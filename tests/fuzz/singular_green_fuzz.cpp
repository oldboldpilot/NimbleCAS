// Fuzz tests for nimblecas.singular_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each kernel is put into its equation by finite differences away from the source, its slope jumps by -1 / p at the source, it is
// symmetric, and radial kernels obey the conditions at their ends.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.singular_green;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Kernel = std::function<Result<Z>(double)>;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// The value and two derivatives from the polynomial through nine points at the distance h.
struct Jet {
    Z value;
    Z slope;
    Z second;
    double size = 0.0;
};
auto jet(const Kernel& f, double x, double h) -> Result<Jet> {
    constexpr std::array kFirst{4.0 / 5, -1.0 / 5, 4.0 / 105, -1.0 / 280};
    constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
    return f(x).and_then([&](Z middle) {
        return try_fold(std::views::enumerate(std::views::zip(kFirst, kSecond)), Jet{.value = middle, .slope = {}, .second = -205.0 / 72 * middle, .size = std::abs(middle)}, [&](Jet j, const auto& entry) {
            const auto& [k, weights] = entry;
            const double step = h * static_cast<double>(k + 1);
            return zip_results(f(x - step), f(x + step)).transform(unpacked([&](Z low, Z high) {
                j.slope += std::get<0>(weights) * (high - low);
                j.second += std::get<1>(weights) * (high + low);
                j.size = std::max({j.size, std::abs(low), std::abs(high)});
                return j;
            }));
        }).transform([&](Jet j) {
            j.slope /= h;
            j.second /= h * h;
            return j;
        });
    });
}
// p u'' + p' u' = q u at x, on a side of the source.
auto solves(const Kernel& f, double x, double h, double p, double p_slope, Z q) -> fuzz::Verdict {
    return jet(f, x, h).transform([&](const Jet& j) {
        const Z rest = p * j.second + p_slope * j.slope - q * j.value;
        const double size = (std::abs(p) / (h * h) + std::abs(p_slope) / h + std::abs(q)) * j.size;
        return verdict(std::abs(rest) <= 1e-9 * size, std::format("not a solution at {}: {} of {}", x, std::abs(rest), size));
    }).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

auto on_the_line(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double at = 6 * unit(s) - 3;
    const double source = 6 * unit(s) - 3;
    const double re = 2 * unit(s) - 0.45;
    const double im = 2 * unit(s) - 1;
    const Z a{re, im};
    const double h = std::min(0.05, std::abs(at - source) / 5);
    if (h < 0.005) {
        return fuzz::skip();
    }
    const auto symmetric = zip_results(oscillator_green(a, at, source), oscillator_green(a, source, at)).transform(unpacked([](Z x, Z y) { return x == y; }));
    if (symmetric != true) {
        return "not symmetric";
    }
    if (const auto v = solves([&](double x) { return airy_green(x, source); }, at, h, 1, 0, at)) {
        return v;
    }
    return solves([&](double x) { return oscillator_green(a, x, source); }, at, h, 1, 0, at * at / 4 + a);
}
auto on_the_sphere(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double at = 1.6 * unit(s) - 0.8;
    const double source = 1.6 * unit(s) - 0.8;
    const double m = s.chance(0.5) ? 0.0 : 2 * unit(s);
    const double re = 3 * unit(s) - 0.5;
    const double im = 0.1 + unit(s);
    const Z nu{re, im};
    const double h = std::min(0.02, std::abs(at - source) / 5);
    if (h < 0.004) {
        return fuzz::skip();
    }
    return solves([&](double x) { return legendre_green(nu, m, x, source); }, at, h, 1 - at * at, -2 * at, m * m / (1 - at * at) - nu * (nu + 1.0));
}

auto radial_equation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    RadialProblem p{.dimension = 1 + static_cast<int>(s.below(5)), .angular = s.chance(0.5) ? static_cast<double>(s.below(4)) : 4 * unit(s)};
    const std::uint64_t kind = s.below(4);
    const double size = 6 * unit(s);
    const double angle = 2 * std::numbers::pi * unit(s) - std::numbers::pi;
    p.sigma = kind == 0 ? Z{} : kind == 1 ? Z{size} : kind == 2 ? Z{-size} : std::polar(size, angle);
    const bool inner = s.chance(0.5);
    const bool outer = s.chance(0.5);
    p.inner = inner ? 0.5 + unit(s) : 0.0;
    p.outer = outer ? 3.0 + unit(s) : p.outer;
    p.at_inner = {.value = 1.0, .slope = -unit(s)};
    p.at_outer = {.value = 1.0, .slope = unit(s)};
    const double at = 1.7 + unit(s);
    const double source = 1.7 + unit(s);
    const double h = std::min(0.03, std::abs(at - source) / 5);
    if (h < 0.004) {
        return fuzz::skip();
    }
    const double n = p.dimension;
    const Kernel f = [&](double r) { return radial_green(p, r, source); };
    if (f(at) == std::unexpected(MathError::not_implemented)) {
        return fuzz::skip();
    }
    if (const auto v = solves(f, at, h, 1, (n - 1) / at, p.angular * (p.angular + n - 2) / (at * at) + p.sigma)) {
        return v;
    }
    // The recurrences give the same.
    const auto quick = zip_results(radial_reflections(p, at, source, 3), radial_reflection(p, at, source), radial_green(p, at, source)).transform(unpacked([](const std::vector<Z>& a, Z b, Z size) { return std::abs(a.front() - b) <= 1e-11 * std::abs(size); }));
    if (quick != true) {
        return "by recurrence something else";
    }
    // Conditions at the ends, by differences to one side; the source derivative there by symmetry is the slope of the kernel.
    const auto end = [&](double r, const RadialEnd& e) -> fuzz::Verdict {
        return zip_results(radial_green(p, source, r), radial_green(p, source, r, 1)).transform(unpacked([&](Z v, Z slope) {
            return verdict(std::abs(e.value * v + e.slope * slope) <= 1e-13 * (std::abs(v) + std::abs(slope)), "a condition at an end");
        })).value_or(fuzz::Verdict{"an error at an end"});
    };
    if (inner) {
        if (const auto v = end(p.inner, p.at_inner)) {
            return v;
        }
    }
    if (outer) {
        if (const auto v = end(p.outer, p.at_outer)) {
            return v;
        }
    }
    // The jump of the slope in s: G is symmetric, and p G' jumps by -1.
    return zip_results(radial_green(p, at, at * (1 + 1e-12), 1), radial_green(p, at, at * (1 - 1e-12), 1), radial_green(p, at, source), radial_green(p, source, at)).transform(unpacked([&](Z above, Z below, Z a, Z b) {
        const double jump = std::pow(at, 1 - n);
        return verdict(std::abs(above - below + jump) < 1e-9 * (jump + std::abs(above)) && std::abs(a - b) <= 1e-13 * std::abs(a), "the jump, or symmetry");
    })).value_or(fuzz::Verdict{"an error at the source"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto cosine = fuzz::mixed(fuzz::magnitudes(-3, 0, true), fuzz::any_real(), 0.1);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    return fuzz::Suite("nimblecas.singular_green", 60)
        .function("airy_green", airy_green, number, number)
        .function("oscillator_green", [](double re, double im, double x, double s) { return oscillator_green({re, im}, x, s); }, number, number, number, number)
        .function("legendre_green", [](double re, double m, double x, double s) { return legendre_green({re, 0.1}, m, x, s); }, number, number, cosine, cosine)
        .function("legendre_zero_green", legendre_zero_green, cosine, cosine)
        .function("radial_green", [](std::int64_t n, double l, double re, double r, double s) { return radial_green({.dimension = static_cast<int>(n), .angular = l, .sigma = re}, r, s); }, fuzz::integers(0, 9), length, number, length, length)
        .function("radial_reflection", [](std::int64_t n, double l, double re, double r, double outer) { return radial_reflection({.dimension = static_cast<int>(n), .angular = l, .sigma = re, .outer = outer}, r, r); }, fuzz::integers(0, 9), length, number, length, length)
        .function("radial_reflections", [](std::int64_t n, double re, double r, double outer, std::int64_t count) { return radial_reflections({.dimension = static_cast<int>(n), .sigma = re, .outer = outer}, r, r, static_cast<std::size_t>(count)); }, fuzz::integers(0, 9), number, length, length, fuzz::integers(0, 40))
        .function("radial_carriers", [](std::int64_t n, double re, double r, double outer, std::int64_t count) { return radial_carriers({.dimension = static_cast<int>(n), .sigma = re, .outer = outer}, r, true, static_cast<std::size_t>(count)); }, fuzz::integers(0, 9), number, length, length, fuzz::integers(0, 40))
        .law("on_the_line", on_the_line, seeds)
        .law("on_the_sphere", on_the_sphere, seeds)
        .law("radial_equation", radial_equation, seeds)
        .run();
}
