// Fuzz tests for nimblecas.particle_kernels (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Kernels of time obey the equation of Bloch by finite differences, and two of them joined by an integral give the one of the sum of the
// times. The Green functions of Coulomb obey their equations, jump at the source, are symmetric, and the parts add up to the whole.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.particle_kernels;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Kernel = std::function<Result<Z>(double)>;
using Point = std::array<double, 3>;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }

// Two derivatives of the polynomial through nine points.
struct Jet {
    Z first;
    Z second;
    double size = 0.0;
};
auto jet(const Kernel& f, double x, double h) -> Result<Jet> {
    constexpr std::array kFirst{4.0 / 5, -1.0 / 5, 4.0 / 105, -1.0 / 280};
    constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
    return f(x)
        .and_then([&](Z middle) {
            return try_fold(std::views::enumerate(std::views::zip(kFirst, kSecond)), Jet{.first = {}, .second = -205.0 / 72 * middle, .size = std::abs(middle)}, [&](Jet j, const auto& entry) {
                const auto& [k, weights] = entry;
                const double step = h * static_cast<double>(k + 1);
                return zip_results(f(x - step), f(x + step)).transform(unpacked([&](Z low, Z high) {
                    j.first += std::get<0>(weights) * (high - low);
                    j.second += std::get<1>(weights) * (high + low);
                    j.size = std::max({j.size, std::abs(low), std::abs(high)});
                    return j;
                }));
            });
        })
        .transform([&](const Jet& j) { return Jet{.first = j.first / h, .second = j.second / (h * h), .size = j.size}; });
}

struct Oscillator {
    double mass = 1.0;
    double frequency = 1.0;
};
auto oscillator(fuzz::Source& s) -> Oscillator {
    const double mass = between(s, 0.3, 3.0);
    const double frequency = s.below(5) == 0 ? 0.0 : between(s, 0.2, 2.0);
    return {mass, frequency};
}
auto kernel(const Oscillator& o, Z tau, double x, double y) -> Result<Z> { return mehler_kernel(o.mass, o.frequency, tau, std::array{x}, std::array{y}); }

// dK/dtau = K'' / (2 m) - m w^2 x^2 K / 2 for complex times.
auto bloch_equation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Oscillator o = oscillator(s);
    const double damping = between(s, 0.3, 2.0);
    const Z tau{damping, between(s, -9.0, 9.0)};
    const double x = between(s, -1.5, 1.5);
    const double y = between(s, -1.5, 1.5);
    // Kernels for short times are steep.
    constexpr double h = 0.004;
    return zip_results(kernel(o, tau, x, y), jet([&](double d) { return kernel(o, tau + d, x, y); }, 0.0, h), jet([&](double d) { return kernel(o, tau, x + d, y); }, 0.0, h))
        .transform(unpacked([&](Z k, const Jet& time, const Jet& place) {
            const Z rest = time.first - place.second / (2 * o.mass) + o.mass * o.frequency * o.frequency * x * x / 2 * k;
            return verdict(std::abs(rest) <= 1e-7 * (time.size + place.size), std::format("{} is left of {}", std::abs(rest), time.size));
        }))
        .value_or(fuzz::Verdict{"no kernel"});
}

// The integral over the point in the middle, by the rule of the trapezium, which is as good as exact for a Gaussian.
auto joined_times(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Oscillator o = oscillator(s);
    const double a = between(s, 0.5, 1.0);
    const Z first{a, between(s, -6.0, 6.0)};
    const double b = between(s, 0.5, 1.0);
    const Z second{b, between(s, -6.0, 6.0)};
    const double x = between(s, -1.0, 1.0);
    const double y = between(s, -1.0, 1.0);
    constexpr double kReach = 90.0;
    constexpr int kPoints = 12000;
    constexpr double h = 2 * kReach / kPoints;
    return zip_results(kernel(o, first + second, x, y), try_fold(std::views::iota(0, kPoints + 1), Z{}, [&](Z sum, int k) {
               const double z = -kReach + h * k;
               return zip_results(kernel(o, first, x, z), kernel(o, second, z, y)).transform(unpacked([&](Z p, Z q) { return sum + h * p * q; }));
           }))
        .transform(unpacked([&](Z whole, Z sum) { return verdict(std::abs(whole - sum) <= 1e-9 * (std::abs(whole) + 1e-3), std::format("{} {} joined, {} {} at once", sum.real(), sum.imag(), whole.real(), whole.imag())); }))
        .value_or(fuzz::Verdict{"no kernel"});
}

struct Atom {
    double charge = 1.0;
    double mass = 1.0;
    Z energy;
};
auto atom(fuzz::Source& s) -> Atom {
    const double charge = between(s, -2.0, 2.0);
    const double mass = between(s, 0.4, 2.0);
    const double re = between(s, -2.0, 3.0);
    const double im = between(s, -1.0, 1.0);
    const std::uint64_t kind = s.below(3);
    return {charge, mass, kind == 0 ? Z{0.0} : kind == 1 ? Z{std::abs(re)} : Z{re, im}};
}
auto point(fuzz::Source& s, double r) -> Point {
    const double cosine = between(s, -1.0, 1.0);
    const double angle = between(s, 0.0, 6.28);
    const double sine = std::sqrt(1 - cosine * cosine);
    return {r * sine * std::cos(angle), r * sine * std::sin(angle), r * cosine};
}
auto green(const Atom& a, const Point& x, const Point& y) -> Result<Z> { return coulomb_green(a.charge, a.mass, a.energy, x, y); }

auto coulomb_equation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Atom a = atom(s);
    const double r = between(s, 0.8, 2.0);
    const Point x = point(s, r);
    const double far = between(s, 3.0, 4.0);
    const Point y = point(s, far);
    const auto along = [&](double i, double j, double k) {
        return jet([&](double d) { return green(a, {x[0] + i * d, x[1] + j * d, x[2] + k * d}, y); }, 0.0, 0.03);
    };
    return zip_results(green(a, x, y), green(a, y, x), along(1, 0, 0), along(0, 1, 0), along(0, 0, 1))
        .transform(unpacked([&](Z g, Z turned, const Jet& i, const Jet& j, const Jet& k) {
            const Z rest = (a.energy + a.charge / r) * g + (i.second + j.second + k.second) / (2 * a.mass);
            return verdict(std::abs(rest) <= 1e-6 * i.size && std::abs(g - turned) <= 1e-13 * std::abs(g), std::format("{} is left of {}", std::abs(rest), i.size));
        }))
        .value_or(fuzz::Verdict{"no kernel"});
}

auto parts_of_coulomb(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Atom a = atom(s);
    const double r = between(s, 0.3, 0.8);
    const double far = between(s, 2.0, 3.0);
    const Point x = point(s, r);
    const Point y = point(s, far);
    const double cosine = std::inner_product(x.begin(), x.end(), y.begin(), 0.0) / (r * far);
    struct State {
        Z sum;
        double before = 0.0;
        double now = 1.0;
    };
    return zip_results(green(a, x, y), try_fold(std::views::iota(0, 34), State{}, [&](State at, int l) {
               return coulomb_radial_green(a.charge, a.mass, l, a.energy, r, far).transform([&](Z g) {
                   at.sum += (2.0 * l + 1) / (4 * std::numbers::pi * r * far) * g * at.now;
                   const double next = ((2.0 * l + 1) * cosine * at.now - l * at.before) / (l + 1.0);
                   at.before = at.now;
                   at.now = next;
                   return at;
               });
           }))
        .transform(unpacked([&](Z whole, const State& parts) { return verdict(std::abs(whole - parts.sum) <= 1e-11 * (std::abs(whole) + 0.01), std::format("{} and the parts {}", whole.real(), parts.sum.real())); }))
        .value_or(fuzz::Verdict{"no kernel"});
}

// The equation away from the source, and at the source the slope jumps by 2 m.
auto radial_equation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Atom a = atom(s);
    const int l = static_cast<int>(s.below(6));
    const double at = between(s, 0.5, 3.0);
    const auto g = [&](double r, double source) { return coulomb_radial_green(a.charge, a.mass, l, a.energy, r, source); };
    constexpr double h = 1e-5;
    return zip_results(g(at, at), g(at + h, at), g(at - h, at), jet([&](double r) { return g(r, 6.0); }, at, 0.02), g(at, 6.0))
        .transform(unpacked([&](Z middle, Z above, Z below, const Jet& j, Z value) {
            const Z rest = (a.energy + a.charge / at - l * (l + 1.0) / (2 * a.mass * at * at)) * value + j.second / (2 * a.mass);
            const Z jump = (above + below - 2.0 * middle) / h;
            return verdict(std::abs(jump - 2 * a.mass) <= 1e-3 * (1 + std::abs(middle)) * (1 + l * l) && std::abs(rest) <= 1e-6 * j.size, std::format("jump {}, {} is left of {}", jump.real(), std::abs(rest), j.size));
        }))
        .value_or(fuzz::Verdict{"no kernel"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    return fuzz::Suite("nimblecas.particle_kernels", 60)
        .function("mehler_kernel", [](double m, double w, double re, double im, double x) { return mehler_kernel(m, w, {re, im}, std::array{x, 0.5}, std::array{-0.25, x}); }, length, length, length, number, number)
        .function("coulomb_green", [](double charge, double m, double re, double im, double x) { return coulomb_green(charge, m, {re, im}, {x, 0.25, 0.0}, {-1.0, 0.5, x}); }, number, length, number, number, number)
        .function("coulomb_radial_green", [](double charge, std::int64_t l, double re, double r, double s) { return coulomb_radial_green(charge, 1.0, static_cast<int>(l), re, r, s); }, number, fuzz::integers(-1, 1001), number, length, length)
        .law("bloch_equation", bloch_equation, seeds)
        .law("joined_times", joined_times, seeds)
        .law("coulomb_equation", coulomb_equation, seeds)
        .law("parts_of_coulomb", parts_of_coulomb, seeds)
        .law("radial_equation", radial_equation, seeds)
        .run();
}
