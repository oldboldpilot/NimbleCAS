// Fuzz tests for nimblecas.product_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// On random domains with random conditions the kernels are symmetric, solve their equation by finite differences, obey the conditions at the
// faces, do not depend on the way of the computation, and have the singularity of all of space. The solutions for data that are made from a
// function give that function.

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.fuzz;
import nimblecas.product_green;
import nimblecas.quadrature;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).or_else([](MathError e) { return Result<fuzz::Verdict>{std::format("where a value was due: {}", to_string_view(e))}; }).value_or(std::nullopt);
}
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

auto end_from(fuzz::Source& s, bool with_film) -> DomainEnd {
    const auto kind = static_cast<EndCondition>(s.below(with_film ? 3 : 2));
    return {.kind = kind, .film = kind == EndCondition::film ? 0.2 + 3 * unit(s) : 0.0};
}
struct Case {
    ProductDomain domain;
    Point x;
    Point s;
    std::string text;
    double volume = 1.0;
};
auto case_from(fuzz::Source& s, std::size_t n, bool with_film, bool bounded_only = false) -> Case {
    Case c;
    for ([[maybe_unused]] const std::size_t i : indices(n)) {
        const std::uint64_t kind = bounded_only ? 2 + s.below(2) : s.below(4);
        const double length = 0.7 + unit(s);
        const DomainEnd left = end_from(s, with_film);
        const DomainEnd right = end_from(s, with_film);
        const auto name = [](const DomainEnd& e) { return e.kind == EndCondition::value ? "D" : e.kind == EndCondition::slope ? "N" : "R"; };
        c.domain.push_back(kind == 0 ? DomainFactor{WholeLine{}} : kind == 1 ? DomainFactor{HalfLine{left}} : kind == 2 ? DomainFactor{Interval{length, left, right}} : DomainFactor{PeriodicLine{length}});
        c.text += kind == 0 ? "line " : kind == 1 ? std::format("half {} ", name(left)) : kind == 2 ? std::format("{}{} ", name(left), name(right)) : "circle ";
        c.volume *= length;
        const double a = 0.15 + 0.7 * unit(s);
        const double b = 0.15 + 0.7 * unit(s);
        c.x.push_back(a * length);
        c.s.push_back(b * length);
    }
    return c;
}
auto distance(const Case& c) -> double {
    double sum = 0.0;
    for (const auto& [f, a, b] : std::views::zip(c.domain, c.x, c.s)) {
        const double d = std::holds_alternative<PeriodicLine>(f) ? std::remainder(a - b, std::get<PeriodicLine>(f).length) : a - b;
        sum += d * d;
    }
    return std::sqrt(sum);
}
auto sigma_from(fuzz::Source& s, const Case& c) -> Z {
    const std::uint64_t kind = s.below(4);
    const double size = 20 * unit(s);
    const double angle = kPi * (2 * unit(s) - 1);
    return kind == 0 ? Z{} : kind == 1 ? Z{size} : kind == 2 ? Z{-size} : std::polar(size, angle);
}

auto kernels(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(3);
    const Case c = case_from(s, n, true);
    const Z sigma = sigma_from(s, c);
    const double r = distance(c);
    if (r < 0.05) {
        return fuzz::skip();
    }
    const auto g = [&](const Point& x) { return product_green(c.domain, sigma, x, c.s); };
    const auto here = g(c.x);
    const std::string where = std::format("{}sigma {} {}", c.text, sigma.real(), sigma.imag());
    if (here.transform([](Z v) { return std::abs(v) > 1e3; }) == true || here == std::unexpected(MathError::domain_error)) {
        return fuzz::skip();  // next to an eigenvalue
    }
    // Differences of the eighth order.
    const double h = std::min(0.025, r / 12);
    constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
    const auto curvature = here.and_then([&](Z middle) {
        return try_fold(indices(n), Z{}, [&](Z sum, std::size_t axis) {
            return try_fold(indices(4), sum - 205.0 / 72 * middle / (h * h), [&](Z all, std::size_t k) {
                Point low = c.x;
                Point high = c.x;
                low[axis] -= h * static_cast<double>(k + 1);
                high[axis] += h * static_cast<double>(k + 1);
                return zip_results(g(low), g(high)).transform(unpacked([&](Z a, Z b) { return all + kSecond.at(k) * (a + b) / (h * h); }));
            });
        });
    });
    // A constant less than delta where the mean is taken out.
    const double less = sigma == 0.0 && has_zero_mode(c.domain) ? 1 / c.volume : 0.0;
    const auto equation = checked([&](Z v, Z back, Z bend) -> fuzz::Verdict {
        const double size = std::abs(v) + 0.1;
        if (std::abs(v - back) > 1e-11 * size) {
            return std::format("{}: not symmetric, {} and {}", where, v.real(), back.real());
        }
        return verdict(std::abs(-bend + sigma * v + less) < 1e-9 * size / (h * h) + 1e-5 * size / (r * r), std::format("{}: the equation leaves {}", where, std::abs(-bend + sigma * v + less)));
    }, here, product_green(c.domain, sigma, c.s, c.x), curvature);
    if (equation) {
        return equation;
    }
    // The conditions at each face, for the source on it.
    for (const std::size_t axis : indices(n)) {
        const auto face = [&](const DomainEnd& e, double wall, double outward) -> fuzz::Verdict {
            Point y = c.s;
            y[axis] = wall;
            const auto value = product_green(c.domain, sigma, c.x, y);
            const auto slope = product_green(c.domain, sigma, c.x, y, axis);
            return checked([&](Z v, Z d) {
                const Z rest = e.kind == EndCondition::value ? v : outward * d + e.film * v;
                return verdict(std::abs(rest) < 1e-10 * (std::abs(v) + std::abs(d) + 0.1), std::format("{}: a condition at a face leaves {}", where, std::abs(rest)));
            }, value, slope);
        };
        if (std::holds_alternative<HalfLine>(c.domain[axis])) {
            if (const auto v = face(std::get<HalfLine>(c.domain[axis]).end, 0.0, -1.0)) {
                return v;
            }
        }
        if (std::holds_alternative<Interval>(c.domain[axis])) {
            const Interval& i = std::get<Interval>(c.domain[axis]);
            for (const auto& v : {face(i.left, 0.0, -1.0), face(i.right, i.length, 1.0)}) {
                if (v) {
                    return v;
                }
            }
        }
    }
    return fuzz::pass();
}

// On both sides of |Im| = Re the integral and the sum over eigenfunctions have to agree; and next to the source the kernel is that of all of space.
auto two_ways(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(3);
    Case c = case_from(s, n, false);
    if (distance(c) < 0.02) {
        return fuzz::skip();
    }
    const double size = 0.1 + 20 * unit(s);
    const auto at = [&](double turn) { return product_green(c.domain, Z{size, size * turn}, c.x, c.s); };
    const auto ways = checked([&](Z a, Z b) { return verdict(std::abs(a - b) < 1e-10 * (std::abs(a) + 0.01), std::format("{}: {} by one way and {} by the other", c.text, a.real(), b.real())); }, at(1 - 1e-13), at(1 + 1e-13));
    if (ways || n == 1) {
        return ways;
    }
    const Z sigma = sigma_from(s, c);
    const auto rest = [&](double d) {
        Point near = c.s;
        near.front() += d;
        return zip_results(product_green(c.domain, sigma, near, c.s), helmholtz_free(static_cast<int>(n), sigma, d)).transform(unpacked([](Z g, Z f) { return g - f; }));
    };
    return checked([&](Z a, Z b) { return verdict(std::abs(a) > 100 || std::abs(a - b) < 0.02 * (1 + std::abs(a) + std::sqrt(std::abs(sigma))), std::format("{}: the singularity, {} and {}", c.text, std::abs(a), std::abs(b))); }, rest(1e-3), rest(1e-5));
}

auto heat(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s, 1, true);
    const double first = std::pow(10.0, -3 + 3 * unit(s));
    const double second = std::pow(10.0, -3 + 3 * unit(s));
    // The state at one time makes that at another.
    const auto length = std::holds_alternative<Interval>(c.domain.front()) ? std::get<Interval>(c.domain.front()).length : std::holds_alternative<PeriodicLine>(c.domain.front()) ? std::get<PeriodicLine>(c.domain.front()).length : 20.0;
    const double low = std::holds_alternative<WholeLine>(c.domain.front()) ? -20.0 : 0.0;
    const auto through = integrate_adaptive([&](double y) { return product_heat_kernel(c.domain, first, c.x, Point{y}).value_or(0.0) * product_heat_kernel(c.domain, second, Point{y}, c.s).value_or(0.0); }, low, length, {.absolute = 1e-13, .relative = 1e-11, .breakpoints = {std::min(c.x.front(), c.s.front()), std::max(c.x.front(), c.s.front()) + 1e-6}});
    const auto way = checked([&](const QuadratureResult& a, double b) { return verdict(std::abs(a.value - b) < 1e-10 * (1 + b), std::format("{}: {} by two steps and {} by one", c.text, a.value, b)); }, through, product_heat_kernel(c.domain, first + second, c.x, c.s));
    if (way) {
        return way;
    }
    // Between the bounds, on a square with u = 0.
    const ProductDomain square{Interval{1.0, {}, {}}, Interval{1.0, {}, {}}};
    const Point x{unit(s), unit(s)};
    const Point y{unit(s), unit(s)};
    const auto depth = [](const Point& p) { return std::min({p[0], 1 - p[0], p[1], 1 - p[1]}); };
    return checked([](double k, const KernelBounds& b) { return verdict(k >= b.lower * (1 - 1e-12) - 1e-13 && k <= b.upper * (1 + 1e-12) + 1e-13, "outside of the bounds"); }, product_heat_kernel(square, first, x, y), dirichlet_heat_bounds(2, first, std::hypot(x[0] - y[0], x[1] - y[1]), std::max(depth(x), depth(y))));
}

// u = cos(a x + b) cos(c y + d) + e, in the time multiplied by cos(w t).
auto solutions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(2);
    const Case c = case_from(s, n, true, true);
    Point waves;
    Point phases;
    for (const DomainFactor& f : c.domain) {
        waves.push_back(std::holds_alternative<PeriodicLine>(f) ? 2 * kPi / std::get<PeriodicLine>(f).length : 3 * unit(s));
        phases.push_back(6 * unit(s));
    }
    const double constant = unit(s);
    const double sigma = s.chance(0.5) ? 0.0 : 5 * unit(s);
    const auto part = [&](std::span<const double> y, std::optional<std::size_t> slope) {
        double p = 1.0;
        for (const std::size_t i : indices(n)) {
            const double angle = waves[i] * y[i] + phases[i];
            p *= slope == i ? -waves[i] * std::sin(angle) : std::cos(angle);
        }
        return p;
    };
    const double size = std::inner_product(waves.begin(), waves.end(), waves.begin(), 0.0);
    const auto data = [&](const DomainFace& face, std::span<const double> y) {
        const Interval& i = std::get<Interval>(c.domain[face.axis]);
        const DomainEnd& e = face.upper ? i.right : i.left;
        const double slope = (face.upper ? 1.0 : -1.0) * part(y, face.axis);
        const double value = part(y, std::nullopt) + constant;
        return e.kind == EndCondition::value ? value : slope + e.film * value;
    };
    const double here = part(c.x, std::nullopt) + constant;
    const bool open = sigma == 0.0 && has_zero_mode(c.domain);
    const auto still = solve_on_product(c.domain, sigma, [&](std::span<const double> y) { return (size + sigma) * part(y, std::nullopt) + sigma * constant; }, data, c.x);
    const auto first = checked([&](const DomainSolution& v) {
        // With a zero mode u is found less its mean.
        double mean = 0.0;
        if (open) {
            mean = constant;
            double product = 1.0;
            for (const std::size_t i : indices(n)) {
                const bool circle = std::holds_alternative<PeriodicLine>(c.domain[i]);
                const double length = circle ? std::get<PeriodicLine>(c.domain[i]).length : std::get<Interval>(c.domain[i]).length;
                product *= (std::sin(waves[i] * length + phases[i]) - std::sin(phases[i])) / (waves[i] * length);
            }
            mean += product;
        }
        return verdict(std::abs(v.value - here + mean) < 1e-9 && std::abs(v.defect) < 1e-9, std::format("{}: {} for {}, defect {}", c.text, v.value, here - mean, v.defect));
    }, still);
    if (first) {
        return first;
    }
    const double w = 3 * unit(s);
    const double t = 0.05 + unit(s);
    const double d = 0.3 + unit(s);
    const HeatData moving{.initial = [&](std::span<const double> y) { return part(y, std::nullopt) + constant; },
                          .source = [&](std::span<const double> y, double u) { return (d * size * std::cos(w * u) - w * std::sin(w * u)) * part(y, std::nullopt) - constant * w * std::sin(w * u); },
                          .boundary = [&](const DomainFace& face, std::span<const double> y, double u) { return std::cos(w * u) * data(face, y); }};
    return checked([&](double v) { return verdict(std::abs(v - here * std::cos(w * t)) < 1e-9, std::format("{}: heat {} for {}", c.text, v, here * std::cos(w * t))); }, heat_on_product(c.domain, d, moving, t, c.x));
}

// Kernels for complex times join: the integral over the point in the middle gives the sum of the times; for real times they are the heat kernels.
auto evolution(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double length = 0.5 + unit(s);
    const DomainEnd left = end_from(s, true);
    const DomainEnd right = end_from(s, true);
    const ProductDomain domain{s.below(4) == 0 ? DomainFactor{PeriodicLine{length}} : DomainFactor{Interval{length, left, right}}};
    const double damped = 0.02 + 0.1 * unit(s);
    const Z first{damped, unit(s) - 0.5};
    const double more = 0.02 + 0.1 * unit(s);
    const Z second{more, unit(s) - 0.5};
    const double x = length * unit(s);
    const double y = length * unit(s);
    constexpr std::array kNodes{-0.90617984593866399280, -0.53846931010568309104, 0.0, 0.53846931010568309104, 0.90617984593866399280};
    constexpr std::array kWeights{0.23692688505618908751, 0.47862867049936646804, 0.56888888888888888889, 0.47862867049936646804, 0.23692688505618908751};
    constexpr int kPieces = 40;
    const auto joined = try_fold(std::views::iota(0, kPieces), Z{}, [&](Z sum, int k) {
        return try_fold(std::views::zip(kNodes, kWeights), sum, [&](Z all, const auto& q) {
            const double z = length * (2 * k + 1 + std::get<0>(q)) / (2 * kPieces);
            return zip_results(product_evolution_kernel(domain, first, Point{x}, Point{z}), product_evolution_kernel(domain, second, Point{z}, Point{y})).transform(unpacked([&](Z a, Z b) { return all + length / (2 * kPieces) * std::get<1>(q) * a * b; }));
        });
    });
    return checked([&](Z whole, Z sum, Z real, double heat) {
        return verdict(std::abs(whole - sum) < 1e-8 * (1 + std::abs(whole)) && std::abs(real - heat) < 1e-11 * (1 + std::abs(heat)), std::format("joined {} {}, at once {} {}, heat {} {}", sum.real(), sum.imag(), whole.real(), whole.imag(), real.real(), heat));
    }, product_evolution_kernel(domain, first + second, Point{x}, Point{y}), joined, product_evolution_kernel(domain, damped, Point{x}, Point{y}), product_heat_kernel(domain, damped, Point{x}, Point{y}));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 1, true), fuzz::any_real(), 0.2);
    const auto inside = fuzz::magnitudes(-3, 0, false);
    const auto kinds = fuzz::integers(0, 3);
    const auto made = [](std::int64_t kind, double film) { return ProductDomain{Interval{1.0, {static_cast<EndCondition>(kind), film}, {}}, HalfLine{{static_cast<EndCondition>(kind), film}}}; };
    const auto one = [](std::span<const double> y) { return y.front(); };
    return fuzz::Suite("nimblecas.product_green", 40)
        .function("has_zero_mode", [=](std::int64_t k, double f) { return has_zero_mode(made(k, f)); }, kinds, number)
        .function("image_sources", [=](std::int64_t k, double a, double r) { return image_sources(made(k, 0.0), Point{a, a}, Point{0.5, 0.5}, r).transform([](const auto& v) { return v.size(); }); }, fuzz::integers(0, 1), inside, fuzz::mixed(fuzz::magnitudes(-1, 2, false), fuzz::any_real(), 0.1))
        .function("product_heat_kernel", [=](std::int64_t k, double f, double t, double a) { return product_heat_kernel(made(k, f), t, Point{a, a}, Point{0.5, 0.5}); }, kinds, number, number, inside)
        .function("dirichlet_heat_bounds", [](std::int64_t n, double t, double r, double d) { return dirichlet_heat_bounds(static_cast<int>(n), t, r, d).transform([](const KernelBounds& b) { return b.upper; }); }, fuzz::integers(0, 4), number, number, number)
        .function("product_green", [=](std::int64_t k, double f, double re, double im, double a) { return product_green(made(k, f), {re, im}, Point{a, a}, Point{0.5, 0.5}); }, kinds, inside, fuzz::magnitudes(-2, 2, true), fuzz::magnitudes(-2, 1, true), inside)
        .function("product_green_power", [=](std::int64_t k, double p, double re, double a) { return product_green_power(made(k, 1.0), p, re, Point{a, a}, Point{0.5, 0.5}); }, kinds, fuzz::magnitudes(-1, 0.7, false), fuzz::magnitudes(-2, 2, false), inside)
        .function("product_wave", [=](std::int64_t k, double t, double a) { return product_wave(made(k, 0.0), {}, [](double u) { return u; }, t, Point{a, a}, Point{0.5, 0.5}); }, fuzz::integers(0, 1), fuzz::magnitudes(-1, 1, false), inside)
        .function("product_schroedinger", [](std::int64_t k, double t, double a) { return product_schroedinger({HalfLine{{static_cast<EndCondition>(k)}}}, 0.5, t, Point{a}, Point{0.5}); }, kinds, number, inside)
        .function("product_poisson_kernel", [=](std::int64_t k, double re, double a, bool upper) { return product_poisson_kernel(made(k, 1.0), re, Point{a, a}, {.axis = 0, .upper = upper}, Point{upper ? 1.0 : 0.0, 0.5}); }, kinds, fuzz::magnitudes(-2, 2, false), inside, fuzz::one_of(std::vector<bool>{false, true}))
        .function("solve_on_product", [=](double re, double a) { return solve_on_product({Interval{}}, re, one, {}, Point{a}).transform([](const DomainSolution& v) { return v.value; }); }, number, inside)
        .function("heat_on_product", [=](double t, double a) { return heat_on_product({Interval{}}, 1.0, {.initial = one, .source = {}, .boundary = {}}, t, Point{a}); }, number, inside)
        .function("product_evolution_kernel", [](std::int64_t k, double re, double im, double a) { return product_evolution_kernel({Interval{1.0, {static_cast<EndCondition>(k), 1.0}, {}}, WholeLine{}}, {re, im}, Point{a, a}, Point{0.5, 0.1}); }, kinds, fuzz::magnitudes(-4, 1, false), number, inside)
        .law("evolution", evolution, seeds)
        .law("kernels", kernels, seeds)
        .law("two_ways", two_ways, seeds)
        .law("heat", heat, seeds)
        .law("solutions", solutions, seeds)
        .run();
}
