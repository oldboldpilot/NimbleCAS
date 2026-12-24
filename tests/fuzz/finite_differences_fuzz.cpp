// Fuzz tests for nimblecas.finite_differences (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.finite_differences;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }
auto real(fuzz::Source& s) -> double { return static_cast<double>(s.below(2001)) / 1000 - 1; }
auto fraction(fuzz::Source& s, std::uint64_t reach) -> BigRational {
    const auto top = static_cast<std::int64_t>(s.below(2 * reach + 1)) - static_cast<std::int64_t>(reach);
    return BigRational::from_int(top).divide(BigRational::from_int(1 + static_cast<std::int64_t>(s.below(6)))).value_or(BigRational::from_int(-987654321));
}
auto close(const std::vector<double>& a, const Result<std::vector<double>>& b, double tolerance) -> bool {
    return b.transform([&](const std::vector<double>& value) { return std::ranges::equal(a, value, [&](double x, double y) { return near(x, y, tolerance); }); }).value_or(false);
}

auto stencil(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<BigRational> offsets;
    const std::size_t n = 1 + s.below(8);
    for (std::size_t k = 0; k < n; ++k) {
        offsets.push_back(fraction(s, 12));
    }
    const std::size_t order = s.below(n + 1);
    const auto weights = stencil_weights(offsets, order);
    std::vector<BigRational> sorted = offsets;
    std::ranges::sort(sorted);
    if (order >= n || std::ranges::adjacent_find(sorted) != sorted.end()) {
        return holds(!weights, "an error");
    }
    // The moments sum w x^m are m! for m = order and 0 for the other m below n.
    for (std::size_t m = 0; m < n; ++m) {
        BigRational sum;
        for (const auto& [w, x] : std::views::zip(*weights, offsets)) {
            sum = sum.add(w.multiply(x.pow(static_cast<std::int64_t>(m)).value_or(BigRational::from_int(0))));
        }
        if (m == 0) {  // 0^0 is 1
            sum = std::ranges::fold_left(*weights, BigRational{}, [](const BigRational& a, const BigRational& b) { return a.add(b); });
        }
        if (!near(sum.to_double(), m == order ? std::tgamma(static_cast<double>(m) + 1) : 0, 1e-9)) {
            return "a moment";
        }
    }
    return fuzz::pass();
}
auto derivative(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t order = s.below(5);
    const std::size_t accuracy = 1 + s.below(8);
    // A polynomial of degree order + accuracy - 1 is differentiated exactly.
    std::vector<double> c(order + accuracy);
    std::ranges::generate(c, [&] { return real(s); });
    const std::size_t count = 5 + s.below(20);
    const double h = 0.1;
    const auto value = [&](double x, std::size_t m) {
        double out = 0;
        for (std::size_t k = c.size(); k-- > m;) {
            double falling = 1;
            for (std::size_t i = 0; i < m; ++i) {
                falling *= static_cast<double>(k - i);
            }
            out = out * x + c.at(k) * falling;
        }
        return out;
    };
    std::vector<double> u;
    std::vector<double> want;
    for (std::size_t k = 0; k < count; ++k) {
        const double x = h * (static_cast<double>(k) - static_cast<double>(count) / 2);
        u.push_back(value(x, 0));
        want.push_back(value(x, order));
    }
    const auto got = differentiate_samples(u, h, order, accuracy);
    if (count < order + accuracy) {
        return holds(!got, "too few values");
    }
    const double size = 1 + std::abs(std::ranges::max(u, {}, [](double v) { return std::abs(v); }));
    return holds(!got ? count == order + accuracy : close(*got, want, 1e-11 * size * std::pow(h, -static_cast<double>(order)) * 100), "a derivative");
}

auto random_scheme(fuzz::Source& s) -> OneStepScheme {
    OneStepScheme out;
    const auto fill = [&](std::vector<SchemeTerm>& list, std::int64_t reach) {
        for (std::int64_t k = -reach; k <= reach; ++k) {
            list.push_back({k, fraction(s, 5)});
        }
    };
    fill(out.next, static_cast<std::int64_t>(s.below(2)));
    fill(out.known, 1 + static_cast<std::int64_t>(s.below(2)));
    return out;
}
auto named_scheme(fuzz::Source& s) -> OneStepScheme {
    if (s.chance(0.5)) {
        return advection_scheme(static_cast<AdvectionScheme>(s.below(8)), fraction(s, 8)).value_or(OneStepScheme{});
    }
    const auto kind = static_cast<DiffusionScheme>(s.below(4));
    const BigRational root = fraction(s, 3);
    return BigRational::from_int(1).divide(BigRational::from_int(5)).and_then([&](const auto& value) { return diffusion_scheme(kind, root.multiply(root).add(value)); }).transform([&](const auto& got) -> OneStepScheme { return got; }).value_or(OneStepScheme{});
}
// The exact answer against a scan of g over theta.
auto stability(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const OneStepScheme scheme = s.chance(0.5) ? random_scheme(s) : named_scheme(s);
    const auto exact = von_neumann(scheme);
    double greatest = 0;
    for (int k = 0; k <= 400; ++k) {
        const auto g = amplification_factor(scheme, std::numbers::pi * k / 400);
        greatest = std::max(greatest, g ? std::abs(*g) : 0);
    }
    if (!exact) {
        return fuzz::skip();
    }
    if (exact->stable) {
        return holds(greatest <= 1 + 1e-9 && !exact->cos_theta, "a stable scheme");
    }
    const auto growing = amplification_factor(scheme, std::acos(exact->cos_theta->to_double()));
    return holds(growing && std::abs(*growing) > 1 - 1e-12, "a wave that grows");
}
auto modified(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const OneStepScheme scheme = named_scheme(s);
    const auto c = modified_equation(scheme, 12);
    if (!c) {
        return "no equation";
    }
    // log g(theta) for a small theta against the series, whose radius shrinks with the ratio.
    const double theta = 0.01;
    std::complex<double> sum{};
    for (const BigRational& slot : *c | std::views::reverse) {
        sum = sum * std::complex<double>{0, theta} + slot.to_double();
    }
    const auto amplification_factor_result = amplification_factor(scheme, theta);
    if (!amplification_factor_result) { return "amplification_factor gives an error"; }
    const auto g = std::log(*amplification_factor_result);
    OneStepScheme unbalanced = scheme;
    unbalanced.known.front().weight = unbalanced.known.front().weight.add(BigRational::from_int(1));
    return holds(std::abs(sum - g) < 1e-12 && !modified_equation(unbalanced, 3) && !modified_equation(scheme, 21), std::format("the logarithm {} {}", sum.real() - g.real(), sum.imag() - g.imag()));
}
auto orders(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto r = BigRational::from_int(1).divide(BigRational::from_int(3 + static_cast<std::int64_t>(s.below(20))));
    if (!r) { return "divide gives an error"; }
    const auto kind = static_cast<AdvectionScheme>(s.below(8));
    const BigRational signed_r = s.chance(0.5) ? *r : r->negate();
    const auto advection_scheme_result = advection_scheme(kind, signed_r);
    if (!advection_scheme_result) { return "advection_scheme gives an error"; }
    const auto order = scheme_order(*advection_scheme_result, 1, signed_r.negate());
    using enum AdvectionScheme;
    const bool second = kind == lax_wendroff || kind == beam_warming || kind == fromm || kind == crank_nicolson;
    const auto heat = static_cast<DiffusionScheme>(s.below(4));
    const auto diffusion_scheme_result = diffusion_scheme(heat, *r);
    if (!diffusion_scheme_result) { return "diffusion_scheme gives an error"; }
    const auto heat_order = scheme_order(*diffusion_scheme_result, 2, *r);
    const bool lucky = heat == DiffusionScheme::forward_euler && BigRational::from_int(6).reciprocal() == *r;
    return advection_scheme(kind, signed_r).transform([&](const auto& value) -> fuzz::Verdict { return holds(order.value_or(0) == (second ? 2UZ : 1UZ) && heat_order.value_or(0) == (heat == DiffusionScheme::crandall || lucky ? 4UZ : 2UZ) &&
                     !scheme_order(value, 1, r->multiply(BigRational::from_int(2))),
                 "the order"); }).value_or(fuzz::Verdict{"advection_scheme gives an error"});
}
auto march(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const OneStepScheme scheme = named_scheme(s);
    const std::size_t n = 5 + s.below(12);
    const auto wave = static_cast<double>(s.below(n));
    const double theta = 2 * std::numbers::pi * wave / static_cast<double>(n);
    std::vector<double> u;
    for (std::size_t j = 0; j < n; ++j) {
        u.push_back(std::cos(theta * static_cast<double>(j)));
    }
    const std::size_t steps = s.below(4);
    const auto g = amplification_factor(scheme, theta);
    const auto after = march_scheme(scheme, u, steps, true);
    if (!g || !after) {
        return "no step";
    }
    const std::complex<double> factor = std::pow(*g, static_cast<double>(steps));
    std::vector<double> want;
    for (std::size_t j = 0; j < n; ++j) {
        want.push_back((factor * std::polar(1.0, theta * static_cast<double>(j))).real());
    }
    if (steps == 0) {
        want = u;
    }
    // With fixed ends, straight lines are kept by diffusion.
    std::vector<double> line;
    for (std::size_t j = 0; j < n; ++j) {
        line.push_back(1 + 0.5 * static_cast<double>(j));
    }
    const auto diffusion_scheme_result = diffusion_scheme(DiffusionScheme::crandall, BigRational::from_int(2));
    if (!diffusion_scheme_result) { return "diffusion_scheme gives an error"; }
    const auto kept = march_scheme(*diffusion_scheme_result, line, 3, false);
    return holds(close(*after, want, 1e-9 * (1 + std::abs(factor))) && kept && close(*kept, line, 1e-11), "a wave");
}

struct Region {
    PlaneGrid grid;
    std::array<double, 6> c{};
    auto operator()(double x, double y) const -> double {
        const auto& [k0, k1, k2, k3, k4, k5] = c;
        return k0 + k1 * x + k2 * y + k3 * x * x + k4 * x * y + k5 * y * y;
    }
};
auto region(fuzz::Source& s) -> Region {
    Region out{.grid = {.intervals = {2 + s.below(7), 2 + s.below(7)}, .lower = {real(s), real(s)}, .upper = {2 + real(s) / 2, 2 + real(s) / 2}}};
    std::ranges::generate(out.c, [&] { return real(s); });
    return out;
}
// Second differences are exact for parabolas.
auto poisson(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Region u = region(s);
    const double source = -2 * (u.c.at(3) + u.c.at(5));
    const auto exact = sample_plane(u.grid, u);
    for (const std::size_t order : {2UZ, 4UZ}) {
        const auto found = solve_poisson_grid(u.grid, [&](double, double) { return source; }, u, order);
        if (!found || !close(*found, *exact, 1e-10)) {
            return "a parabola";
        }
    }
    // The nine points are exact for degree 5 on squares: here x^4 y, with -Laplacian = -12 x^2 y.
    PlaneGrid square = u.grid;
    square.intervals = {4, 4};
    square.upper = {square.lower.front() + 1, square.lower.back() + 1};
    const auto quintic = [](double x, double y) { return x * x * x * x * y - y * y * y; };
    const auto found = solve_poisson_grid(square, [](double x, double y) { return -12 * x * x * y + 6 * y; }, quintic, 4);
    return holds(found && close(*found, sample_plane(square, quintic), 1e-10) && !solve_poisson_grid(u.grid, u, u, 3), "a quintic");
}
auto heat(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Region u = region(s);
    const double d = 0.1 + std::abs(real(s));
    // (1 + t) u with u a parabola: time differences and means are exact for it.
    const PlaneProblem problem{.coefficient = d, .source = [&](double x, double y, double t) { return u(x, y) - d * (1 + t) * 2 * (u.c.at(3) + u.c.at(5)); },
                               .boundary = [&](double x, double y, double t) { return (1 + t) * u(x, y); }};
    const auto after = solve_heat_grid(u.grid, problem, u, 1, 1 + s.below(5));
    return holds(after && close(*after, sample_plane(u.grid, [&](double x, double y) { return 2 * u(x, y); }), 1e-9), "growth of a parabola");
}
auto waves(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Region u = region(s);
    // (1 + t + t^2) u.
    const PlaneProblem problem{.coefficient = 0.5, .source = [&](double x, double y, double t) { return 2 * u(x, y) - 0.25 * (1 + t + t * t) * 2 * (u.c.at(3) + u.c.at(5)); },
                               .boundary = [&](double x, double y, double t) { return (1 + t + t * t) * u(x, y); }};
    const std::size_t steps = 1 + s.below(30);
    const auto after = solve_wave_grid(u.grid, problem, u, u, 1, steps);
    const auto [nx, ny] = u.grid.intervals;
    const double hx = (u.grid.upper.front() - u.grid.lower.front()) / static_cast<double>(nx);
    const double hy = (u.grid.upper.back() - u.grid.lower.back()) / static_cast<double>(ny);
    if (0.5 / static_cast<double>(steps) * std::hypot(1 / hx, 1 / hy) > 1) {
        return holds(!after, "an unstable step");
    }
    return holds(after && close(*after, sample_plane(u.grid, [&](double x, double y) { return 3 * u(x, y); }), 1e-9), "growth of a parabola");
}
auto reactions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const PlaneGrid grid = region(s).grid;
    const auto [nx, ny] = grid.intervals;
    std::vector<double> first((nx + 1) * (ny + 1));
    std::ranges::generate(first, [&] { return real(s); });
    std::vector<double> second = first;
    std::ranges::reverse(second);
    const double d = std::abs(real(s));
    const std::array diffusivities{d, 0.0};
    const auto exchange = [](std::span<const double> u) { return std::vector{u.back() - u.front(), u.front() - u.back()}; };
    const auto after = solve_reaction_diffusion(grid, diffusivities, exchange, {first, second}, 0.5, 5);
    // Without flux through the border the trapezoidal sums of both together stay.
    const auto content = [&](const std::vector<double>& u) {
        double sum = 0;
        for (std::size_t j = 0; j <= ny; ++j) {
            for (std::size_t i = 0; i <= nx; ++i) {
                sum += u.at(i + j * (nx + 1)) * (i == 0 || i == nx ? 0.5 : 1) * (j == 0 || j == ny ? 0.5 : 1);
            }
        }
        return sum;
    };
    if (!after || !near(content(after->front()) + content(after->back()), content(first) + content(second), 1e-9)) {
        return "the content";
    }
    // Constants react alone: u' = 1 - 2 u by Heun's method.
    const double start = real(s);
    double heun = start;
    for (int k = 0; k < 5; ++k) {
        const double one = 1 - 2 * heun;
        const double two = 1 - 2 * (heun + 0.1 * one);
        heun += 0.05 * (one + two);
    }
    const auto alone = solve_reaction_diffusion(grid, std::array{d}, [](std::span<const double> u) { return std::vector{1 - 2 * u.front()}; }, {std::vector<double>(first.size(), start)}, 0.5, 5);
    return holds(alone && std::ranges::all_of(alone->front(), [&](double v) { return near(v, heun, 1e-11); }) &&
                     !solve_reaction_diffusion(grid, std::array{d}, [](std::span<const double>) { return std::vector<double>{}; }, {first}, 1, 1),
                 "a constant");
}
auto hostile(double a, double b, std::int64_t n) -> fuzz::Verdict {
    const PlaneGrid grid{.intervals = {static_cast<std::size_t>(n), 3}, .lower = {a, 0}, .upper = {b, 1}};
    const auto constant = [=](double, double) { return a; };
    const auto finite = [](const Result<std::vector<double>>& u) { return !u || std::ranges::all_of(*u, [](double v) { return std::isfinite(v); }); };
    const bool good = std::isfinite(a) && std::isfinite(b) && a < b && std::isfinite(b - a) && n >= 2;
    return holds(sample_plane(grid, constant).has_value() == good && finite(solve_poisson_grid(grid, constant, constant)) && finite(solve_heat_grid({}, {.coefficient = a}, constant, b, 2)) &&
                     finite(solve_wave_grid({}, {.coefficient = a}, constant, constant, b, 2)) && !solve_poisson_grid({}, {}, [](double, double) { return std::numeric_limits<double>::infinity(); }) &&
                     finite(differentiate_samples(std::array{a, b, a, b, a}, 1, 1, 2)) && !amplification_factor({}, a) && !von_neumann({}) && !march_scheme({}, {a}, 1, true) &&
                     !solve_reaction_diffusion(grid, std::array{a}, {}, {}, b, 1) && !sample_plane({}, {}),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.finite_differences")
        .function("stencil_weights", stencil, seeds)
        .function("differentiate_samples", derivative, seeds)
        .function("advection_scheme", orders, seeds)
        .function("diffusion_scheme", orders, seeds)
        .function("amplification_factor", march, seeds)
        .function("von_neumann", stability, seeds)
        .function("modified_equation", modified, seeds)
        .function("scheme_order", orders, seeds)
        .function("march_scheme", march, seeds)
        .function("sample_plane", poisson, seeds)
        .function("solve_poisson_grid", poisson, seeds)
        .function("solve_heat_grid", heat, seeds)
        .function("solve_wave_grid", waves, seeds)
        .function("solve_reaction_diffusion", reactions, seeds)
        .law("any argument", hostile, any, any, fuzz::integers(0, 5))
        .run();
}
