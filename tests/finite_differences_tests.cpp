// Tests for nimblecas.finite_differences. Known answers: the classical stencils (Fornberg, Math. Comp. 51 (1988) 699), the
// stability limits and orders in LeVeque, Finite Difference Methods for Ordinary and Partial Differential Equations, and
// manufactured solutions for the observed orders.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.finite_differences;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, double got, double want, double absolute, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= absolute, std::format("{}: {}, not {}", what, got, want));
}
auto q(std::string_view s) -> BigRational { return BigRational::from_string(s).value(); }
auto list(std::initializer_list<std::string_view> s) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::ranges::transform(s, std::back_inserter(out), q);
    return out;
}
auto order(TestContext& t, double coarse, double fine, double want, std::string_view what) -> void {
    near(t, std::log2(coarse / fine), want, 0.25, what);
}
auto largest(const std::vector<double>& a, const std::vector<double>& b) -> double {
    double out = 0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        out = std::max(out, std::abs(x - y));
    }
    return out;
}

auto stencils(TestContext& t) -> void {
    t.expect(stencil_weights(list({"-2", "-1", "0", "1", "2"}), 1).value() == list({"1/12", "-2/3", "0", "2/3", "-1/12"}), "first derivative, order 4");
    t.expect(stencil_weights(list({"-2", "-1", "0", "1", "2"}), 2).value() == list({"-1/12", "4/3", "-5/2", "4/3", "-1/12"}), "second derivative, order 4");
    t.expect(stencil_weights(list({"0", "1", "2", "3"}), 1).value() == list({"-11/6", "3", "-3/2", "1/3"}), "one-sided");
    t.expect(stencil_weights(list({"-1/2", "1/2"}), 0).value() == list({"1/2", "1/2"}), "a mean");
    t.expect(stencil_weights(list({"0", "0"}), 1).error_or(MathError::overflow) == MathError::domain_error, "the same node twice");
    std::vector<double> errors;
    for (const int n : {20, 40}) {
        std::vector<double> u;
        for (int k = 0; k <= n; ++k) {
            u.push_back(std::exp(std::sin(static_cast<double>(k) / n)));
        }
        const auto d = differentiate_samples(u, 1.0 / n, 1, 4).value();
        double error = 0;
        for (int k = 0; k <= n; ++k) {
            const double x = static_cast<double>(k) / n;
            error = std::max(error, std::abs(d.at(static_cast<std::size_t>(k)) - std::cos(x) * std::exp(std::sin(x))));
        }
        errors.push_back(error);
    }
    order(t, errors.front(), errors.back(), 4, "of a derivative");
}
auto stability(TestContext& t) -> void {
    using enum AdvectionScheme;
    const auto stable = [](AdvectionScheme kind, std::string_view r) { return von_neumann(advection_scheme(kind, q(r)).value()).value().stable; };
    t.expect(!stable(central, "1/1000"), "forward Euler with central differences");
    for (const AdvectionScheme kind : {upwind, lax_friedrichs, lax_wendroff, fromm}) {
        t.expect(stable(kind, "1") && stable(kind, "-1") && stable(kind, "1/3") && !stable(kind, "1000001/1000000"), "stable up to 1");
    }
    t.expect(stable(beam_warming, "2") && !stable(beam_warming, "2000001/1000000"), "stable up to 2");
    t.expect(stable(backward_euler, "50") && stable(crank_nicolson, "50"), "implicit");
    const auto heat = [](DiffusionScheme kind, std::string_view r) { return von_neumann(diffusion_scheme(kind, q(r)).value()).value(); };
    t.expect(heat(DiffusionScheme::forward_euler, "1/2").stable, "1/2");
    const auto beyond = heat(DiffusionScheme::forward_euler, "51/100");
    t.expect(!beyond.stable && beyond.cos_theta && beyond.cos_theta->to_double() < -0.9, "the shortest waves grow first");
    t.expect(heat(DiffusionScheme::crandall, "7").stable && heat(DiffusionScheme::backward_euler, "7").stable, "implicit");
    // u(j) + u(j + 1) on the left annihilates the wave (-1)^j.
    t.expect(von_neumann({{{0, q("1")}, {1, q("1")}}, {{0, q("2")}}}).error_or(MathError::overflow) == MathError::domain_error, "not solvable");
    near(t, std::abs(amplification_factor(advection_scheme(crank_nicolson, q("3/2")).value(), 0.7).value()), 1, 1e-15, "Crank-Nicolson keeps the amplitude");
}
auto equations(TestContext& t) -> void {
    // Upwind: c_2 = r (1 - r) / 2, the numerical viscosity. Lax-Wendroff: c_3 = r (r^2 - 1) / 6.
    t.expect(modified_equation(advection_scheme(AdvectionScheme::upwind, q("1/3")).value(), 2).value() == list({"0", "-1/3", "1/9"}), "upwind");
    t.expect(modified_equation(advection_scheme(AdvectionScheme::lax_wendroff, q("1/2")).value(), 3).value() == list({"0", "-1/2", "0", "-1/16"}), "Lax-Wendroff");
    using enum AdvectionScheme;
    for (const auto& [kind, want] : {std::pair{central, 1UZ}, std::pair{upwind, 1UZ}, std::pair{lax_friedrichs, 1UZ}, std::pair{lax_wendroff, 2UZ}, std::pair{beam_warming, 2UZ},
                                     std::pair{fromm, 2UZ}, std::pair{backward_euler, 1UZ}, std::pair{crank_nicolson, 2UZ}}) {
        t.expect(scheme_order(advection_scheme(kind, q("1/3")).value(), 1, q("-1/3")).value() == want, "the order for advection");
    }
    t.expect(scheme_order(advection_scheme(upwind, q("1")).value(), 1, q("-1")).value() == 19, "the exact shift");
    t.expect(scheme_order(diffusion_scheme(DiffusionScheme::forward_euler, q("1/4")).value(), 2, q("1/4")).value() == 2, "heat");
    t.expect(scheme_order(diffusion_scheme(DiffusionScheme::forward_euler, q("1/6")).value(), 2, q("1/6")).value() == 4, "heat at 1/6");
    t.expect(scheme_order(diffusion_scheme(DiffusionScheme::crandall, q("2/5")).value(), 2, q("2/5")).value() == 4, "Crandall");
    t.expect(!scheme_order(advection_scheme(upwind, q("1/3")).value(), 1, q("1/3")), "the other direction");
    // sin(pi x) under Crandall's scheme with fixed ends decays by g(pi h) at each step.
    std::vector<double> u;
    for (int k = 0; k <= 10; ++k) {
        u.push_back(std::sin(pi * k / 10));
    }
    const auto scheme = diffusion_scheme(DiffusionScheme::crandall, q("1/2")).value();
    const auto after = march_scheme(scheme, u, 10, false).value();
    near(t, after.at(5), std::pow(amplification_factor(scheme, pi / 10).value().real(), 10), 1e-14, "decay");
    near(t, after.at(5), std::exp(-pi * pi * 0.05), 1e-4, "decay");
    const auto shifted = march_scheme(advection_scheme(upwind, q("1")).value(), {1, 2, 3, 4}, 3, true).value();
    t.expect(shifted == std::vector<double>{2, 3, 4, 1}, "a shift");
}
auto rectangles(TestContext& t) -> void {
    const auto u = [](double x, double y) { return std::exp(x) * std::sin(2 * y); };
    const auto f = [&](double x, double y) { return 3 * u(x, y); };
    for (const std::size_t p : {2UZ, 4UZ}) {
        std::vector<double> errors;
        for (const std::size_t n : {16UZ, 32UZ}) {
            const PlaneGrid grid{.intervals = {n, n / 2}, .upper = {1, 0.8}};
            errors.push_back(largest(solve_poisson_grid(grid, f, u, p).value(), sample_plane(grid, u).value()));
        }
        order(t, errors.front(), errors.back(), static_cast<double>(p), "of Poisson's equation");
    }
    // cos(t) u, with a boundary that moves.
    std::vector<double> heat;
    std::vector<double> waves;
    for (const std::size_t n : {10UZ, 20UZ}) {
        const PlaneGrid grid{.intervals = {n, n}};
        const auto exact = sample_plane(grid, [&](double x, double y) { return std::cos(1.0) * u(x, y); }).value();
        const PlaneProblem warm{.coefficient = 0.5, .source = [&](double x, double y, double s) { return (1.5 * std::cos(s) - std::sin(s)) * u(x, y); },
                                .boundary = [&](double x, double y, double s) { return std::cos(s) * u(x, y); }};
        heat.push_back(largest(solve_heat_grid(grid, warm, u, 1, n).value(), exact));
        const PlaneProblem drum{.coefficient = 0.5, .source = [&](double x, double y, double s) { return (0.75 - 1) * std::cos(s) * u(x, y); }, .boundary = warm.boundary};
        waves.push_back(largest(solve_wave_grid(grid, drum, u, {}, 1, n).value(), exact));
    }
    order(t, heat.front(), heat.back(), 2, "of alternating directions");
    order(t, waves.front(), waves.back(), 2, "of waves");
    t.expect(solve_wave_grid({}, {}, u, {}, 1, 30).error_or(MathError::overflow) == MathError::domain_error, "too long a step");
}
auto reactions(TestContext& t) -> void {
    // u' = -v, v' = u with diffusion of cos(pi x) cos(2 pi y): (cos t, sin t) exp(-5 pi^2 D t) times the wave.
    std::vector<double> errors;
    for (const std::size_t n : {16UZ, 32UZ}) {
        const PlaneGrid grid{.intervals = {n, 2 * n}};
        const auto wave = sample_plane(grid, [](double x, double y) { return std::cos(pi * x) * std::cos(2 * pi * y); }).value();
        const auto after = solve_reaction_diffusion(grid, std::array{0.02, 0.02}, [](std::span<const double> w) { return std::vector{-w.back(), w.front()}; },
                                                    {wave, std::vector<double>(wave.size(), 0.0)}, 1, n).value();
        const double decay = std::exp(-0.1 * pi * pi);
        errors.push_back(std::abs(after.front().front() - decay * std::cos(1.0)) + std::abs(after.back().front() - decay * std::sin(1.0)));
    }
    order(t, errors.front(), errors.back(), 2, "of Strang's splitting");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.finite_differences")
        .test("stencils", stencils)
        .test("stability", stability)
        .test("modified equations", equations)
        .test("rectangles", rectangles)
        .test("reaction and diffusion", reactions)
        .run();
}
