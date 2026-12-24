// Tests for nimblecas.finite_differences. Known answers: the classical stencils (Fornberg, Math. Comp. 51 (1988) 699), the
// stability limits and orders in LeVeque, Finite Difference Methods for Ordinary and Partial Differential Equations, and
// manufactured solutions for the observed orders.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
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
auto q(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational::from_int(-987654321)); }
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
    t.expect(stencil_weights(list({"-2", "-1", "0", "1", "2"}), 1) == list({"1/12", "-2/3", "0", "2/3", "-1/12"}), "first derivative, order 4");
    t.expect(stencil_weights(list({"-2", "-1", "0", "1", "2"}), 2) == list({"-1/12", "4/3", "-5/2", "4/3", "-1/12"}), "second derivative, order 4");
    t.expect(stencil_weights(list({"0", "1", "2", "3"}), 1) == list({"-11/6", "3", "-3/2", "1/3"}), "one-sided");
    t.expect(stencil_weights(list({"-1/2", "1/2"}), 0) == list({"1/2", "1/2"}), "a mean");
    t.expect(stencil_weights(list({"0", "0"}), 1).error_or(MathError::overflow) == MathError::domain_error, "the same node twice");
    std::vector<double> errors;
    for (const int n : {20, 40}) {
        std::vector<double> u;
        for (int k = 0; k <= n; ++k) {
            u.push_back(std::exp(std::sin(static_cast<double>(k) / n)));
        }
        t.with(differentiate_samples(u, 1.0 / n, 1, 4), "differentiate_samples gives a value", [&](const auto& d) {
            double error = 0;
            for (int k = 0; k <= n; ++k) {
                const double x = static_cast<double>(k) / n;
                error = std::max(error, std::abs(d.at(static_cast<std::size_t>(k)) - std::cos(x) * std::exp(std::sin(x))));
            }
            errors.push_back(error);
        });
    }
    order(t, errors.front(), errors.back(), 4, "of a derivative");
}
auto stability(TestContext& t) -> void {
    using enum AdvectionScheme;
    const auto stable = [](AdvectionScheme kind, std::string_view r) { return advection_scheme(kind, q(r)).and_then([&](const auto& value) { return von_neumann(value); }).transform([&](const auto& got) { return got.stable; }); };
    t.expect_that(stable(central, "1/1000"), [&](const auto& value) { return !value; }, "forward Euler with central differences");
    for (const AdvectionScheme kind : {upwind, lax_friedrichs, lax_wendroff, fromm}) {
        t.expect_that(zip_results(stable(kind, "1"), stable(kind, "-1"), stable(kind, "1/3"), stable(kind, "1000001/1000000")), [&](const auto& made) {
            const auto& [first, second, third, fourth] = made;
            return first && second && third && !fourth;
        }, "stable up to 1");
    }
    t.expect_that(zip_results(stable(beam_warming, "2"), stable(beam_warming, "2000001/1000000")), [&](const auto& made) {
        const auto& [first, second] = made;
        return first && !second;
    }, "stable up to 2");
    t.expect_that(zip_results(stable(backward_euler, "50"), stable(crank_nicolson, "50")), [&](const auto& made) {
        const auto& [first, second] = made;
        return first && second;
    }, "implicit");
    const auto heat = [](DiffusionScheme kind, std::string_view r) { return diffusion_scheme(kind, q(r)).and_then([&](const auto& value) { return von_neumann(value); }); };
    t.expect_that(heat(DiffusionScheme::forward_euler, "1/2"), [&](const auto& value) { return value.stable; }, "1/2");
    t.with(heat(DiffusionScheme::forward_euler, "51/100"), "heat gives a value", [&](const auto& beyond) {
        t.expect(!beyond.stable && beyond.cos_theta && beyond.cos_theta->to_double() < -0.9, "the shortest waves grow first");
    });
    t.expect_that(zip_results(heat(DiffusionScheme::crandall, "7"), heat(DiffusionScheme::backward_euler, "7")), [&](const auto& made) {
        const auto& [first, second] = made;
        return first.stable && second.stable;
    }, "implicit");
    // u(j) + u(j + 1) on the left annihilates the wave (-1)^j.
    t.expect(von_neumann({{{0, q("1")}, {1, q("1")}}, {{0, q("2")}}}).error_or(MathError::overflow) == MathError::domain_error, "not solvable");
    t.with(advection_scheme(crank_nicolson, q("3/2")).and_then([&](const auto& value) { return amplification_factor(value, 0.7); }), "advection_scheme gives a value", [&](const auto& got) {
        near(t, std::abs(got), 1, 1e-15, "Crank-Nicolson keeps the amplitude");
    });
}
auto equations(TestContext& t) -> void {
    // Upwind: c_2 = r (1 - r) / 2, the numerical viscosity. Lax-Wendroff: c_3 = r (r^2 - 1) / 6.
    t.expect(advection_scheme(AdvectionScheme::upwind, q("1/3")).and_then([&](const auto& value) { return modified_equation(value, 2); }) == list({"0", "-1/3", "1/9"}), "upwind");
    t.expect(advection_scheme(AdvectionScheme::lax_wendroff, q("1/2")).and_then([&](const auto& value) { return modified_equation(value, 3); }) == list({"0", "-1/2", "0", "-1/16"}), "Lax-Wendroff");
    using enum AdvectionScheme;
    for (const auto& [kind, want] : {std::pair{central, 1UZ}, std::pair{upwind, 1UZ}, std::pair{lax_friedrichs, 1UZ}, std::pair{lax_wendroff, 2UZ}, std::pair{beam_warming, 2UZ},
                                     std::pair{fromm, 2UZ}, std::pair{backward_euler, 1UZ}, std::pair{crank_nicolson, 2UZ}}) {
        t.expect(advection_scheme(kind, q("1/3")).and_then([&](const auto& value) { return scheme_order(value, 1, q("-1/3")); }) == want, "the order for advection");
    }
    t.expect(advection_scheme(upwind, q("1")).and_then([&](const auto& value) { return scheme_order(value, 1, q("-1")); }) == 19, "the exact shift");
    t.expect(diffusion_scheme(DiffusionScheme::forward_euler, q("1/4")).and_then([&](const auto& value) { return scheme_order(value, 2, q("1/4")); }) == 2, "heat");
    t.expect(diffusion_scheme(DiffusionScheme::forward_euler, q("1/6")).and_then([&](const auto& value) { return scheme_order(value, 2, q("1/6")); }) == 4, "heat at 1/6");
    t.expect(diffusion_scheme(DiffusionScheme::crandall, q("2/5")).and_then([&](const auto& value) { return scheme_order(value, 2, q("2/5")); }) == 4, "Crandall");
    t.expect_that(advection_scheme(upwind, q("1/3")), [&](const auto& value) { return !scheme_order(value, 1, q("1/3")); }, "the other direction");
    // sin(pi x) under Crandall's scheme with fixed ends decays by g(pi h) at each step.
    std::vector<double> u;
    for (int k = 0; k <= 10; ++k) {
        u.push_back(std::sin(pi * k / 10));
    }
    t.with(diffusion_scheme(DiffusionScheme::crandall, q("1/2")), "diffusion_scheme gives a value", [&](const auto& scheme) {
        t.with(march_scheme(scheme, u, 10, false), "march_scheme gives a value", [&](const auto& after) {
            t.with(amplification_factor(scheme, pi / 10), "amplification_factor gives a value", [&](const auto& value) {
                near(t, after.at(5), std::pow(value.real(), 10), 1e-14, "decay");
            });
            near(t, after.at(5), std::exp(-pi * pi * 0.05), 1e-4, "decay");
        });
    });
    t.with(advection_scheme(upwind, q("1")).and_then([&](const auto& value) { return march_scheme(value, {1, 2, 3, 4}, 3, true); }), "advection_scheme gives a value", [&](const auto& shifted) {
        t.expect(shifted == std::vector<double>{2, 3, 4, 1}, "a shift");
    });
}
auto rectangles(TestContext& t) -> void {
    const auto u = [](double x, double y) { return std::exp(x) * std::sin(2 * y); };
    const auto f = [&](double x, double y) { return 3 * u(x, y); };
    for (const std::size_t p : {2UZ, 4UZ}) {
        std::vector<double> errors;
        for (const std::size_t n : {16UZ, 32UZ}) {
            const PlaneGrid grid{.intervals = {n, n / 2}, .upper = {1, 0.8}};
            t.with(zip_results(solve_poisson_grid(grid, f, u, p), sample_plane(grid, u)), "solve_poisson_grid and sample_plane give values", [&](const auto& made) {
                const auto& [first, second] = made;
                errors.push_back(largest(first, second));
            });
        }
        order(t, errors.front(), errors.back(), static_cast<double>(p), "of Poisson's equation");
    }
    // cos(t) u, with a boundary that moves.
    std::vector<double> heat;
    std::vector<double> waves;
    for (const std::size_t n : {10UZ, 20UZ}) {
        const PlaneGrid grid{.intervals = {n, n}};
        t.with(sample_plane(grid, [&](double x, double y) { return std::cos(1.0) * u(x, y); }), "sample_plane gives a value", [&](const auto& exact) {
            const PlaneProblem warm{.coefficient = 0.5, .source = [&](double x, double y, double s) { return (1.5 * std::cos(s) - std::sin(s)) * u(x, y); },
                                    .boundary = [&](double x, double y, double s) { return std::cos(s) * u(x, y); }};
            t.with(solve_heat_grid(grid, warm, u, 1, n), "solve_heat_grid gives a value", [&](const auto& value) {
                heat.push_back(largest(value, exact));
            });
            const PlaneProblem drum{.coefficient = 0.5, .source = [&](double x, double y, double s) { return (0.75 - 1) * std::cos(s) * u(x, y); }, .boundary = warm.boundary};
            t.with(solve_wave_grid(grid, drum, u, {}, 1, n), "solve_wave_grid gives a value", [&](const auto& value) {
                waves.push_back(largest(value, exact));
            });
        });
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
        t.with(sample_plane(grid, [](double x, double y) { return std::cos(pi * x) * std::cos(2 * pi * y); }), "sample_plane gives a value", [&](const auto& wave) {
            t.with(solve_reaction_diffusion(grid, std::array{0.02, 0.02}, [](std::span<const double> w) { return std::vector{-w.back(), w.front()}; },
                                                        {wave, std::vector<double>(wave.size(), 0.0)}, 1, n), "solve_reaction_diffusion gives a value", [&](const auto& after) {
                const double decay = std::exp(-0.1 * pi * pi);
                errors.push_back(std::abs(after.front().front() - decay * std::cos(1.0)) + std::abs(after.back().front() - decay * std::sin(1.0)));
            });
        });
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
