// Tests for nimblecas.pde_separation. Bessel zeros, Mathieu's characteristic values and the series values were
// computed with mpmath (20 digits) and scipy 1.16; the separated equations are the textbook ones.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.tensor_algebra.zero;
import nimblecas.collocation;
import nimblecas.pde_analysis;
import nimblecas.pde_separation;
import nimblecas.pde_separation.equations;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }
auto pde(std::string_view s, std::vector<std::string> v) -> Result<Pde> { return make_pde(e(s), std::move(v)); }
auto same(const Expr& a, std::string_view b) -> bool { return prove_zero(a.add(Expr::integer(-1).mul(e(b)))) == Proof::yes; }
auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
constexpr auto kFixed = std::array{BoxEnd::dirichlet, BoxEnd::dirichlet};
constexpr auto kFree = std::array{BoxEnd::neumann, BoxEnd::neumann};

auto separated(TestContext& t) -> void {
    t.with(pde("u_t - D*u_xx", {"x", "t"}).and_then([&](const auto& value) { return separate_variables(value); }), "pde gives a value", [&](const auto& heat) {
        t.expect(heat.constants == std::vector<std::string>{"k1"}, "one constant");
        t.expect(same(heat.factors.front().equation, "-D*f_xx - k1*f") && same(heat.factors.back().equation, "f_t + k1*f"),
                 heat.factors.front().equation.to_string() + "; " + heat.factors.back().equation.to_string());
    });
    // Laplace in polar coordinates: h is the angle.
    t.with(pde("u_rr + u_r/r + u_hh/r^2", {"r", "h"}).and_then([&](const auto& value) { return separate_variables(value); }), "pde gives a value", [&](const auto& polar) {
        t.expect(same(polar.factors.front().equation, "r^2*f_rr + r*f_r - k1*f") && same(polar.factors.back().equation, "f_hh + k1*f"),
                 polar.factors.front().equation.to_string());
    });
    // Helmholtz in spherical coordinates: the angle h around the axis, then p from it, then r.
    t.with(pde("u_rr + 2*u_r/r + (u_pp + cos(p)/sin(p)*u_p)/r^2 + u_hh/(r^2*sin(p)^2) + w^2*u", {"r", "p", "h"}), "pde gives a value", [&](const auto& value) {
        const auto sphere = separate_variables(value);
        t.expect(sphere.has_value() && sphere->factors.size() == 3, "spherical coordinates");
    });
    t.expect_that(pde("u_xx + u_yy + sin(x*y)*u", {"x", "y"}), [&](const auto& value) {
        return separate_variables(value).error_or(MathError::overflow) == MathError::not_implemented;
    }, "a potential in x y");
    t.expect_that(pde("u_t + u*u_x", {"x", "t"}), [&](const auto& value) {
        return separate_variables(value).error_or(MathError::overflow) == MathError::not_implemented;
    }, "nonlinear");
    t.expect_that(pde("u_xx + u_yy + (x^2 + y^2)*u", {"x", "y"}), [&](const auto& value) {
        return separate_variables(value).has_value();
    }, "the oscillator in the plane");
}
auto eigenvalues(TestContext& t) -> void {
    t.with(sturm_liouville_modes({.b = pi}, 6), "sturm_liouville_modes gives a value", [&](const auto& sine) {
        for (std::size_t k = 0; k < 6; ++k) {
            near(t, sine.at(k).value, std::pow(static_cast<double>(k) + 1, 2), 1e-9, "sin((k + 1) x)");
        }
        t.with(evaluate_solution(sine.at(1).function, 0.4), "evaluate_solution gives a value", [&](const auto& value) {
            near(t, value.real(), std::sqrt(2 / pi) * std::sin(0.8), 1e-10, "the second function");
        });
    });
    // Mathieu, q = 1: y'' + (a - 2 cos 2x) y = 0; b_k with y = 0 at 0 and pi, a_k with y' = 0.
    t.with(sturm_liouville_modes({.q = e("2*cos(2*x)"), .b = pi}, 4), "sturm_liouville_modes gives a value", [&](const auto& odd) {
        for (const auto& [mode, want] : std::views::zip(odd, std::array{-0.11024881699209521, 3.917024772998471, 9.047739259809374, 16.032970081405793})) {
            near(t, mode.value, want, 1e-9, "Mathieu b");
        }
    });
    t.with(sturm_liouville_modes({.q = e("2*cos(2*x)"), .b = pi, .left = {0, 1}, .right = {0, 1}}, 3), "sturm_liouville_modes gives a value", [&](const auto& even) {
        for (const auto& [mode, want] : std::views::zip(even, std::array{-0.45513860410741364, 1.8591080725143634, 4.371300982735086})) {
            near(t, mode.value, want, 1e-9, "Mathieu a");
        }
    });
    // -(x y')' = lambda y / x on [1, e]: sin(k pi ln x), lambda = k^2 pi^2.
    t.with(sturm_liouville_modes({.p = e("x"), .w = e("1/x"), .a = 1, .b = std::numbers::e}, 2), "sturm_liouville_modes gives a value", [&](const auto& value) {
        near(t, value.back().value, 4 * pi * pi, 1e-8, "Euler's equation");
    });
    // Robin: y' = -y at 1, y = 0 at 0: tan z = -z, z = 2.028757838110434.
    t.with(sturm_liouville_modes({.right = {1, 1}}, 1), "sturm_liouville_modes gives a value", [&](const auto& value) {
        near(t, value.front().value, std::pow(2.028757838110434, 2), 1e-9, "Robin");
    });
    t.expect(!sturm_liouville_modes({.w = e("x")}, 1), "a singular weight");
    // Two wells behind a high wall: the first two values agree to all digits, so that the functions that are found are mixtures of
    // the even and the odd one, with the wrong number of zeros.
    t.expect_error(sturm_liouville_modes({.q = e("700*(x^2 - 1)^2"), .a = -2, .b = 2}, 20), MathError::not_implemented, "two values that are one");
}
auto zeros(TestContext& t) -> void {
    for (const auto& [nu, k, want] : std::initializer_list<std::tuple<double, std::size_t, double>>{{0.0, 1UZ, 2.404825557695772769}, {0.0, 2UZ, 5.520078110286310650}, {1.0, 1UZ, 3.831705970207512316},
                                                {5.0, 3UZ, 15.70017407971167104}, {100.0, 1UZ, 108.8361658984097744}, {0.0, 1000UZ, 3140.807295225078629}, {0.5, 2UZ, 2 * pi}}) {
        near(t, bessel_j_zero(nu, k), want, 1e-12 * want, std::format("zero {} of J_{}", k, nu));
    }
    t.expect(!bessel_j_zero(0, 0) && !bessel_j_zero(-0.5, 1), "out of range");
}
auto series(TestContext& t) -> void {
    // A rod: u = exp(-D pi^2 t) sin(pi x); and with free ends the mean stays.
    const BoxDomain rod{.lengths = {1}, .ends = {kFixed}};
    t.with(expand_in_modes(rod, [](std::span<const double> x) { return std::sin(pi * x.front()); }, 5), "expand_in_modes gives a value", [&](const auto& start) {
        t.with(diffuse_modes(start, 0.1, 2), "diffuse_modes gives a value", [&](const auto& value) {
            near(t, evaluate_modes(value, std::array{0.3}), std::exp(-0.2 * pi * pi) * std::sin(0.3 * pi), 1e-13, "a rod");
        });
    });
    const BoxDomain square{.lengths = {1, 2}, .ends = {kFree, kFixed}};
    const auto f = [](std::span<const double> x) { return std::cos(pi * x.front()) * std::sin(pi * x.back()); };
    t.with(expand_in_modes(square, f, 4), "expand_in_modes gives a value", [&](const auto& g) {
        t.with(solve_poisson_modes(g), "solve_poisson_modes gives a value", [&](const auto& value) {
            near(t, evaluate_modes(value, std::array{0.2, 0.3}), f(std::array{0.2, 0.3}) / (2 * pi * pi), 1e-13, "Poisson");
        });
        auto still = g;
        std::ranges::for_each(still.modes, [](EigenMode& m) { m.coefficient = 0; });
        t.with(oscillate_modes(still, g, 3, 0.2), "oscillate_modes gives a value", [&](const auto& value) {
            near(t, evaluate_modes(value, std::array{0.2, 0.3}),
                 f(std::array{0.2, 0.3}) * std::sin(0.6 * std::sqrt(2.0) * pi) / (3 * std::sqrt(2.0) * pi), 1e-13, "a struck membrane");
        });
    });
    // -Delta u = 1 with free ends has no solution.
    const BoxDomain free{.lengths = {1}, .ends = {kFree}};
    t.with(expand_in_modes(free, [](std::span<const double>) { return 1.0; }, 3), "expand_in_modes gives a value", [&](const auto& one) {
        t.expect(solve_poisson_modes(one).error_or(MathError::overflow) == MathError::domain_error, "no solution");
        t.with(solve_poisson_modes(one, 4), "solve_poisson_modes gives a value", [&](const auto& value) {
            near(t, evaluate_modes(value, std::array{0.7}), 0.25, 1e-13, "with sigma");
        });
    });
    // A disk that starts at 1: the series sum 2 J_0(z r) exp(-z^2 t) / (z J_1(z)).
    t.with(expand_in_modes(DiskDomain{}, [](std::span<const double>) { return 1.0; }, 12), "expand_in_modes gives a value", [&](const auto& disk) {
        t.with(diffuse_modes(disk, 1, 0.1), "diffuse_modes gives a value", [&](const auto& value) {
            near(t, evaluate_modes(value, std::array{0.0, 0.4}), 0.69679683265191042, 1e-9, "a disk that cools");
        });
    });
}
auto boundary(TestContext& t) -> void {
    near(t, disk_harmonic([](double s) { return std::exp(std::cos(s)); }, 1, 0.5, 0.7), 1.7067232144885905, 1e-13, "a disk");
    near(t, disk_harmonic([](double s) { return std::cos(3 * s); }, 2, 1.8, 0.4), std::pow(0.9, 3) * std::cos(1.2), 1e-13, "r^3 cos 3 theta");
    near(t, ball_harmonic([](double c) { return std::exp(c); }, 1, 0.5, 0.3), 1.3047852047808004, 1e-13, "a ball");
    near(t, ball_harmonic([](double c) { return c; }, 4, 2, 0.3), 0.15, 1e-13, "z / R");
    t.expect(!disk_harmonic([](double) { return 1.0; }, 1, 1, 0), "on the circle");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.pde_separation")
        .test("separated equations", separated)
        .test("eigenvalues", eigenvalues)
        .test("Bessel zeros", zeros)
        .test("series", series)
        .test("boundary values", boundary)
        .run();
}
