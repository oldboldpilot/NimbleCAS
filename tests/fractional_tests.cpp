// Known-answer tests for nimblecas.fractional.
// @author Olumuyiwa Oluwasanmi
//
// References: mpmath (the Mittag-Leffler series summed with 80 to 250 digits, erfc and gamma),
// closed forms derived by hand, and the nonlinear example of Diethelm, Ford and Freed, whose
// solution is t^8 - 3 t^(4+a/2) + 9/4 t^a.

import std;
import nimblecas.core;
import nimblecas.fractional;
import nimblecas.ratpoly;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto close(const Result<double>& r, double expected, double tolerance = 1e-12) -> bool {
    return r && std::abs(*r - expected) <= tolerance * std::max(std::abs(expected), 1e-300);
}

auto ml(double alpha, double beta, double x) -> Result<double> {
    return mittag_leffler({.alpha = alpha, .beta = beta}, x);
}

auto fails(const auto& r, MathError e) -> bool { return !r && r.error() == e; }

auto sum(std::initializer_list<PowerTerm> terms) -> PowerSum {
    const std::vector<PowerTerm> v(terms);
    return PowerSum::make(v).transform([&](const auto& value) -> PowerSum { return value; }).value_or(PowerSum{});
}

auto monomial(Rational c, Rational p) -> PowerSum { return sum({{c, p}}); }

auto mittag_leffler_values(TestContext& t) -> void {
    struct Case {
        double a;
        double b;
        double x;
        double value;
    };
    for (const auto& [a, b, x, value] :
         {Case{0.5, 1, -1, 0.42758357615580700}, Case{0.5, 1, -5, 0.11070463773306863},
          Case{0.5, 1, -20, 0.028174348741051319}, Case{0.5, 1, -100, 0.0056416137829894329},
          Case{0.8, 1, -10, 0.024902819761976532}, Case{1.5, 1, -50, -0.004578385105839278},
          Case{0.9, 0.9, -30, 0.00011825044794307207}, Case{3, 1, -1000, -71.407687812437789},
          Case{1.8, 1, -200, 0.039793602440140165}, Case{0.6, 1.6, 7, 31714995332.644356},
          Case{1.25, -0.5, -8, 0.247936403683529}, Case{2.5, 2, 40, 7.2663582425396177},
          Case{1, 2, -3, -std::expm1(-3.0) / 3.0}}) {
        t.expect(close(ml(a, b, x), value, 1e-11), std::format("E({}, {}; {})", a, b, x));
    }
    // Far from 0, where the poles of the integral representation contribute.
    for (const auto& [a, b, x, value] :
         {Case{1.5, 1, -1e4, -2.8209475474899629e-5}, Case{1.9, 1, -2e4, -4.5149682165334304e-6},
          Case{1.99, 1, -1e4, -0.1048499691511828}, Case{2.5, 1, -1e6, 4.0721165621082063e33}}) {
        t.expect(close(ml(a, b, x), value, 1e-10), std::format("E({}, {}; {})", a, b, x));
    }
    t.expect(close(ml(2, 1, -250000), std::cos(500.0), 1e-11), "cos 500");
    t.expect(close(ml(2, 2, -90000), std::sin(300.0) / 300.0, 1e-11), "sin 300 / 300");
    t.expect(close(ml(1, 1, 2), std::exp(2.0)), "E11 = exp");
    t.expect(close(ml(1.0 + 1e-13, 1.0, -12.0), 6.1442123430566786e-6, 1e-11), "beside alpha = 1");
    t.expect(close(ml(2, 1, -9), std::cos(3.0)), "E21(-x^2) = cos x");
    t.expect(close(ml(2, 2, 4), std::sinh(2.0) / 2.0), "E22(x^2) = sinh x / x");
    t.expect(close(ml(0.3, 2.5, 0), 1.0 / std::tgamma(2.5)), "at zero");
    t.expect(close(ml(1, 0, -39.5), -39.5 * std::exp(-39.5)), "E10 = x e^x");
    t.expect(ml(0.7, -2, 0) == Result<double>{0.0}, "1/Gamma vanishes at its poles");
    const auto estimate = mittag_leffler_estimate({.alpha = 0.5}, -5.0);
    t.expect(estimate && estimate->error <= 1e-10 * std::abs(estimate->value), "estimate");
}

auto mittag_leffler_refusals(TestContext& t) -> void {
    t.expect(fails(ml(0, 1, 1), MathError::domain_error), "alpha = 0");
    t.expect(fails(ml(1, 1, std::nan("")), MathError::domain_error), "NaN");
    t.expect(fails(ml(1, 200, 1), MathError::not_implemented), "large beta");
    t.expect(fails(ml(0.1, 1, 10), MathError::overflow), "e^(10^10)");
    t.expect(fails(ml(1, 1, -1000), MathError::not_converged), "underflow");
}

auto power_rule(TestContext& t) -> void {
    const auto x = monomial(q(1), q(1));
    const auto half = q(1, 2);
    t.expect_that(x.integral(half), [&](const auto& value) { return close(value.evaluate(2.0), 2.1276921621409743 * 1.0); }, "I^(1/2) x");
    t.expect_that(x.derivative(half), [&](const auto& value) { return close(value.evaluate(2.0), 2.0 * std::sqrt(2.0 / std::numbers::pi)); }, "D^(1/2) x");
    // Integer order: the ordinary derivative, exactly.
    t.expect(monomial(q(1), q(3)).derivative(q(1)) == monomial(q(3), q(2)), "d/dx x^3");
    t.expect(monomial(q(2), q(1, 2)).derivative(q(1)) == monomial(q(1), q(-1, 2)),
             "d/dx 2 sqrt x");
    t.expect(x.integral(q(2)) == monomial(q(1, 6), q(3)), "I^2 x");
    t.expect_that(x.integral(half), [&](const auto& value) { return value.integral(half) == x.integral(q(1)); }, "semigroup");
    t.expect_that(x.integral(half), [&](const auto& value) { return value.derivative(half) == x; }, "D I = identity");
    // Gamma poles and constants.
    t.expect_that(monomial(q(1), half).derivative(q(3, 2)), [&](const auto& value) { return value.is_zero(); }, "pole");
    const auto one = monomial(q(1), q(0));
    t.expect(one.caputo(half) == PowerSum{}, "Caputo of a constant");
    t.expect_that(one.derivative(half), [&](const auto& value) {
        return close(value.evaluate(4.0), 1.0 / std::sqrt(4.0 * std::numbers::pi));
    }, "RL derivative of a constant");
    t.expect(sum({{q(1), q(0)}, {q(1), q(1)}}).caputo(q(3, 2)) == PowerSum{},
             "Caputo of a linear function");
    t.expect(fails(monomial(q(1), half).caputo(q(3, 2)), MathError::domain_error),
             "Caputo of sqrt x beyond order 1");
    t.expect(fails(monomial(q(1), q(-1)).integral(half), MathError::domain_error), "1/x");
    t.expect(fails(x.integral(q(-1)), MathError::domain_error), "negative order");
    // 30! does not fit in int64: the ratio stays as Gamma(31)/Gamma(61/2).
    t.with(monomial(q(1), q(30)).derivative(half), "derivative gives a value", [&](const auto& big) {
        t.expect(big.terms().size() == 1 && big.terms().front().gamma ==
                                                GammaRatio{q(31), q(61, 2)},
                 "unreduced ratio");
        // Gamma(31) / Gamma(30.5) * 1.1^29.5, mpmath.
        t.expect(close(big.evaluate(1.1), 91.506999707251769), "evaluate unreduced");
        t.expect(big.integral(half) == monomial(q(1), q(30)), "I D returns x^30");
    });
    // I^(14/5) I^(1/2) = I^(33/10) where one of the two routes has a ratio too large to reduce.
    const auto s = sum({{q(1, 4), q(16, 3)}, {q(-5), q(6)}});
    t.expect_that(s.integral(half), [&](const auto& value) { return value.integral(q(14, 5)) == s.integral(q(33, 10)); }, "semigroup with a long ratio");
    t.expect(fails(x.evaluate(-1.0), MathError::domain_error), "negative x");
    t.expect(fails(monomial(q(1), q(-1, 2)).evaluate(0.0), MathError::domain_error), "pole at 0");
    t.expect(x.evaluate(0.0) == Result<double>{0.0} && one.evaluate(0.0) == Result<double>{1.0},
             "at 0");
    t.expect(sum({{q(1), q(1)}, {q(-1), q(1)}}).is_zero(), "like terms cancel");
    t.expect_that(x.scale(q(2)), [&](const auto& value) { return x.scale(q(3)) == x.add(value); }, "add and scale");
    t.expect_that(x.scale(q(3)), [](const auto& value) { return value.to_string() == "(3/1) x^(1/1)" || value.to_string() == "(3) x^(1)"; }, "to_string");
}

// The error at t = 1 on f = t^3 falls at the stated order when the step is halved.
auto operator_orders(TestContext& t) -> void {
    const std::function<double(double)> cube = [](double s) { return s * s * s; };
    const std::function<double(double)> quartic = [](double s) { return s * s * s * s; };
    const auto exact = [](double order) { return 6.0 / std::tgamma(4.0 - order); };
    const auto order_of = [](const auto& op, double expected) {
        const double coarse = std::abs(op(Interval{1.0, 200}).value_or(std::nan("")) - expected);
        const double fine = std::abs(op(Interval{1.0, 400}).value_or(std::nan("")) - expected);
        return std::log2(coarse / fine);
    };
    for (const double a : {0.3, 0.5, 0.8}) {
        const double gl = order_of(
            [&](Interval i) { return grunwald_letnikov(cube, a, i); }, exact(a));
        const double pi = order_of(
            [&](Interval i) { return product_integral(cube, a, i); }, exact(-a));
        const double l1 = order_of([&](Interval i) { return caputo_l1(cube, a, i); }, exact(a));
        // The second differences of a cubic are exact, so L2 needs the quartic. Its h^2 term
        // is small near alpha = 1.8, where a finer grid still shows a faster rate.
        const auto error = [&](std::size_t n) {
            return std::abs(caputo_l2(quartic, 1.0 + a, {1.0, n}).value_or(std::nan("")) -
                            24.0 / std::tgamma(4.0 - a));
        };
        const double l2 = std::log2(error(800) / error(1600));
        t.expect(std::abs(gl - 1.0) < 0.05, std::format("GL order {}", gl));
        t.expect(std::abs(pi - 2.0) < 0.1, std::format("product integral order {}", pi));
        t.expect(std::abs(l1 - (2.0 - a)) < 0.1, std::format("L1 order {} at {}", l1, a));
        t.expect(l2 > 1.85, std::format("L2 order {} at {}", l2, a));
    }
    t.expect(close(caputo_l2(cube, 1.5, {1.0, 500}), exact(1.5), 1e-8), "L2 is exact on cubics");
}

auto operator_reductions(TestContext& t) -> void {
    const std::array values{1.0, 4.0, 9.0, 16.0, 25.0};
    const UniformSamples f{values, 0.5};
    t.expect(close(grunwald_letnikov(f, 1.0), (25.0 - 16.0) / 0.5), "backward difference");
    t.expect(close(grunwald_letnikov(f, 2.0), (25.0 - 32.0 + 9.0) / 0.25), "second difference");
    t.expect(close(grunwald_letnikov(f, 0.0), 25.0), "order 0");
    t.expect(close(product_integral(f, 1.0), 0.5 * (0.5 + 4.0 + 9.0 + 16.0 + 12.5)),
             "trapezoidal rule");
    t.expect(fails(grunwald_letnikov([](double v) { return std::exp(v); }, 8.0, {1.0, 1000}),
                   MathError::not_converged),
             "rounding swamps a high order");
    t.expect(fails(caputo_l2([](double v) { return std::exp(v); }, 1.5, {1e-4, 1000}),
                   MathError::not_converged),
             "rounding swamps the second differences");
    t.expect(fails(caputo_l1(f, 1.0), MathError::domain_error), "L1 order 1");
    t.expect(fails(caputo_l2(f, 2.0), MathError::domain_error), "L2 order 2");
    t.expect(fails(product_integral(UniformSamples{values, 0.0}, 0.5), MathError::domain_error),
             "zero step");
}

auto linear_problems(TestContext& t) -> void {
    const LinearFractionalIvp cosine{.alpha = q(2), .lambda = q(-1), .forcing = q(0),
                                     .y0 = q(1), .y1 = q(1)};
    t.expect(close(linear_solution(cosine, 2.0), std::cos(2.0) + std::sin(2.0)), "cos + sin");
    t.expect_that(linear_series(cosine, 9), [&](const auto& value) { return close(value.evaluate(0.5), std::cos(0.5) + std::sin(0.5)); }, "series");
    const LinearFractionalIvp growth{.alpha = q(1), .lambda = q(2), .forcing = q(4),
                                     .y0 = q(1), .y1 = q(0)};
    t.expect(close(linear_solution(growth, 1.0), 3.0 * std::exp(2.0) - 2.0), "forced");
    const LinearFractionalIvp half{.alpha = q(1, 2), .lambda = q(-1), .forcing = q(0),
                                   .y0 = q(1), .y1 = q(0)};
    t.expect(close(linear_solution(half, 1.0), 0.42758357615580700), "erfc");
    // The series satisfies the equation term by term.
    t.with(linear_series(half, 3), "linear_series gives a value", [&](const auto& three) {
        t.expect_that(linear_series(half, 2), [&](const auto& value) { return three.caputo(q(1, 2)) == value.scale(q(-1)); }, "series solves the equation");
    });
    auto forced = half;
    forced.forcing = q(3);
    t.expect_that(zip_results(linear_series(forced, 3), linear_series(forced, 2).and_then([&](const auto& value) { return value.scale(q(-1)); })), [&](const auto& made) {
        const auto& [first, second] = made;
        return first.caputo(q(1, 2)) == second.add(monomial(q(3), q(0)));
    }, "forced series solves the equation");
    auto bad = half;
    bad.y1 = q(1);
    t.expect(fails(linear_solution(bad, 1.0), MathError::domain_error), "y'0 for alpha <= 1");
    t.expect(fails(linear_series(half, 0), MathError::domain_error), "no terms");
    auto steep = half;
    steep.lambda = q(1'000'000);
    t.expect(fails(linear_series(steep, 10), MathError::overflow), "coefficient overflow");
}

auto initial_value_problems(TestContext& t) -> void {
    for (const double a : {0.5, 1.25, 1.8}) {
        FractionalIvp p{.alpha = a, .initial = {1.0}, .t_end = 2.0, .steps = 800};
        if (a > 1.0) {
            p.initial.push_back(0.0);
        }
        const auto s = solve_fractional_ivp([](double, double y) { return -y; }, p);
        t.with(ml(a, 1.0, -std::pow(2.0, a)), "ml gives a value", [&](double exact) {
            t.expect(s && std::abs(s->values.back() - exact) < 2e-4 && s->times.back() == 2.0 &&
                         s->values.size() == 801,
                     std::format("relaxation {}", a));
        });
    }
    // Diethelm, Ford and Freed: order min(2, 1 + a) at t = 1.
    for (const double a : {0.5, 1.25}) {
        const auto rhs = [a](double s, double y) {
            const double forcing =
                40320.0 / std::tgamma(9.0 - a) * std::pow(s, 8.0 - a) -
                3.0 * std::tgamma(5.0 + a / 2.0) / std::tgamma(5.0 - a / 2.0) *
                    std::pow(s, 4.0 - a / 2.0) +
                2.25 * std::tgamma(a + 1.0);
            return forcing + std::pow(1.5 * std::pow(s, a / 2.0) - std::pow(s, 4.0), 3.0) -
                   std::pow(std::abs(y), 1.5);
        };
        const auto error = [&](std::size_t steps) {
            FractionalIvp p{.alpha = a, .initial = {0.0}, .steps = steps};
            if (a > 1.0) {
                p.initial.push_back(0.0);
            }
            return solve_fractional_ivp(rhs, p).transform([](const auto& solution) { return std::abs(solution.values.back() - 0.25); }).value_or(std::nan(""));
        };
        const double order = std::log2(error(320) / error(640));
        t.expect(std::abs(order - std::min(2.0, 1.0 + a)) < 0.25,
                 std::format("ABM order {} at {}", order, a));
    }
    const FractionalIvp stiff{.alpha = 1.0, .initial = {1.0}, .t_end = 10.0, .steps = 20};
    t.expect(fails(solve_fractional_ivp([](double, double y) { return -50.0 * y; }, stiff),
                   MathError::not_converged),
             "unstable step");
    t.expect(fails(solve_fractional_ivp([](double, double) { return std::nan(""); }, stiff),
                   MathError::undefined_value),
             "NaN right-hand side");
    FractionalIvp odd = stiff;
    odd.steps = 3;
    t.expect(fails(solve_fractional_ivp([](double, double y) { return y; }, odd),
                   MathError::domain_error),
             "odd steps");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fractional")
        .test("Mittag-Leffler values", mittag_leffler_values)
        .test("Mittag-Leffler refusals", mittag_leffler_refusals)
        .test("power rule", power_rule)
        .test("orders of the operators", operator_orders)
        .test("operator reductions", operator_reductions)
        .test("linear problems", linear_problems)
        .test("initial value problems", initial_value_problems)
        .run();
}
