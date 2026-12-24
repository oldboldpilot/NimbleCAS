// Tests for nimblecas.sde_reduction. The equations and solutions are examples of Kloeden and Platen,
// "Numerical Solution of Stochastic Differential Equations", sections 4.3 and 4.4; each can be checked by the formula
// of Ito.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.stochastic_calculus;
import nimblecas.sde_reduction;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using testing::expect_values;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
auto sde(std::string_view a, std::string_view b) -> Sde { return {.variables = {"x"}, .drift = {e(a)}, .noise = {{e(b)}}}; }

auto solutions(TestContext& t) -> void {
    expect_values(t, closed_form_solution(sde("a^2*x*(1 + x^2)", "a*(1 + x^2)"), e("y")), "tan(a*W + atan(y))", "tangent", 0.4);
    expect_values(t, closed_form_solution(sde("-x/2", "(1 - x^2)^(1/2)"), e("y")), "sin(W + asin(y))", "sine", 0.4);
    expect_values(t, closed_form_solution(sde("3*x^(1/3)", "3*x^(2/3)"), e("y")), "(W + y^(1/3))^3", "cube");
    expect_values(t, closed_form_solution(sde("m*x", "s*x"), e("y")), "y*exp((m - s^2/2)*t + s*W)", "geometric motion");
    expect_values(t, closed_form_solution(sde("1", "2*x^(1/2)"), e("y")), "(W + y^(1/2))^2", "square of a Brownian motion");
    // The same with a drift that the root does not see: dY = b dt + dW for Y = X^(1/2).
    expect_values(t, closed_form_solution(sde("1 + 2*b*x^(1/2)", "2*x^(1/2)"), e("y")), "(b*t + W + y^(1/2))^2", "with a drift");
}
auto reductions(TestContext& t) -> void {
    // The stochastic equation of Verhulst: Y = 1 / X is linear.
    t.with(reduce_autonomous(sde("m*x - x^2", "s*x")), "reduce_autonomous gives a value", [&](const auto& v) {
        expect_values(t, v.transform, "1/x", "transform");
        expect_values(t, v.linear.drift_slope, "s^2 - m", "drift slope");
        expect_values(t, v.linear.drift_level, "1", "drift level");
        expect_values(t, v.linear.noise_slope, "-s", "noise slope");
    });
    // The square root process with 4 k q = s^2: twice the root over s is an Ornstein-Uhlenbeck process.
    t.with(reduce_autonomous(sde("1/4 - k*x", "x^(1/2)")), "reduce_autonomous gives a value", [&](const auto& r) {
        expect_values(t, r.transform, "2*x^(1/2)", "transform");
        expect_values(t, r.linear.drift_slope, "-k/2", "drift slope");
        expect_values(t, r.linear.noise_level, "1", "noise level");
    });
    // Coefficients with the time: dX = (2 X / (1 + t) + (1 + t)^2) dt + (1 + t)^2 dW, Y = X / (1 + t)^2.
    t.with(reduce_to_additive(sde("2*x/(1 + t) + b*(1 + t)^2", "(1 + t)^2")), "reduce_to_additive gives a value", [&](const auto& g) {
        const Expr scale = g.linear.noise_level;
        expect_values(t, g.transform / scale, "x/(1 + t)^2", "transform");
        expect_values(t, g.linear.drift_level / scale, "b", "drift");
    });
}
auto verdicts(TestContext& t) -> void {
    t.expect(autonomous_reducibility(sde("x^3", "1")) == Reducibility::irreducible, "a cubic drift");
    t.expect(reduce_autonomous(sde("x^3", "1")) == std::unexpected(MathError::undefined_value), "and no reduction");
    t.expect(additive_reducibility(sde("-x", "1")) == Reducibility::reducible, "Ornstein-Uhlenbeck, with an exponential of t");
    t.expect(additive_reducibility(sde("m*x - x^2", "s*x")) == Reducibility::irreducible, "Verhulst is linear, not additive");
    t.expect(closed_form_solution(sde("-x", "1"), e("y")) == std::unexpected(MathError::not_implemented), "a functional of the path");
}
auto inversion(TestContext& t) -> void {
    expect_values(t, invert_expression(e("3*exp(2*x + 1) - a"), "x", e("v")), "(ln((v + a)/3) - 1)/2", "exp");
    expect_values(t, invert_expression(e("2^x"), "x", e("v")), "ln(v)/ln(2)", "a power");
    expect_values(t, invert_expression(e("sqrt(x) + 1"), "x", e("v")), "(v - 1)^2", "a root");
    t.expect(invert_expression(e("x + sin(x)"), "x", e("v")) == std::unexpected(MathError::not_implemented), "twice");
    t.expect(invert_expression(e("a"), "x", e("v")) == std::unexpected(MathError::domain_error), "never");
}
auto refusals(TestContext& t) -> void {
    t.expect(!autonomous_reducibility(sde("t*x", "1")), "depends on time");
    t.expect(!additive_reducibility(sde("x", "0")), "no noise");
    t.expect(!closed_form_solution(sde("1", "1"), e("W")) && !closed_form_solution(sde("1", "1"), e("1"), "x"), "names");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.sde_reduction")
        .test("solutions", solutions)
        .test("reductions", reductions)
        .test("verdicts", verdicts)
        .test("inversion", inversion)
        .test("refusals", refusals)
        .run();
}
