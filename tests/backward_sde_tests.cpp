// Tests for nimblecas.backward_sde. The equation with the cubic driver, whose solution is Y = e / (1 + e) with
// e = exp(W_t + t), is a usual example for schemes; its solution is checked here by substitution.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_points;
import nimblecas.backward_sde;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using testing::expect_values;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto linear(TestContext& t) -> void {
    // Under the measure of the pricing equation the discounted exp(X) is a martingale: the value of the stock is x.
    const LinearBackward stock{.drift = e("m - v^2/2"), .noise = e("v"), .a = e("-r"), .b = e("(r - m)/v"), .source = e("0"), .terminal = e("exp(x)"), .horizon = e("T")};
    expect_values(t, solve_linear_backward(stock), "exp(x)", "a stock");
    // E W_T^2 = x^2 + T - t, discounted at rate a: the value is exp(a(T - t)) times that. No running payment (source 0).
    const LinearBackward square{.drift = e("0"), .noise = e("1"), .a = e("a"), .b = e("0"), .source = e("0"), .terminal = e("x^2"), .horizon = e("T")};
    expect_values(t, solve_linear_backward(square), "exp(a*(T - t))*(x^2 + T - t)", "a square");
    const LinearBackward paid{.drift = e("0"), .noise = e("0"), .a = e("a"), .b = e("0"), .source = e("1"), .terminal = e("0"), .horizon = e("T")};
    expect_values(t, solve_linear_backward(paid), "(exp(a*(T - t)) - 1)/a", "an annuity");
    auto entropic = stock;
    entropic.a = entropic.b = e("0");
    entropic.drift = e("m");
    entropic.terminal = e("2*x");
    expect_values(t, solve_quadratic_backward(entropic, e("g")), "2*x + (2*m + 2*g*v^2)*(T - t)", "the entropic risk of a normal variable");
    t.expect(!solve_quadratic_backward(entropic, e("0")) && !solve_quadratic_backward(stock, e("1")), "no gamma, or a linear part");
    entropic.noise = e("x");
    t.expect(!solve_linear_backward(entropic), "noise that depends on x");
}
auto cubic(TestContext& t) -> void {
    const BackwardEquation equation{.drift = e("0"), .noise = e("1"), .driver = e("-y^3 + 5/2*y^2 - 3/2*y")};
    expect_values(t, semilinear_residual(equation, e("exp(x + t)/(1 + exp(x + t))")), "0", "the solution");
    const auto logistic = [](double x) { return 1.0 / (1.0 + std::exp(-x)); };
    const BackwardProblem problem{.drift = [](double, double) { return 0.0; },
                                  .noise = [](double, double) { return 1.0; },
                                  .driver = [](double, double, double y, double) { return y * (-y * y + 2.5 * y - 1.5); },
                                  .terminal = [&](double x) { return logistic(x + 1.0); },
                                  .start = 0.0,
                                  .horizon = 1.0};
    t.with(solve_backward_grid(problem, {}), "solve_backward_grid gives a value", [&](const auto& grid) {
        t.expect(std::abs(grid.value - 0.5) < 2e-4 && std::abs(grid.control - 0.25) < 1e-3, std::format("on the grid: {}, {}", grid.value, grid.control));
        t.expect(std::abs(grid.value - 0.5) < grid.value_error && std::abs(grid.control - 0.25) < grid.control_error, "within the estimates");
    });
    auto rng = Rng::seeded(3);
    t.with(solve_backward_regression(problem, {.steps = 20}, rng), "solve_backward_regression gives a value", [&](const auto& sample) {
        // The bias of the time step is below 0.01 here.
        t.expect(std::abs(sample.value - 0.5) < 0.01 + 4 * sample.value_error && std::abs(sample.control - 0.25) < 0.02 + 4 * sample.control_error,
                 std::format("by regression: {} +- {}, {} +- {}", sample.value, sample.value_error, sample.control, sample.control_error));
        t.expect(sample.value_error < 0.005, "the standard error");
    });
}
auto refusals(TestContext& t) -> void {
    BackwardProblem p{.drift = [](double, double) { return 0.0; }, .noise = [](double, double) { return 1.0; }, .driver = [](double, double, double, double) { return 0.0; },
                      .terminal = [](double x) { return x > 0.5 ? std::numeric_limits<double>::infinity() : x; }, .start = 0.0, .horizon = 1.0};
    auto rng = Rng::seeded(1);
    t.expect(solve_backward_grid(p, {.points = 3}).error_or(MathError::overflow) == MathError::domain_error, "three points");
    t.expect(solve_backward_grid(p, {.steps = 10000, .points = 1001}).error_or(MathError::overflow) == MathError::not_implemented, "too large a grid");
    t.expect(solve_backward_grid(p, {}).error_or(MathError::overflow) == MathError::undefined_value, "a terminal value that is not finite");
    p.horizon = 0.0;
    t.expect(!solve_backward_grid(p, {}) && !solve_backward_regression(p, {}, rng), "no time");
    p.horizon = 1.0;
    p.terminal = {};
    t.expect(!solve_backward_grid(p, {}) && !solve_backward_regression(p, {}, rng), "no function");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.backward_sde").test("linear", linear).test("cubic", cubic).test("refusals", refusals).run();
}
