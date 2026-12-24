// Tests for nimblecas.reduction_formulae. The formulae follow by hand from one integration by parts; the
// other antiderivatives are checked against their integrands, and Wallis's values are products of fractions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.reader;
import nimblecas.reduction_formulae;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto f(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
// Equal at two points; prove_zero does not decide symbolic exponents.
auto same(const Result<Expr>& a, std::string_view b) -> bool {
    return a && std::ranges::all_of(std::array{1.2, 1.6}, [&](double x) {
        const std::unordered_map<std::string, double> at{{"x", x}, {"n", 2.5 * x}, {"m", 1.5}, {"t", 0.25 + x}};
        const auto left = eval_double(*a, at);
        const auto right = eval_double(f(b), at);
        return left && right && std::abs(*left - *right) <= 1e-12 * (1.0 + std::abs(*right));
    });
}
// F' = f at three points where f is real.
auto inverts(std::string_view text) -> bool {
    const auto slope = integrate_by_reduction(f(text), "x").and_then([](const Expr& e) { return differentiate(e, "x"); });
    return slope && std::ranges::all_of(std::array{0.3, 0.7, 1.2}, [&](double x) {
        const auto a = eval_double(*slope, "x", x);
        const auto b = eval_double(f(text), "x", x);
        return a && b && std::abs(*a - *b) <= 1e-9 * (1.0 + std::abs(*b));
    });
}

auto steps(TestContext& t) -> void {
    const auto sine = reduction_step({.family = ReductionFamily::sine, .order = f("n"), .argument = f("x")}, "x");
    t.expect(sine && same(sine->boundary, "-(sin(x)^(n-1))*cos(x)/n") && same(sine->factor, "(n-1)/n") && same(sine->rest.order, "n-2"), "sin^n with a symbolic n");
    const auto secant = reduction_step({.family = ReductionFamily::secant, .order = f("5"), .argument = f("2*x")}, "x");
    t.expect(secant && same(secant->boundary, "sec(2*x)^3*tan(2*x)/8") && same(secant->factor, "3/4"), "sec(2x)^5");
    const auto log = reduction_step({.family = ReductionFamily::power_logarithm, .order = f("n"), .argument = f("x"), .power = f("m")}, "x");
    t.expect(log && same(log->boundary, "x^(m+1)*ln(x)^n/(m+1)") && same(log->factor, "-n/(m+1)"), "x^m ln(x)^n");
    t.expect(!reduction_step({.family = ReductionFamily::tangent, .order = f("1"), .argument = f("x")}, "x") &&
                 !reduction_step({.family = ReductionFamily::power_logarithm, .order = f("2"), .argument = f("x"), .power = f("-1")}, "x"),
             "no division by 0");
    t.expect(!reduction_step({.family = ReductionFamily::sine, .order = f("2"), .argument = f("x^2")}, "x"), "an argument that is not linear");
}

auto antiderivatives(TestContext& t) -> void {
    t.expect(same(integrate_by_reduction(f("x^3*exp(x)"), "x"), "exp(x)*(x^3 - 3*x^2 + 6*x - 6)"), "x^3 e^x");
    t.expect(same(integrate_by_reduction(f("x^2*ln(x)^2"), "x"), "x^3*(ln(x)^2/3 - 2*ln(x)/9 + 2/27)"), "x^2 ln(x)^2");
    t.expect(same(integrate_by_reduction(f("tan(x)^3"), "x"), "sin(x)^2/cos(x)^2/2 + ln(cos(x)^2)/2"), "tan^3");
    t.expect(same(integrate_by_reduction(f("ln(x)^3/x"), "x"), "ln(x)^4/4"), "ln(x)^3 / x");
    t.expect(same(integrate_by_reduction(f("x^t*ln(x)"), "x"), "x^(t+1)*(ln(x)/(t+1) - 1/(t+1)^2)"), "a symbolic power");
    for (const std::string_view text : {"sin(x)^6", "cos(2*x)^5", "sin(x)^4*cos(x)^6", "sin(x)^3*cos(x)^2", "tan(x)^4", "cot(x)^5", "sec(x)^4", "sec(x)^5", "csc(x)^3", "csc(x)^4",
                                        "1/(sin(x)*cos(x))", "sin(x)^4/cos(x)^2", "sin(x)^2/cos(x)^5", "1/(sin(x)^3*cos(x)^4)", "cos(x)^4/sin(x)^3", "1/(sin(x)^2*cos(x)^3)", "sinh(x)^4", "sinh(x)^3",
                                        "cosh(3*x)^4", "tanh(x)^5", "sech(x)^3", "sech(x)^4", "1/cosh(x)^2", "x^4*sin(2*x + 1)", "x^3*cos(x)", "x^2*exp(-x)*sin(3*x)", "exp(2*x)*cos(x)", "x*exp(-x)*cos(x)",
                                        "1/(x^2 + 3)^3", "1/(2*x^2 + 1)^2", "5*x^2*exp(-x) + 3*sin(x)^2 - 1/x", "x^(-1/2)*ln(x)^2", "x*2^x", "x^5", "pi*sqrt(2)/(1 + x)"}) {
        t.expect(inverts(text), std::string{text});
    }
    t.expect(integrate_by_reduction(f("exp(x^2)"), "x").error_or(MathError::overflow) == MathError::not_implemented && !integrate_by_reduction(f("1/ln(x)"), "x") &&
                 !integrate_by_reduction(f("sin(x)*sin(2*x)*exp(x)"), "x"), "refused");
}

auto wallis(TestContext& t) -> void {
    t.expect(same(wallis_integral(0, 0), "pi/2") && same(wallis_integral(4, 0), "3*pi/16") && same(wallis_integral(0, 5), "8/15"), "powers of one");
    t.expect(same(wallis_integral(1, 1), "1/2") && same(wallis_integral(2, 2), "pi/16") && same(wallis_integral(3, 2), "2/15") && same(wallis_integral(3, 3), "1/12"), "products");
    t.expect(!wallis_integral(2000, 0) && wallis_integral(500, 0).error_or(MathError::domain_error) == MathError::overflow, "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.reduction_formulae").test("steps", steps).test("antiderivatives", antiderivatives).test("wallis", wallis).run(); }
