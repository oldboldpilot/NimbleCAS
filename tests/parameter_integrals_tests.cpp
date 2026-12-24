// Tests for nimblecas.parameter_integrals. The integrals are the classic examples of the technique, whose values follow by
// hand; feynman_integral compares each of them with a numerical integral as well.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.reader;
import nimblecas.quadrature;
import nimblecas.parameter_integrals;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto f(std::string_view text) -> Expr { return text == "inf" ? Expr::apply("inf", {}) : text == "-inf" ? Expr::apply("neg_inf", {}) : parse(text).value_or(Expr::symbol("missing")); }
auto integral(std::string_view of, std::string_view a, std::string_view b) -> ParameterIntegral { return {f(of), "x", "t", f(a), f(b)}; }
auto r(std::int64_t n, std::int64_t d = 1) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }
const ParameterRange kPositive{r(0)};
const ParameterRange kUnit{r(0), r(1)};

// Equal at two values of t.
auto same(const Result<Expr>& a, std::string_view b, std::array<double, 2> places = {0.4, 0.85}) -> bool {
    return a && std::ranges::all_of(places, [&](double t) {
        const auto left = eval_double(*a, "t", t);
        const auto right = eval_double(f(b), "t", t);
        return left && right && std::abs(*left - *right) <= 1e-12 * (1.0 + std::abs(*right));
    });
}
auto value(const Result<FeynmanIntegral>& i) -> Result<Expr> { return i.transform([](const FeynmanIntegral& v) { return v.value; }); }

auto leibniz(TestContext& t) -> void {
    const auto moving = integral("sin(t*x)/x", "t", "t^2");
    const auto d = leibniz_derivative(moving);
    t.expect(d && same(d->boundary, "2*sin(t^3)/t - sin(t^2)/t") && d->integral.integrand == f("cos(t*x)"), "moving limits");
    const auto at = leibniz_derivative_at(moving, 1.5);
    t.expect(at && std::abs(at->value - (3 * std::sin(3.375) - 2 * std::sin(2.25)) / 1.5) < 1e-9, "their derivative");
    t.expect(!leibniz_derivative(integral("x", "0", "x")) && !leibniz_derivative({f("x"), "x", "x", f("0"), f("1")}), "refused");
    t.expect(!parameter_integral_at(integral("x*y", "0", "1"), 1.0), "a symbol without a value");
}

auto forms(TestContext& t) -> void {
    const auto is = [](std::string_view of, std::string_view a, std::string_view b, std::string_view want, const ParameterRange& range = kPositive) {
        return same(parameter_integral_form(integral(of, a, b), range), want);
    };
    t.expect(is("x^3*exp(-t*x)", "0", "inf", "6/t^4") && is("exp(-t*x)*cos(2*x)", "0", "inf", "t/(t^2 + 4)"), "Laplace integrals");
    t.expect(is("x^t*ln(x)^2", "0", "1", "2/(t + 1)^3"), "powers and logarithms from 0 to 1");
    t.expect(is("exp(-t*x^2)", "-inf", "inf", "sqrt(pi/t)") && is("x^4*exp(-t*x^2)", "0", "inf", "3*sqrt(pi/t)/(8*t^2)"), "Gaussians");
    t.expect(is("x^3*exp(-t*x^2)", "0", "inf", "1/(2*t^2)") && is("x^3*exp(-t*x^2)", "-inf", "inf", "0"), "odd powers");
    t.expect(is("exp(-x^2)*cos(2*t*x)", "0", "inf", "sqrt(pi)*exp(-(t^2))/2") && is("x*exp(-x^2)*sin(2*t*x)", "0", "inf", "t*sqrt(pi)*exp(-(t^2))/2"), "Gaussians and waves");
    t.expect(is("1/(x^2 + t^2)^2", "0", "inf", "pi/(4*t^3)") && is("1/((x^2 + 1)*(x^2 + t^2))", "-inf", "inf", "pi/(t*(1 + t))"), "quadratics");
    t.expect(is("1/(1 + t*cos(x))", "0", "pi", "pi/sqrt(1 - t^2)", kUnit), "a half period");
    t.expect(is("1/(1 + t^2 - 2*t*cos(x))", "0", "pi", "pi/(1 - t^2)", kUnit), "a half period with squares");
    t.expect(is("1/(2 + t*cos(x))", "0", "pi", "pi/sqrt(4 - t^2)", {r(-1), r(1)}) && !parameter_integral_form(integral("cos(x)/(2 + t*cos(x))", "0", "pi"), {r(-1), r(1)}), "a coefficient that vanishes");
    t.expect(is("sin(x)^2*t", "0", "pi", "pi*t/2") && is("x*sin(t*x)", "0", "1", "sin(t)/t^2 - cos(t)/t"), "finite limits");
    const auto refused = [](std::string_view of, std::string_view a, std::string_view b, const ParameterRange& range) { return !parameter_integral_form(integral(of, a, b), range); };
    t.expect(refused("exp(t*x)", "0", "inf", kPositive) && refused("x*exp(t*x)*exp(-2*x)", "0", "inf", {r(3)}) && refused("exp(-t*x)", "0", "inf", {r(-1), r(1)}) && refused("x^(-t-1)", "0", "1", kPositive) && refused("1/x", "1", "inf", kPositive) &&
                 refused("1/(1 + 2*cos(x))", "0", "pi", kPositive) && refused("cos(x)", "0", "inf", kPositive) && refused("1/(x-1)^2", "0", "2", kPositive),
             "divergent");
}

auto feynman(TestContext& t) -> void {
    t.expect(same(value(feynman_integral(integral("(x^t - 1)/ln(x)", "0", "1"), kPositive)), "ln(t + 1)"), "(x^t - 1)/ln x");
    t.expect(same(value(feynman_integral(integral("exp(-t*x)*sin(x)/x", "0", "inf"), kPositive)), "pi/2 - atan(t)"), "exp(-t x) sin(x)/x");
    t.expect(same(value(feynman_integral(integral("(exp(-t*x) - exp(-2*x))/x", "0", "inf"), kPositive, IntegralAnchor{f("2"), f("0")})), "ln(2/t)"), "Frullani");
    t.expect(same(value(feynman_integral(integral("atan(t*x)/(x*(1 + x^2))", "0", "inf"), kPositive)), "pi*ln(1 + t)/2"), "atan(t x)");
    t.expect(same(value(feynman_integral(integral("(1 - exp(-t*x^2))/x^2", "0", "inf"), kPositive)), "sqrt(pi*t)"), "(1 - exp(-t x^2))/x^2");
    const auto poisson = integral("ln(1 - 2*t*cos(x) + t^2)", "0", "pi");
    t.expect(same(value(feynman_integral(poisson, kUnit)), "0"), "Poisson's integral below 1");
    t.expect(same(value(feynman_integral(poisson, {r(1)}, IntegralAnchor{f("1"), f("0")})), "2*pi*ln(t)", {1.5, 3.0}), "and above");
    t.expect(feynman_integral(integral("(x^t - 1)/ln(x)", "0", "1"), kPositive, IntegralAnchor{f("0"), f("1")}).error_or(MathError::overflow) == MathError::not_converged, "a wrong anchor");
}

auto identities(TestContext& t) -> void {
    const auto third = differentiate_identity({integral("exp(-t*x)", "0", "inf"), f("1/t")}, 3);
    t.expect(third && same(third->value, "-6/t^4"), "x^3 exp(-t x)");
    const auto number = third.and_then([](const IntegralIdentity& i) { return parameter_integral_at(i.integral, 1.3); });
    t.expect(number && std::abs(number->value + 6 / std::pow(1.3, 4)) < 1e-8, "and as a number");
    t.expect(!differentiate_identity({integral("x", "0", "t"), f("t^2/2")}, 1), "a moving limit");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.parameter_integrals").test("leibniz", leibniz).test("forms", forms).test("feynman", feynman).test("identities", identities).run(); }
