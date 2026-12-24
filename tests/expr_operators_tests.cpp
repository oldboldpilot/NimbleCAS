// Tests for nimblecas.expr_operators; the expected values are worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto operators(TestContext& t) -> void {
    const Expr x = e("x");
    const Expr y = e("y");
    testing::expect_values(t, (x - y) * (x + y) / -y, "y - x^2/y", "the operators");
    testing::expect_values(t, exp_of(x), "exp(x)", "exp_of");
    t.expect(exact_expr(ratio(-3, 4)) == Expr::rational(-3, 4), "-3/4");
    t.expect(exact_expr(exact_number("6/3")) == Expr::integer(2), "a big 2");
    t.expect(exact_expr(exact_number("100000000000000000000/3")) == std::unexpected(MathError::overflow),
             "10^20 / 3 does not fit");
}
auto zero(TestContext& t) -> void {
    t.expect(vanishes(e("(x + 1)^2 - x^2 - 2*x - 1")), "a square");
    t.expect(vanishes(e("1/(x - 1) - 1/(x + 1) - 2/(x^2 - 1)")), "partial fractions");
    t.expect(!vanishes(e("x - y")) && !vanishes(e("1")), "not 0");
    testing::expect_values(t, constant_in(e("(x^2 + a*x)/(x + a) - x + b"), "x").value_or(e("0")), "b", "constant in x");
    t.expect(!constant_in(e("a*x"), "x"), "not constant");
}
auto polynomials(TestContext& t) -> void {
    const std::vector<std::string> xy{"x", "y"};
    t.with(polynomial_terms(e("(x + a*y)^2 - x^2 + sin(a)"), xy), "polynomial_terms gives a value", [&](const auto& p) {
        t.expect(p.size() == 3 && !p.contains({2, 0}), "three terms, x^2 cancels");
        testing::expect_values(t, p.at({1, 1}), "2*a", "x y");
        testing::expect_values(t, p.at({0, 2}), "a^2", "y^2");
        testing::expect_values(t, p.at({0, 0}), "sin(a)", "constant");
    });
    t.expect(polynomial_terms(e("1/x"), xy) == std::unexpected(MathError::domain_error), "a pole");
    t.expect(polynomial_terms(e("sin(x)"), xy) == std::unexpected(MathError::domain_error), "a function");
    t.expect(polynomial_terms(e("x^65"), xy) == std::unexpected(MathError::not_implemented), "degree 65");
}

auto exponentials(TestContext& t) -> void {
    t.with(exponential_terms(e("(x + exp(a*x + b))^2 - x^2 + exp(-2*x)*sin(a)"), "x"), "exponential_terms gives a value", [&](const auto& terms) {
        t.expect(terms.size() == 3, "x^2 cancels");
        const auto find = [&](std::size_t power, std::string_view rate) {
            for (const auto& term : terms) {
                if (term.power == power && testing::same_values(term.rate, e(rate))) {
                    return term.coefficient;
                }
            }
            return e("0");
        };
        testing::expect_values(t, find(1, "a"), "2*exp(b)", "x exp(a x)");
        testing::expect_values(t, find(0, "2*a"), "exp(2*b)", "exp(2 a x)");
        testing::expect_values(t, find(0, "-2"), "sin(a)", "exp(-2 x)");
    });
    t.expect(exponential_terms(e("exp(x^2)"), "x") == std::unexpected(MathError::domain_error), "a square in the exponent");
    testing::expect_values(t, elementary_form(e("ln(x*exp(y))")), "ln(x) + y", "ln of a product");
    t.expect(elementary_form(e("exp(2*ln(x) + y)")) == e("exp(y)*x^2"), "exp of a logarithm");
    // E x^4 = m^4 + 6 m^2 v + 3 v^2; E x exp(a x) = (m + a v) exp(a m + a^2 v / 2).
    testing::expect_values(t, gaussian_mean(e("x^4"), "x", e("m"), e("v")), "m^4 + 6*m^2*v + 3*v^2", "the fourth moment");
    testing::expect_values(t, gaussian_mean(e("x*exp(a*x)"), "x", e("m"), e("v")), "(m + a*v)*exp(a*m + a^2*v/2)", "a tilted mean");
    testing::expect_values(t, gaussian_mean(e("1 + x^2"), "x", e("0"), e("v")), "1 + v", "a mean 0");
}
// Rules that hold for all real arguments, and the ones next to them that do not.
auto forms(TestContext& t) -> void {
    const Expr x = Expr::symbol("x");
    const auto n = [](std::int64_t p, std::int64_t d) { return Expr::integer(p) / Expr::integer(d); };
    const auto at = [](const Expr& f, double v) { return elementary_form(f).and_then([&](const auto& value) { return eval_double(value, {{"x", v}}); }); };
    t.expect_that(at(Expr::power(Expr::power(x, n(2, 1)), n(3, 1)), -1.5), [&](const auto& value) { return std::abs(value - std::pow(1.5, 6)) < 1e-12; }, "(x^2)^3");
    testing::expect_values(t, elementary_form(e("(x^2*sin(y))^3")), "x^6*sin(y)^3", "a power of a product with a power");
    t.expect_that(at(Expr::power(Expr::power(x, n(1, 3)), n(2, 1)), 8.0), [&](const auto& value) { return std::abs(value - 4.0) < 1e-12; }, "(x^(1/3))^2");
    t.expect_that(at(Expr::power(Expr::power(x, n(2, 1)), n(1, 2)), -1.5), [&](const auto& value) { return std::abs(value - 1.5) < 1e-12; }, "(x^2)^(1/2) is not x");
    t.expect_that(at(e("atan(tan(x))"), 3.0), [&](const auto& value) { return std::abs(value - (3.0 - std::numbers::pi)) < 1e-12; }, "atan(tan(x)) is not x");
    t.expect_that(at(e("ln(x^2)"), -2.0), [&](const auto& value) { return std::abs(value - std::log(4.0)) < 1e-12; }, "ln(x^2) is not 2 ln(x)");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.expr_operators").test("operators", operators).test("zero", zero).test("polynomials", polynomials).test("exponentials", exponentials).test("forms", forms).run();
}
