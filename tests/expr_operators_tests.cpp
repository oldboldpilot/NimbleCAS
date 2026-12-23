// Tests for nimblecas.expr_operators; the expected values are worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value(); }

auto operators(TestContext& t) -> void {
    const Expr x = e("x");
    const Expr y = e("y");
    testing::expect_values(t, (x - y) * (x + y) / -y, "y - x^2/y", "the operators");
    testing::expect_values(t, exponential(x), "exp(x)", "exponential");
    t.expect(exact_expr(Rational::make(-3, 4).value()) == Expr::rational(-3, 4), "-3/4");
    t.expect(exact_expr(BigRational::from_string("6/3").value()) == Expr::integer(2), "a big 2");
    t.expect(exact_expr(BigRational::from_string("100000000000000000000/3").value()) == std::unexpected(MathError::overflow),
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
    const auto p = polynomial_terms(e("(x + a*y)^2 - x^2 + sin(a)"), xy).value();
    t.expect(p.size() == 3 && !p.contains({2, 0}), "three terms, x^2 cancels");
    testing::expect_values(t, p.at({1, 1}), "2*a", "x y");
    testing::expect_values(t, p.at({0, 2}), "a^2", "y^2");
    testing::expect_values(t, p.at({0, 0}), "sin(a)", "constant");
    t.expect(polynomial_terms(e("1/x"), xy) == std::unexpected(MathError::domain_error), "a pole");
    t.expect(polynomial_terms(e("sin(x)"), xy) == std::unexpected(MathError::domain_error), "a function");
    t.expect(polynomial_terms(e("x^65"), xy) == std::unexpected(MathError::not_implemented), "degree 65");
}

auto exponentials(TestContext& t) -> void {
    const auto terms = exponential_terms(e("(x + exp(a*x + b))^2 - x^2 + exp(-2*x)*sin(a)"), "x").value();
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
    t.expect(exponential_terms(e("exp(x^2)"), "x") == std::unexpected(MathError::domain_error), "a square in the exponent");
    testing::expect_values(t, elementary_form(e("ln(x*exp(y))")), "ln(x) + y", "ln of a product");
    t.expect(elementary_form(e("exp(2*ln(x) + y)")).value() == e("exp(y)*x^2"), "exp of a logarithm");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.expr_operators").test("operators", operators).test("zero", zero).test("polynomials", polynomials).test("exponentials", exponentials).run();
}
