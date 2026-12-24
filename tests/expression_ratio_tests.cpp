// Tests for nimblecas.expression_ratio.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.expression_ratio;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr std::int64_t kLeast = std::numeric_limits<std::int64_t>::min();

auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto r(std::int64_t v) -> Rational { return Rational::from_int(v); }
auto poly(const std::vector<std::int64_t>& c) -> RationalPoly { return RationalPoly::from_coeffs(c | std::views::transform(r) | std::ranges::to<std::vector>()); }
auto x() -> Expr { return Expr::symbol("x"); }
auto a() -> Expr { return Expr::symbol("a"); }
auto same(const std::optional<Expr>& got, const Expr& want) -> bool { return got && got->is_equivalent_to(want); }

auto constants(TestContext& t) -> void {
    t.expect(rational_value(n(-7)) == r(-7) && Expr::rational(3, 4).and_then(rational_value) == Rational::make(3, 4), "a whole number and a fraction");
    t.expect_error(rational_value(Expr::real(0.5)), MathError::not_implemented, "a double is not exact");
    t.expect_error(rational_value(x()), MathError::not_implemented, "a symbol is not a number");
    t.expect(whole_value(n(kLeast)) == kLeast && !whole_value(x()), "a whole number, and none");
    t.expect_that(Expr::rational(1, 2), [](const Expr& e) { return !whole_value(e); }, "1/2 is not whole");
    t.expect_that(rational_constant(r(5)), [](const Expr& e) { return whole_value(e) == 5; }, "5 as a constant");
    t.expect(Rational::make(-2, 6).and_then(rational_constant).and_then(rational_value) == Rational::make(-1, 3), "-1/3 there and back");
}
auto linear_forms(TestContext& t) -> void {
    t.expect(same(linear_factor(x(), x()), n(1)) && same(shift_from(x(), x()), n(0)), "x alone is 1 x and x + 0");
    t.expect(same(linear_factor(Expr::product({n(3), x()}), x()), n(3)) && same(shift_from(Expr::sum({x(), a()}), x()), a()), "3 x and x + a");
    t.expect(same(linear_factor(Expr::product({a(), x(), n(3)}), x()), Expr::product({a(), n(3)})), "a x 3");
    t.expect(!linear_factor(Expr::product({x(), x()}), x()) && !shift_from(Expr::sum({x(), x()}), x()), "x x and x + x");
    t.expect(!linear_factor(a(), x()) && !linear_factor(Expr::product({a(), n(2)}), x()) && !shift_from(Expr::sum({a(), n(2)}), x()), "no x");
    t.expect(!linear_factor(Expr::sum({x(), a()}), x()) && !shift_from(Expr::product({x(), a()}), x()), "the other form");
}
auto quotients(TestContext& t) -> void {
    // (x + 1) / x^2 + 3
    const Expr e = Expr::sum({Expr::product({Expr::sum({x(), n(1)}), Expr::power(x(), n(-2))}), n(3)});
    t.with(quotient_of(e, "x"), "a ratio", [&](const PolynomialQuotient& q) { t.expect(q.num.is_equal(poly({1, 1, 3})) && q.den.is_equal(poly({0, 0, 1})), "(3 x^2 + x + 1) / x^2"); });
    t.with(quotient_of(Expr::power(n(0), n(0)), "x"), "0^0", [&](const PolynomialQuotient& q) { t.expect(q.num.is_equal(poly({1})) && q.den.is_equal(poly({1})), "is 1"); });
    t.expect_error(quotient_of(Expr::power(n(0), n(-1)), "x"), MathError::division_by_zero, "1 / 0");
    t.expect_error(quotient_of(a(), "x"), MathError::not_implemented, "another symbol");
    t.expect_error(quotient_of(Expr::apply("sin", {x()}), "x"), MathError::not_implemented, "a function");
    t.expect_error(quotient_of(Expr::power(x(), x()), "x"), MathError::not_implemented, "an exponent that is not a number");
}
auto limits(TestContext& t) -> void {
    t.expect_that(quotient_of(Expr::power(x(), n(kMaxQuotientDegree)), "x"), [](const PolynomialQuotient& q) { return q.num.degree() == kMaxQuotientDegree; }, "the highest degree");
    for (const std::int64_t k : {kMaxQuotientDegree + 1, -kMaxQuotientDegree - 1, kLeast}) {
        t.expect_error(quotient_of(Expr::power(x(), n(k)), "x"), MathError::not_implemented, "a degree above it");
    }
    const Expr half = Expr::power(x(), n(600));
    t.expect_error(quotient_of(Expr::product({half, half}), "x"), MathError::not_implemented, "a product above it");
    t.expect_error(quotient_of(Expr::power(n(10), n(40)), "x"), MathError::overflow, "10^40");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.expression_ratio").test("constants", constants).test("linear_forms", linear_forms).test("quotients", quotients).test("limits", limits).run();
}
