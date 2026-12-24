// Tests for nimblecas.weyl_algebra with known answers, worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;
import nimblecas.weyl_algebra;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using W = WeylOperator;
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
// In one variable: c x^a d^b.
auto op(const std::vector<std::tuple<std::int64_t, std::uint32_t, std::uint32_t>>& terms) -> W {
    W::Terms out;
    for (const auto& [c, a, b] : terms) {
        out.emplace(W::Monomial{{a}, {b}}, r(c));
    }
    return W::make(1, std::move(out)).value_or(W{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.weyl_algebra")
        .test("products",
              [](TestContext& t) {
                  const W x = op({{1, 1, 0}});
                  const W d = op({{1, 0, 1}});
                  t.expect_eq(d.multiply(x), op({{1, 1, 1}, {1, 0, 0}}), "d x = x d + 1");
                  t.expect_eq(d.commutator(x), op({{1, 0, 0}}), "[d, x] = 1");
                  t.expect_eq(op({{1, 0, 2}}).multiply(op({{1, 2, 0}})), op({{1, 2, 2}, {4, 1, 1}, {2, 0, 0}}), "d^2 x^2 = x^2 d^2 + 4 x d + 2");
                  // (x d)^2 = x^2 d^2 + x d: the numbers of Stirling.
                  t.expect_eq(op({{1, 1, 1}}).pow(3), op({{1, 3, 3}, {3, 2, 2}, {1, 1, 1}}), "(x d)^3");
                  t.expect_eq(x.pow(0), op({{1, 0, 0}}), "to the power 0");
                  t.expect_error(x.pow(65), MathError::not_implemented, "a large exponent");
                  t.expect_error(x.multiply(W{}), MathError::domain_error, "another number of variables");
                  t.expect_eq(zip_results(W::derivative(2, 1), W::position(2, 2)).and_then([](const auto& p) { return std::get<0>(p).commutator(std::get<1>(p)); }).transform(&W::is_zero), true, "d1 and x2 commute");
              })
        .test("action",
              [](TestContext& t) {
                  // The equation of Hermite: (d^2 - 2 x d + 6) (8 x^3 - 12 x) = 0.
                  t.expect_eq(op({{1, 0, 2}, {-2, 1, 1}, {6, 0, 0}}).apply_to({{{3}, r(8)}, {{1}, r(-12)}}), PolynomialTerms{}, "a polynomial of Hermite");
                  t.expect_eq(op({{1, 1, 2}}).apply_to({{{3}, r(1)}}), PolynomialTerms{{{2}, r(6)}}, "x d^2 x^3 = 6 x^2");
                  t.expect_error(op({{1, 1, 0}}).apply_to({{{1, 2}, r(1)}}), MathError::domain_error, "two exponents");
              })
        .test("maps",
              [](TestContext& t) {
                  t.expect_eq(op({{1, 1, 1}}).adjoint(), op({{-1, 1, 1}, {-1, 0, 0}}), "the adjoint of x d is -d x");
                  t.expect_eq(op({{1, 1, 1}}).fourier(), op({{-1, 1, 1}, {-1, 0, 0}}), "x d goes to -d x");
                  t.expect_eq(op({{1, 0, 2}, {-1, 2, 0}}).fourier(), op({{-1, 0, 2}, {1, 2, 0}}), "the oscillator goes to minus itself");
                  t.expect(op({{1, 3, 1}, {1, 0, 2}}).order() == 2U && op({{1, 3, 1}, {1, 0, 2}}).bernstein_degree() == 4U && !W{}.order().has_value(), "order and degree");
              })
        .test("making_operators",
              [](TestContext& t) {
                  t.expect_eq(op({{1, 1, 2}, {-3, 0, 0}}).to_string(), "x1 d1^2 - 3", "text");
                  t.expect_eq(W{}.to_string(), "0", "0");
                  t.expect_error(W::position(2, 3), MathError::domain_error, "x3 of two variables");
                  t.expect_error(W::derivative(2, 0), MathError::domain_error, "d0");
                  t.expect_error(W::constant(17, r(1)), MathError::domain_error, "17 variables");
                  t.expect_error(W::make(1, {{{{1001}, {0}}, r(1)}}), MathError::domain_error, "a large exponent");
              })
        .run();
}
