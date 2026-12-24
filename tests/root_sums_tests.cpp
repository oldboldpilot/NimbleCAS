// Tests for nimblecas.root_sums. The quotients and nested roots are from sympy (radsimp, sqrtdenest),
// the decimal values from mpmath with 40 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto root(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::root_of(q(n, d)).transform([&](const auto& value) -> RootSum { return value; }).value_or(RootSum{}); }
auto near(const Result<double>& x, double want) -> bool { return x && std::abs(*x - want) <= 4e-16 * std::abs(want); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.root_sums")
        .test("form",
              [](TestContext& t) {
                  t.expect(root(12).to_string() == "2*sqrt(3)" && root(1, 2).to_string() == "1/2*sqrt(2)" && root(9, 4).rational() == q(3, 2) && z(0).to_string() == "0", "roots");
                  t.expect((root(2) - z(3) * root(5) + z(1)).to_string() == "1 + sqrt(2) - 3*sqrt(5)" && (-root(7)).to_string() == "-sqrt(7)", "sum");
                  t.expect(RootSum::root_of(q(-1)) == std::unexpected(MathError::domain_error), "negative");
                  const auto made = RootSum::make(std::array{RootTerm{q(1), BigInt::from_i64(8)}, RootTerm{q(-2), BigInt::from_i64(2)}, RootTerm{q(5), BigInt::from_i64(0)}});
                  t.expect(made && made->is_zero() && made->terms().empty() && made->sign() == 0, "2 sqrt(2) - 2 sqrt(2) + 5 sqrt(0)");
                  t.expect(RootSum::make(std::array{RootTerm{q(1), BigInt::from_i64(-8)}}) == std::unexpected(MathError::domain_error), "a negative radicand");
                  // 1009^2 is not found in 2 * 1009^2 * 1013, but the values are equal.
                  const RootSum hidden = root(2 * 1009 * 1009).multiply(root(1013));
                  t.expect(hidden == z(1009) * root(2026) && root(std::int64_t{1009} * 1009 * 2026) == hidden, "a hidden square");
              })
        .test("arithmetic",
              [](TestContext& t) {
                  t.expect(root(2) * root(6) == root(12) && root(6) * root(10) == z(2) * root(15) && (z(1) + root(2)) * (z(1) - root(2)) == z(-1), "products");
                  t.expect_that((z(1) + root(2) + root(3)).reciprocal(), [&](const auto& value) {
                      return value.to_string() == "1/2 + 1/4*sqrt(2) - 1/4*sqrt(6)";
                  }, "three terms");
                  const auto r = (z(1) + root(2) + root(3) + root(5)).reciprocal();
                  t.expect(r->to_string() == "93/71 - 61/71*sqrt(2) - 55/71*sqrt(3) + 53/71*sqrt(5) + 46/71*sqrt(6) - 34/71*sqrt(10) - 26/71*sqrt(15) + 14/71*sqrt(30)", "four terms");
                  t.expect(near(r->approximate(), 0.1566825332123030547), "its value");
                  t.expect(root(3).divide(root(12)) == RootSum::from_rational(q(1, 2)) && z(1).divide(z(0)) == std::unexpected(MathError::division_by_zero), "quotients");
                  const RootSum seven = root(2) + root(3) + root(5) + root(7) + root(11) + root(13) + root(17);
                  t.expect(seven.reciprocal() == std::unexpected(MathError::overflow) && root(7).scale(q(2)) == root(28) && root(7).scale(q(0)).is_zero(), "seven roots, and scale");
              })
        .test("order",
              [](TestContext& t) {
                  // sqrt(10) + sqrt(17) - sqrt(53) = 0.00527..., and a difference of -2.75e-9.
                  t.expect((root(10) + root(17) - root(53)).sign() == 1 && root(10) + root(17) > root(53) && root(2) < root(3) && z(3) >= root(9), "near");
                  const RootSum close = root(1000001) + root(1000025) + root(1000031) - root(1000003) - root(1000020) - root(1000034);
                  t.expect(close.sign() == -1 && near(close.approximate(), -2.750119617880358139550737773801915699161e-9), "nearer");
                  // (sqrt(2) - 1)^60 is about 1e-23.
                  RootSum small = z(1);
                  for (int i = 0; i < 60; ++i) {
                      small = small * (root(2) - z(1));
                  }
                  t.expect(small.sign() == 1 && (-small).sign() == -1 && near(small.approximate(), 1.080087350210932592271832e-23), "small");
                  t.expect_that(small.reciprocal(), [&](const auto& value) { return value.rational() == std::nullopt && value * small == z(1); }, "its reciprocal");
              })
        .test("roots",
              [](TestContext& t) {
                  t.expect((z(5) + z(2) * root(6)).root() == root(2) + root(3) && (z(3) - z(2) * root(2)).root() == root(2) - z(1), "two terms");
                  t.expect((z(10) + z(2) * (root(6) + root(10) + root(15))).root() == root(2) + root(3) + root(5), "four terms");
                  t.expect((z(1) + root(2)).root() == std::unexpected(MathError::not_implemented) && (z(1) - root(2)).root() == std::unexpected(MathError::domain_error) && root(2).root() == std::unexpected(MathError::not_implemented), "not of this kind");
                  t.expect(z(0).root() == z(0) && z(49).root() == z(7), "rational");
              })
        .test("bounds",
              [](TestContext& t) {
                  const auto e = root(2).enclosure(100);
                  t.expect_that(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2).pow(100)), [&](const auto& value) {
                      return e && e->first.multiply(e->first) < q(2) && e->second.multiply(e->second) > q(2) && e->second.subtract(e->first) <= value;
                  }, "sqrt(2)");
                  t.expect_that(z(3).enclosure(5), [&](const auto& value) {
                      return root(2).enclosure(16385) == std::unexpected(MathError::overflow) && value.first == q(3);
                  }, "limits");
                  const RootSum huge = RootSum::from_rational(BigRational::from_bigint(BigInt::from_i64(10).pow(400)));
                  t.expect_that(huge.reciprocal(), [&](const auto& value) {
                      return huge.approximate() == std::unexpected(MathError::overflow) && value.approximate() == 0.0;
                  }, "range");
              })
        .run();
}
