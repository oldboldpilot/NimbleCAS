// Tests for nimblecas.ratpoly: exact rationals and Q[x] (division, gcd).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::Rational;
using nimblecas::RationalPoly;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// Build a RationalPoly from integer coefficients (low degree first).
[[nodiscard]] auto ipoly(std::vector<std::int64_t> c) -> RationalPoly {
    return RationalPoly::from_integers(c);
}

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.ratpoly")
        .test("rational_canonicalisation",
              [](TestContext& t) {
                  t.expect(rat(2, 4) == rat(1, 2), "2/4 reduces to 1/2");
                  t.expect(rat(-1, -2) == rat(1, 2), "-1/-2 reduces to 1/2");
                  t.expect(rat(3, -6) == rat(-1, 2), "sign moves to the numerator");
                  t.expect(rat(0, 5) == Rational{}, "0/5 is the zero rational");
                  t.expect(Rational::from_int(7).is_integer(), "7 is integral");
                  t.expect(!Rational::make(1, 0).has_value(), "1/0 is division_by_zero");
              })
        .test("rational_arithmetic",
              [](TestContext& t) {
                  // 1/2 + 1/3 = 5/6
                  t.expect(rat(1, 2).add(rat(1, 3)) == rat(5, 6), "1/2 + 1/3 = 5/6");
                  // 1/2 - 1/3 = 1/6
                  t.expect(rat(1, 2).subtract(rat(1, 3)) == rat(1, 6), "1/2 - 1/3 = 1/6");
                  // 2/3 * 3/4 = 1/2
                  t.expect(rat(2, 3).multiply(rat(3, 4)) == rat(1, 2), "2/3 * 3/4 = 1/2");
                  // (2/3) / (4/9) = 3/2
                  t.expect(rat(2, 3).divide(rat(4, 9)) == rat(3, 2), "(2/3)/(4/9) = 3/2");
                  t.expect(!rat(1, 2).divide(Rational{}).has_value(), "divide by zero fails");
                  // Results that fit do not overflow on the way.
                  const Rational tiny = rat(1, 1'307'674'368'000);  // 1 / 15!
                  t.expect_that(tiny.subtract(tiny), [&](const auto& value) { return value.is_zero(); }, "1/15! - 1/15! = 0");
                  t.expect(tiny.add(tiny) == rat(1, 653'837'184'000), "1/15! + 1/15! = 2/15!");
                  t.expect(tiny.multiply(Rational::from_int(1'307'674'368'000)) == rat(1, 1), "15! / 15! = 1");
                  t.expect(tiny.divide(tiny) == rat(1, 1), "(1/15!) / (1/15!) = 1");
                  // overflow is reported, not wrapped
                  const std::int64_t big = std::numeric_limits<std::int64_t>::max();
                  t.expect_that(Rational::make(big, 1), [&](const auto& value) {
                      return value.multiply(Rational::from_int(2)) == std::unexpected(MathError::overflow);
                  }, "int64 overflow in multiply is reported");
              })
        .test("division_with_remainder",
              [](TestContext& t) {
                  // (x^2 - 1) / (x - 1) = x + 1, remainder 0
                  t.with(ipoly({-1, 0, 1}).divide(ipoly({-1, 1})), "divide gives a value", [&](const auto& dm) {
                      t.expect(dm.quotient.is_equal(ipoly({1, 1})), "quotient is x + 1");
                      t.expect(dm.remainder.is_zero(), "remainder is 0");
                  });

                  // (x^2 + 1) / (2x) : non-integer coefficients appear in the quotient.
                  // x^2 + 1 = (1/2 x)(2x) + 1  =>  quotient 1/2 x, remainder 1
                  t.with(ipoly({1, 0, 1}).divide(ipoly({0, 2})), "divide gives a value", [&](const auto& dm2) {
                      t.expect(dm2.quotient.is_equal(
                                   RationalPoly::from_coeffs({Rational{}, rat(1, 2)})),
                               "quotient is (1/2) x");
                      t.expect(dm2.remainder.is_equal(ipoly({1})), "remainder is 1");
                  });

                  // reconstruction a == q*b + r for a non-trivial pair
                  auto a = ipoly({-4, 0, -2, 1});  // x^3 - 2x^2 - 4
                  auto b = ipoly({-3, 1});         // x - 3
                  t.with(a.divide(b), "divide gives a value", [&](const auto& d) {
                      t.with(d.quotient.multiply(b), "multiply gives a value", [&](const auto& qb) {
                          t.with(qb.add(d.remainder), "add gives a value", [&](const auto& recon) {
                              t.expect(recon.is_equal(a), "a == q*b + r");
                          });
                      });
                      t.expect(d.remainder.degree() < b.degree(), "deg(r) < deg(b)");
                  });
              })
        .test("gcd_is_monic",
              [](TestContext& t) {
                  // gcd(x^2 - 1, x - 1) = x - 1 (already monic)
                  t.with(ipoly({-1, 0, 1}).gcd(ipoly({-1, 1})), "gcd gives a value", [&](const auto& g) {
                      t.expect(g.is_equal(ipoly({-1, 1})), "gcd(x^2-1, x-1) = x - 1");
                  });

                  // gcd(2x^2 - 2, 2x - 2) = x - 1 (monic normalisation divides out the 2)
                  t.with(ipoly({-2, 0, 2}).gcd(ipoly({-2, 2})), "gcd gives a value", [&](const auto& g2) {
                      t.expect(g2.is_equal(ipoly({-1, 1})), "gcd is normalised to monic x - 1");
                  });

                  // coprime -> gcd is the constant 1
                  t.with(ipoly({1, 1}).gcd(ipoly({-1, 1})), "gcd gives a value", [&](const auto& g3) {  // gcd(x+1, x-1)
                      t.expect(g3.is_equal(ipoly({1})), "gcd(x+1, x-1) = 1");
                  });

                  // gcd with zero returns the monic other operand
                  t.with(RationalPoly{}.gcd(ipoly({-2, 0, 2})), "gcd gives a value", [&](const auto& g4) {  // gcd(0, 2x^2-2)
                      t.expect(g4.is_equal(ipoly({-1, 0, 1})), "gcd(0, 2x^2-2) = x^2 - 1 (monic)");
                  });
              })
        .test("derivative_and_conversions",
              [](TestContext& t) {
                  // d/dx (x^3 + 2x + 1) = 3x^2 + 2
                  t.with(ipoly({1, 2, 0, 1}).derivative(), "derivative gives a value", [&](const auto& d) {
                      t.expect(d.is_equal(ipoly({2, 0, 3})), "derivative is 3x^2 + 2");
                  });

                  // round-trip Z[x] -> Q[x] -> Z[x]
                  const std::vector<std::int64_t> p{3, -5, 7};
                  t.with(RationalPoly::from_integers(p).to_integers(), "to_integers gives a value", [&](const auto& back) {
                      t.expect(back == p, "integer polynomial round-trips");
                  });
                  t.expect(RationalPoly::from_integers(std::vector<std::int64_t>{0, 4, 0, 0}).is_equal(RationalPoly::from_coeffs({rat(0, 1), rat(4, 1)})),
                           "zeros at the end are dropped");
                  t.expect(RationalPoly::from_integers({}).is_zero(), "no coefficients give 0");

                  // a genuinely fractional polynomial cannot convert back to Z[x]
                  const auto frac = RationalPoly::from_coeffs({rat(1, 2)});
                  t.expect(frac.to_integers() == std::unexpected(MathError::domain_error),
                           "1/2 is not an integer polynomial");
              })
        .run();
}
