// Tests for nimblecas.mvpoly: sparse multivariate polynomials and exact multivariate GCD.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.testing;

using nimblecas::BigRational;
using nimblecas::MathError;
using nimblecas::MvPoly;
using nimblecas::divides;
using nimblecas::exact_divide;
using nimblecas::mvgcd;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.mvpoly")
        .test("checked_forms_refuse_a_huge_power",
              [](TestContext& c) {
                  const auto x = MvPoly::variable("x");
                  const auto y = MvPoly::variable("y");
                  const auto huge = std::numeric_limits<std::size_t>::max();
                  const auto refused = nimblecas::checked_pow(x + y, huge);
                  c.expect(!refused, "too many terms");
                  c.expect(!nimblecas::checked_pow(
                               MvPoly::constant(nimblecas::BigRational::from_int(3)), huge),
                           "too many bits");
                  const auto one_term = nimblecas::checked_pow(x, huge);
                  c.expect(one_term && *one_term == MvPoly::variable("x", huge), "a monomial");
                  const auto square = nimblecas::checked_multiply(x + y, x + y);
                  c.expect(square && *square == (x + y).pow(2), "(x+y)^2");
              })
        .test("monomials_given_in_any_form_are_made_canonical",
              [](TestContext& t) {
                  // y^0 x y x is x^2 y; found by fuzzing from_terms.
                  const nimblecas::Monomial raw{.powers = {{"y", 0}, {"x", 1}, {"y", 1}, {"x", 1}}};
                  const auto p = MvPoly::from_terms(
                      {nimblecas::MvTerm{raw, nimblecas::BigRational::from_int(1)}});
                  t.expect(p == MvPoly::variable("x", 2) * MvPoly::variable("y"), "x^2 y");
              })
        .test("huge_exponents_are_refused_not_wrapped",
              [](TestContext& t) {
                  constexpr std::size_t top = std::numeric_limits<std::size_t>::max();
                  const auto p = MvPoly::variable("x", top) * MvPoly::variable("x", 2);
                  t.expect(p.total_degree() == top, "saturates");
                  const auto g = nimblecas::mvgcd(p, MvPoly::variable("x"));
                  t.expect(g == nimblecas::Result<MvPoly>{MvPoly::variable("x")}, "a monomial has no degree that is too high for mvgcd");
                  const auto x = MvPoly::variable("x");
                  const auto y = MvPoly::variable("y");
                  const auto one = MvPoly::one();
                  t.expect(nimblecas::mvgcd((x + y).pow(129), x + y + one) == nimblecas::Result<MvPoly>{one}, "mvgcd of a high degree");
                  // 60 variables, and fractions.
                  MvPoly many = MvPoly::constant(nimblecas::BigRational::make(nimblecas::BigInt::from_i64(3), nimblecas::BigInt::from_i64(7)).value_or(nimblecas::BigRational{}));
                  for (int k = 0; k < 60; ++k) {
                      many = many + MvPoly::variable(std::format("v{}", k), static_cast<std::size_t>(1 + k * k));
                  }
                  t.expect(nimblecas::exact_divide(many * many, many) == nimblecas::Result<MvPoly>{many} && (many * many).terms().size() == 61 * 62 / 2, "60 variables");
                  t.expect(nimblecas::exact_divide(many * many + one, many) == std::unexpected(nimblecas::MathError::domain_error), "and 1 more");
                  const MvPoly far = MvPoly::variable("x", std::size_t{1} << 40U) + y;
                  t.expect((far * far).terms().size() == 3 && nimblecas::exact_divide(far * far, far) == std::unexpected(nimblecas::MathError::not_implemented), "exponents that fit no field");
                  // gcd(x^300 - 1, x^200 - 1) = x^100 - 1, and with x^5 y^2 and x^3 y^4 in front.
                  const auto less = [&](std::size_t k) { return MvPoly::variable("x", k) - one; };
                  t.expect(nimblecas::mvgcd(less(300), less(200)) == nimblecas::Result<MvPoly>{less(100)}, "powers of x^100");
                  t.expect(nimblecas::mvgcd(x.pow(5) * y.pow(2) * less(301), x.pow(3) * y.pow(4) * less(203)) == nimblecas::Result<MvPoly>{x.pow(3) * y.pow(2) * less(7)}, "x^3 y^2 (x^7 - 1)");
                  // Four variables with cofactors of 200 terms each: the remainder sequence needs more than its limit of steps.
                  const auto z = MvPoly::variable("z");
                  const auto w = MvPoly::variable("w");
                  const MvPoly known = x.pow(6) + y * z + w.pow(3) * x + y.pow(2) + one;
                  t.expect(nimblecas::mvgcd(known * (x + y + z + w + one).pow(5), known * (x * y - z + w.pow(2) + x + one).pow(4)) == nimblecas::Result<MvPoly>{known.monic()}, "four variables");
                  t.expect(nimblecas::mvgcd((x + y).pow(90) * (x - z), (x + y).pow(70) * (x + z)) == nimblecas::Result<MvPoly>{(x + y).pow(70)}, "homogeneous polynomials");
                  const MvPoly two = one + one;
                  t.expect(nimblecas::mvgcd((x + y) * (x + two * y), (x + y) * (x + two)) == nimblecas::Result<MvPoly>{x + y}, "one homogeneous polynomial of the two");
                  // Seven variables of degree 6: the numbers of the heuristic gcd would have a million bits.
                  const auto R = MvPoly::variable("R");
                  const auto s = MvPoly::variable("s");
                  const auto u = MvPoly::variable("u");
                  const MvPoly q = (x.pow(2) + y.pow(2) + z.pow(2)) * (s.pow(2) + u.pow(2) + w.pow(2)) - R.pow(2) * (x * s + y * u + z * w) + R.pow(4);
                  t.expect(nimblecas::mvgcd(q.pow(3) * (x + s * R + one), q.pow(2) * (x * y - s * u + R)) == nimblecas::Result<MvPoly>{q.pow(2).monic()}, "seven variables");
                  t.expect(nimblecas::mvgcd((R * x + s).pow(2) * (R * y + x * z + u), (R * x + s) * (s * y - x * z + u + w * R)) == nimblecas::Result<MvPoly>{(R * x + s).monic()}, "a leading coefficient that is no number");
                  const auto v = p.evaluate({{"x", nimblecas::BigRational::from_int(2)}});
                  t.expect(!v && v == std::unexpected(nimblecas::MathError::not_implemented), "evaluate");
              })
        .test("ring_arithmetic_evaluation_and_partials",
              [](TestContext& t) {
                  auto x = MvPoly::variable("x");
                  auto y = MvPoly::variable("y");
                  auto z = MvPoly::variable("z");

                  // (x + y)^2 - (x^2 + 2xy + y^2) == 0
                  auto lhs = (x + y).pow(2);
                  auto rhs = (x * x) + (x * y).scalar_mul(BigRational::from_int(2)) + (y * y);
                  t.expect(lhs == rhs, "(x+y)^2 == x^2 + 2xy + y^2");

                  // Evaluate at x=2, y=3, z=5: (x*y + z)^2 = 11^2 = 121
                  auto p = (x * y + z).pow(2);
                  auto val = p.evaluate({
                      {"x", BigRational::from_int(2)},
                      {"y", BigRational::from_int(3)},
                      {"z", BigRational::from_int(5)},
                  });
                  t.expect(val.has_value() && *val == BigRational::from_int(121),
                           "(2*3 + 5)^2 == 121");

                  // Partial derivative d/dx (x^2 * y + 3*x*z + y^4) = 2*x*y + 3*z
                  auto q = (x.pow(2) * y) + (x * z).scalar_mul(BigRational::from_int(3)) + y.pow(4);
                  auto dq_dx = q.partial_derivative("x");
                  auto expected_dq = (x * y).scalar_mul(BigRational::from_int(2)) +
                                     z.scalar_mul(BigRational::from_int(3));
                  t.expect(dq_dx == expected_dq, "partial_derivative wrt x exact");
              })
        .test("exact_multivariate_division",
              [](TestContext& t) {
                  auto x = MvPoly::variable("x");
                  auto y = MvPoly::variable("y");
                  auto z = MvPoly::variable("z");

                  auto f = (x + y + z) * (x - y + MvPoly::one());
                  auto q = exact_divide(f, x + y + z);
                  t.expect(q.has_value() && *q == (x - y + MvPoly::one()),
                           "exact_divide recovers cofactor");

                  auto bad = exact_divide(f + MvPoly::one(), x + y + z);
                  t.expect(!bad.has_value() && bad == std::unexpected(MathError::domain_error),
                           "non-divisible returns domain_error");

                  auto div0 = exact_divide(f, MvPoly::zero());
                  t.expect(!div0.has_value() && div0 == std::unexpected(MathError::division_by_zero),
                           "divide by zero returns division_by_zero");
              })
        .test("multivariate_gcd_2_and_3_variables",
              [](TestContext& t) {
                  auto x = MvPoly::variable("x");
                  auto y = MvPoly::variable("y");
                  auto z = MvPoly::variable("z");

                  // Common factor g = x^2 - y^2 = (x-y)(x+y)
                  auto g_true = (x * x) - (y * y);
                  auto a = g_true * (x + MvPoly::constant(BigRational::from_int(2)));
                  auto b = g_true * (y - MvPoly::constant(BigRational::from_int(3)));
                  auto g = mvgcd(a, b);
                  t.expect(g.has_value() && *g == g_true.monic(),
                           "2-var mvgcd recovers x^2 - y^2");

                  // 3-variable non-trivial GCD: g = x*y + z + 1
                  auto g3_true = (x * y) + z + MvPoly::one();
                  auto p3 = g3_true * (x.pow(2) + y - z);
                  auto q3 = g3_true * (y.pow(2) + x * z + MvPoly::constant(BigRational::from_int(5)));
                  auto g3 = mvgcd(p3, q3);
                  t.expect(g3.has_value() && *g3 == g3_true.monic(),
                           "3-var mvgcd recovers xy + z + 1");
                  if (g3) {
                      t.expect(divides(p3, *g3) && divides(q3, *g3),
                               "3-var gcd divides both inputs");
                  }

                  // Coprime polynomials in disjoint variables -> GCD == 1
                  auto cop = mvgcd(x + MvPoly::one(), y + MvPoly::one());
                  t.expect(cop.has_value() && *cop == MvPoly::one(),
                           "coprime variables -> gcd == 1");
              })
        .run();
}
