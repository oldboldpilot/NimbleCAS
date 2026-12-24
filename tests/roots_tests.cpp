// Tests for nimblecas.roots: rational roots via the rational root theorem.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.roots;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::Polynomial;
using nimblecas::Rational;
using nimblecas::RationalPoly;
using nimblecas::rational_roots;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// Build a RationalPoly from integer coefficients (low degree first).
[[nodiscard]] auto ipoly(std::vector<std::int64_t> c) -> RationalPoly {
    return RationalPoly::from_polynomial(Polynomial{std::move(c)});
}

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

// Order of the returned roots is unspecified, so search for an expected pair.
[[nodiscard]] auto has_root(const std::vector<std::pair<Rational, std::int64_t>>& roots,
                            const Rational& r, std::int64_t mult) -> bool {
    return std::ranges::any_of(roots, [&](const auto& e) {
        return e.first == r && e.second == mult;
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.roots")
        .test("a_sturm_chain_of_degree_45_is_quick",
              [](TestContext& t) {
                  // x^45 - x = x (x^44 - 1): the real roots are -1, 0 and 1.
                  std::vector<nimblecas::Rational> c(46);
                  c.at(1) = nimblecas::Rational::from_int(-1);
                  c.at(45) = nimblecas::Rational::from_int(1);
                  const auto p = nimblecas::BigRationalPoly::from_ratpoly(RationalPoly::from_coeffs(c));
                  const auto intervals = nimblecas::isolate_real_roots(p);
                  t.expect(intervals.has_value() && intervals->size() == 3, "three real roots");
                  const auto exact = nimblecas::rational_roots(RationalPoly::from_coeffs(c));
                  t.expect(exact.has_value() && exact->size() == 3, "three rational roots");
              })
        .test("three_simple_roots",
              [](TestContext& t) {
                  // (x-1)(x-2)(x+3) = x^3 - 7x + 6
                  t.with(rational_roots(ipoly({6, -7, 0, 1})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 3, "three distinct roots");
                      t.expect(has_root(roots, Rational::from_int(1), 1), "root 1 (mult 1)");
                      t.expect(has_root(roots, Rational::from_int(2), 1), "root 2 (mult 1)");
                      t.expect(has_root(roots, Rational::from_int(-3), 1), "root -3 (mult 1)");
                  });
              })
        .test("repeated_root_multiplicity",
              [](TestContext& t) {
                  // (x-1)^2 (x+2) = x^3 - 3x + 2  (coeffs low degree first: 2, -3, 0, 1)
                  t.with(rational_roots(ipoly({2, -3, 0, 1})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 2, "two distinct roots");
                      t.expect(has_root(roots, Rational::from_int(1), 2), "root 1 has multiplicity 2");
                      t.expect(has_root(roots, Rational::from_int(-2), 1), "root -2 (mult 1)");
                  });
              })
        .test("irrational_has_no_rational_roots",
              [](TestContext& t) {
                  // x^2 + 1: complex roots, none rational
                  t.with(rational_roots(ipoly({1, 0, 1})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.empty(), "x^2 + 1 has no rational roots");
                  });
              })
        .test("common_factor_cleared",
              [](TestContext& t) {
                  // 2x^2 - 2 = 2(x-1)(x+1)
                  t.with(rational_roots(ipoly({-2, 0, 2})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 2, "two roots after clearing the factor 2");
                      t.expect(has_root(roots, Rational::from_int(1), 1), "root 1 (mult 1)");
                      t.expect(has_root(roots, Rational::from_int(-1), 1), "root -1 (mult 1)");
                  });
              })
        .test("fractional_root",
              [](TestContext& t) {
                  // 2x - 1: root 1/2
                  t.with(rational_roots(ipoly({-1, 2})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 1, "one root");
                      t.expect(has_root(roots, rat(1, 2), 1), "root 1/2 (mult 1)");
                  });
              })
        .test("zero_root_with_multiplicity",
              [](TestContext& t) {
                  // x^2 (x - 1): roots 0 (mult 2) and 1
                  t.with(rational_roots(ipoly({0, 0, -1, 1})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 2, "two distinct roots");
                      t.expect(has_root(roots, Rational{}, 2), "root 0 has multiplicity 2");
                      t.expect(has_root(roots, Rational::from_int(1), 1), "root 1 (mult 1)");
                  });
              })
        .test("degenerate_inputs",
              [](TestContext& t) {
                  // zero polynomial: every value is a root -> domain_error
                  t.expect(rational_roots(RationalPoly{}) == std::unexpected(MathError::domain_error),
                           "zero polynomial is a domain error");
                  // nonzero constant: no roots
                  t.with(rational_roots(ipoly({5})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.empty(), "nonzero constant has no roots");
                  });
              })
        .test("sturm_isolates_sqrt2_and_refines",
              [&](TestContext& t) {
                  using nimblecas::BigRational;
                  using nimblecas::BigRationalPoly;
                  const auto bq = [](std::int64_t v) { return BigRational::from_int(v); };
                  // x^2 - 2: two irrational roots, isolated and ordered.
                  const auto p = BigRationalPoly::from_ratpoly(ipoly({-2, 0, 1}));
                  auto iv = nimblecas::isolate_real_roots(p);
                  t.expect(iv.has_value() && iv->size() == 2, "x^2 - 2 has two real roots");
                  if (!iv || iv->size() != 2) {
                      return;
                  }
                  t.expect((*iv)[0].hi <= (*iv)[1].lo, "intervals are increasing and disjoint");
                  t.with(BigRational::make(nimblecas::BigInt::from_i64(1),
                                                     nimblecas::BigInt::from_i64(1000000)), "make gives a value", [&](const auto& value) {
                      auto fine = nimblecas::refine_root(
                          p, (*iv)[1], value);
                      t.expect(fine.has_value(), "refinement succeeds");
                      if (fine) {
                          // 1.414213 < sqrt 2 <= 1.414214 must be consistent with the interval.
                          t.expect(fine->lo.to_double() < 1.4142136 && fine->hi.to_double() > 1.4142135,
                                   "refined interval brackets sqrt 2");
                          // Exactness: lo^2 < 2 <= hi^2.
                          t.expect(fine->lo.multiply(fine->lo) < bq(2) &&
                                       !(fine->hi.multiply(fine->hi) < bq(2)),
                                   "lo^2 < 2 <= hi^2 exactly");
                      }
                  });
                  // Multiplicity is ignored (distinct roots): (x-1)^2 (x+3) has 2 roots.
                  const auto sq = BigRationalPoly::from_ratpoly(ipoly({3, -5, 1, 1}));
                  auto c = nimblecas::count_real_roots(sq, bq(-10), bq(10));
                  t.expect(c.has_value() && *c == 2, "distinct real roots counted once");
                  // A rational root on a bisection point collapses to an exact point.
                  auto r1 = nimblecas::isolate_real_roots(sq);
                  t.expect(r1.has_value() && r1->size() == 2, "(x-1)^2(x+3) isolates 2 roots");
                  // x^2 + 1: none.
                  auto none = nimblecas::isolate_real_roots(
                      BigRationalPoly::from_ratpoly(ipoly({1, 0, 1})));
                  t.expect(none.has_value() && none->empty(), "x^2 + 1 has no real roots");
                  // Degenerate inputs are domain errors.
                  t.expect(nimblecas::sturm_sequence(BigRationalPoly::from_ratpoly(ipoly({5})))
                                    == std::unexpected(MathError::domain_error),
                           "a constant has no Sturm sequence");
                  t.expect(nimblecas::count_real_roots(p, bq(1), bq(1)) ==
                               std::unexpected(MathError::domain_error),
                           "an empty interval is a domain error");
              })
        // Shrunk from the fuzz test: the divisor search never ended on a coefficient of 2^63,
        // and Horner overflowed although the value fits.
        .test("large_coefficients_neither_hang_nor_overflow",
              [](TestContext& t) {
                  constexpr auto low = std::numeric_limits<std::int64_t>::min();
                  const auto p = RationalPoly::from_coeffs(
                      {Rational::from_int(-12), Rational::from_int(-12), Rational::from_int(-8),
                       Rational::from_int(low), rat(-5, 2), Rational::from_int(-3037000500),
                       rat(2, 3)});
                  t.expect(rational_roots(p).has_value(), "63-bit coefficients are searched");
                  // (x - M)(x - 1) with M = 2^62: roots 1 and M.
                  constexpr std::int64_t m = std::int64_t{1} << 62;
                  t.with(rational_roots(ipoly({m, -m - 1, 1})), "rational_roots gives a value", [&](const auto& roots) {
                      t.expect(roots.size() == 2 && has_root(roots, Rational::from_int(m), 1) &&
                                   has_root(roots, Rational::from_int(1), 1),
                               "a root of 2^62");
                  });
                  // At x = M the intermediate x^2 overflows and the value is 0.
                  t.expect(nimblecas::evaluate(ipoly({m, -m - 1, 1}), Rational::from_int(m))
                                    == Rational{},
                           "value 0 through a large intermediate");
              })
        .run();
}
