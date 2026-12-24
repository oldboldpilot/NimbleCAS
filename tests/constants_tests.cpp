// Tests for nimblecas.constants: arbitrary-precision classical constants.
// @author Olumuyiwa Oluwasanmi
//
// The constants are transcendental / irrational: there is no exact rational answer, only a
// BigFloat rounded to the requested precision. These tests therefore assert the LEADING
// decimal digits against the well-known reference values (35 fractional digits, well below
// the 256-bit working precision so the compared digits are exact), check that raising the
// precision keeps those digits stable, verify a couple of defining identities, and confirm
// the prec <= 0 domain_error path.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.constants;
import nimblecas.testing;

using nimblecas::BigFloat;
using nimblecas::MathError;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

// The first 35 fractional digits printed via to_string(45), i.e. "X." + 35 digits. Printing
// 45 digits at 256 bits keeps the first 35 exact (far from the final printed-rounding place).
[[nodiscard]] auto lead(const BigFloat& x) -> std::string { return x.to_string(45).substr(0, 37); }

}  // namespace

auto main() -> int {
    constexpr std::int64_t p = 256;
    return TestSuite("nimblecas.constants")
        .test("pi_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::pi(p), "pi gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "3.14159265358979323846264338327950288",
                               "pi matches its first 35 fractional digits");
                  });
              })
        .test("e_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::e(p), "e gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "2.71828182845904523536028747135266249",
                               "e matches its first 35 fractional digits");
                  });
              })
        .test("euler_mascheroni_matches_reference_digits",
              [](TestContext& t) {
                  // The correctness-critical one: verify Brent-McMillan against the known
                  // gamma = 0.5772156649015328606065120900824024310...
                  t.with(nimblecas::euler_mascheroni(p), "euler_mascheroni gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "0.57721566490153286060651209008240243",
                               "gamma matches its first 35 fractional digits");
                  });
              })
        .test("ln2_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::ln2(p), "ln2 gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "0.69314718055994530941723212145817656",
                               "ln2 matches its first 35 fractional digits");
                  });
              })
        .test("ln10_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::ln10(p), "ln10 gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "2.30258509299404568401799145468436420",
                               "ln10 matches its first 35 fractional digits");
                  });
              })
        .test("sqrt2_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::sqrt2(p), "sqrt2 gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "1.41421356237309504880168872420969807",
                               "sqrt2 matches its first 35 fractional digits");
                  });
              })
        .test("golden_ratio_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::golden_ratio(p), "golden_ratio gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "1.61803398874989484820458683436563811",
                               "golden ratio matches its first 35 fractional digits");
                  });
              })
        .test("catalan_matches_reference_digits",
              [](TestContext& t) {
                  t.with(nimblecas::catalan_constant(p), "catalan_constant gives a value", [&](const auto& v) {
                      t.expect(lead(v) == "0.91596559417721901505460351493238411",
                               "Catalan's constant matches its first 35 fractional digits");
                  });
              })
        .test("increasing_precision_keeps_leading_digits_stable",
              [](TestContext& t) {
                  // The first 30 fractional digits must not move as precision rises.
                  t.with(nimblecas::pi(128), "pi gives a value", [&](const auto& value) {
                      const auto pi128 = value.to_string(40).substr(0, 32);
                      t.with(nimblecas::pi(256), "pi gives a value", [&](const auto& value) {
                          const auto pi256 = value.to_string(40).substr(0, 32);
                          t.with(nimblecas::pi(512), "pi gives a value", [&](const auto& value) {
                              const auto pi512 = value.to_string(40).substr(0, 32);
                              t.expect(pi128 == pi256 && pi256 == pi512, "pi is stable across 128/256/512 bits");
                          });
                      });
                  });

                  t.with(nimblecas::euler_mascheroni(128), "euler_mascheroni gives a value", [&](const auto& value) {
                      const auto g128 = value.to_string(40).substr(0, 32);
                      t.with(nimblecas::euler_mascheroni(256), "euler_mascheroni gives a value", [&](const auto& value) {
                          const auto g256 = value.to_string(40).substr(0, 32);
                          t.expect(g128 == g256, "gamma is stable across 128/256 bits");
                      });
                  });

                  t.with(nimblecas::e(128), "e gives a value", [&](const auto& value) {
                      const auto e128 = value.to_string(40).substr(0, 32);
                      t.with(nimblecas::e(256), "e gives a value", [&](const auto& value) {
                          const auto e256 = value.to_string(40).substr(0, 32);
                          t.expect(e128 == e256, "e is stable across 128/256 bits");
                      });
                  });
              })
        .test("sqrt2_squared_rounds_back_to_two",
              [](TestContext& t) {
                  const std::int64_t prec = 256;
                  t.with(nimblecas::sqrt2(prec), "sqrt2 gives a value", [&](const auto& r) {
                      t.with(r.multiply(r, prec), "multiply gives a value", [&](const auto& sq) {
                          // Dropping a few low bits collapses the tiny sqrt round-off, so sqrt2^2 == 2.
                          t.with(BigFloat::from_i64(2, prec), "from_i64 gives a value", [&](const auto& two) {
                              t.expect_that(zip_results(sq.with_precision(prec - 8), two.with_precision(prec - 8)), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return first == second;
                              }, "sqrt2^2 rounds back to 2");
                          });
                      });
                  });
              })
        .test("golden_ratio_satisfies_phi_squared_equals_phi_plus_one",
              [](TestContext& t) {
                  const std::int64_t prec = 256;
                  t.with(nimblecas::golden_ratio(prec), "golden_ratio gives a value", [&](const auto& phi) {
                      t.with(zip_results(phi.multiply(phi, prec), BigFloat::from_i64(1, prec)), "multiply and from_i64 give values", [&](const auto& made) {
                          const auto& [phi_sq, one] = made;
                          t.with(phi.add(one, prec), "add gives a value", [&](const auto& phi_plus_one) {
                              // phi^2 = phi + 1 by definition of the golden ratio (drop low bits for the
                              // shared rounding slack).
                              t.expect_that(zip_results(phi_sq.with_precision(prec - 8), phi_plus_one.with_precision(prec - 8)), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return first == second;
                              }, "phi^2 == phi + 1");
                          });
                      });
                  });
              })
        .test("pi_over_four_equals_arctan_identity_bounds",
              [](TestContext& t) {
                  // Coarse sanity: 3.14159 < pi < 3.14160 at low precision.
                  t.with(nimblecas::pi(64), "pi gives a value", [&](const auto& pi64) {
                      t.expect_that(BigFloat::from_string("3.14159", 64), [&](const auto& value) { return pi64 > value; }, "pi > 3.14159");
                      t.expect_that(BigFloat::from_string("3.14160", 64), [&](const auto& value) { return pi64 < value; }, "pi < 3.14160");
                  });
                  // ln10 = ln2 + ln5 sanity via ln10 > 3*ln2 (since ln10 = 3ln2 + ln(5/4)).
                  t.with(zip_results(nimblecas::ln2(128), nimblecas::ln10(128)), "ln2 and ln10 give values", [&](const auto& made) {
                      const auto& [l2, l10] = made;
                      t.with(BigFloat::from_i64(3, 128).and_then([&](const auto& value) { return l2.multiply(value, 128); }), "from_i64 gives a value", [&](const auto& three_l2) {
                          t.expect(l10 > three_l2, "ln10 > 3*ln2");
                      });
                  });
              })
        .test("non_positive_precision_is_domain_error",
              [](TestContext& t) {
                  t.expect(nimblecas::pi(0) == std::unexpected(MathError::domain_error),
                           "pi(0) -> domain_error");
                  t.expect(nimblecas::e(-5) == std::unexpected(MathError::domain_error),
                           "e(-5) -> domain_error");
                  t.expect(nimblecas::euler_mascheroni(0) == std::unexpected(MathError::domain_error),
                           "gamma(0) -> domain_error");
                  t.expect(nimblecas::catalan_constant(-1) == std::unexpected(MathError::domain_error),
                           "catalan_constant(-1) -> domain_error");
                  t.expect(nimblecas::ln2(0) == std::unexpected(MathError::domain_error),
                           "ln2(0) -> domain_error");
                  t.expect(nimblecas::sqrt2(0) == std::unexpected(MathError::domain_error),
                           "sqrt2(0) -> domain_error");
                  t.expect(nimblecas::golden_ratio(0) == std::unexpected(MathError::domain_error),
                           "golden_ratio(0) -> domain_error");
                  t.expect(nimblecas::ln10(0) == std::unexpected(MathError::domain_error),
                           "ln10(0) -> domain_error");
              })
        .run();
}
