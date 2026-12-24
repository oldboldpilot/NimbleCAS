// Feature/integration tests: the WIDE-ARITHMETIC TOWER end to end (int128, bigint,
// bigrational, bigfloat, doubledouble, bigcombinatorics, bigpowerseries, bigmatrix,
// bigeigen, constants, numbertheory).
// @author Olumuyiwa Oluwasanmi
//
// These are cross-module *feature* tests, not per-module unit tests: each case wires two or
// more tiers of the exact-arithmetic tower together and asserts a concrete value or an exact
// mathematical identity. Where a result is an exact element of Z or Q the assertions use
// bit-for-bit equality (BigInt / BigRational / Rational128 are canonical, so == is a value
// compare). Only the transcendental / floating tiers (BigFloat, constants, DoubleDouble) use
// a stated digit tolerance, because those are honestly rounded, not exact.
//
// The spine of the suite is TIER CONSISTENCY: a computation that overflows the int64
// Rational is exact in Rational128; one that overflows Rational128 is exact in BigRational;
// and the same mathematical value agrees across every tier that can represent it.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.int128;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigfloat;
import nimblecas.doubledouble;
import nimblecas.bigcombinatorics;
import nimblecas.bigpowerseries;
import nimblecas.bigmatrix;
import nimblecas.bigeigen;
import nimblecas.constants;
import nimblecas.numbertheory;
import nimblecas.testing;

using nimblecas::BigFloat;
using nimblecas::BigInt;
using nimblecas::BigMatrix;
using nimblecas::BigPowerSeries;
using nimblecas::BigRational;
using nimblecas::DoubleDouble;
using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::Rational;
using nimblecas::Rational128;

// bigcombinatorics (BigInt-valued integer sequences).
using nimblecas::bell;
using nimblecas::binomial;
using nimblecas::double_factorial;
using nimblecas::factorial;
using nimblecas::falling_factorial;
using nimblecas::fibonacci;
using nimblecas::lucas;
using nimblecas::multinomial;
using nimblecas::rising_factorial;
using nimblecas::stirling_first_unsigned;
using nimblecas::stirling_second;

// bigeigen (over BigMatrix).
using nimblecas::characteristic_polynomial;
using nimblecas::determinant;
using nimblecas::inverse;
using nimblecas::rational_eigenvalues;

// bigfloat batched reductions.
using nimblecas::bigfloat_dot;
using nimblecas::bigfloat_sum;

// doubledouble EFTs / reductions.
using nimblecas::dd_dot;
using nimblecas::dd_dot_scalar;
using nimblecas::dd_sum;
using nimblecas::dd_sum_scalar;
using nimblecas::two_sum;

// int128 free functions.
using nimblecas::int128_from_i64;
using nimblecas::int128_from_string;
using nimblecas::int128_to_string;

// constants (transcendental / irrational, correctly-rounded BigFloat).
using nimblecas::e;
using nimblecas::euler_mascheroni;
using nimblecas::golden_ratio;
using nimblecas::ln10;
using nimblecas::ln2;
using nimblecas::pi;
using nimblecas::sqrt2;

// numbertheory.
using nimblecas::crt;
using nimblecas::extended_gcd;
using nimblecas::is_probable_prime;
using nimblecas::jacobi_symbol;
using nimblecas::mod_inverse;
using nimblecas::next_prime;

using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::Result;
using nimblecas::unpacked;
using nimblecas::zip_results;

namespace {

// --- BigInt / BigRational builders -----------------------------------------

[[nodiscard]] auto bi(std::string_view s) -> BigInt { return BigInt::from_string(s).value_or(BigInt::from_i64(-987654321)); }
[[nodiscard]] auto biv(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
[[nodiscard]] auto bri(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
[[nodiscard]] auto brmake(std::int64_t n, std::int64_t d) -> BigRational {
    return BigRational::make(biv(n), biv(d)).value_or(BigRational::from_int(-987654321));
}

// --- BigFloat builder ------------------------------------------------------

[[nodiscard]] auto bf(std::int64_t v, std::int64_t prec) -> Result<BigFloat> {
    return BigFloat::from_i64(v, prec);
}

// --- int64 Matrix builder (mirrors tests/feature_linalg_tests.cpp) ---------

[[nodiscard]] auto mat(const std::vector<std::vector<std::int64_t>>& rows) -> Matrix {
    std::vector<std::vector<Rational>> r;
    r.reserve(rows.size());
    for (const auto& row : rows) {
        std::vector<Rational> rr;
        rr.reserve(row.size());
        for (const std::int64_t v : row) {
            rr.push_back(Rational::from_int(v));
        }
        r.push_back(std::move(rr));
    }
    return Matrix::from_rows(std::move(r)).value_or(Matrix::zero(0, 0));
}

// --- BigMatrix builder from integer rows -----------------------------------

[[nodiscard]] auto bmat(const std::vector<std::vector<std::int64_t>>& rows) -> BigMatrix {
    std::vector<std::vector<BigRational>> r;
    r.reserve(rows.size());
    for (const auto& row : rows) {
        std::vector<BigRational> rr;
        rr.reserve(row.size());
        for (const std::int64_t v : row) {
            rr.push_back(BigRational::from_int(v));
        }
        r.push_back(std::move(rr));
    }
    return BigMatrix::from_rows(std::move(r)).transform([&](const auto& value) -> BigMatrix { return value; }).value_or(BigMatrix{});
}

// Horner evaluation of a low-degree-first BigRational polynomial at x (all infallible).
[[nodiscard]] auto bpoly_eval(const std::vector<BigRational>& p, const BigRational& x)
    -> BigRational {
    BigRational acc;  // 0/1
    for (std::size_t i = p.size(); i-- > 0;) {
        acc = acc.multiply(x).add(p[i]);
    }
    return acc;
}

[[nodiscard]] auto close(double a, double b, double tol) -> bool {
    return std::fabs(a - b) < tol;
}

}  // namespace

auto main() -> int {
    return TestSuite("feature.arithmetic")
        // ===================================================================
        // TIER CONSISTENCY: int64 Rational -> Rational128 -> BigRational.
        // ===================================================================
        .test("int64_overflows_where_rational128_and_bigrational_are_exact",
              [](TestContext& t) {
                  const std::int64_t ten10 = 10000000000LL;  // 10^10 (fits int64)
                  const std::string p20 = biv(10).pow(20).to_string();

                  // 10^10 * 10^10 == 10^20 overflows the ~9.2e18 int64 Rational ceiling.
                  auto r64 = Rational::from_int(ten10).multiply(Rational::from_int(ten10));
                  t.expect(!r64.has_value(), "int64 Rational 10^20 overflows");
                  t.expect(r64 == std::unexpected(MathError::overflow), "and reports MathError::overflow");

                  // Rational128 represents 10^20 exactly (native __int128, ~1.7e38 ceiling).
                  t.with(Rational128::from_int(ten10).multiply(Rational128::from_int(ten10)), "Rational128 holds 10^20", [&](auto r128) {
                      t.expect(r128.to_string() == p20, "Rational128 value == 10^20");
                  });

                  // BigRational agrees on the same value (unbounded exact tier).
                  const auto rb = BigRational::from_int(ten10).multiply(BigRational::from_int(ten10));
                  t.expect(rb.is_integer() && rb.numerator().to_string() == p20,
                           "BigRational value == 10^20 (agrees with Rational128)");
              })
        .test("rational128_overflows_where_bigrational_stays_exact",
              [](TestContext& t) {
                  const std::int64_t ten10 = 10000000000LL;
                  const std::string p30 = biv(10).pow(30).to_string();
                  const std::string p40 = biv(10).pow(40).to_string();

                  const auto a = Rational128::from_int(ten10);
                  auto a2 = a.multiply(a);          // 10^20
                  t.with(a2, "Rational128 10^20 ok", [&](const auto& a2_value) {
                      auto a3 = a2_value.multiply(a);        // 10^30 (still < 2^127)
                      t.with(a3, "Rational128 10^30 ok", [&](const auto& a3_value) {
                          auto a4 = a3_value.multiply(a);        // 10^40 exceeds the 128-bit ceiling
                          t.expect(!a4.has_value() && a4 == std::unexpected(MathError::overflow),
                                   "Rational128 10^40 overflows -> MathError::overflow");

                          // BigRational carries 10^40 exactly.
                          t.with(BigRational::from_int(ten10).pow(4), "pow gives a value", [&](const auto& big4) {
                              t.expect(big4.numerator().to_string() == p40, "BigRational 10^40 exact");
                          });

                          // Cross-tier agreement at the largest commonly representable value, 10^30.
                          t.with(BigRational::from_int(ten10).pow(3), "pow gives a value", [&](const auto& big3) {
                              t.expect(a3_value.to_string() == p30 && big3.numerator().to_string() == p30,
                                       "Rational128 and BigRational agree at 10^30");
                          });
                      });
                  });
              })
        .test("int128_string_roundtrip_and_exact_rational128_fractions",
              [](TestContext& t) {
                  // 2^127 - 1 is the Int128 maximum; 2^127 is one past it.
                  t.with(int128_from_string("170141183460469231731687303715884105727"), "2^127-1 parses", [&](auto vmax) {
                      t.expect(int128_to_string(vmax) == "170141183460469231731687303715884105727",
                               "Int128 max round-trips through decimal");
                  });
                  t.expect(!int128_from_string("170141183460469231731687303715884105728").has_value(),
                           "2^127 overflows Int128");

                  // 1/3 + 1/6 == 1/2 exactly over Int128, reduced.
                  t.with(zip_results(Rational128::make(int128_from_i64(1), int128_from_i64(3)), Rational128::make(int128_from_i64(1), int128_from_i64(6)), Rational128::make(int128_from_i64(1), int128_from_i64(2))), "make gives a value", [&](const auto& made) {
                      const auto& [third, sixth, half] = made;
                      t.expect(third.add(sixth) == half, "1/3 + 1/6 == 1/2 over Int128");
                  });
              })
        // ===================================================================
        // BigInt: 100!, Fibonacci, gcd identities, Knuth-division round-trips.
        // ===================================================================
        .test("factorial_100_is_exact_and_matches_bigcombinatorics",
              [](TestContext& t) {
                  // 100! via a raw BigInt multiply loop, and via bigcombinatorics::factorial.
                  BigInt loop = biv(1);
                  for (std::int64_t i = 2; i <= 100; ++i) {
                      loop = loop.multiply(biv(i));
                  }
                  t.expect(loop == factorial(100),
                           "100! by BigInt loop == bigcombinatorics::factorial(100)");
                  const std::string s = loop.to_string();
                  // Known structure of 100!: 158 digits, leading 93326215443944152681, and
                  // exactly floor(100/5)+floor(100/25) = 24 trailing zeros.
                  t.expect(s.size() == 158, "100! has 158 digits");
                  t.expect(s.substr(0, 20) == "93326215443944152681", "100! leading 20 digits");
                  t.expect(s.substr(s.size() - 24) == std::string(24, '0'),
                           "100! ends in 24 zeros");
              })
        .test("fibonacci_fast_doubling_matches_naive_and_is_exact_beyond_int64",
              [](TestContext& t) {
                  // F(100) overflows int64 (F(93) already does); its exact value is known.
                  t.expect_that(fibonacci(100), [&](const auto& value) {
                      return value.to_string() == "354224848179261915075";
                  }, "F(100) == 354224848179261915075 (beyond int64)");

                  // Fast-doubling fibonacci(n) agrees with the naive additive recurrence.
                  bool all_match = true;
                  BigInt a = biv(0);
                  BigInt b = biv(1);
                  for (std::int64_t n = 0; n <= 100; ++n) {
                      t.with(fibonacci(n), "fibonacci gives a value", [&](const auto& value) {
                          if (!(value == a)) {
                              all_match = false;
                          }
                      });
                      BigInt next = a.add(b);
                      a = b;
                      b = next;
                  }
                  t.expect(all_match, "fast-doubling F(n) == naive recurrence for n in [0,100]");

                  // gcd(F_m, F_n) == F_gcd(m,n): gcd(F12, F18) == F6 == 8.
                  t.expect_that(zip_results(fibonacci(12), fibonacci(18), fibonacci(6)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return BigInt::gcd(first, second) == third;
                  }, "gcd(F12,F18) == F(gcd(12,18)) == F6");
                  t.expect(fibonacci(6) == biv(8), "F6 == 8");
              })
        .test("knuth_division_roundtrips_and_modpow_identities",
              [](TestContext& t) {
                  const BigInt a = bi("314159265358979323846264338327950288419716939937510");
                  const BigInt b = bi("2718281828459045235360287471352");

                  t.with(a.divmod(b), "divmod gives a value", [&](const auto& dm) {
                      t.expect(dm.first.multiply(b).add(dm.second) == a,
                               "a == (a/b)*b + a%b (positive dividend)");
                      t.expect(dm.second.sign() >= 0 && dm.second < b, "0 <= r < b for positive a");
                  });

                  // Negative dividend: remainder takes the DIVIDEND's sign, |r| < |b|.
                  const BigInt an = a.negate();
                  t.with(an.divmod(b), "divmod gives a value", [&](const auto& dmn) {
                      t.expect(dmn.first.multiply(b).add(dmn.second) == an,
                               "roundtrip holds for a negative dividend");
                      t.expect((dmn.second.is_zero() || dmn.second.is_negative()) &&
                                   dmn.second.abs() < b,
                               "remainder inherits the dividend's sign, |r| < |b|");
                  });

                  // modpow sanity: 2^10 mod 1000 == 24, and x mod 1 == 0.
                  t.expect(biv(2).modpow(biv(10), biv(1000)) == biv(24),
                           "2^10 mod 1000 == 24");
                  t.expect_that(biv(5).modpow(biv(3), biv(1)), [&](const auto& value) { return value.is_zero(); }, "x mod 1 == 0");
              })
        .test("fermat_little_theorem_via_modpow",
              [](TestContext& t) {
                  // a^(p-1) == 1 (mod p) for a prime p and a not divisible by p.
                  const BigInt p = bi("97");
                  for (const std::int64_t av : {2, 5, 10, 50}) {
                      t.expect(biv(av).modpow(p.subtract(biv(1)), p) == biv(1),
                               "Fermat: a^(p-1) == 1 mod 97");
                  }
                  // Same identity for a large prime discovered by next_prime.
                  t.with(next_prime(biv(1000000), 42), "next_prime gives a value", [&](const BigInt& pr) {
                      t.expect(is_probable_prime(pr, 42) == true, "next_prime(1000000) is prime");
                      t.expect(biv(7).modpow(pr.subtract(biv(1)), pr) == biv(1),
                               "Fermat holds for a >10^6 prime");
                  });
              })
        // ===================================================================
        // BigRational: exact harmonic / telescoping sums, canonical reduction.
        // ===================================================================
        .test("harmonic_and_telescoping_sums_are_exact_reduced_fractions",
              [](TestContext& t) {
                  // H_5 = 1 + 1/2 + 1/3 + 1/4 + 1/5 == 137/60.
                  BigRational h;  // 0/1
                  for (std::int64_t k = 1; k <= 5; ++k) {
                      h = h.add(brmake(1, k));
                  }
                  t.expect(h == brmake(137, 60), "H_5 == 137/60 exactly");
                  t.expect(h.denominator().sign() > 0, "denominator kept strictly positive");
                  t.expect(BigInt::gcd(h.numerator(), h.denominator()) == biv(1),
                           "fraction is gcd-reduced (lowest terms)");

                  // Telescoping: sum_{k=1}^{10} 1/(k(k+1)) == 1 - 1/11 == 10/11.
                  BigRational s;
                  for (std::int64_t k = 1; k <= 10; ++k) {
                      s = s.add(brmake(1, k * (k + 1)));
                  }
                  t.expect(s == brmake(10, 11), "telescoping sum == 10/11");
              })
        // ===================================================================
        // bigcombinatorics vs bigint: binomial identities and sequences.
        // ===================================================================
        .test("binomial_identities_against_factorials_and_powers",
              [](TestContext& t) {
                  // C(20,7) == 20!/(7! 13!) == 77520.
                  t.with(zip_results(binomial(20, 7), factorial(20)), "binomial and factorial give values", [&](const auto& made) {
                      const auto& [c207, num] = made;
                      t.with(zip_results(factorial(7), factorial(13)), "factorial gives a value", [&](const auto& made) {
                          const auto& [first, second] = made;
                          const BigInt den = first.multiply(second);
                          t.expect(c207 == num.divide(den), "C(20,7) == 20!/(7! 13!)");
                      });
                      t.expect(c207 == biv(77520), "C(20,7) == 77520");
                  });

                  // Pascal's rule: C(30,12) == C(29,11) + C(29,12).
                  t.expect_that(zip_results(binomial(30, 12), binomial(29, 11), binomial(29, 12)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first == second.add(third);
                  }, "Pascal's rule C(n,k)=C(n-1,k-1)+C(n-1,k)");

                  // Row sum: sum_{k=0}^{25} C(25,k) == 2^25.
                  BigInt rowsum = biv(0);
                  for (std::int64_t k = 0; k <= 25; ++k) {
                      t.with(binomial(25, k), "binomial gives a value", [&](const auto& value) {
                          rowsum = rowsum.add(value);
                      });
                  }
                  t.expect(rowsum == biv(2).pow(25), "sum_k C(25,k) == 2^25");

                  // Vandermonde: sum_j C(8,j) C(9,7-j) == C(17,7).
                  BigInt vsum = biv(0);
                  for (std::int64_t j = 0; j <= 7; ++j) {
                      t.with(zip_results(binomial(8, j), binomial(9, 7 - j)), "binomial gives a value", [&](const auto& made) {
                          const auto& [first, second] = made;
                          vsum = vsum.add(first.multiply(second));
                      });
                  }
                  t.expect(vsum == binomial(17, 7),
                           "Vandermonde sum_j C(8,j)C(9,7-j) == C(17,7)");

                  // Catalan number C_10 == C(20,10)/11 == 16796 (via binomial; see import note).
                  t.expect((binomial(20, 10) / biv(11)) == biv(16796),
                           "Catalan C_10 == C(20,10)/11 == 16796");
              })
        .test("integer_sequences_have_their_known_values",
              [](TestContext& t) {
                  // multinomial (2,3,4) = 9!/(2!3!4!) == 1260.
                  std::array<std::int64_t, 3> ks{2, 3, 4};
                  t.expect(multinomial(std::span<const std::int64_t>(ks)) == biv(1260),
                           "multinomial(2,3,4) == 1260");
                  t.expect(lucas(10) == biv(123), "L_10 == 123");
                  t.expect(bell(5) == biv(52), "Bell_5 == 52");
                  t.expect(stirling_second(5, 2) == biv(15), "S(5,2) == 15");
                  t.expect(stirling_first_unsigned(5, 2) == biv(50), "c(5,2) == 50");
                  t.expect(double_factorial(9) == biv(945), "9!! == 945");
                  t.expect(falling_factorial(10, 3) == biv(720), "10 falling 3 == 720");
                  t.expect(rising_factorial(10, 3) == biv(1320), "10 rising 3 == 1320");
              })
        // ===================================================================
        // bigpowerseries: exact transcendental identities over Q, unbounded.
        // ===================================================================
        .test("power_series_transcendental_identities_over_Q",
              [](TestContext& t) {
                  const std::size_t N = 12;
                  t.with(zip_results(BigPowerSeries::variable(N), BigPowerSeries::one(N)), "variable and one give values", [&](const auto& made) {
                      const auto& [x, one] = made;
                      // exp(x)^2 == exp(2x), coefficientwise.
                      t.with(x.exp(), "exp gives a value", [&](const auto& exp_x) {
                          t.with(x.scale(bri(2)).and_then([&](const auto& value) { return value.exp(); }), "scale gives a value", [&](const auto& exp_2x) {
                              t.expect(exp_x.multiply(exp_x) == exp_2x,
                                       "exp(x)^2 == exp(2x) coefficientwise");
                          });

                          // (1 - x) * geometric == 1, and the geometric series has all-ones coeffs.
                          t.with(one.subtract(x), "subtract gives a value", [&](const auto& omx) {
                              t.with(omx.inverse(), "inverse gives a value", [&](const auto& geo) {  // 1/(1-x) = sum x^k
                                  t.expect(omx.multiply(geo) == one, "(1-x) * 1/(1-x) == 1");
                                  bool geo_ones = true;
                                  for (std::size_t k = 0; k < N; ++k) {
                                      if (!(geo.coefficient(k) == bri(1))) {
                                          geo_ones = false;
                                      }
                                  }
                                  t.expect(geo_ones, "geometric series coefficients are all 1");
                              });
                          });

                          // log(exp(x)) == x.
                          t.expect(exp_x.log() == x, "log(exp(x)) == x");
                      });
                  });

                  // derivative and integrate are inverse (top term truncated to 0, so pick f
                  // whose x^{N-1} coefficient is 0): derivative(integrate(f)) == f.
                  t.with(BigPowerSeries::from_coeffs({bri(3), bri(5), bri(7), bri(2), bri(9)}, 6), "from_coeffs gives a value", [&](const auto& f) {
                      t.expect(f.integrate().and_then([&](const auto& value) { return value.derivative(); }) == f,
                               "derivative(integrate(f)) == f");
                  });
              })
        .test("exp_series_coefficient_25_is_one_over_25_factorial",
              [](TestContext& t) {
                  // The x^25 coefficient of exp is 1/25! — 25! overflows the int64 powerseries
                  // tier but is exact here over BigRational.
                  t.with(zip_results(BigPowerSeries::variable(30).and_then([&](const auto& value) { return value.exp(); }), factorial(25)), "variable and factorial give values", [&](const auto& made) {
                      const auto& [exp_x, f25] = made;
                      t.with(BigRational::make(biv(1), f25), "make gives a value", [&](const auto& expected) {
                          t.expect(exp_x.coefficient(25) == expected, "[x^25] exp == 1/25!");
                      });
                      t.expect(!exp_x.coefficient(25).is_integer(), "1/25! is a genuine fraction");
                  });
              })
        // ===================================================================
        // bigmatrix + bigeigen: characteristic polynomial, determinant routes.
        // ===================================================================
        .test("triangular_char_poly_factors_and_spectrum_matches_trace_and_det",
              [](TestContext& t) {
                  // Upper-triangular with diagonal (2,3,5): char poly == (x-2)(x-3)(x-5),
                  // trace 10, determinant 30, spectrum {2,3,5} — all rational.
                  const auto A = bmat({{2, 1, 4}, {0, 3, 5}, {0, 0, 5}});

                  t.with(characteristic_polynomial(A), "characteristic_polynomial gives a value", [&](const auto& cp) {
                      t.expect(cp.size() == 4, "degree-3 char poly has 4 coefficients");
                      t.expect(cp.back() == bri(1), "char poly is monic");
                      t.expect(cp.front() == bri(-30), "constant term == (-1)^3 det == -30");
                      for (const std::int64_t d : {2, 3, 5}) {
                          t.expect(bpoly_eval(cp, bri(d)) == bri(0),
                                   "char poly vanishes at each diagonal eigenvalue");
                      }

                      // Two independent exact determinants agree: Bareiss (BigMatrix) and the constant term
                      // from Faddeev-LeVerrier (bigeigen).
                      t.with(A.determinant(), "determinant gives a value", [&](const auto& det_bareiss) {
                          const auto det_faddeev = cp.front().negate();
                          t.expect(det_bareiss == bri(30) && det_faddeev == bri(30),
                                   "det == 30 by both Bareiss and Faddeev-LeVerrier");
                          t.expect(determinant(A) == nimblecas::Result<BigRational>{det_faddeev}, "Bareiss det == Faddeev-LeVerrier det");

                          // Fully rational spectrum: sum == trace, product == det.
                          t.with(rational_eigenvalues(A), "rational_eigenvalues gives a value", [&](const auto& eig) {
                              std::int64_t total_mult = 0;
                              BigRational spec_sum;         // 0/1
                              BigRational spec_prod = bri(1);
                              for (const auto& [val, m] : eig) {
                                  total_mult += m;
                                  for (std::int64_t i = 0; i < m; ++i) {
                                      spec_sum = spec_sum.add(val);
                                      spec_prod = spec_prod.multiply(val);
                                  }
                              }
                              t.expect(total_mult == 3, "all 3 eigenvalues are rational");
                              t.expect(eig.size() == 3 && eig[0].first == bri(2) && eig[1].first == bri(3) &&
                                           eig[2].first == bri(5),
                                       "sorted rational spectrum == {2,3,5}");
                              t.expect(spec_sum == bri(10), "sum of eigenvalues == trace == 10");
                              t.expect(spec_prod == det_bareiss, "product of eigenvalues == det == 30");
                          });
                      });
                  });

                  // The inverse is one.
                  t.expect((A * inverse(A)) == BigMatrix::identity(3),
                           "A * A^-1 == I ");
              })
        .test("bigmatrix_determinant_exact_where_int64_matrix_overflows",
              [](TestContext& t) {
                  // diag(10^10, 10^10, 10^10): det == 10^30 dwarfs the int64 ceiling.
                  const std::int64_t big10 = 10000000000LL;
                  const auto m64 = mat({{big10, 0, 0}, {0, big10, 0}, {0, 0, big10}});
                  t.expect(!m64.determinant().has_value(),
                           "int64 Matrix determinant 10^30 overflows");

                  t.with(BigMatrix::from_matrix(m64), "from_matrix gives a value", [&](const auto& mbig) {  // exact promotion
                      const auto expected = BigRational::from_bigint(biv(10).pow(30));
                      t.expect(mbig.determinant() == expected,
                               "BigMatrix determinant == 10^30 exactly");
                  });
              })
        // ===================================================================
        // constants + bigfloat: high-precision transcendentals vs references.
        // ===================================================================
        .test("constants_agree_with_independent_references",
              [](TestContext& t) {
                  const std::int64_t P = 200;  // significant bits
                  t.expect_that(pi(P), [&](const auto& value) { return close(value.to_double(), std::numbers::pi, 1e-12); }, "pi");
                  t.expect_that(e(P), [&](const auto& value) { return close(value.to_double(), std::numbers::e, 1e-12); }, "e");
                  t.expect_that(ln2(P), [&](const auto& value) { return close(value.to_double(), std::numbers::ln2, 1e-12); }, "ln2");
                  t.expect_that(ln10(P), [&](const auto& value) { return close(value.to_double(), std::numbers::ln10, 1e-12); }, "ln10");
                  t.expect_that(sqrt2(P), [&](const auto& value) { return close(value.to_double(), std::numbers::sqrt2, 1e-12); }, "sqrt2");
                  t.expect_that(euler_mascheroni(P), [&](const auto& value) { return close(value.to_double(), std::numbers::egamma, 1e-12); }, "Euler-Mascheroni gamma");
                  t.expect_that(golden_ratio(P), [&](const auto& value) { return close(value.to_double(), std::numbers::phi, 1e-12); }, "golden ratio");

                  // phi^2 == phi + 1 (the defining identity of the golden ratio).
                  t.with(golden_ratio(P), "golden_ratio gives a value", [&](const auto& phi) {
                      t.with(phi.multiply(phi, P), "multiply gives a value", [&](const auto& phi_sq) {
                          t.with(bf(1, P).and_then([&](const auto& value) { return phi.add(value, P); }), "bf gives a value", [&](const auto& phi_1) {
                              t.expect(close(phi_sq.to_double(), phi_1.to_double(), 1e-12),
                                       "phi^2 == phi + 1");
                          });
                      });
                  });
              })
        .test("constants_first_thirty_decimal_digits_are_correct",
              [](TestContext& t) {
                  // Request 35 digits (240-bit compute, ~72 correct digits) and compare the
                  // first 30 decimals, which rounding at digit 35 cannot perturb.
                  const std::int64_t P = 240;
                  t.expect_that(pi(P), [&](const auto& value) { return value.to_string(35).substr(0, 32) == "3.141592653589793238462643383279"; }, "pi to 30 decimals");
                  t.expect_that(e(P), [&](const auto& value) { return value.to_string(35).substr(0, 32) == "2.718281828459045235360287471352"; }, "e to 30 decimals");
                  t.expect_that(euler_mascheroni(P), [&](const auto& value) {
                      return value.to_string(35).substr(0, 32) == "0.577215664901532860606512090082";
                  }, "gamma to 30 decimals");
              })
        .test("bigfloat_correctly_rounded_roundtrips",
              [](TestContext& t) {
                  // Perfect squares: sqrt is exact.
                  t.expect_that(zip_results(bf(4, 64).and_then([&](const auto& value) { return value.sqrt(64); }), bf(2, 64)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "sqrt(4) == 2 exactly");
                  t.expect_that(zip_results(bf(9, 64).and_then([&](const auto& value) { return value.sqrt(64); }), bf(3, 64)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "sqrt(9) == 3 exactly");

                  // Dyadic add/multiply are exact (structural equality of canonical BigFloats).
                  t.with(zip_results(BigFloat::from_double(0.5, 64), BigFloat::from_double(0.25, 64), BigFloat::from_double(0.75, 64)), "from_double gives a value", [&](const auto& made) {
                      const auto& [half, quarter, three_q] = made;
                      t.expect(half.multiply(half, 64) == quarter, "0.5 * 0.5 == 0.25 exact");
                      t.expect_that(zip_results(quarter.add(three_q, 64), bf(1, 64)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first == second;
                      }, "0.25 + 0.75 == 1 exact");
                  });

                  // sqrt(2)^2 rounds back to 2 within ~200 bits.
                  t.with(bf(2, 200).and_then([&](const auto& value) { return value.sqrt(200); }), "bf gives a value", [&](const auto& r2) {
                      t.with(zip_results(r2.multiply(r2, 200), bf(2, 200)).and_then(unpacked([&](const auto& first, const auto& second) { return first.subtract(second, 200); })), "zip_results gives a value", [&](const auto& diff) {
                          t.expect(std::fabs(diff.to_double()) < 1e-40, "sqrt(2)^2 ~ 2 to ~200 bits");
                      });
                  });

                  // Division by zero is on the railway.
                  t.expect_that(zip_results(bf(1, 64), bf(0, 64)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return !first.divide(second, 64).has_value();
                  }, "bigfloat divide by zero -> error");

                  // Batched reductions of exact integers.
                  t.with(zip_results(bf(1, 64), bf(2, 64), bf(3, 64), bf(4, 64)), "bf gives a value", [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      std::vector<BigFloat> xs{first, second, third, fourth};
                      t.with(zip_results(bf(5, 64), bf(6, 64), bf(7, 64), bf(8, 64)), "bf gives a value", [&](const auto& made) {
                          const auto& [first, second, third, fourth] = made;
                          std::vector<BigFloat> ys{first, second, third, fourth};
                          t.expect_that(zip_results(bigfloat_sum(std::span<const BigFloat>(xs), 64), bf(10, 64)), [&](const auto& made) {
                              const auto& [first, second] = made;
                              return first == second;
                          }, "bigfloat_sum(1..4) == 10");
                          t.expect_that(zip_results(bigfloat_dot(std::span<const BigFloat>(xs), std::span<const BigFloat>(ys), 64), bf(70, 64)), [&](const auto& made) {
                              const auto& [first, second] = made;
                              return first == second;
                          }, "bigfloat_dot == 5+12+21+32 == 70");
                      });
                  });
              })
        // ===================================================================
        // doubledouble: error-free transforms and compensated reductions.
        // ===================================================================
        .test("doubledouble_efts_and_compensated_reductions",
              [](TestContext& t) {
                  // TwoSum recovers the low bit that a naive double add drops.
                  const auto ts = two_sum(1e16, 1.0);  // 1e16 + 1 rounds to 1e16, error 1
                  t.expect(ts.hi == 1e16 && ts.lo == 1.0, "two_sum(1e16,1) == {1e16, 1}");

                  // Compensated sum: {1e16, 1, -1e16} sums to exactly 1, not 0.
                  std::vector<double> cancel{1e16, 1.0, -1e16};
                  const auto s = dd_sum(std::span<const double>(cancel));
                  t.expect(s.to_double() == 1.0, "dd_sum compensates cancellation to exactly 1");
                  t.expect(s == dd_sum_scalar(std::span<const double>(cancel)),
                           "dd_sum SIMD path == scalar reference (bit-identical)");

                  // Exact integer dot product: 9 + 16 + 144 == 169, with a zero low word.
                  std::vector<double> a{3.0, 4.0, 12.0};
                  std::vector<double> b{3.0, 4.0, 12.0};
                  const auto d = dd_dot(std::span<const double>(a), std::span<const double>(b));
                  t.expect(d.to_double() == 169.0 && d.lo == 0.0, "dd_dot == 169 exactly");
                  t.expect(d == dd_dot_scalar(std::span<const double>(a),
                                              std::span<const double>(b)),
                           "dd_dot SIMD path == scalar reference (bit-identical)");

                  // Compensated dot with catastrophic cancellation: 1e16 + 1 - 1e16 == 1.
                  std::vector<double> ca{1e16, 1.0, 1.0};
                  std::vector<double> cb{1.0, 1.0, -1e16};
                  const auto cd = dd_dot(std::span<const double>(ca), std::span<const double>(cb));
                  t.expect(cd.to_double() == 1.0, "dd_dot compensated to exactly 1");

                  // sqrt to ~106 bits: sqrt(2)^2 is far closer to 2 than a plain double.
                  t.with(DoubleDouble::from_double(2.0).sqrt(), "sqrt gives a value", [&](const auto& r2) {
                      const auto err = r2.multiply(r2).subtract(DoubleDouble::from_double(2.0));
                      t.expect(std::fabs(err.to_double()) < 1e-28, "dd sqrt(2)^2 ~ 2 to ~106 bits");
                  });
                  t.expect_that(DoubleDouble::from_double(16.0).sqrt(), [&](const auto& value) { return value.to_double() == 4.0; }, "dd sqrt(16) == 4");

                  // Exact dyadic divide and the zero-divisor railway.
                  t.expect(DoubleDouble::from_double(1.0)
                                   .divide(DoubleDouble::from_double(4.0))
                                    == DoubleDouble::from_double(0.25),
                           "dd 1/4 == 0.25 exact");
                  t.expect(!DoubleDouble::from_double(1.0)
                                .divide(DoubleDouble::from_double(0.0))
                                .has_value(),
                           "dd divide by zero -> error");
              })
        // ===================================================================
        // numbertheory: primality, CRT, modular inverse, Bezout, Jacobi.
        // ===================================================================
        .test("miller_rabin_classifies_primes_composites_and_carmichaels",
              [](TestContext& t) {
                  const std::uint64_t seed = 20260703;
                  for (const std::string_view p : {"2", "3", "97", "7919", "104729", "2147483647"}) {
                      t.expect(is_probable_prime(bi(p), seed) == true, "prime classified prime");
                  }
                  // 561,1105,1729,2465 are Carmichael numbers (they fool the Fermat test but
                  // not Miller-Rabin); 2147483649 == 3 * 715827883.
                  for (const std::string_view c : {"1", "100", "561", "1105", "1729", "2465", "2147483649"}) {
                      t.expect(is_probable_prime(bi(c), seed) == false,
                               "composite/Carmichael classified composite");
                  }
                  t.expect(is_probable_prime(bi("7919").multiply(bi("104729")), seed) == false,
                           "product of two primes is composite");
              })
        .test("crt_modinverse_extended_gcd_and_jacobi",
              [](TestContext& t) {
                  // CRT: x == 2 (3), 3 (5), 2 (7) -> x == 23 in [0, 105).
                  t.with(crt({bi("2"), bi("3"), bi("2")}, {bi("3"), bi("5"), bi("7")}), "crt gives a value", [&](const auto& x) {
                      t.expect(x == bi("23"), "CRT reconstruction == 23");
                      t.expect(x.mod(bi("3")) == bi("2") &&
                                   x.mod(bi("5")) == bi("3") &&
                                   x.mod(bi("7")) == bi("2"),
                               "CRT residues all satisfied");
                  });

                  // Modular inverse: 3^-1 == 4 (mod 11), and 3*4 == 1 (mod 11).
                  t.with(mod_inverse(bi("3"), bi("11")), "mod_inverse gives a value", [&](const auto& inv3) {
                      t.expect(inv3 == bi("4"), "3^-1 mod 11 == 4");
                      t.expect(bi("3").multiply(inv3).mod(bi("11")) == bi("1"),
                               "a * a^-1 == 1 (mod m)");
                  });
                  t.expect(!mod_inverse(bi("2"), bi("4")).has_value(),
                           "non-invertible element -> domain_error");

                  // Extended Euclid Bezout identity: 240x + 46y == gcd == 2.
                  const auto eg = extended_gcd(bi("240"), bi("46"));
                  t.expect(eg.g == bi("2"), "gcd(240,46) == 2");
                  t.expect(bi("240").multiply(eg.x).add(bi("46").multiply(eg.y)) == eg.g,
                           "Bezout: 240*x + 46*y == g");

                  // Jacobi symbol: (2/15)==1, (3/15)==0 (gcd>1), (2/7)==1; even n is an error.
                  t.expect(jacobi_symbol(bi("2"), bi("15")) == 1, "(2/15) == 1");
                  t.expect(jacobi_symbol(bi("3"), bi("15")) == 0, "(3/15) == 0");
                  t.expect(jacobi_symbol(bi("2"), bi("7")) == 1, "(2/7) == 1");
                  t.expect(!jacobi_symbol(bi("3"), bi("4")).has_value(),
                           "even modulus -> domain_error");
              })
        .run();
}
