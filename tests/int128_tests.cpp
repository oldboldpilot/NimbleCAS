// Tests for nimblecas.int128: native 128-bit integers and exact 128-bit rationals.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.int128;
import nimblecas.ratpoly;
import nimblecas.testing;

using nimblecas::Int128;
using nimblecas::MathError;
using nimblecas::Rational;
using nimblecas::Rational128;
using nimblecas::checked_add;
using nimblecas::checked_mul;
using nimblecas::checked_sub;
using nimblecas::int128_from_string;
using nimblecas::int128_to_string;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

// Parse a decimal literal that may exceed the int64 range (test fixtures only; the
// value is expected to be well-formed and in range).
[[nodiscard]] auto i128(std::string_view s) -> Int128 {
    return int128_from_string(s).transform([&](const auto& value) -> Int128 { return value; }).value_or(Int128{});
}

[[nodiscard]] auto r128(Int128 n, Int128 d) -> Rational128 {
    return Rational128::make(n, d).transform([&](const auto& value) -> Rational128 { return value; }).value_or(Rational128{});
}

// The extreme signed 128-bit values, as decimal strings.
constexpr std::string_view kMax = "170141183460469231731687303715884105727";   //  2^127 - 1
constexpr std::string_view kMin = "-170141183460469231731687303715884105728";  // -2^127

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.int128")
        .test("int128_string_round_trips",
              [](TestContext& t) {
                  // The two extremes survive a parse -> render round-trip.
                  t.expect_eq(int128_to_string(i128(kMax)), std::string(kMax), "INT128_MAX round-trips");
                  t.expect_eq(int128_to_string(i128(kMin)), std::string(kMin), "INT128_MIN round-trips");

                  // A value far beyond int64 (10^30) round-trips exactly.
                  const std::string_view p30 = "1000000000000000000000000000000";
                  t.expect_eq(int128_to_string(i128(p30)), std::string(p30), "10^30 round-trips");

                  // Sign handling: leading '+', bare negatives, and zero forms.
                  t.expect_eq(int128_to_string(i128("-42")), std::string("-42"), "negative renders with sign");
                  t.expect_eq(int128_to_string(i128("+7")), std::string("7"), "leading plus is accepted");
                  t.expect_eq(int128_to_string(i128("-0")), std::string("0"), "negative zero is zero");
                  t.expect_eq(int128_to_string(i128("007")), std::string("7"), "leading zeros parse");

                  // Malformed input is syntax_error, not a wrapped or partial value.
                  t.expect(int128_from_string("") == std::unexpected(MathError::syntax_error), "empty is syntax_error");
                  t.expect(int128_from_string("-") == std::unexpected(MathError::syntax_error), "lone sign is syntax_error");
                  t.expect(int128_from_string("12a") == std::unexpected(MathError::syntax_error), "trailing garbage is syntax_error");
                  t.expect(int128_from_string("1.5") == std::unexpected(MathError::syntax_error), "decimal point is syntax_error");
                  t.expect(int128_from_string(" 3") == std::unexpected(MathError::syntax_error), "leading space is syntax_error");
              })
        .test("int128_parse_overflow",
              [](TestContext& t) {
                  // One past each boundary must report overflow rather than wrap.
                  t.expect(int128_from_string("170141183460469231731687303715884105728") ==
                               std::unexpected(MathError::overflow),
                           "INT128_MAX + 1 overflows");
                  t.expect(int128_from_string("-170141183460469231731687303715884105729") ==
                               std::unexpected(MathError::overflow),
                           "INT128_MIN - 1 overflows");
                  t.expect(int128_from_string("999999999999999999999999999999999999999999") ==
                               std::unexpected(MathError::overflow),
                           "a 42-digit value overflows");
              })
        .test("checked_arithmetic_boundary",
              [](TestContext& t) {
                  // A product that fits: 10^18 * 10^18 = 10^36 (well under ~1.7e38).
                  const Int128 e18 = i128("1000000000000000000");
                  auto prod = checked_mul(e18, e18);
                  t.expect(prod.has_value(), "10^18 * 10^18 fits in 128 bits");
                  t.with(prod, "prod has a value", [&](const auto& value) {
                      t.expect_eq(int128_to_string(value),
                                  std::string("1000000000000000000000000000000000000"), "product is 10^36");
                  });

                  // A product that does not fit: MAX * 2 overflows the 128-bit ceiling.
                  const Int128 mx = i128(kMax);
                  t.expect(checked_mul(mx, 2) == std::unexpected(MathError::overflow), "MAX * 2 overflows");
                  t.expect(checked_add(mx, 1) == std::unexpected(MathError::overflow), "MAX + 1 overflows");
                  t.expect(checked_sub(i128(kMin), 1) == std::unexpected(MathError::overflow), "MIN - 1 overflows");

                  // Non-overflowing checked ops return the exact value.
                  t.with(checked_add(e18, e18), "checked_add gives a value", [&](const auto& value) {
                      t.expect_eq(value, i128("2000000000000000000"), "10^18 + 10^18 = 2*10^18");
                  });
              })
        .test("rational128_canonicalisation",
              [](TestContext& t) {
                  t.expect(r128(2, 4) == r128(1, 2), "2/4 reduces to 1/2");
                  t.expect(r128(2, -4) == r128(-1, 2), "sign moves to the numerator");
                  t.expect(r128(-1, -2) == r128(1, 2), "-1/-2 reduces to 1/2");
                  t.expect(r128(0, 5) == Rational128{}, "0/5 is the zero rational");
                  t.expect(Rational128::from_int(7).is_integer(), "7 is integral");
                  t.expect(r128(2, -4).denominator() > 0, "denominator kept positive");
                  t.expect(!Rational128::make(1, 0).has_value(), "1/0 is division_by_zero");
                  t.expect(Rational128::make(1, 0) == std::unexpected(MathError::division_by_zero), "1/0 error is division_by_zero");
              })
        .test("rational128_exact_beyond_int64",
              [](TestContext& t) {
                  // (10^18 / 1) + (1 / 10^18) = (10^36 + 1) / 10^18. The denominator
                  // 10^18 already exceeds sqrt(INT64_MAX)-scale cross products, and the
                  // numerator 10^36 + 1 is far past what an int64 Rational could hold.
                  const Int128 e18 = i128("1000000000000000000");
                  auto a = r128(e18, 1);
                  auto b = r128(1, e18);
                  t.with(a.add(b), "add gives a value", [&](const auto& sum) {
                      t.expect_eq(int128_to_string(sum.numerator()),
                                  std::string("1000000000000000000000000000000000001"),
                                  "numerator is 10^36 + 1");
                      t.expect_eq(int128_to_string(sum.denominator()),
                                  std::string("1000000000000000000"), "denominator is 10^18");
                  });

                  // Multiplying the two big fractions collapses to exactly 1.
                  t.expect(a.multiply(b) == Rational128::from_int(1), "(10^18)(1/10^18) = 1");
              })
        .test("rational128_arithmetic_laws",
              [](TestContext& t) {
                  // 1/2 + 1/3 = 5/6
                  t.expect(r128(1, 2).add(r128(1, 3)) == r128(5, 6), "1/2 + 1/3 = 5/6");
                  // 1/2 - 1/3 = 1/6
                  t.expect(r128(1, 2).subtract(r128(1, 3)) == r128(1, 6), "1/2 - 1/3 = 1/6");
                  // 2/3 * 3/4 = 1/2
                  t.expect(r128(2, 3).multiply(r128(3, 4)) == r128(1, 2), "2/3 * 3/4 = 1/2");
                  // (2/3) / (4/9) = 3/2
                  t.expect(r128(2, 3).divide(r128(4, 9)) == r128(3, 2), "(2/3)/(4/9) = 3/2");
                  // reciprocal(3/7) = 7/3, and x * (1/x) = 1
                  t.expect(r128(3, 7).reciprocal() == r128(7, 3), "reciprocal(3/7) = 7/3");
                  auto x = r128(-5, 8);
                  t.expect((x * x.reciprocal()) == Rational128::from_int(1),
                           "x * reciprocal(x) = 1");
                  // negate keeps canonical form
                  t.expect(r128(3, 4).negate() == r128(-3, 4), "negate(3/4) = -3/4");
              })
        .test("rational128_error_paths",
              [](TestContext& t) {
                  t.expect(r128(1, 2).divide(Rational128{}) == std::unexpected(MathError::division_by_zero),
                           "divide by zero fails");
                  t.expect(Rational128{}.reciprocal() == std::unexpected(MathError::division_by_zero),
                           "reciprocal of zero fails");

                  // Overflow past 128 bits is reported, not wrapped: MAX * 2.
                  auto max_rat = r128(i128(kMax), 1);
                  t.expect(max_rat.multiply(Rational128::from_int(2)) == std::unexpected(MathError::overflow),
                           "128-bit overflow in multiply is reported");
                  // Adding fractions whose common denominator overflows also surfaces overflow.
                  auto big = r128(i128(kMax), i128("1000000000000000000"));
                  t.expect(big.add(big) == std::unexpected(MathError::overflow),
                           "overflow in the cross-multiplied denominator is reported");
              })
        .test("rational128_int128_min_boundary_guards",
              [](TestContext& t) {
                  // -2^127 has no positive counterpart, so make() must reject it as a numerator
                  // or denominator (negating/normalising it would overflow) rather than risk UB.
                  // These regression-lock the guards the review verified.
                  auto n_min = Rational128::make(i128(kMin), 1);
                  t.expect(!n_min.has_value() && n_min == std::unexpected(MathError::overflow),
                           "make(INT128_MIN, 1) rejected as overflow (no UB)");
                  auto d_min = Rational128::make(1, i128(kMin));
                  t.expect(!d_min.has_value() && d_min == std::unexpected(MathError::overflow),
                           "make(1, INT128_MIN) rejected as overflow (no UB)");
                  // A value one above the minimum is fine, and INT128_MAX as a numerator works.
                  const auto ok = Rational128::make(i128("-170141183460469231731687303715884105727"), 1);
                  t.expect(ok.has_value(), "make(-(2^127 - 1), 1) is representable");
                  t.expect(r128(i128(kMax), 1).numerator() == i128(kMax),
                           "INT128_MAX numerator is preserved");
              })
        .test("cross_check_with_int64_rational",
              [](TestContext& t) {
                  // For values both tiers can represent, Rational128 must agree with the
                  // int64 Rational field operations coefficient-for-coefficient.
                  const auto check = [&t](std::string_view what, Rational128 got, Rational want) {
                      const bool eq = got.numerator() == static_cast<Int128>(want.numerator()) &&
                                      got.denominator() == static_cast<Int128>(want.denominator());
                      t.expect(eq, what);
                  };
                  t.with(zip_results(r128(1, 2).add(r128(1, 3)), Rational::make(1, 2) + ratio(1, 3)), "add and the sum give values", [&](const auto& made) {
                      const auto& [first, second] = made;
                      check("1/2 + 1/3 agrees",
                            first,
                            second);
                  });
                  t.with(zip_results(r128(2, 3).multiply(r128(3, 4)), Rational::make(2, 3) * ratio(3, 4)), "multiply and the product give values", [&](const auto& made) {
                      const auto& [first, second] = made;
                      check("2/3 * 3/4 agrees",
                            first,
                            second);
                  });
                  t.with(zip_results(r128(2, 3).divide(r128(4, 9)), Rational::make(2, 3) / ratio(4, 9)), "divide and the quotient give values", [&](const auto& made) {
                      const auto& [first, second] = made;
                      check("(2/3)/(4/9) agrees",
                            first,
                            second);
                  });
                  t.with(zip_results(r128(7, 9).subtract(r128(1, 6)), Rational::make(7, 9) - ratio(1, 6)), "subtract and the difference give values", [&](const auto& made) {
                      const auto& [first, second] = made;
                      check("(7/9) - (1/6) agrees",
                            first,
                            second);
                  });
              })
        .test("products_and_sums_that_fit_are_not_refused",
              [](TestContext& t) {
                  const auto big = nimblecas::Int128{1} << 100;
                  const auto a = nimblecas::Rational128::make(1, big);
                  const auto b = nimblecas::Rational128::make(big, 3);
                  const auto product = a->multiply(*b);
                  t.expect(product && product->numerator() == 1 && product->denominator() == 3,
                           "(1/2^100)(2^100/3) = 1/3");
                  const auto sum = a->add(*a);
                  t.expect(sum && sum->numerator() == 1 && sum->denominator() == big / 2,
                           "1/2^100 + 1/2^100 = 1/2^99");
              })
        .run();
}
