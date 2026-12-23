// Tests for nimblecas.combinatorics: factorials, binomials, permutations, Catalan,
// Fibonacci, Stirling numbers, and Bernoulli numbers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.combinatorics;
import nimblecas.testing;

using nimblecas::bernoulli_int64;
using nimblecas::binomial_int64;
using nimblecas::catalan_int64;
using nimblecas::factorial_int64;
using nimblecas::fibonacci_int64;
using nimblecas::generalized_harmonic;
using nimblecas::harmonic;
using nimblecas::MathError;
using nimblecas::permutations;
using nimblecas::Rational;
using nimblecas::stirling_first_int64;
using nimblecas::stirling_second_int64;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value();
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.combinatorics")
        .test("factorial_int64",
              [](TestContext& t) {
                  t.expect(factorial_int64(0).value() == 1, "0! = 1");
                  t.expect(factorial_int64(1).value() == 1, "1! = 1");
                  t.expect(factorial_int64(5).value() == 120, "5! = 120");
                  t.expect(factorial_int64(10).value() == 3628800, "10! = 3628800");
                  t.expect(factorial_int64(20).value() == 2432902008176640000LL,
                           "20! is the largest factorial in int64");
                  t.expect(factorial_int64(21) == std::unexpected(MathError::overflow), "21! overflows");
                  t.expect(factorial_int64(-1) == std::unexpected(MathError::domain_error),
                           "negative factorial is a domain error");
              })
        .test("binomial_int64",
              [](TestContext& t) {
                  t.expect(binomial_int64(52, 5).value() == 2598960, "C(52, 5) = 2598960");
                  t.expect(binomial_int64(10, 0).value() == 1, "C(10, 0) = 1");
                  t.expect(binomial_int64(10, 10).value() == 1, "C(10, 10) = 1");
                  t.expect(binomial_int64(5, 7).value() == 0, "C(5, 7) = 0 (k > n)");
                  t.expect(binomial_int64(5, -1).value() == 0, "C(5, -1) = 0 (k < 0)");
                  t.expect(binomial_int64(6, 3).value() == 20, "C(6, 3) = 20 (symmetry)");
                  t.expect(binomial_int64(30, 15).value() == 155117520, "C(30, 15) = 155117520");
                  // Large but exact: C(62, 31) ~ 4.65e17 fits in int64, and the
                  // running value never exceeds the answer thanks to divide-as-you-go.
                  // Verify via Pascal's identity C(n,k) = C(n-1,k-1) + C(n-1,k).
                  t.expect(binomial_int64(62, 31).value() ==
                               binomial_int64(61, 30).value() + binomial_int64(61, 31).value(),
                           "C(62, 31) is exact (Pascal) and does not spuriously overflow");
                  t.expect(binomial_int64(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("permutations",
              [](TestContext& t) {
                  t.expect(permutations(5, 3).value() == 60, "P(5, 3) = 60");
                  t.expect(permutations(5, 0).value() == 1, "P(5, 0) = 1");
                  t.expect(permutations(5, 5).value() == 120, "P(5, 5) = 5!");
                  t.expect(permutations(5, 7).value() == 0, "P(5, 7) = 0 (k > n)");
                  t.expect(permutations(-1, 2) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("catalan_int64",
              [](TestContext& t) {
                  const std::array<std::int64_t, 6> expected{1, 1, 2, 5, 14, 42};
                  for (std::int64_t n = 0; n < 6; ++n) {
                      t.expect(catalan_int64(n).value() == expected[static_cast<std::size_t>(n)],
                               "Catalan(0..5) = 1, 1, 2, 5, 14, 42");
                  }
                  t.expect(catalan_int64(15).value() == 9694845, "Catalan(15) = 9694845");
                  t.expect(catalan_int64(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("fibonacci_int64",
              [](TestContext& t) {
                  t.expect(fibonacci_int64(0).value() == 0, "F(0) = 0");
                  t.expect(fibonacci_int64(1).value() == 1, "F(1) = 1");
                  t.expect(fibonacci_int64(10).value() == 55, "F(10) = 55");
                  t.expect(fibonacci_int64(90).value() == 2880067194370816120LL,
                           "F(90) is large but fits int64");
                  t.expect(fibonacci_int64(92).value() == 7540113804746346429LL,
                           "F(92) is the largest Fibonacci number in int64");
                  t.expect(fibonacci_int64(93) == std::unexpected(MathError::overflow), "F(93) overflows");
                  t.expect(fibonacci_int64(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("stirling_second_int64",
              [](TestContext& t) {
                  t.expect(stirling_second_int64(4, 2).value() == 7, "S(4, 2) = 7");
                  t.expect(stirling_second_int64(0, 0).value() == 1, "S(0, 0) = 1");
                  t.expect(stirling_second_int64(3, 0).value() == 0, "S(3, 0) = 0");
                  t.expect(stirling_second_int64(5, 3).value() == 25, "S(5, 3) = 25");
                  t.expect(stirling_second_int64(5, 5).value() == 1, "S(5, 5) = 1");
                  t.expect(stirling_second_int64(3, 5).value() == 0, "S(3, 5) = 0 (k > n)");
                  t.expect(stirling_second_int64(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("stirling_first_int64",
              [](TestContext& t) {
                  t.expect(stirling_first_int64(4, 2).value() == 11, "c(4, 2) = 11");
                  t.expect(stirling_first_int64(0, 0).value() == 1, "c(0, 0) = 1");
                  t.expect(stirling_first_int64(4, 1).value() == 6, "c(4, 1) = 3! = 6");
                  t.expect(stirling_first_int64(4, 4).value() == 1, "c(4, 4) = 1");
                  t.expect(stirling_first_int64(3, 5).value() == 0, "c(3, 5) = 0 (k > n)");
              })
        .test("bernoulli_int64",
              [](TestContext& t) {
                  t.expect(bernoulli_int64(0).value() == Rational::from_int(1), "B_0 = 1");
                  t.expect(bernoulli_int64(1).value() == rat(-1, 2), "B_1 = -1/2 (first convention)");
                  t.expect(bernoulli_int64(2).value() == rat(1, 6), "B_2 = 1/6");
                  t.expect(bernoulli_int64(3).value() == Rational{}, "B_3 = 0");
                  t.expect(bernoulli_int64(4).value() == rat(-1, 30), "B_4 = -1/30");
                  t.expect(bernoulli_int64(5).value() == Rational{}, "B_5 = 0");
                  t.expect(bernoulli_int64(6).value() == rat(1, 42), "B_6 = 1/42");
                  t.expect(bernoulli_int64(8).value() == rat(-1, 30), "B_8 = -1/30");
                  t.expect(bernoulli_int64(10).value() == rat(5, 66), "B_10 = 5/66");
                  t.expect(bernoulli_int64(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("harmonic",
              [](TestContext& t) {
                  t.expect(harmonic(0).value() == Rational{}, "H_0 = 0");
                  t.expect(harmonic(1).value() == Rational::from_int(1), "H_1 = 1");
                  t.expect(harmonic(2).value() == rat(3, 2), "H_2 = 3/2");
                  t.expect(harmonic(3).value() == rat(11, 6), "H_3 = 11/6");
                  t.expect(harmonic(4).value() == rat(25, 12), "H_4 = 25/12");
                  t.expect(harmonic(-1) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("generalized_harmonic",
              [](TestContext& t) {
                  // H_{n,1} coincides with the ordinary harmonic number H_n.
                  t.expect(generalized_harmonic(4, 1).value() == harmonic(4).value(),
                           "H_{4,1} == H_4 = 25/12");
                  t.expect(generalized_harmonic(2, 2).value() == rat(5, 4),
                           "H_{2,2} = 1 + 1/4 = 5/4");
                  t.expect(generalized_harmonic(3, 2).value() == rat(49, 36),
                           "H_{3,2} = 1 + 1/4 + 1/9 = 49/36");
                  t.expect(generalized_harmonic(2, 3).value() == rat(9, 8),
                           "H_{2,3} = 1 + 1/8 = 9/8");
                  t.expect(generalized_harmonic(0, 2).value() == Rational{},
                           "H_{0,2} = 0 (empty sum)");
                  t.expect(generalized_harmonic(-1, 2) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
                  t.expect(generalized_harmonic(2, 0) == std::unexpected(MathError::domain_error),
                           "r < 1 is a domain error");
              })
        .test("values_that_fit_near_a_large_n",
              [](TestContext& t) {
                  // C(100, 2) by hand: a partition into 99 blocks merges one pair.
                  const auto s = nimblecas::stirling_second_int64(100, 99);
                  const auto c = nimblecas::stirling_first_int64(100, 99);
                  t.expect(s && *s == 4950 && c && *c == 4950, "S(100, 99) = c(100, 99) = 4950");
                  const auto h = nimblecas::generalized_harmonic(
                      1, std::numeric_limits<std::int64_t>::max());
                  t.expect(h && *h == nimblecas::Rational::from_int(1), "1^r is 1");
                  t.expect(nimblecas::bernoulli_int64(std::numeric_limits<std::int64_t>::max())
                               .has_value(),
                           "an odd Bernoulli number is 0");
              })
        .run();
}
