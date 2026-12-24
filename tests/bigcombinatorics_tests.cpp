// Tests for nimblecas.bigcombinatorics: the unbounded (BigInt-backed) exact integer
// combinatorics — factorial, binomial, multinomial, Catalan, falling/rising factorial,
// double factorial, Fibonacci (fast doubling), Lucas, Stirling numbers, and Bell numbers.
// The suite pins hand-verified big literals BEYOND the int64 range, checks combinatorial
// identities on large arguments, and cross-checks every overlapping function against the
// int64 nimblecas.combinatorics module for the small n where the latter does not overflow.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;
import nimblecas.combinatorics;
import nimblecas.testing;

using nimblecas::BigInt;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

// Non-clashing unbounded functions (names unique to nimblecas.bigcombinatorics).
using nimblecas::bell;
using nimblecas::double_factorial;
using nimblecas::eulerian_number;
using nimblecas::euler_number;
using nimblecas::falling_factorial;
using nimblecas::lucas;
using nimblecas::multinomial;
using nimblecas::partition_count;
using nimblecas::rising_factorial;
using nimblecas::stirling_first_unsigned;
using nimblecas::subfactorial;

// Non-clashing int64 functions used for cross-checking (names unique to
// nimblecas.combinatorics).
using nimblecas::permutations;
using nimblecas::factorial;
using nimblecas::binomial;
using nimblecas::catalan;
using nimblecas::fibonacci;
using nimblecas::stirling_second;
using nimblecas::factorial_int64;
using nimblecas::binomial_int64;
using nimblecas::catalan_int64;
using nimblecas::fibonacci_int64;
using nimblecas::stirling_second_int64;
using nimblecas::stirling_first_int64;
using nimblecas::zip_results;

namespace {

// True when a successful Result<BigInt> renders to exactly the decimal string s.
[[nodiscard]] auto big_is(const Result<BigInt>& r, std::string_view s) -> bool {
    return r.has_value() && r->to_string() == s;
}

// True when both results succeeded and the BigInt equals the int64 value (compared as
// decimal text, which is how the cross-check is specified).
[[nodiscard]] auto matches_i64(const Result<BigInt>& big,
                               const Result<std::int64_t>& small) -> bool {
    return small.transform([&](const auto& value) -> bool { return big.has_value() && small.has_value() &&
           big->to_string() == std::to_string(value); }).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bigcombinatorics")
        .test("factorial",
              [](TestContext& t) {
                  t.expect(big_is(factorial(0), "1"), "0! = 1");
                  t.expect(big_is(factorial(1), "1"), "1! = 1");
                  t.expect(big_is(factorial(5), "120"), "5! = 120");
                  t.expect(big_is(factorial(10), "3628800"), "10! = 3628800");
                  // 20! is the largest factorial that fits int64; still exact here.
                  t.expect(big_is(factorial(20), "2432902008176640000"),
                           "20! = 2432902008176640000");
                  // 25! overflows int64 (21! already does) but is exact as a BigInt.
                  t.expect(big_is(factorial(25), "15511210043330985984000000"),
                           "25! is exact beyond int64");
                  // 50! to its full 65-digit decimal expansion.
                  t.expect(big_is(factorial(50),
                                  "3041409320171337804361260816606476884437764156896"
                                  "0512000000000000"),
                           "50! full digit string");
                  t.expect(factorial(-1) == std::unexpected(MathError::domain_error),
                           "negative factorial is a domain error");
              })
        .test("binomial",
              [](TestContext& t) {
                  t.expect(big_is(binomial(52, 5), "2598960"), "C(52, 5) = 2598960");
                  t.expect(big_is(binomial(10, 0), "1"), "C(10, 0) = 1");
                  t.expect(big_is(binomial(10, 10), "1"), "C(10, 10) = 1");
                  t.expect(big_is(binomial(5, 7), "0"), "C(5, 7) = 0 (k > n)");
                  t.expect(big_is(binomial(5, -1), "0"), "C(5, -1) = 0 (k < 0)");
                  // The exact 30-digit central binomial coefficient C(100, 50).
                  t.expect(big_is(binomial(100, 50),
                                  "100891344545564193334812497256"),
                           "C(100, 50) = 100891344545564193334812497256");
                  // Symmetry C(n, k) == C(n, n-k) on a large, beyond-int64 case.
                  t.expect_that(zip_results(binomial(100, 30), binomial(100, 70)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "C(100, 30) == C(100, 70) (symmetry)");
                  // Pascal's rule C(n, k) == C(n-1, k-1) + C(n-1, k) on large n.
                  t.expect_that(zip_results(binomial(200, 100), binomial(199, 99), binomial(199, 100)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first == second.add(third);
                  }, "C(200, 100) == C(199, 99) + C(199, 100) (Pascal)");
                  t.expect(binomial(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("multinomial",
              [](TestContext& t) {
                  const std::array<std::int64_t, 3> ones{1, 1, 1};
                  t.expect(big_is(multinomial(ones), "6"),
                           "multinomial(1,1,1) = 3!/(1!1!1!) = 6");
                  const std::array<std::int64_t, 3> mix{2, 3, 4};
                  t.expect(big_is(multinomial(mix), "1260"),
                           "multinomial(2,3,4) = 9!/(2!3!4!) = 1260");
                  // An empty multiset: the empty product is 1.
                  t.expect(big_is(multinomial(std::span<const std::int64_t>{}), "1"),
                           "multinomial() = 1 (empty product)");
                  // Two-part multinomial reduces to a binomial: (30+70)!/(30!70!)==C(100,30).
                  const std::array<std::int64_t, 2> two{30, 70};
                  t.expect_that(zip_results(multinomial(two), binomial(100, 30)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "multinomial(30,70) == C(100, 30)");
                  const std::array<std::int64_t, 2> bad{-1, 2};
                  t.expect(multinomial(bad) == std::unexpected(MathError::domain_error),
                           "a negative multiplicity is a domain error");
              })
        .test("catalan",
              [](TestContext& t) {
                  const std::array<std::string_view, 6> expected{"1", "1", "2", "5", "14", "42"};
                  for (std::int64_t n = 0; n < 6; ++n) {
                      t.expect(big_is(catalan(n), expected[static_cast<std::size_t>(n)]),
                               "Catalan(0..5) = 1, 1, 2, 5, 14, 42");
                  }
                  // Catalan(20) is exact here (the int64 module overflows from n = 36).
                  t.expect(big_is(catalan(20), "6564120420"),
                           "Catalan(20) = 6564120420");
                  // Cross-identity: C_n == C(2n, n) - C(2n, n+1).
                  t.expect_that(zip_results(catalan(25), binomial(50, 25), binomial(50, 26)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first == second.subtract(third);
                  }, "Catalan(25) == C(50,25) - C(50,26)");
                  t.expect(catalan(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("falling_and_rising_factorial",
              [](TestContext& t) {
                  t.expect(big_is(falling_factorial(5, 0), "1"),
                           "falling(5, 0) = 1 (empty product)");
                  t.expect(big_is(falling_factorial(5, 3), "60"),
                           "falling(5, 3) = 5*4*3 = 60");
                  t.expect(big_is(falling_factorial(5, 5), "120"),
                           "falling(5, 5) = 5! = 120");
                  // n is unrestricted: a negative base yields a signed result.
                  t.expect(big_is(falling_factorial(-1, 3), "-6"),
                           "falling(-1, 3) = (-1)(-2)(-3) = -6");
                  t.expect(big_is(rising_factorial(2, 0), "1"),
                           "rising(2, 0) = 1 (empty product)");
                  t.expect(big_is(rising_factorial(2, 4), "120"),
                           "rising(2, 4) = 2*3*4*5 = 120");
                  t.expect(big_is(rising_factorial(1, 6), "720"),
                           "rising(1, 6) = 6! = 720");
                  // Identity rising(n, k) == falling(n+k-1, k).
                  t.expect_that(zip_results(rising_factorial(7, 5), falling_factorial(11, 5)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "rising(7,5) == falling(7+5-1, 5)");
                  t.expect(falling_factorial(5, -1) == std::unexpected(MathError::domain_error),
                           "falling with k < 0 is a domain error");
                  t.expect(rising_factorial(5, -1) == std::unexpected(MathError::domain_error),
                           "rising with k < 0 is a domain error");
              })
        .test("double_factorial",
              [](TestContext& t) {
                  t.expect(big_is(double_factorial(-1), "1"), "(-1)!! = 1");
                  t.expect(big_is(double_factorial(0), "1"), "0!! = 1");
                  t.expect(big_is(double_factorial(1), "1"), "1!! = 1");
                  t.expect(big_is(double_factorial(9), "945"),
                           "9!! = 9*7*5*3*1 = 945");
                  t.expect(big_is(double_factorial(8), "384"),
                           "8!! = 8*6*4*2 = 384");
                  t.expect(big_is(double_factorial(7), "105"),
                           "7!! = 7*5*3*1 = 105");
                  t.expect(double_factorial(-2) == std::unexpected(MathError::domain_error),
                           "n < -1 is a domain error");
              })
        .test("fibonacci",
              [](TestContext& t) {
                  t.expect(big_is(fibonacci(0), "0"), "F(0) = 0");
                  t.expect(big_is(fibonacci(1), "1"), "F(1) = 1");
                  t.expect(big_is(fibonacci(2), "1"), "F(2) = 1");
                  t.expect(big_is(fibonacci(10), "55"), "F(10) = 55");
                  t.expect(big_is(fibonacci(100), "354224848179261915075"),
                           "F(100) = 354224848179261915075");
                  // F(200) is far beyond int64 (F(93) already overflows it).
                  t.expect(big_is(fibonacci(200),
                                  "280571172992510140037611932413038677189525"),
                           "F(200) is exact beyond int64");
                  // Fast doubling must agree with the naive iterative recurrence.
                  std::vector<BigInt> naive;
                  naive.push_back(BigInt{});             // F(0)
                  naive.push_back(BigInt::from_u64(1));  // F(1)
                  for (std::size_t i = 2; i <= 50; ++i) {
                      naive.push_back(naive[i - 1].add(naive[i - 2]));
                  }
                  bool all_match = true;
                  for (std::int64_t i = 0; i <= 50; ++i) {
                      t.with(fibonacci(i), "fibonacci gives a value", [&](const auto& value) {
                          if (value.to_string() !=
                              naive[static_cast<std::size_t>(i)].to_string()) {
                              all_match = false;
                          }
                      });
                  }
                  t.expect(all_match,
                           "fast-doubling F(n) matches naive iterative F(n) for n in 0..50");
                  t.expect(fibonacci(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("lucas",
              [](TestContext& t) {
                  t.expect(big_is(lucas(0), "2"), "L(0) = 2");
                  t.expect(big_is(lucas(1), "1"), "L(1) = 1");
                  t.expect(big_is(lucas(2), "3"), "L(2) = 3");
                  t.expect(big_is(lucas(10), "123"), "L(10) = 123");
                  t.expect(big_is(lucas(50), "28143753123"), "L(50) = 28143753123");
                  // Identity L(n) == F(n-1) + F(n+1) == 2 F(n+1) - F(n).
                  t.expect_that(zip_results(lucas(40), fibonacci(41), fibonacci(40)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first == second.add(second) .subtract(third);
                  }, "L(40) == 2 F(41) - F(40)");
                  t.expect(lucas(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("stirling_second",
              [](TestContext& t) {
                  t.expect(big_is(stirling_second(0, 0), "1"), "S(0, 0) = 1");
                  t.expect(big_is(stirling_second(4, 2), "7"), "S(4, 2) = 7");
                  t.expect(big_is(stirling_second(5, 3), "25"), "S(5, 3) = 25");
                  t.expect(big_is(stirling_second(10, 3), "9330"), "S(10, 3) = 9330");
                  t.expect(big_is(stirling_second(3, 0), "0"), "S(3, 0) = 0");
                  t.expect(big_is(stirling_second(3, 5), "0"), "S(3, 5) = 0 (k > n)");
                  // Row sum: sum_k S(n, k) == Bell(n).
                  BigInt row_sum{};
                  for (std::int64_t k = 0; k <= 10; ++k) {
                      t.with(stirling_second(10, k), "stirling_second gives a value", [&](const auto& value) {
                          row_sum = row_sum.add(value);
                      });
                  }
                  t.expect(row_sum == bell(10),
                           "sum_k S(10, k) == Bell(10)");
                  t.expect(stirling_second(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
                  t.expect(stirling_second(2, -1) == std::unexpected(MathError::domain_error),
                           "negative k is a domain error");
              })
        .test("stirling_first_unsigned",
              [](TestContext& t) {
                  t.expect(big_is(stirling_first_unsigned(0, 0), "1"), "c(0, 0) = 1");
                  t.expect(big_is(stirling_first_unsigned(4, 2), "11"), "c(4, 2) = 11");
                  t.expect(big_is(stirling_first_unsigned(4, 1), "6"), "c(4, 1) = 3! = 6");
                  t.expect(big_is(stirling_first_unsigned(4, 4), "1"), "c(4, 4) = 1");
                  t.expect(big_is(stirling_first_unsigned(3, 5), "0"), "c(3, 5) = 0 (k > n)");
                  // Row sum: sum_k c(n, k) == n!.
                  BigInt row_sum{};
                  for (std::int64_t k = 0; k <= 6; ++k) {
                      t.with(stirling_first_unsigned(6, k), "stirling_first_unsigned gives a value", [&](const auto& value) {
                          row_sum = row_sum.add(value);
                      });
                  }
                  t.expect(row_sum == factorial(6),
                           "sum_k c(6, k) == 6! = 720");
                  t.expect(stirling_first_unsigned(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
                  t.expect(stirling_first_unsigned(2, -1) == std::unexpected(MathError::domain_error),
                           "negative k is a domain error");
              })
        .test("bell",
              [](TestContext& t) {
                  t.expect(big_is(bell(0), "1"), "Bell(0) = 1");
                  t.expect(big_is(bell(1), "1"), "Bell(1) = 1");
                  t.expect(big_is(bell(2), "2"), "Bell(2) = 2");
                  t.expect(big_is(bell(5), "52"), "Bell(5) = 52");
                  t.expect(big_is(bell(10), "115975"), "Bell(10) = 115975");
                  t.expect(bell(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("partition_count",
              [](TestContext& t) {
                  const std::array<std::string_view, 11> expected{
                      "1", "1", "2", "3", "5", "7", "11", "15", "22", "30", "42"};
                  for (std::int64_t n = 0; n <= 10; ++n) {
                      t.expect(big_is(partition_count(n),
                                      expected[static_cast<std::size_t>(n)]),
                               "p(0..10) = 1,1,2,3,5,7,11,15,22,30,42");
                  }
                  t.expect(big_is(partition_count(50), "204226"), "p(50) = 204226");
                  t.expect(big_is(partition_count(100), "190569292"),
                           "p(100) = 190569292");
                  t.expect(partition_count(-1) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
              })
        .test("euler_number",
              [](TestContext& t) {
                  t.expect(big_is(euler_number(0), "1"), "E_0 = 1");
                  t.expect(big_is(euler_number(1), "0"), "E_1 = 0 (odd index)");
                  t.expect(big_is(euler_number(2), "-1"), "E_2 = -1");
                  t.expect(big_is(euler_number(3), "0"), "E_3 = 0 (odd index)");
                  t.expect(big_is(euler_number(4), "5"), "E_4 = 5");
                  t.expect(big_is(euler_number(6), "-61"), "E_6 = -61");
                  t.expect(big_is(euler_number(8), "1385"), "E_8 = 1385");
                  t.expect(big_is(euler_number(10), "-50521"), "E_10 = -50521");
                  t.expect(euler_number(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("subfactorial",
              [](TestContext& t) {
                  const std::array<std::string_view, 6> expected{"1", "0", "1", "2", "9", "44"};
                  for (std::int64_t n = 0; n <= 5; ++n) {
                      t.expect(big_is(subfactorial(n),
                                      expected[static_cast<std::size_t>(n)]),
                               "!0..!5 = 1,0,1,2,9,44");
                  }
                  t.expect(big_is(subfactorial(10), "1334961"), "!10 = 1334961");
                  // Identity n! == sum_k C(n,k) !k, exercised at n = 25 (25! is beyond int64).
                  BigInt s{};
                  for (std::int64_t k = 0; k <= 25; ++k) {
                      t.with(zip_results(binomial(25, k), subfactorial(k)), "binomial and subfactorial give values", [&](const auto& made) {
                          const auto& [first, second] = made;
                          s = s.add(first.multiply(
                              second));
                      });
                  }
                  t.expect(s == factorial(25),
                           "sum_k C(25,k) !k == 25! (exact beyond int64)");
                  t.expect(subfactorial(-1) == std::unexpected(MathError::domain_error),
                           "negative index is a domain error");
              })
        .test("eulerian_number",
              [](TestContext& t) {
                  t.expect(big_is(eulerian_number(0, 0), "1"), "<0,0> = 1");
                  t.expect(big_is(eulerian_number(1, 0), "1"), "<1,0> = 1");
                  const std::array<std::string_view, 3> row3{"1", "4", "1"};
                  for (std::int64_t k = 0; k < 3; ++k) {
                      t.expect(big_is(eulerian_number(3, k),
                                      row3[static_cast<std::size_t>(k)]),
                               "<3,0..2> = 1,4,1");
                  }
                  const std::array<std::string_view, 4> row4{"1", "11", "11", "1"};
                  for (std::int64_t k = 0; k < 4; ++k) {
                      t.expect(big_is(eulerian_number(4, k),
                                      row4[static_cast<std::size_t>(k)]),
                               "<4,0..3> = 1,11,11,1");
                  }
                  // Symmetry <n,k> == <n,n-1-k>.
                  t.expect_that(zip_results(eulerian_number(5, 1), eulerian_number(5, 3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "<5,1> == <5,3> (symmetry)");
                  // Row sum: sum_k <n,k> == n!.
                  BigInt row_sum{};
                  for (std::int64_t k = 0; k <= 5; ++k) {
                      t.with(eulerian_number(6, k), "eulerian_number gives a value", [&](const auto& value) {
                          row_sum = row_sum.add(value);
                      });
                  }
                  t.expect(row_sum == factorial(6),
                           "sum_k <6,k> == 6! = 720");
                  t.expect(big_is(eulerian_number(3, 5), "0"), "<3,5> = 0 (k >= n)");
                  t.expect(eulerian_number(-1, 0) == std::unexpected(MathError::domain_error),
                           "negative n is a domain error");
                  t.expect(eulerian_number(2, -1) == std::unexpected(MathError::domain_error),
                           "negative k is a domain error");
              })
        .test("cross_check_against_int64_combinatorics",
              [](TestContext& t) {
                  // Where the int64 module does not overflow, the BigInt result must equal
                  // it exactly (compared as decimal text).
                  bool fact_ok = true;
                  for (std::int64_t n = 0; n <= 20; ++n) {
                      if (!matches_i64(factorial(n), factorial_int64(n))) {
                          fact_ok = false;
                      }
                  }
                  t.expect(fact_ok, "factorial(n) matches int64 module for n in 0..20");

                  bool fib_ok = true;
                  for (std::int64_t n = 0; n <= 90; ++n) {
                      if (!matches_i64(fibonacci(n), fibonacci_int64(n))) {
                          fib_ok = false;
                      }
                  }
                  t.expect(fib_ok, "fibonacci(n) matches int64 module for n in 0..90");

                  bool cat_ok = true;
                  for (std::int64_t n = 0; n <= 15; ++n) {
                      if (!matches_i64(catalan(n), catalan_int64(n))) {
                          cat_ok = false;
                      }
                  }
                  t.expect(cat_ok, "catalan(n) matches int64 module for n in 0..15");

                  t.expect(matches_i64(binomial(52, 5), binomial_int64(52, 5)),
                           "binomial(52, 5) matches int64 module");
                  t.expect(matches_i64(binomial(30, 15), binomial_int64(30, 15)),
                           "binomial(30, 15) matches int64 module");
                  t.expect(matches_i64(binomial(62, 31), binomial_int64(62, 31)),
                           "binomial(62, 31) matches int64 module");

                  t.expect(matches_i64(stirling_second(9, 4), stirling_second_int64(9, 4)),
                           "stirling_second(9, 4) matches int64 module");

                  // falling_factorial mirrors the int64 permutations (falling factorial).
                  t.expect(matches_i64(falling_factorial(6, 4), permutations(6, 4)),
                           "falling_factorial(6, 4) matches int64 permutations(6, 4)");
                  // stirling_first_unsigned mirrors the int64 unsigned stirling_first.
                  t.expect(matches_i64(stirling_first_unsigned(7, 3), stirling_first_int64(7, 3)),
                           "stirling_first_unsigned(7, 3) matches int64 stirling_first_int64(7, 3)");
              })
        .test("arguments_that_cannot_be_computed",
              [](TestContext& t) {
                  const auto huge = std::int64_t{1} << 40;
                  t.expect(nimblecas::double_factorial(huge) == std::unexpected(nimblecas::MathError::overflow),
                           "refused, not run");
                  const auto f = nimblecas::falling_factorial(
                      std::numeric_limits<std::int64_t>::min(), 2);
                  // (-2^63)(-2^63 - 1) = 2^126 + 2^63
                  t.expect(f && f->to_string() == "85070591730234615875067023894796828672",
                           "the second factor lies outside int64");
              })
        .run();
}
