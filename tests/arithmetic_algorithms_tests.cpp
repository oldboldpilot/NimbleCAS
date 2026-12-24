// Known answers for nimblecas.arithmetic_algorithms. Sources: OEIS A003313 (shortest addition
// chains) and A003064 (the least numbers that need r steps), A007088-style conversions by hand,
// Knuth's examples of balanced ternary (208.3 has the integer part 10T01... for 208) and of the
// factorial system, the Zeckendorf form 100 = 89 + 8 + 3, and Python's integers for long products.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.arithmetic_algorithms;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::arithmetic;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
auto bigs(std::initializer_list<std::int64_t> xs) -> std::vector<BigInt> {
    return xs | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>();
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.arithmetic_algorithms")
        .test("long products",
              [](TestContext& t) {
                  // (2^64000 - 1)^2 = 2^128000 - 2^64001 + 1
                  const auto two = big(2);
                  const auto ones = two.pow(64000).subtract(big(1));
                  const auto square = two.pow(128000).subtract(two.pow(64001)).add(big(1));
                  t.expect(karatsuba_multiply(ones, ones) == square && transform_multiply(ones, ones.negate()) == square.negate() &&
                               fast_multiply(ones, ones) == square, "all ones");
                  t.expect(newton_divmod(square, ones) == std::pair{ones, BigInt{}}, "and back");
                  t.expect(newton_divmod(square.subtract(big(1)).negate(), ones) ==
                               std::pair{ones.subtract(big(1)).negate(), ones.subtract(big(1)).negate()}, "signs of divmod");
                  // Above every threshold: 6000 words by 12000.
                  const auto long_ones = two.pow(192000).subtract(big(1));
                  const auto long_square = two.pow(384000).subtract(two.pow(192001)).add(big(1));
                  t.expect(fast_multiply(long_ones, long_ones) == long_square && fast_divmod(long_square, long_ones) == std::pair{long_ones, BigInt{}}, "6000 words");
                  t.expect(newton_divmod(ones, BigInt{}) == std::unexpected(MathError::division_by_zero), "by zero");
              })
        .test("radix conversion",
              [](TestContext& t) {
                  t.expect(to_base(big(1000), 16) == Digits{8, 14, 3} && from_base(Digits{8, 14, 3}, 16) == big(1000), "hexadecimal");
                  const auto n = big(10).pow(20000).add(big(7));
                  const auto text = to_decimal(n);
                  t.expect(text.size() == 20001 && text.front() == '1' && text.back() == '7' && std::ranges::count(text, '0') == 19999, "10^20000 + 7");
                  t.expect(from_decimal(text) == n && from_decimal("-12") == big(-12) && !from_decimal("1x") && !from_decimal("-"), "parse");
                  t.expect(!to_base(big(-1), 2) && !to_base(big(1), 1) && !from_base(Digits{2}, 2), "refused");
              })
        .test("greatest common divisors",
              [](TestContext& t) {
                  t.expect(binary_gcd(big(40902), big(24140)) == big(34) && lehmer_gcd(big(24140), big(40902)) == big(34), "34");
                  t.expect(binary_gcd(big(0), big(-6)) == big(6) && lehmer_gcd(big(0), big(-6)) == big(6) && binary_gcd({}, {}).is_zero() && lehmer_gcd({}, {}).is_zero(), "zero");
                  // Neighbours in Fibonacci's sequence need the most divisions.
                  BigInt a = big(1);
                  BigInt b = big(1);
                  for (int i = 0; i < 5000; ++i) {
                      a = std::exchange(b, a.add(b));
                  }
                  const BigInt common = big(3).pow(300).multiply(big(2).pow(77));
                  t.expect(lehmer_gcd(a, b) == big(1) && binary_gcd(a, b) == big(1), "Fibonacci numbers");
                  t.expect(lehmer_gcd(a.multiply(common), b.multiply(common)) == common && binary_gcd(b.multiply(common), a.multiply(common).negate()) == common, "a common factor");
              })
        .test("number systems",
              [](TestContext& t) {
                  t.expect(to_balanced(big(208)) == SignedDigits{1, 0, -1, -1, 0, 1}, "208 = 243 - 27 - 9 + 1");
                  t.expect(to_balanced(big(-5), 5) == SignedDigits{0, -1} && !to_balanced(big(1), 4), "base 5");
                  t.expect(to_negative_base(big(-3)) == SignedDigits{1, 0, 1, 1} && to_negative_base(big(6)) == SignedDigits{0, 1, 0, 1, 1}, "base -2");
                  t.expect(nonadjacent_form(big(7)) == SignedDigits{-1, 0, 0, 1} && nonadjacent_form(big(-3)) == SignedDigits{1, 0, -1}, "7 = 8 - 1");
                  t.expect(to_factorial_base(big(463)) == std::vector<std::uint64_t>{1, 0, 1, 4, 3}, "463 = 3 5! + 4 4! + 3! + 1!");
                  t.expect(to_mixed_radix(big(100000), bigs({60, 60, 24, 7})) == bigs({40, 46, 3, 1}), "seconds, minutes, hours, days");
                  t.expect(!to_mixed_radix(big(6), bigs({2, 3})) && !from_mixed_radix(bigs({2}), bigs({2})) && !from_mixed_radix(bigs({0}), {}), "refused");
                  t.expect(to_fibonacci_base(big(100)) == std::vector<std::size_t>{11, 6, 4}, "Zeckendorf");
              })
        .test("residues",
              [](TestContext& t) {
                  const auto moduli = bigs({99, 98, 97});
                  t.with(residues_of(big(123456), moduli).and_then([&](const auto& value) { return garner_digits(value, moduli); }), "residues_of gives a value", [&](const auto& digits) {
                      t.expect(from_mixed_radix(digits, moduli) == big(123456), "three moduli");
                  });
                  t.expect(!garner_digits(bigs({0, 0}), bigs({4, 6})) && !residues_of(big(1), bigs({0})), "refused");
                  t.with(Montgomery::make(2305843009213693951), "make gives a value", [&](const auto& field) {
                      t.expect(field.power(3, 2305843009213693950) == 1 && field.decode(field.multiply(field.encode(1ULL << 60), field.encode(4))) == 2, "modulo 2^61 - 1");
                  });
                  t.expect_that(Montgomery::make(1), [&](const auto& value) { return !Montgomery::make(10) && value.power(5, 5) == 0; }, "modulus");
              })
        .test("addition chains",
              [](TestContext& t) {
                  const std::vector<std::size_t> lengths{0, 1, 2, 2, 3, 3, 4, 3, 4, 4, 5, 4, 5, 5, 5, 4, 5, 5, 6, 5, 6, 6, 6, 5, 6, 6, 6, 6, 7, 6};
                  for (std::size_t n = 1; n <= lengths.size(); ++n) {
                      t.expect_that(optimal_chain(n), [&](const auto& value) { return value.size() - 1 == lengths.at(n - 1); }, std::format("A003313({})", n));
                  }
                  std::size_t steps = 0;
                  for (const std::uint64_t n : {1, 2, 3, 5, 7, 11, 19, 29, 47, 71, 127}) {
                      t.expect_that(optimal_chain(n), [&](const auto& value) { return value.size() == ++steps; }, std::format("A003064: {}", n));
                  }
                  t.expect_that(optimal_chain(15), [&](const auto& value) {
                      return binary_chain(15) == AdditionChain{1, 2, 3, 6, 7, 14, 15} && value.size() == 6;
                  }, "15 by 3 and 5");
                  // The power tree misses the shortest chain at 77, 154 and 233 and at no other number up to 260.
                  std::vector<std::uint64_t> longer;
                  for (std::uint64_t n = 1; n <= 260; ++n) {
                      t.with(zip_results(power_tree_chain(n), optimal_chain(n)), "power_tree_chain and optimal_chain give values", [&](const auto& made) {
                          const auto& [first, second] = made;
                          if (first.size() != second.size()) {
                              longer.push_back(n);
                          }
                      });
                  }
                  t.expect(longer == std::vector<std::uint64_t>{77, 154, 233}, "A113945");
                  t.expect(power_tree_chain(23) == AdditionChain{1, 2, 3, 5, 10, 13, 23} && !power_tree_chain(0) &&
                               power_tree_chain(1ULL << 40) == std::unexpected(MathError::overflow), "power tree");
                  t.expect(!binary_chain(0) && !is_addition_chain(AdditionChain{1, 3}) && optimal_chain(1000003, 10) == std::unexpected(MathError::not_converged), "refused");
                  const auto times = [](std::int64_t a, std::int64_t b) { return a * b; };
                  t.expect(optimal_chain(15).and_then([&](const auto& value) { return power_by_chain(std::int64_t{3}, value, times); }) == 14348907, "3^15");
              })
        .test("further forms",
              [](TestContext& t) {
                  // (2^n - 1)^2 = 2^2n - 2^(n + 1) + 1, and the same with factors of different lengths.
                  const auto two = big(2);
                  const auto ones = [&](std::uint64_t n) { return two.pow(n).subtract(big(1)); };
                  t.expect(toom_multiply(ones(64000), ones(64000)) == two.pow(128000).subtract(two.pow(64001)).add(big(1)), "Toom and Cook");
                  t.expect(toom_multiply(ones(30000), ones(9000).negate()) == two.pow(39000).subtract(two.pow(30000)).subtract(two.pow(9000)).add(big(1)).negate() && toom_multiply(ones(9000), BigInt{}) == BigInt{} && toom_multiply(big(-3), big(7)) == big(-21), "other lengths and signs");
                  // 47 = 101 111 in base 2.
                  t.expect(windowed_chain(47, 3) == AdditionChain{1, 2, 3, 5, 7, 10, 20, 40, 47} && windowed_chain(47, 1) == binary_chain(47) && windowed_chain(1, 4) == AdditionChain{1}, "windows");
                  const auto refused = std::unexpected(MathError::domain_error);
                  t.expect(windowed_chain(0, 3) == refused && windowed_chain(5, 0) == refused && windowed_chain(5, 9) == refused, "no windows");
                  using Digits = std::vector<std::int64_t>;
                  t.expect(evaluate_digits(Digits{1, 0, -1, -1, 0, 1}, big(3)) == big(208) && evaluate_digits(Digits{1, 0, 1, 1}, big(-2)) == big(-3) && evaluate_digits(Digits{}, big(10)) == BigInt{} && evaluate_digits(Digits{7, 5}, BigInt{}) == big(7), "digits");
                  using Factorial = std::vector<std::uint64_t>;
                  t.expect(from_factorial_base(Factorial{1, 0, 1, 4, 3}) == big(463) && from_factorial_base(Factorial{}) == BigInt{} && from_factorial_base(Factorial{2}) == refused && from_factorial_base(Factorial{1, 3}) == refused, "463 = 3 5! + 4 4! + 3! + 1!");
              })
        .run();
}
