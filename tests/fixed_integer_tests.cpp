// Tests with known answers for nimblecas.fixed_integer.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.fixed_integer;
import nimblecas.testing;

using nimblecas::FixedInteger;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr std::uint64_t kAll = std::numeric_limits<std::uint64_t>::max();
using Three = FixedInteger<3>;
constexpr auto three(std::uint64_t low, std::uint64_t middle, std::uint64_t high) -> Three {
    return Three{std::array{low, middle, high}};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fixed_integer")
        .test("carries_run_through_all_words",
              [](TestContext& t) {
                  Three x = three(kAll, kAll, kAll);
                  t.expect(x.add(Three{1}) == 1 && x.is_zero(), "2^192 - 1 + 1");
                  t.expect(x.subtract(Three{1}) == 1 && x == three(kAll, kAll, kAll), "0 - 1");
                  t.expect(three(0, 0, 1) - Three{1} == three(kAll, kAll, 0), "2^128 - 1");
              })
        .test("the_largest_square",
              [](TestContext& t) {
                  // (2^192 - 1)^2 = 2^384 - 2^193 + 1.
                  const auto p = three(kAll, kAll, kAll) * three(kAll, kAll, kAll);
                  t.expect(p.words() == std::array<std::uint64_t, 6>{1, 0, 0, kAll - 1, kAll, kAll}, "the words");
              })
        .test("shifts",
              [](TestContext& t) {
                  const Three x = three(1, 2, 3);
                  t.expect((x << 0) == x && (x >> 0) == x, "by 0");
                  t.expect((x << 64) == three(0, 1, 2) && (x >> 64) == three(2, 3, 0), "by a word");
                  t.expect((x << 191) == three(0, 0, std::uint64_t{1} << 63), "to the highest bit");
                  t.expect((x << 192).is_zero() && (x >> 192).is_zero() && (x << 1000).is_zero(), "by all bits and more");
                  t.expect((x >> 129) == Three{1}, "by 129");
              })
        .test("order_and_zeros",
              [](TestContext& t) {
                  t.expect(three(kAll, 0, 1) < three(0, 1, 1) && three(5, 6, 7) == three(5, 6, 7), "the highest word decides");
                  t.expect(Three{}.leading_zeros() == 192 && Three{1}.leading_zeros() == 191, "leading zeros");
                  t.expect(three(1, 2, 3).highest() == 3, "the highest word");
              })
        .test("a_product_that_is_too_large",
              [](TestContext& t) {
                  Three x{5};
                  // 5 - 7 (2^64 - 1) = 12 - 7 * 2^64.
                  t.expect(x.subtract_product(Three{7}, kAll) == 1 && x == three(12, kAll - 6, kAll), "one is missing above");
              })
        .test("montgomery",
              [](TestContext& t) {
                  // Modulo 7: 2^64 = 2, so 3 * 5 / 2^64 = 1 / 2 = 4.
                  using One = FixedInteger<1>;
                  const One n{7};
                  t.expect(One::montgomery_inverse(n) * 7 == kAll, "7 times the inverse is -1");
                  t.expect(One::montgomery_product(One{3}, One{5}, n, One::montgomery_inverse(n)) == One{4}, "3 * 5 / 2^64 mod 7");
              })
        .run();
}
