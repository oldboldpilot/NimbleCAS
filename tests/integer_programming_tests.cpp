// Tests for nimblecas.integer_programming. Programs and answers are worked out by hand, or follow from
// a formula that is named.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.integer_programming;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::integer_programming;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Numbers = std::vector<std::int64_t>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto solve(IntegerProgram p) -> IntegerSolution { return maximize_integer(p).transform([&](const auto& value) -> IntegerSolution { return value; }).value_or(IntegerSolution{}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.integer_programming")
        .test("branch and cut",
              [](TestContext& t) {
                  // 5x + 4y with 6x + 4y <= 24 and x + 2y <= 6: (3, 3/2) with 21, integers (4, 0) with 20.
                  const IntegerProgram p{.rows = {{6, 4}, {1, 2}}, .bounds = {24, 6}, .objective = {5, 4}, .continuous = {}};
                  t.expect(solve(p).outcome == Outcome::optimal && solve(p).x == std::vector{q(4), q(0)} && solve(p).value == q(20), "integers");
                  t.expect_that(maximize_relaxation(p), [&](const auto& value) { return value.x == std::vector{q(3), q(3, 2)} && value.value == q(21); }, "relaxation");
                  IntegerProgram mixed = p;
                  mixed.continuous = {false, true};
                  t.expect(solve(mixed).x == std::vector{q(3), q(3, 2)}, "x is an integer already");
                  mixed.continuous = {true, false};
                  // y = 1: x = 10/3 gives 62/3; y = 0: 20.
                  t.expect(solve(mixed).value == q(62, 3), "y is an integer");
                  // y is at most 11/2 + 3x and 9 - 4x: 5 for x = 1, which is seen first, and 11/2 for x = 0.
                  const IntegerProgram close{.rows = {{-6, 2}, {4, 1}}, .bounds = {11, 9}, .objective = {0, 1}, .continuous = {false, true}};
                  t.expect_that(maximize_integer(close, {.rounds_first = 0, .rounds_later = 0}), [&](const auto& value) {
                      return value.value == q(11, 2);
                  }, "half a unit better");
              })
        .test("other outcomes",
              [](TestContext& t) {
                  t.expect_that(maximize_relaxation({.rows = {{2}, {-2}}, .bounds = {1, -1}, .objective = {1}, .continuous = {}}), [&](const auto& value) {
                      return solve({.rows = {{2}, {-2}}, .bounds = {1, -1}, .objective = {1}, .continuous = {}}).outcome == Outcome::infeasible && value.value == q(1, 2);
                  }, "2x = 1");
                  t.expect(solve({.rows = {{-1, 0}}, .bounds = {-2}, .objective = {1, 1}, .continuous = {}}).outcome == Outcome::unbounded, "no limit");
                  t.expect(solve({.rows = {{1}, {-1}}, .bounds = {1, -2}, .objective = {0}, .continuous = {}}).outcome == Outcome::infeasible, "2 <= x <= 1");
                  // 2x - 2y = 1 has a line of solutions, but no integers: it ends by the limit or a cut.
                  const auto parity = solve({.rows = {{2, -2}, {-2, 2}}, .bounds = {1, -1}, .objective = {1, 0}, .continuous = {}});
                  t.expect(parity.outcome == Outcome::infeasible || parity.outcome == Outcome::stopped, "parity");
                  t.expect_that(maximize_integer({.rows = {{6, 4}, {1, 2}}, .bounds = {24, 6}, .objective = {5, 4}, .continuous = {}}, {.steps = 1}), [&](const auto& value) {
                      return value.outcome == Outcome::stopped;
                  }, "one step");
                  t.expect(!maximize_integer({.rows = {{1}}, .bounds = {}, .objective = {1}, .continuous = {}}) && !maximize_integer({.rows = {}, .bounds = {}, .objective = Numbers(201), .continuous = {}}) && solve({}).outcome == Outcome::optimal, "refused");
              })
        .test("knapsacks",
              [](TestContext& t) {
                  t.expect(bounded_knapsack(Numbers{3, 4, 5}, Numbers{4, 5, 7}, std::vector<std::uint64_t>{2, 1, 1}, 11) == Load{.copies = {2, 0, 1}, .value = 15}, "3 + 3 + 5");
                  t.expect(unbounded_knapsack(Numbers{3, 4}, Numbers{4, 6}, 10) == Load{.copies = {2, 1}, .value = 14}, "3 + 3 + 4");
                  t.expect_that(bounded_knapsack(Numbers{0, 1}, Numbers{3, 1}, std::vector<std::uint64_t>{5, 9}, 2), [&](const auto& value) {
                      return value.value == 17 && !unbounded_knapsack(Numbers{0}, Numbers{3}, 2);
                  }, "no weight");
                  t.expect(!bounded_knapsack(Numbers{0}, Numbers{std::numeric_limits<std::int64_t>::max()}, std::vector<std::uint64_t>{2}, 2) && !unbounded_knapsack(Numbers{1}, Numbers{1}, -1) && !unbounded_knapsack(Numbers{1}, Numbers{1}, 1 << 26), "refused");
                  constexpr std::int64_t kLarge = 1000000000000;
                  t.expect(knapsack_by_halves(Numbers{3 * kLarge, 4 * kLarge, 5 * kLarge}, Numbers{30, 50, 60}, 8 * kLarge) == Load{.copies = {1, 0, 1}, .value = 90}, "by halves");
                  // Powers of 3: each sum in one way.
                  Numbers powers;
                  for (std::int64_t p = 1; powers.size() < 36; p *= 3) {
                      powers.push_back(p);
                  }
                  t.expect_that(zip_results(subset_with_sum(powers, powers[1] + powers[20] + powers[35]), subset_with_sum(powers, 2)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == std::vector<std::size_t>{1, 20, 35} && second.has_value() == false;
                  }, "powers of 3");
                  t.expect_that(subset_with_sum(Numbers{5, -3, 8}, 2), [&](const auto& value) {
                      return value == std::vector<std::size_t>{0, 1} && !subset_with_sum(Numbers(41), 0);
                  }, "signs");
              })
        .test("bins",
              [](TestContext& t) {
                  // Large items first take 3 bins (5 4, 4 3 .. ), the best way 2: 5 + 3 + 2 and 4 + 4 + 2.
                  t.with(pack_bins(Numbers{5, 4, 4, 3, 2, 2}, 10), "pack_bins gives a value", [&](const auto& two) {
                      t.expect(two.bins.size() == 2 && two.is_optimal, "two bins");
                  });
                  t.expect_that(zip_results(pack_bins(Numbers{7, 7, 4, 4}, 10), pack_bins({}, 10)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return fewest_bins_bound(Numbers{6, 6, 6}, 10) == 3U && fewest_bins_bound(Numbers{7, 7, 4, 4}, 10) == 4U - 1U && first.bins.size() == 3 && second.bins.empty();
                  }, "bounds");
                  // The two of size 9 leave no room for a 4, and three of these need two bins.
                  t.expect(fewest_bins_bound(Numbers{9, 4, 9, 4, 4}, 10) == 4U, "no room beside 9");
                  t.expect(!pack_bins(Numbers{11}, 10) && !pack_bins(Numbers{0}, 10) && !pack_bins(Numbers(1001, 1), 10), "refused");
              })
        .test("coins",
              [](TestContext& t) {
                  t.expect_that(zip_results(fewest_coins(Numbers{1, 5, 10, 25}, 63), fewest_coins(Numbers{1, 3, 4}, 6), fewest_coins(Numbers{4, 6}, 9)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first == std::vector<std::uint64_t>{3, 0, 1, 2} && second == std::vector<std::uint64_t>{0, 2, 0} && third.has_value() == false;
                  }, "fewest");
                  // For two coins the largest is ab - a - b (Sylvester); 43 for boxes of 6, 9 and 20.
                  t.expect(largest_unpayable(Numbers{7, 11}) == 59 && largest_unpayable(Numbers{6, 9, 20}) == 43 && largest_unpayable(Numbers{1, 5}) == -1 && !largest_unpayable(Numbers{4, 6}) && !largest_unpayable({}), "largest");
              })
        .run();
}
