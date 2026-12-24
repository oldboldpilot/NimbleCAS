// Tests for nimblecas.evolutionary_trees, with the example of five leaves of the article "Neighbor joining" of
// Wikipedia, and figures by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.evolutionary_trees;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::evolution;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n(std::int64_t x) -> BigRational { return BigRational::from_int(x); }
auto table(const std::vector<std::vector<std::int64_t>>& rows) -> Distances {
    Distances out;
    for (const auto& row : rows) {
        out.emplace_back();
        std::ranges::for_each(row, [&](std::int64_t x) { out.back().push_back(n(x)); });
    }
    return out;
}
// Four leaves, a and b on one side.
auto quartet(std::size_t a, std::size_t b, std::size_t c, std::size_t d) -> Tree {
    return {.leaves = 4, .nodes = 6, .branches = {{a, 4, n(1)}, {b, 4, n(1)}, {4, 5, n(1)}, {c, 5, n(1)}, {d, 5, n(1)}}};
}

}  // namespace

auto main() -> int {
    const Distances five = table({{0, 5, 9, 9, 8}, {5, 0, 10, 10, 9}, {9, 10, 0, 8, 7}, {9, 10, 8, 0, 3}, {8, 9, 7, 3, 0}});
    return TestSuite("nimblecas.evolutionary_trees")
        .test("joining",
              [&](TestContext& t) {
                  const Tree want{.leaves = 5, .nodes = 8, .branches = {{0, 5, n(2)}, {1, 5, n(3)}, {5, 6, n(3)}, {2, 6, n(4)}, {6, 7, n(2)}, {3, 7, n(2)}, {7, 4, n(1)}}};
                  t.expect(neighbour_joining(five) == want && leaf_distances(want) == five && is_tree_metric(five) == true && is_ultrametric(five) == false, "five leaves");
                  t.expect_that(neighbour_joining(table({{0, 3}, {3, 0}})), [&](const auto& value) {
                      return neighbour_joining(table({{0}})) == Tree{.leaves = 1, .nodes = 1, .branches = {}} && value.branches.size() == 1 && !neighbour_joining({}) && !neighbour_joining(table({{1}})) && !neighbour_joining(table({{0, 1}, {2, 0}}));
                  }, "small");
                  // Four corners of a square, by its sides.
                  t.expect(is_tree_metric(table({{0, 1, 2, 1}, {1, 0, 1, 2}, {2, 1, 0, 1}, {1, 2, 1, 0}})) == false && is_ultrametric(table({{0, 2, 6}, {2, 0, 6}, {6, 6, 0}})) == true, "not a tree");
              })
        .test("changes",
              [](TestContext& t) {
                  const std::vector<std::uint64_t> states{7, 7, 9, 9};
                  t.expect_that(fewest_changes(quartet(0, 2, 1, 3), states), [&](const auto& value) {
                      return fewest_changes(quartet(0, 1, 2, 3), states) == Ancestors{.changes = 1, .states = {7, 7, 9, 9, 7, 9}} && value.changes == 2 && !fewest_changes(quartet(0, 1, 2, 3), {});
                  }, "two trees");
              })
        .test("splits",
              [](TestContext& t) {
                  t.expect(splits(quartet(0, 1, 2, 3)) == std::vector<std::vector<std::size_t>>{{2, 3}} && split_distance(quartet(0, 1, 2, 3), quartet(0, 2, 1, 3)) == 2 && split_distance(quartet(0, 1, 2, 3), quartet(3, 2, 0, 1)) == 0, "quartets");
                  Tree broken = quartet(0, 1, 2, 3);
                  broken.branches.back().first = 2;
                  t.expect(!splits(broken) && !leaf_distances(broken) && !leaf_distances(Tree{}) && !leaf_distances({.leaves = 2, .nodes = std::size_t{1} << 60, .branches = {}}), "refused");
              })
        .run();
}
