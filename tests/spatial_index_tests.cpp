// Tests for nimblecas.spatial_index: small cases by hand, and counts on lattices.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.spatial_index;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::spatial;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The points (i, j) with 0 <= i, j < n; (i, j) has the index n i + j.
auto lattice(std::size_t n) -> std::vector<Point> {
    std::vector<Point> out;
    for (std::size_t i = 0; i < n * n; ++i) {
        out.push_back({static_cast<double>(i / n), static_cast<double>(i % n)});
    }
    return out;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInfinity = std::numeric_limits<double>::infinity();

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spatial_index")
        .test("trees of points",
              [](TestContext& t) {
                  t.with(KdTree::make(lattice(10)), "make gives a value", [&](const auto& tree) {
                      t.expect(tree.within({.low = {2, 3}, .high = {3, 4.5}}) == Indices{23, 24, 33, 34}, "a box");
                      t.expect_that(tree.within_distance({5, 5}, 5), [&](const auto& value) {
                          return tree.within_distance({5, 5}, 1) == Indices{45, 54, 55, 56, 65} && value.size() == 79;
                      }, "circles");
                      t.expect_that(zip_results(tree.nearest({0.1, 0.2}, 3), tree.nearest({5, 5})), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.at(1).index == 1 && second == std::vector<Neighbour>{{.index = 55, .distance = 0}};
                      }, "neighbours");
                      t.expect_that(zip_results(tree.nearest({0, 0}, 1000), tree.nearest({0, 0}, 0)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return tree.nearest({-3, -4}) == std::vector<Neighbour>{{.index = 0, .distance = 5}} && first.size() == 100 && second.empty();
                      }, "how many");
                      t.expect(!KdTree::make({{1, 2}, {1}}) && !KdTree::make({{}}) && !KdTree::make({{kNaN}}) && !tree.nearest({1}) && !tree.within_distance({1, 1}, -1) && !tree.within({.low = {0, 0}, .high = {kInfinity, 1}}), "refused");
                  });
                  t.with(KdTree::make({}), "make gives a value", [&](const auto& got) {
                      t.expect_that(got.nearest({1, 2, 3}), [&](const auto& value) { return value.empty(); }, "no points");
                  });
              })
        .test("counting",
              [](TestContext& t) {
                  const auto points = lattice(100);
                  t.with(RangeTree::make(points), "make gives a value", [&](const auto& tree) {
                      t.expect(tree.count({.low = {10, 20}, .high = {29, 69.5}}) == 1000U && tree.count({.low = {-5, -5}, .high = {500, 500}}) == 10000U && tree.count({.low = {3, 3}, .high = {2, 9}}) == 0U, "rectangles");
                      t.expect(tree.within({.low = {7, 8}, .high = {8, 8}}) == Indices{708, 808}, "names");
                      t.expect(!RangeTree::make(std::vector<Point>{{1, 2, 3}}) && !tree.count({.low = {1}, .high = {2}}), "refused");
                  });
              })
        .test("intervals",
              [](TestContext& t) {
                  t.with(IntervalTree::make({{15, 20}, {10, 30}, {17, 19}, {5, 20}, {12, 15}, {30, 40}}), "make gives a value", [&](const auto& tree) {
                      t.expect_that(tree.containing(4), [&](const auto& value) {
                          return tree.containing(15) == Indices{0, 1, 3, 4} && tree.containing(30) == Indices{1, 5} && value.empty();
                      }, "points");
                      t.expect_that(tree.meeting(9, 8), [&](const auto& value) {
                          return tree.meeting(14, 16) == Indices{0, 1, 3, 4} && tree.meeting(21, 23) == Indices{1} && value.empty();
                      }, "intervals");
                      t.expect(!IntervalTree::make({{2, 1}}) && !IntervalTree::make({{kNaN, 1}}) && !tree.containing(kNaN), "refused");
                  });
              })
        .test("grid file",
              [](TestContext& t) {
                  t.with(GridFile::make(2, 4), "make gives a value", [&](auto grid) {
                      const auto points = lattice(20);
                      for (std::size_t i = 0; i < points.size(); ++i) {
                          t.expect(grid.insert(points[i], i) == true, "insert");
                      }
                      t.expect(grid.valid() && grid.size() == 400 && grid.buckets() >= 100 && grid.cells() >= grid.buckets(), "shape");
                      t.expect(grid.at({3, 4}) == std::vector<std::uint64_t>{64} && grid.within({.low = {1, 1}, .high = {2, 2}}) == std::vector<std::uint64_t>{21, 22, 41, 42}, "search");
                      t.expect(grid.insert({3, 4}, 64) == false && grid.insert({3, 4}, 7) == true && grid.at({3, 4})->size() == 2 && grid.erase({3, 4}, 64) == true && grid.erase({3, 4}, 64) == false, "names");
                      for (std::uint64_t i = 0; i < 50; ++i) {
                          t.expect(grid.insert({0.5, 0.5}, i) == true, "insert");
                      }
                      t.expect(grid.valid() && grid.at({0.5, 0.5})->size() == 50, "a bucket that cannot be split");
                      t.expect(!GridFile::make(0) && !GridFile::make(17) && !GridFile::make(2, 0) && !grid.insert({1, kNaN}, 0) && !grid.erase({1}, 0) && !grid.at({1e200, 0}), "refused");
                  });
              })
        .test("inverted file",
              [](TestContext& t) {
                  InvertedFile recipes;
                  t.expect(recipes.insert(1, {"flour", "sugar", "eggs"}) && recipes.insert(2, {"flour", "butter"}) && recipes.insert(3, {"sugar", "nuts"}) && !recipes.insert(3, {"sugar", "nuts", "eggs"}), "insert");
                  t.expect(recipes.with("sugar") == std::vector<std::uint64_t>{1, 3} && recipes.with("salt").empty() && recipes.keys_of(2) == std::set<std::string>{"butter", "flour"}, "lists");
                  t.expect(recipes.matching({"eggs"}, {"flour", "nuts"}, {"sugar"}).empty() && recipes.matching({"eggs", "sugar"}, {}, {"flour"}) == std::vector<std::uint64_t>{3} &&
                               recipes.matching({}, {"nuts", "butter"}) == std::vector<std::uint64_t>{2, 3} && recipes.matching({}).size() == 3, "combinations");
                  t.expect(recipes.erase(1) && !recipes.erase(1) && recipes.with("eggs") == std::vector<std::uint64_t>{3} && recipes.size() == 2, "erase");
              })
        .run();
}
