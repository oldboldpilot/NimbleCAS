// Tests for nimblecas.computational_geometry. Figures worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.computational_geometry;
import nimblecas.computational_geometry.place;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Points = std::vector<Point>;
using Names = std::vector<std::size_t>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
constexpr std::int64_t kFar = std::int64_t{1} << 29;

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.computational_geometry")
        .test("signs",
              [](TestContext& t) {
                  t.expect(orientation({0, 0}, {1, 0}, {1, 1}) == 1 && orientation({0, 0}, {1, 1}, {1, 0}) == -1 && orientation({0, 0}, {2, 2}, {5, 5}) == 0, "turns");
                  t.expect(in_circle({0, 0}, {2, 0}, {2, 2}, {1, 1}) == 1 && in_circle({2, 2}, {2, 0}, {0, 0}, {0, 2}) == 0 && in_circle({2, 2}, {2, 0}, {0, 0}, {3, 3}) == -1 && !in_circle({0, 0}, {1, 1}, {2, 2}, {0, 1}), "circle");
                  // A corner of the largest square moved by one unit.
                  t.expect(in_circle({-kFar, -kFar}, {kFar, -kFar}, {kFar, kFar}, {-kFar, kFar}) == 0 && in_circle({-kFar, -kFar}, {kFar, -kFar}, {kFar, kFar}, {-kFar, kFar - 1}) == 1 && !orientation({kFar + 1, 0}, {0, 0}, {0, 0}), "large");
                  t.expect(segments_meet({0, 0}, {4, 4}, {0, 4}, {4, 0}) == true && segments_meet({0, 0}, {1, 1}, {2, 2}, {3, 3}) == false && segments_meet({0, 0}, {2, 0}, {1, 0}, {1, 5}) == true, "segments");
              })
        .test("points",
              [](TestContext& t) {
                  const Points square{{0, 0}, {2, 0}, {1, 1}, {2, 2}, {0, 2}, {1, 0}, {0, 0}};
                  t.expect_that(convex_hull({}), [&](const auto& value) {
                      return convex_hull(square) == Names{0, 1, 3, 4} && convex_hull(Points{{3, 3}, {1, 1}, {2, 2}}) == Names{1, 0} && value.empty();
                  }, "hull");
                  t.expect(closest_pair(square) == PointPair{.first = 0, .second = 6, .squared_distance = 0} && farthest_pair(Points{{0, 0}, {2, 0}, {5, 1}, {1, 2}}) == PointPair{.first = 0, .second = 2, .squared_distance = 26}, "pairs");
                  t.expect_that(farthest_pair(Points{{-kFar, -kFar}, {kFar, kFar}}), [&](const auto& value) {
                      return !closest_pair(Points{{0, 0}}) && value.squared_distance == std::uint64_t{1} << 61;
                  }, "limits");
              })
        .test("triangulations",
              [](TestContext& t) {
                  // A flat rhombus takes its short diagonal.
                  const Points rhombus{{0, 0}, {5, -1}, {10, 0}, {5, 1}};
                  t.expect_that(delaunay_triangulation(Points{{0, 0}, {1, 1}, {2, 2}}), [&](const auto& value) {
                      return delaunay_triangulation(rhombus) == std::vector<Triangle>{{0, 1, 3}, {1, 2, 3}} && value.empty() && !delaunay_triangulation(Points{{0, 0}, {0, 0}});
                  }, "rhombus");
                  // The centre of 0, 1, 3 is (13/5, 0).
                  t.with(voronoi_edges(rhombus), "voronoi_edges gives a value", [&](const auto& edges) {
                      const auto middle = std::ranges::find_if(edges, [](const VoronoiEdge& e) { return e.first == 1 && e.second == 3; });
                      t.expect(edges.size() == 5 && middle != edges.end() && middle->left == ExactPoint{.x = q(13, 5), .y = q(0)} && middle->right == ExactPoint{.x = q(37, 5), .y = q(0)} && edges.front().right == std::nullopt && edges.front().left.has_value(), "regions");
                  });
                  t.expect_that(zip_results(voronoi_edges(Points{{0, 0}, {2, 0}, {2, 2}, {0, 2}}), voronoi_edges(Points{{4, 0}, {0, 0}, {2, 0}})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.size() == 4 && second.size() == 2;
                  }, "square and line");
              })
        .test("polygons",
              [](TestContext& t) {
                  const Points arrow{{0, 0}, {4, 4}, {0, 2}, {-4, 4}};
                  t.expect(is_simple_polygon(arrow) == true && twice_area(arrow) == 16 && is_simple_polygon(Points{{0, 0}, {2, 2}, {2, 0}, {0, 2}}) == false && is_simple_polygon(Points{{0, 0}, {1, 0}, {2, 0}, {0, 2}}) == false && !twice_area(Points{{0, 0}, {1, 1}}), "arrow");
                  t.expect(locate(arrow, {0, 1}) == Place::inside && locate(arrow, {0, 3}) == Place::outside && locate(arrow, {2, 3}) == Place::boundary && locate(arrow, {-9, 0}) == Place::outside, "places");
                  t.expect(triangulate_polygon(arrow) == std::vector<Triangle>{{0, 1, 2}, {0, 2, 3}} && !triangulate_polygon(Points{{0, 0}, {2, 2}, {2, 0}, {0, 2}}), "triangles");
                  // Twice the area is 16, with 4 + 2 + 2 + 4 points on the sides.
                  t.expect(count_lattice_points(arrow) == LatticePoints{.inside = 3, .boundary = 12}, "Pick");
              })
        .run();
}
