// Tests for nimblecas.polygon_geometry. Area, centroid and length of the pentagon are from shapely, its
// moments from integration with sympy over three triangles; the rest is by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.polygon_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Points = std::vector<PlanePoint>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).transform([&](const auto& value) -> RootSum { return value; }).value_or(RootSum{}); }
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kOverflow = std::unexpected(MathError::overflow);

}  // namespace

auto main() -> int {
    const Points pentagon{at(0, 0), at(6, 0), at(6, 4), at(3, 1), at(1, 5)};
    const Points backwards{pentagon.rbegin(), pentagon.rend()};
    const Points bow{at(0, 0), at(2, 2), at(2, 0), at(0, 2)};
    // A star with five points: its middle is counted twice.
    const Points star{at(0, 5), at(3, -4), at(-5, 2), at(5, 2), at(-3, -4)};
    return TestSuite("nimblecas.polygon_geometry")
        .test("shape",
              [&](TestContext& t) {
                  t.expect(is_simple_outline(pentagon) == true && is_simple_outline(bow) == false && is_simple_outline(star) == false && is_simple_outline(Points{at(0, 0), at(1, 0), at(2, 0), at(0, 2)}) == false && is_simple_outline(Points{at(0, 0), at(1, 0)}) == kDomain, "simple");
                  t.expect(is_simple_outline(Points{at(0, 0), at(4, 0), at(4, 4), at(2, 0), at(0, 4)}) == false, "a corner on another side");
                  t.expect(is_convex_outline(pentagon) == false && is_convex_outline(Points{at(0, 0), at(0, 2), at(3, 3), at(2, 0)}) == true && is_convex_outline(star) == false, "convex");
                  t.expect(tidy_outline(Points{at(2, 2), at(2, 1), at(2, 0), at(2, 0), at(1, 0), at(0, 0), at(0, 2)}) == Points{at(0, 0), at(2, 0), at(2, 2), at(0, 2)} && tidy_outline(bow) == kDomain, "tidy");
                  const auto v = inner_angles(Points{at(0, 0), at(2, 0), at(2, 2), at(1, 1), at(0, 2)});
                  t.expect(v && v->size() == 5 && (*v)[0] == angle_of_steps(6) && (*v)[2] == angle_of_steps(3) && (*v)[3] == angle_of_steps(18) && inner_angles(bow) == kDomain, "angles");
                  t.expect_that(zip_results(inner_angles(backwards), inner_angles(pentagon)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.front() == second.back();
                  }, "the other sense");
              })
        .test("winding",
              [&](TestContext& t) {
                  t.expect(winding_counts(star, at(0, 0)) == WindingCounts{.turns = -2, .crossings = 2} && winding_counts(star, at(0, 4)) == WindingCounts{.turns = -1, .crossings = 1} && winding_counts(star, at(9, 0)) == WindingCounts{} && winding_counts(star, at(0, 2)) == kDomain, "a star");
                  // The ray meets the corner (3, 1), between two sides above it: both count.
                  t.expect(winding_counts(pentagon, at(-1, 1)) == WindingCounts{.turns = 0, .crossings = 4} && winding_counts(pentagon, at(1, 1)) == WindingCounts{.turns = 1, .crossings = 3}, "through a corner");
              })
        .test("measures",
              [&](TestContext& t) {
                  t.expect(polygon_area(pentagon) == z(16) && polygon_area(backwards) == z(-16) && polygon_area(bow) == z(0), "area");
                  // 6 + 4 + 3 sqrt(2) + 2 sqrt(5) + sqrt(26) = 23.8137961...
                  t.expect(polygon_perimeter(pentagon) == z(10) + root(18) + root(20) + root(26), "perimeter");
                  t.expect(polygon_centroid(pentagon) == plane_point(q(145, 48), q(25, 16)) && polygon_centroid(backwards) == polygon_centroid(pentagon) && polygon_centroid(bow) == kDomain, "centroid");
                  t.expect(polygon_moment(pentagon, 2, 0) == z(599, 3) && polygon_moment(pentagon, 1, 1) == z(218, 3) && polygon_moment(backwards, 0, 2) == z(173, 3) && polygon_moment(pentagon, 3, 2) == z(48713, 15) && polygon_moment(pentagon, 5, 0) == z(516493, 21), "moments");
                  t.expect(polygon_moment(pentagon, 20, 5) == kOverflow && polygon_moment(pentagon, std::numeric_limits<std::size_t>::max(), 1) == kOverflow && polygon_moment(bow, 1, 0) == kDomain, "limits");
                  // b h^3 / 12 for a rectangle about its centre.
                  t.expect_that(second_moments(pentagon, plane_point(q(145, 48), q(25, 16))), [&](const auto& value) {
                      return second_moments(Points{at(1, 1), at(7, 1), at(7, 3), at(1, 3)}, at(4, 2)) == SecondMoments{.about_x = z(4), .about_y = z(36), .product = z(0)} && value.about_x == z(893, 48);
                  }, "second moments");
              })
        .test("regular",
              [&](TestContext& t) {
                  t.expect(regular_outline(at(0, 0), at(1, 0), 4) == Points{at(1, 0), at(0, 1), at(-1, 0), at(0, -1)}, "square");
                  // n sin(2 pi / n) / 2: 3 sqrt(3) / 2, 2 sqrt(2) and 3 for 6, 8 and 12 corners.
                  t.expect_that(zip_results(regular_outline(at(2, 1), at(3, 1), 6), regular_outline(at(0, 0), at(0, 1), 8), regular_outline(at(0, 0), at(0, 1), 12)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return polygon_area(first) == root(3).scale(q(3, 2)) && polygon_area(second) == root(8) && polygon_area(third) == z(3);
                  }, "areas");
                  t.expect(regular_outline(at(0, 0), at(1, 0), 5) == std::unexpected(MathError::not_implemented) && regular_outline(at(0, 0), at(1, 0), 2) == kDomain && regular_outline(at(0, 0), at(0, 0), 3) == kDomain && regular_outline(at(0, 0), at(1, 0), std::numeric_limits<std::size_t>::max()) == std::unexpected(MathError::not_implemented), "limits");
              })
        .test("enclosing",
              [&](TestContext& t) {
                  t.expect(plane_bounds(pentagon) == PlaneBounds{.low = at(0, 0), .high = at(6, 5)} && plane_bounds({}) == kDomain, "bounds");
                  // The diameter from (0, 0) to (6, 4) leaves (1, 5) inside; an obtuse and an acute triangle.
                  t.expect(smallest_circle(pentagon) == PlaneCircle{.centre = at(3, 2), .squared_radius = z(13)} && smallest_circle(Points{at(0, 0), at(4, 1), at(8, 0)}) == PlaneCircle{.centre = at(4, 0), .squared_radius = z(16)} && smallest_circle(Points{at(0, 0), at(14, 0), at(5, 12)}) == PlaneCircle{.centre = plane_point(q(7), q(33, 8)), .squared_radius = z(4225, 64)}, "circle");
                  t.expect(smallest_circle(Points{at(1, 1), at(1, 1)}) == PlaneCircle{.centre = at(1, 1), .squared_radius = z(0)} && smallest_circle({}) == kDomain && smallest_circle(Points(2001, at(0, 0))) == kOverflow, "one point, none, and too many");
              })
        .run();
}
