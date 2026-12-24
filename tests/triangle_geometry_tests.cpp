// Tests for nimblecas.triangle_geometry. The centres of the triangle with sides 13, 14, 15 are from the
// barycentric coordinates of Kimberling's encyclopedia, evaluated with sympy; the rest is by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.triangle_geometry;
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

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).transform([&](const auto& value) -> RootSum { return value; }).value_or(RootSum{}); }
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

}  // namespace

auto main() -> int {
    // Sides a = 15, b = 13, c = 14.
    const PlaneTriangle t0{at(0, 0), at(14, 0), at(5, 12)};
    const PlaneTriangle flat{at(0, 0), at(1, 1), at(2, 2)};
    const PlaneTriangle equal{at(0, 0), at(2, 0), PlanePoint{.x = z(1), .y = root(3)}};
    return TestSuite("nimblecas.triangle_geometry")
        .test("construction",
              [&](TestContext& t) {
                  t.expect(triangle_from_sides(z(15), z(13), z(14)) == t0 && triangle_from_sides(z(1), z(2), z(3)) == kDomain && triangle_from_sides(z(2), z(2), z(2)) == equal, "three sides");
                  t.expect(triangle_from_two_sides(z(13), {.cosine = z(5, 13), .sine = z(12, 13)}, z(14)) == t0 && triangle_from_two_sides(z(2), angle_of_steps(4), z(2)) == equal && triangle_from_two_sides(z(2), angle_of_steps(12), z(2)) == kDomain && triangle_from_two_sides(z(2), {.cosine = z(1), .sine = z(1)}, z(2)) == kDomain, "two sides");
                  // cos B = 3/5 for this triangle.
                  const PlaneAngle a{.cosine = z(5, 13), .sine = z(12, 13)};
                  const PlaneAngle b{.cosine = z(3, 5), .sine = z(4, 5)};
                  t.expect(triangle_from_one_side(a, z(14), b) == t0 && triangle_from_two_angles(a, b, z(15)) == t0 && triangle_from_one_side(angle_of_steps(8), z(1), angle_of_steps(4)) == kDomain && triangle_from_two_angles(angle_of_steps(8), angle_of_steps(4), z(1)) == kDomain, "one side");
                  const auto two = triangles_from_opposite_angle(z(7), z(8), angle_of_steps(4));  // b = 3 and 5
                  t.expect(two && two->size() == 2 && squared_distance(two->front()[0], two->front()[2]) == z(9) && squared_distance(two->back()[0], two->back()[2]) == z(25), "two triangles");
                  t.expect_that(zip_results(triangles_from_opposite_angle(z(1), z(2), angle_of_steps(2)), triangles_from_opposite_angle(z(1), z(3), angle_of_steps(2)), triangles_from_opposite_angle(z(3), z(2), angle_of_steps(2))), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first.size() == 1 && second.empty() && third.size() == 1 && triangles_from_opposite_angle(z(0), z(2), angle_of_steps(2)) == kDomain;
                  }, "one or none");
              })
        .test("measures",
              [&](TestContext& t) {
                  const auto m = triangle_measures(t0);
                  t.expect(m && m->sides == std::array{z(15), z(13), z(14)} && m->perimeter == z(42) && m->area == z(84) && m->inradius == z(4) && m->circumradius == z(65, 8), "13, 14, 15");
                  t.expect_that(zip_results(triangle_measures(equal), triangle_measures({t0[1], t0[0], t0[2]})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.area == root(3) && triangle_measures(flat) == kDomain && second.area == z(84);
                  }, "area");
                  t.expect_that(triangle_kind({at(0, 0), at(5, 1), at(9, 0)}), [&](const auto& value) {
                      return triangle_kind(t0) == TriangleKind{.angle = LargestAngle::acute, .equal_sides = 1} && triangle_kind({at(0, 0), at(1, 0), at(0, 1)}) == TriangleKind{.angle = LargestAngle::right, .equal_sides = 2} && triangle_kind(equal) == TriangleKind{.angle = LargestAngle::acute, .equal_sides = 3} && value.angle == LargestAngle::obtuse;
                  }, "kinds");
                  const PlaneTriangle mirrored{at(0, 0), at(5, -12), at(14, 0)};
                  t.expect(congruent_triangles(t0, mirrored) == true && congruent_triangles(t0, equal) == false && similar_triangles({at(0, 0), at(28, 0), at(10, 24)}, mirrored) == true && congruent_triangles({at(0, 0), at(28, 0), at(10, 24)}, t0) == false && similar_triangles(t0, equal) == false && similar_triangles(t0, flat) == kDomain, "relations");
              })
        .test("centres",
              [&](TestContext& t) {
                  const auto is = [&](TriangleCentre c, const RootSum& x, const RootSum& y) { return triangle_centre(t0, c) == PlanePoint{.x = x, .y = y}; };
                  using enum TriangleCentre;
                  t.expect(is(incentre, z(6), z(4)) && is(centroid, z(19, 3), z(4)) && is(circumcentre, z(7), z(33, 8)) && is(orthocentre, z(5), z(15, 4)) && is(nine_point_centre, z(6), z(63, 16)), "the first five");
                  t.expect(is(symmedian_point, z(1673, 295), z(1176, 295)) && is(gergonne_point, z(414, 73), z(288, 73)) && is(nagel_point, z(7), z(4)) && is(mittenpunkt, z(973, 146), z(294, 73)) && is(spieker_centre, z(13, 2), z(4)) && is(feuerbach_point, z(6), z(8)) && is(de_longchamps_point, z(9), z(9, 2)), "seven more");
                  t.expect(is(first_isogonic_centre, z(13727, 2353) - root(3).scale(q(224, 2353)), z(18816, 2353) - root(3).scale(q(5523, 2353))) && is(first_isodynamic_point, z(-99169, 2353) + root(3).scale(q(65856, 2353)), z(-2352, 2353) + root(3).scale(q(6867, 2353))), "with roots");
                  t.expect(is(excentre_a, z(21), z(14)) && triangle_centre(equal, feuerbach_point) == kDomain && triangle_centre(flat, incentre) == kDomain && triangle_centre(equal, nagel_point) == triangle_centre(equal, centroid), "excentre, and none");
                  // The Fermat point of a triangle with an angle of 120 degrees is that corner.
                  const PlaneTriangle wide{at(0, 0), at(2, 0), PlanePoint{.x = z(-1), .y = root(3)}};
                  t.expect(triangle_centre(wide, first_isogonic_centre) == at(0, 0), "120 degrees");
              })
        .test("points",
              [&](TestContext& t) {
                  t.expect(barycentric_point(t0, {z(1), z(1), z(2)}) == plane_point(q(6), q(6)) && barycentric_point(t0, {z(1), z(1), z(-2)}) == kDomain && barycentric_weights(t0, at(6, 6)) == std::array{z(1, 4), z(1, 4), z(1, 2)}, "barycentric");
                  t.expect(isogonal_conjugate(t0, plane_point(q(7), q(33, 8))) == plane_point(q(5), q(15, 4)) && isogonal_conjugate(t0, at(7, 0)) == kDomain && isogonal_conjugate(t0, at(0, 0)) == kDomain, "circumcentre and orthocentre");
                  const auto touch = pedal_triangle(t0, at(6, 4));  // the points of contact of the incircle
                  t.expect(touch && (*touch)[2] == at(6, 0) && (*touch)[1] == plane_point(q(30, 13), q(72, 13)) && (*touch)[0] == plane_point(q(46, 5), q(32, 5)), "pedal triangle");
              })
        .test("circles",
              [&](TestContext& t) {
                  using enum TriangleCircle;
                  t.expect(triangle_circle(t0, circumcircle) == PlaneCircle{.centre = plane_point(q(7), q(33, 8)), .squared_radius = z(4225, 64)} && triangle_circle(t0, incircle) == PlaneCircle{.centre = at(6, 4), .squared_radius = z(16)} && triangle_circle(t0, nine_point_circle) == PlaneCircle{.centre = plane_point(q(6), q(63, 16)), .squared_radius = z(4225, 256)}, "three circles");
                  // Radii 84 / (s - a) = 14, 84 / (s - b) = 21 / 2 and 84 / (s - c) = 12.
                  t.expect_that(zip_results(triangle_circle(t0, excircle_b), triangle_circle(t0, excircle_c)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return triangle_circle(t0, excircle_a) == PlaneCircle{.centre = at(21, 14), .squared_radius = z(196)} && first.squared_radius == z(441, 4) && second.squared_radius == z(144) && triangle_circle(flat, incircle) == kDomain;
                  }, "excircles");
                  t.expect_that(euler_line(t0), [&](const auto& value) {
                      return side_of_line(value, plane_point(q(7), q(33, 8))) == 0 && !euler_line(equal) && !euler_line(flat);
                  }, "Euler's line");
              })
        .run();
}
