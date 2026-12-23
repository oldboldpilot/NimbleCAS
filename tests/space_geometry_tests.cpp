// Tests for nimblecas.space_geometry. The sphere, the areas, the inradius, the common line, the foot and
// the distance of the skew lines are from sympy, the solid angle from integration with mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.space_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value(); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).value(); }
auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

}  // namespace

auto main() -> int {
    const SpacePoint o = at(0, 0, 0);
    const SpaceTetrahedron t4{o, at(4, 0, 0), at(1, 3, 0), at(1, 1, 5)};
    const SpaceTetrahedron regular{at(1, 1, 1), at(1, -1, -1), at(-1, 1, -1), at(-1, -1, 1)};
    return TestSuite("nimblecas.space_geometry")
        .test("points",
              [&](TestContext& t) {
                  t.expect(space_dot(at(1, 2, 3), at(4, 5, 6)) == z(32) && space_cross(at(1, 2, 3), at(4, 5, 6)) == at(-3, 6, -3), "products");
                  t.expect(space_point_between(at(1, 1, 1), at(3, 5, 7), z(1, 2)) == at(2, 3, 4) && squared_space_distance(at(1, 1, 1), at(3, 5, 7)) == z(56), "between");
                  t.expect(six_volumes(t4[0], t4[1], t4[2], t4[3]) == z(60) && six_volumes(t4[1], t4[0], t4[2], t4[3]) == z(-60), "volume");
                  t.expect(side_of_sphere(t4[0], t4[1], t4[2], t4[3], at(2, 1, 5)) == 1 && side_of_sphere(t4[1], t4[0], t4[2], t4[3], at(2, 1, 6)) == -1 && side_of_sphere(t4[0], t4[1], t4[2], t4[3], at(4, 2, 0)) == 0 && side_of_sphere(o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0), o) == kDomain, "sphere");
                  t.expect(on_one_space_line({}) && on_one_space_line(std::array{o, o, at(1, 2, 3), at(-2, -4, -6)}) && !on_one_space_line(std::array{o, at(1, 2, 3), at(1, 2, 4)}), "on a line");
                  t.expect(on_one_plane(std::array{o, at(1, 2, 3), at(1, 2, 4), at(2, 4, 0)}) && !on_one_plane(t4), "on a plane");
              })
        .test("planes and lines",
              [&](TestContext& t) {
                  const SpacePlane e = plane_across(at(1, 2, 3), at(1, 0, 0)).value();
                  const SpacePlane f = plane_across(at(2, -1, 1), at(0, 1, 1)).value();
                  t.expect(e.d == z(-1) && f.d == z(0) && refused(plane_across(o, o)) && refused(plane_through(o, at(1, 1, 1), at(2, 2, 2))) && plane_through(at(1, 0, 0), at(0, 1, 0), at(0, 0, 1))->d == z(-1), "planes");
                  t.expect(foot_on_plane(e, at(4, 5, 6)) == space_point(q(25, 14), q(4, 7), q(-9, 14)) && mirror_in_plane(e, at(4, 5, 6)) == space_point(q(-3, 7), q(-27, 7), q(-51, 7)) && side_of_plane(e, at(4, 5, 6)) == 1 && side_of_plane(e, o) == -1, "foot and mirror");
                  const auto common = plane_meets_plane(e, f).value().value();
                  t.expect(on_one_space_line(std::array{common.origin, space_point(q(1, 5), q(2, 5), q(0)), space_point(q(26, 5), q(27, 5), q(-5))}) && common.direction == at(5, 5, -5), "common line");
                  t.expect(!plane_meets_plane(e, *plane_across(at(2, 4, 6), o))->has_value() && refused(plane_meets_plane(e, *plane_across(at(-1, -2, -3), at(1, 0, 0)))), "parallel planes");
                  const SpaceLine l = space_line_through(at(0, 0, 1), at(1, 1, 1)).value();
                  const SpaceLine m = space_line_through(at(3, 0, 0), at(3, 1, 2)).value();
                  const auto near = nearest_points_of_lines(l, m).value();
                  t.expect(squared_space_distance(near[0], near[1]) == z(25, 9) && !space_line_meets_line(l, m)->has_value() && refused(space_line_through(o, o)), "skew lines");
                  t.expect(space_line_meets_line(l, *space_line_through(at(2, 2, 0), at(2, 2, 5)))->value() == at(2, 2, 1) && refused(space_line_meets_line(l, *space_line_through(at(5, 5, 1), at(3, 3, 1)))) && !space_line_meets_line(l, *space_line_through(o, at(1, 1, 0)))->has_value(), "lines that meet");
                  t.expect(foot_on_space_line(l, at(4, 0, 9)) == at(2, 2, 1) && line_meets_plane(m, e)->value() == space_point(q(3), q(-1, 4), q(-1, 2)) && !line_meets_plane(l, *plane_across(at(0, 0, 1), o))->has_value() && refused(line_meets_plane(l, *plane_across(at(0, 0, 1), at(0, 0, 1)))), "a line and a plane");
              })
        .test("angles",
              [&](TestContext& t) {
                  t.expect(cosine_between(at(1, 0, 0), at(1, 1, 0)) == root(2).scale(q(1, 2)) && cosine_between(o, at(1, 1, 0)) == kDomain, "between vectors");
                  // The regular tetrahedron: arccos(1/3) at the edges, 3 arccos(1/3) - pi at the corners.
                  t.expect(dihedral_cosine(regular[0], regular[1], regular[2], regular[3]) == z(1, 3) && dihedral_cosine(o, at(1, 0, 0), at(2, 0, 0), at(0, 1, 0)) == kDomain, "at an edge");
                  t.expect(std::abs(solid_angle_at(regular[0], regular[1], regular[2], regular[3]).value() - (3 * std::acos(1.0 / 3) - std::numbers::pi)) < 1e-15 && std::abs(solid_angle_at(o, at(1, 0, 0), at(1, 2, 0), at(0, 1, 3)).value() - 0.91197744621755518621) < 1e-15 && solid_angle_at(o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)) == kDomain, "at a corner");
              })
        .test("spheres",
              [&](TestContext& t) {
                  t.expect(sphere_through(t4[0], t4[1], t4[2], t4[3]) == SpaceSphere{.centre = space_point(q(2), q(1), q(21, 10)), .squared_radius = z(941, 100)} && sphere_through(o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)) == kDomain, "through four points");
                  const SpaceSphere s{.centre = o, .squared_radius = z(9)};
                  const SpaceLine l{.origin = at(-5, 1, 2), .direction = at(1, 0, 0)};
                  t.expect(line_meets_sphere(l, s) == std::vector{at(-2, 1, 2), at(2, 1, 2)} && line_meets_sphere({.origin = at(3, 1, 0), .direction = at(0, 1, 0)}, s) == std::vector{at(3, 0, 0)} && line_meets_sphere({.origin = at(4, 1, 0), .direction = at(0, 1, 0)}, s)->empty(), "a line");
                  const auto k = plane_meets_sphere(*plane_across(at(1, 2, 2), at(0, 0, 3)), s).value().value();
                  t.expect(k.centre == space_point(q(2, 3), q(4, 3), q(4, 3)) && k.squared_radius == z(5) && !plane_meets_sphere(*plane_across(at(1, 0, 0), at(4, 0, 0)), s)->has_value(), "a plane");
                  const auto c = sphere_meets_sphere(s, {.centre = at(4, 0, 0), .squared_radius = z(9)}).value().value();
                  t.expect(c.centre == at(2, 0, 0) && c.squared_radius == z(5) && sphere_meets_sphere(s, {.centre = at(5, 0, 0), .squared_radius = z(4)}).value()->squared_radius.is_zero() && !sphere_meets_sphere(s, {.centre = o, .squared_radius = z(4)})->has_value() && refused(sphere_meets_sphere(s, s)), "two spheres");
                  // Tangents from (5, 0, 0) touch in the plane x = 9/5.
                  const SpacePlane p = polar_plane(s, at(5, 0, 0)).value();
                  t.expect(p.normal == at(5, 0, 0) && p.d == z(-9) && refused(polar_plane(s, o)) && refused(polar_plane({.centre = o, .squared_radius = z(0)}, at(1, 0, 0))), "polar plane");
                  t.expect(line_meets_sphere(l, {.centre = o, .squared_radius = z(-1)}) == kDomain && line_meets_sphere({.origin = o, .direction = o}, s) == kDomain, "neither line nor sphere");
              })
        .test("tetrahedra",
              [&](TestContext& t) {
                  const TetrahedronMeasures m = tetrahedron_measures(t4).value();
                  t.expect(m.volume == z(10) && m.faces == std::array{root(6).scale(q(9, 2)), root(254).scale(q(1, 2)), root(26).scale(q(2)), z(6)} && m.squared_circumradius == z(941, 100) && std::abs(m.inradius.approximate().value() - 0.85252868944586536563) < 1e-15, "measures");
                  // Edge sqrt(8): volume 8/3, faces 2 sqrt(3), inradius 1 / sqrt(3).
                  const TetrahedronMeasures r = tetrahedron_measures(regular).value();
                  t.expect(r.volume == z(8, 3) && r.surface == root(192) && r.squared_circumradius == z(3) && tetrahedron_insphere(regular) == SpaceSphere{.centre = o, .squared_radius = z(1, 3)}, "regular");
                  // The corner of a cube: the centre (r, r, r) with r = (3 - sqrt(3)) / 6.
                  const RootSum in = (z(3) - root(3)).scale(q(1, 6));
                  t.expect(tetrahedron_insphere({o, at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)})->centre == SpacePoint{.x = in, .y = in, .z = in}, "corner of a cube");
                  t.expect(refused(tetrahedron_measures({o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)})) && tetrahedron_insphere({o, o, o, o}) == kDomain, "flat");
                  t.expect(squared_volume_from_edges({z(8), z(8), z(8), z(8), z(8), z(8)}) == z(64, 9) && squared_volume_from_edges({z(16), z(10), z(27), z(18), z(35), z(29)}) == z(100), "from edges");
              })
        .run();
}
