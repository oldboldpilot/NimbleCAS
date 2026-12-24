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

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? nimblecas::Result<Found>{*found} : nimblecas::make_error<Found>(nimblecas::MathError::undefined_value);
    });
}

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).transform([&](const auto& value) -> RootSum { return value; }).value_or(RootSum{}); }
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
                  t.with(zip_results(plane_across(at(1, 2, 3), at(1, 0, 0)), plane_across(at(2, -1, 1), at(0, 1, 1))), "plane_across gives a value", [&](const auto& made) {
                      const auto& [e, f] = made;
                      t.expect_that(plane_through(at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)), [&](const auto& value) {
                          return e.d == z(-1) && f.d == z(0) && refused(plane_across(o, o)) && refused(plane_through(o, at(1, 1, 1), at(2, 2, 2))) && value.d == z(-1);
                      }, "planes");
                      t.expect(foot_on_plane(e, at(4, 5, 6)) == space_point(q(25, 14), q(4, 7), q(-9, 14)) && mirror_in_plane(e, at(4, 5, 6)) == space_point(q(-3, 7), q(-27, 7), q(-51, 7)) && side_of_plane(e, at(4, 5, 6)) == 1 && side_of_plane(e, o) == -1, "foot and mirror");
                      t.with(present(plane_meets_plane(e, f)), "plane_meets_plane gives a value", [&](const auto& common) {
                          t.expect(on_one_space_line(std::array{common.origin, space_point(q(1, 5), q(2, 5), q(0)), space_point(q(26, 5), q(27, 5), q(-5))}) && common.direction == at(5, 5, -5), "common line");
                      });
                      t.expect_that(zip_results(plane_across(at(2, 4, 6), o).and_then([&](const auto& value) { return plane_meets_plane(e, value); }), plane_across(at(-1, -2, -3), at(1, 0, 0))), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return !first.has_value() && refused(plane_meets_plane(e, second));
                      }, "parallel planes");
                      t.with(zip_results(space_line_through(at(0, 0, 1), at(1, 1, 1)), space_line_through(at(3, 0, 0), at(3, 1, 2))), "space_line_through gives a value", [&](const auto& made) {
                          const auto& [l, m] = made;
                          t.with(nearest_points_of_lines(l, m), "nearest_points_of_lines gives a value", [&](const auto& near) {
                              t.expect_that(space_line_meets_line(l, m), [&](const auto& value) {
                                  return squared_space_distance(near[0], near[1]) == z(25, 9) && !value.has_value() && refused(space_line_through(o, o));
                              }, "skew lines");
                          });
                          t.expect_that(zip_results(space_line_through(at(5, 5, 1), at(3, 3, 1)), space_line_through(o, at(1, 1, 0)).and_then([&](const auto& value) { return space_line_meets_line(l, value); })), [&](const auto& made) {
                              const auto& [first, second] = made;
                              return present(space_line_through(at(2, 2, 0), at(2, 2, 5)).and_then([&](const auto& value) { return space_line_meets_line(l, value); })) == at(2, 2, 1) && refused(space_line_meets_line(l, first)) && !second.has_value();
                          }, "lines that meet");
                          t.expect_that(zip_results(line_meets_plane(m, e), plane_across(at(0, 0, 1), o).and_then([&](const auto& value) { return line_meets_plane(l, value); }), plane_across(at(0, 0, 1), at(0, 0, 1))), [&](const auto& made) {
                              const auto& [first, second, third] = made;
                              return foot_on_space_line(l, at(4, 0, 9)) == at(2, 2, 1) && first == space_point(q(3), q(-1, 4), q(-1, 2)) && !second.has_value() && refused(line_meets_plane(l, third));
                          }, "a line and a plane");
                      });
                  });
              })
        .test("angles",
              [&](TestContext& t) {
                  t.expect(cosine_between(at(1, 0, 0), at(1, 1, 0)) == root(2).scale(q(1, 2)) && cosine_between(o, at(1, 1, 0)) == kDomain, "between vectors");
                  // The regular tetrahedron: arccos(1/3) at the edges, 3 arccos(1/3) - pi at the corners.
                  t.expect(dihedral_cosine(regular[0], regular[1], regular[2], regular[3]) == z(1, 3) && dihedral_cosine(o, at(1, 0, 0), at(2, 0, 0), at(0, 1, 0)) == kDomain, "at an edge");
                  t.expect_that(zip_results(solid_angle_at(regular[0], regular[1], regular[2], regular[3]), solid_angle_at(o, at(1, 0, 0), at(1, 2, 0), at(0, 1, 3))), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return std::abs(first - (3 * std::acos(1.0 / 3) - std::numbers::pi)) < 1e-15 && std::abs(second - 0.91197744621755518621) < 1e-15 && solid_angle_at(o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)) == kDomain;
                  }, "at a corner");
              })
        .test("spheres",
              [&](TestContext& t) {
                  t.expect(sphere_through(t4[0], t4[1], t4[2], t4[3]) == SpaceSphere{.centre = space_point(q(2), q(1), q(21, 10)), .squared_radius = z(941, 100)} && sphere_through(o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)) == kDomain, "through four points");
                  const SpaceSphere s{.centre = o, .squared_radius = z(9)};
                  const SpaceLine l{.origin = at(-5, 1, 2), .direction = at(1, 0, 0)};
                  t.expect_that(line_meets_sphere({.origin = at(4, 1, 0), .direction = at(0, 1, 0)}, s), [&](const auto& value) {
                      return line_meets_sphere(l, s) == std::vector{at(-2, 1, 2), at(2, 1, 2)} && line_meets_sphere({.origin = at(3, 1, 0), .direction = at(0, 1, 0)}, s) == std::vector{at(3, 0, 0)} && value.empty();
                  }, "a line");
                  t.with(present(plane_across(at(1, 2, 2), at(0, 0, 3)).and_then([&](const auto& value) { return plane_meets_sphere(value, s); })), "plane_across gives a value", [&](const auto& k) {
                      t.expect_that(plane_across(at(1, 0, 0), at(4, 0, 0)).and_then([&](const auto& value) { return plane_meets_sphere(value, s); }), [&](const auto& got) {
                          return k.centre == space_point(q(2, 3), q(4, 3), q(4, 3)) && k.squared_radius == z(5) && !got.has_value();
                      }, "a plane");
                  });
                  t.with(present(sphere_meets_sphere(s, {.centre = at(4, 0, 0), .squared_radius = z(9)})), "sphere_meets_sphere gives a value", [&](const auto& c) {
                      t.expect_that(zip_results(sphere_meets_sphere(s, {.centre = at(5, 0, 0), .squared_radius = z(4)}), sphere_meets_sphere(s, {.centre = o, .squared_radius = z(4)})), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return c.centre == at(2, 0, 0) && c.squared_radius == z(5) && first->squared_radius.is_zero() && !second.has_value() && refused(sphere_meets_sphere(s, s));
                      }, "two spheres");
                  });
                  // Tangents from (5, 0, 0) touch in the plane x = 9/5.
                  t.with(polar_plane(s, at(5, 0, 0)), "polar_plane gives a value", [&](const SpacePlane& p) {
                      t.expect(p.normal == at(5, 0, 0) && p.d == z(-9) && refused(polar_plane(s, o)) && refused(polar_plane({.centre = o, .squared_radius = z(0)}, at(1, 0, 0))), "polar plane");
                  });
                  t.expect(line_meets_sphere(l, {.centre = o, .squared_radius = z(-1)}) == kDomain && line_meets_sphere({.origin = o, .direction = o}, s) == kDomain, "neither line nor sphere");
              })
        .test("tetrahedra",
              [&](TestContext& t) {
                  t.with(tetrahedron_measures(t4), "tetrahedron_measures gives a value", [&](const TetrahedronMeasures& m) {
                      t.expect_that(m.inradius.approximate(), [&](const auto& value) {
                          return m.volume == z(10) && m.faces == std::array{root(6).scale(q(9, 2)), root(254).scale(q(1, 2)), root(26).scale(q(2)), z(6)} && m.squared_circumradius == z(941, 100) && std::abs(value - 0.85252868944586536563) < 1e-15;
                      }, "measures");
                  });
                  // Edge sqrt(8): volume 8/3, faces 2 sqrt(3), inradius 1 / sqrt(3).
                  t.with(tetrahedron_measures(regular), "tetrahedron_measures gives a value", [&](const TetrahedronMeasures& r) {
                      t.expect(r.volume == z(8, 3) && r.surface == root(192) && r.squared_circumradius == z(3) && tetrahedron_insphere(regular) == SpaceSphere{.centre = o, .squared_radius = z(1, 3)}, "regular");
                  });
                  // The corner of a cube: the centre (r, r, r) with r = (3 - sqrt(3)) / 6.
                  const RootSum in = (z(3) - root(3)).scale(q(1, 6));
                  t.expect_that(tetrahedron_insphere({o, at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)}), [&](const auto& value) {
                      return value.centre == SpacePoint{.x = in, .y = in, .z = in};
                  }, "corner of a cube");
                  t.expect(refused(tetrahedron_measures({o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)})) && tetrahedron_insphere({o, o, o, o}) == kDomain, "flat");
                  t.expect(squared_volume_from_edges({z(8), z(8), z(8), z(8), z(8), z(8)}) == z(64, 9) && squared_volume_from_edges({z(16), z(10), z(27), z(18), z(35), z(29)}) == z(100), "from edges");
              })
        .run();
}
