// Tests for nimblecas.quadrics, against quadrics worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quadrics;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.conics;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.space_maps;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Points = std::vector<SpacePoint>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value(); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
// The squares, the products, and the linear part.
auto quadric(std::array<std::int64_t, 3> s, std::array<std::int64_t, 3> p, std::array<std::int64_t, 4> l) -> SpaceQuadric {
    return {.xx = z(s[0]), .yy = z(s[1]), .zz = z(s[2]), .xy = z(p[0]), .xz = z(p[1]), .yz = z(p[2]), .x = z(l[0]), .y = z(l[1]), .z = z(l[2]), .one = z(l[3])};
}
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto parallel(const SpacePoint& u, const SpacePoint& v) -> bool { return space_cross(u, v) == SpacePoint{}; }

}  // namespace

auto main() -> int {
    const SpacePoint o = at(0, 0, 0);
    const SpaceQuadric egg = quadric({4, 9, 36}, {0, 0, 0}, {0, 0, 0, -36});
    const SpaceQuadric sheet = quadric({1, 1, -1}, {0, 0, 0}, {0, 0, 0, -1});
    const SpaceQuadric saddle = quadric({0, 0, 0}, {1, 0, 0}, {0, 0, -1, 0});  // z = x y
    const SpaceQuadric bowl = quadric({1, 1, 0}, {0, 0, 0}, {0, 0, -1, 0});    // z = x^2 + y^2
    const SpaceQuadric round_double = quadric({1, 1, -1}, {0, 0, 0}, {0, 0, 0, 0});
    return TestSuite("nimblecas.quadrics")
        .test("kinds",
              [&](TestContext& t) {
                  using enum QuadricKind;
                  t.expect(quadric_kind(egg) == QuadricKind::ellipsoid && quadric_kind(quadric({-2, -2, -2}, {0, 0, 0}, {1, 0, 0, 0})) == sphere && quadric_kind(sheet) == one_sheet_hyperboloid && quadric_kind(quadric({1, 1, -1}, {0, 0, 0}, {0, 0, 0, 1})) == two_sheet_hyperboloid && quadric_kind(bowl) == elliptic_paraboloid && quadric_kind(saddle) == hyperbolic_paraboloid && quadric_kind(round_double) == QuadricKind::cone, "with a centre or none");
                  t.expect(quadric_kind(quadric({1, 2, 0}, {0, 0, 0}, {0, 0, 0, -1})) == elliptic_cylinder && quadric_kind(quadric({0, 0, 0}, {0, 0, 1}, {0, 0, 0, 1})) == hyperbolic_cylinder && quadric_kind(quadric({1, 0, 0}, {0, 0, 0}, {0, 0, 1, 0})) == parabolic_cylinder && quadric_kind(quadric({0, 0, 0}, {0, 1, 0}, {0, 0, 0, 0})) == crossing_planes && quadric_kind(quadric({0, 1, 0}, {0, 0, 0}, {0, 0, 0, -4})) == parallel_planes && quadric_kind(quadric({1, 1, 1}, {2, 2, 2}, {0, 0, 0, 0})) == double_plane, "cylinders and planes");
                  t.expect(quadric_kind(quadric({1, 1, 0}, {0, 0, 0}, {0, 0, 0, 0})) == line && quadric_kind(quadric({1, 1, 1}, {0, 0, 0}, {0, 0, 0, 0})) == point && quadric_kind(quadric({1, 1, 1}, {0, 0, 0}, {0, 0, 0, 1})) == no_real_point && quadric_kind(quadric({-1, -1, 0}, {0, 0, 0}, {0, 0, 0, -1})) == no_real_point && quadric_kind(quadric({1, 0, 0}, {0, 0, 0}, {0, 0, 0, 1})) == no_real_point && quadric_kind(quadric({0, 0, 0}, {0, 0, 0}, {1, 0, 0, 1})) == kDomain, "few real points");
              })
        .test("made",
              [&](TestContext& t) {
                  const SpaceQuadric k = quadric_through({at(1, 0, 0), at(-1, 0, 0), at(0, 1, 0), at(0, -1, 0), at(1, 1, 1), at(1, 1, -1), at(1, 2, 2), at(2, 1, 2), at(-1, 3, 3)}).value();
                  t.expect(quadric_kind(k) == QuadricKind::one_sheet_hyperboloid && quadric_value(k, at(5, 1, 5)).is_zero() && refused(quadric_through({at(1, 0, 0), at(1, 0, 0), at(0, 1, 0), at(0, -1, 0), at(1, 1, 1), at(1, 1, -1), at(1, 2, 2), at(2, 1, 2), at(-1, 3, 3)})), "through nine points");
                  t.expect(quadric_value(quadric_of_sphere({.centre = at(1, 2, 3), .squared_radius = z(9)}), at(3, 4, 4)).is_zero() && quadric_value(quadric_of_planes({.normal = at(1, 2, 0), .d = z(1)}, {.normal = at(0, 0, 1), .d = z(-5)}), at(1, 1, 7)) == z(8), "a sphere and planes");
                  const SpaceQuadric tube = round_cylinder({.origin = at(1, 1, 0), .direction = at(0, 0, 2)}, z(4)).value();
                  t.expect(quadric_kind(tube) == QuadricKind::elliptic_cylinder && quadric_value(tube, at(3, 1, 9)).is_zero() && !quadric_value(tube, at(1, 1, 2)).is_zero() && refused(round_cylinder({.origin = o, .direction = o}, z(1))), "a cylinder");
                  const SpaceQuadric round = round_cone({.origin = at(0, 0, 1), .direction = at(0, 0, 1)}, z(1, 2)).value();
                  t.expect(quadric_kind(round) == QuadricKind::cone && quadric_value(round, at(3, 4, 6)).is_zero() && quadric_value(round, at(3, 4, -4)).is_zero() && refused(round_cone({.origin = o, .direction = at(1, 0, 0)}, z(1))), "a cone");
              })
        .test("axes",
              [&](TestContext& t) {
                  const auto axes = quadric_axes(egg).value();
                  t.expect(axes[0].squared_semi_axis == z(9) && parallel(axes[0].direction, at(1, 0, 0)) && axes[1].squared_semi_axis == z(4) && axes[2].squared_semi_axis == z(1) && parallel(axes[2].direction, at(0, 0, 1)) && ellipsoid_volume_over_pi(egg) == z(8), "an ellipsoid");
                  // Eigenvalues 1/2, 1/2 and 2, the last along (1, 1, 1).
                  const auto round = quadric_axes(quadric({1, 1, 1}, {1, 1, 1}, {0, 0, 0, -1})).value();
                  t.expect(round[0].squared_semi_axis == z(2) && round[1].squared_semi_axis == z(2) && round[2].squared_semi_axis == z(1, 2) && parallel(round[2].direction, at(1, 1, 1)) && space_dot(round[0].direction, round[1].direction).is_zero() && space_dot(round[0].direction, at(1, 1, 1)).is_zero() && space_dot(round[1].direction, at(1, 1, 1)).is_zero(), "a round one");
                  t.expect(quadric_axes(sheet)->back().squared_semi_axis == z(-1) && quadric_centre(quadric({1, 1, -1}, {0, 0, 0}, {-2, 0, 4, 0})) == at(1, 0, 2) && quadric_centre(bowl) == kDomain && refused(quadric_axes(round_double)) && ellipsoid_volume_over_pi(sheet) == kDomain, "a hyperboloid");
                  // t^3 - 7 t^2 + 12 t - 3 has no rational root.
                  t.expect(quadric_axes(quadric({1, 2, 4}, {2, 0, 2}, {0, 0, 0, -1})).transform([](const auto&) { return 0; }) == std::unexpected(MathError::not_implemented), "a cubic");
                  const SpaceQuadric moved = map_quadric(space_translation(at(1, 0, 0)), egg).value();
                  t.expect(quadric_centre(moved) == at(1, 0, 0) && quadric_value(moved, at(4, 0, 0)).is_zero(), "moved");
                  // (x, y, x y) goes to (x y + 1, x, y).
                  const SpaceQuadric turned = map_quadric({.rows = {{at(0, 0, 1), at(1, 0, 0), at(0, 1, 0)}}, .shift = at(1, 0, 0)}, saddle).value();
                  t.expect(quadric_value(turned, at(7, 2, 3)).is_zero() && !quadric_value(turned, at(3, 7, 2)).is_zero() && quadric_kind(turned) == QuadricKind::hyperbolic_paraboloid, "turned");
              })
        .test("lines and planes",
              [&](TestContext& t) {
                  t.expect(line_meets_quadric({.origin = o, .direction = at(1, 0, 0)}, egg) == Points{at(-3, 0, 0), at(3, 0, 0)} && line_meets_quadric({.origin = at(0, 0, 2), .direction = at(1, 0, 0)}, egg) == Points{} && line_meets_quadric({.origin = at(1, 2, 0), .direction = at(0, 0, -1)}, bowl) == Points{at(1, 2, 5)} && line_meets_quadric({.origin = at(1, 0, 0), .direction = at(0, 1, 1)}, sheet) == kDomain, "a line");
                  const SpacePlane polar = quadric_polar_plane(egg, at(9, 0, 0)).value();
                  t.expect(side_of_plane(polar, at(1, 5, 5)) == 0 && side_of_plane(polar, at(2, 0, 0)) == 1 && quadric_pole(egg, polar) == at(9, 0, 0) && refused(quadric_polar_plane(egg, o)) && quadric_pole(egg, {.normal = at(1, 0, 0), .d = {}}) == kDomain, "polar plane");
                  // The pole of z = 2 x + 4 y - 5 for z = x^2 + y^2 is (1, 2, 5), where it touches.
                  t.expect(quadric_pole(bowl, {.normal = at(2, 4, -1), .d = z(-5)}) == at(1, 2, 5) && quadric_pole(bowl, {.normal = at(1, 0, 0), .d = {}}) == kDomain && quadric_pole(round_double, polar) == kDomain, "poles");
                  const auto kind = [&](const SpacePoint& n, std::int64_t d) { return conic_kind(quadric_section(round_double, {.normal = n, .d = z(d)})->conic); };
                  t.expect(kind(at(0, 0, 1), -1) == ConicKind::circle && kind(at(1, 0, 2), -1) == ConicKind::ellipse && kind(at(1, 0, -1), -1) == ConicKind::parabola && kind(at(1, 0, 0), -1) == ConicKind::hyperbola && kind(at(1, 0, 0), 0) == ConicKind::crossing_lines && kind(at(0, 0, 1), 0) == ConicKind::point, "sections of a cone");
                  const auto lines = lines_on_quadric(sheet, at(1, 0, 0)).value();
                  t.expect(lines.size() == 2 && space_cross(lines[0].direction, lines[1].direction) != o && line_meets_quadric(lines[0], sheet) == kDomain && line_meets_quadric(lines[1], sheet) == kDomain && lines_on_quadric(saddle, o)->size() == 2 && lines_on_quadric(egg, at(3, 0, 0))->empty() && lines_on_quadric(round_double, at(3, 4, 5))->size() == 1 && refused(lines_on_quadric(round_double, o)) && refused(lines_on_quadric(sheet, o)), "lines on a quadric");
              })
        .run();
}
