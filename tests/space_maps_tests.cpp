// Tests for nimblecas.space_maps, against maps worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.space_maps;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.polyhedra;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
auto map_of(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& shift) -> SpaceMap { return {.rows = {{a, b, c}}, .shift = shift}; }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

}  // namespace

auto main() -> int {
    const SpacePoint o = at(0, 0, 0);
    const SpaceMap flat = map_of(at(1, 0, 0), at(0, 1, 0), o, o);
    // About the diagonal of the cube a third of a turn: x to y to z to x.
    const SpaceLine diagonal{.origin = o, .direction = at(1, 1, 1)};
    const SpaceMap third = map_of(at(0, 0, 1), at(1, 0, 0), at(0, 1, 0), o);
    return TestSuite("nimblecas.space_maps")
        .test("made",
              [&](TestContext& t) {
                  t.expect_that(space_rotation({.origin = at(1, 0, 0), .direction = at(0, 0, 5)}, angle_of_steps(6)), [&](const auto& value) {
                      return space_rotation(diagonal, angle_of_steps(8)) == third && map_space_point(value, at(2, 0, 7)) == at(1, 1, 7) && refused(space_rotation({.origin = o, .direction = o}, angle_of_steps(6)));
                  }, "rotations");
                  t.expect_that(space_stretch({.normal = at(0, 0, 2), .d = z(-2)}, z(3)), [&](const auto& value) {
                      return space_stretch({.normal = at(1, -1, 0), .d = {}}, z(-1)) == map_of(at(0, 1, 0), at(1, 0, 0), at(0, 0, 1), o) && map_space_point(value, at(5, 6, 2)) == at(5, 6, 4) && refused(space_stretch({.normal = o, .d = z(1)}, z(2)));
                  }, "stretch");
                  t.expect_that(space_scaling(at(1, 1, 1), z(-1)), [&](const auto& value) {
                      return map_space_point(value, at(2, 3, 4)) == at(0, -1, -2) && refused(space_scaling(o, z(0))) && map_space_point(space_translation(at(1, 2, 3)), at(1, 1, 1)) == at(2, 3, 4);
                  }, "scaling");
                  t.expect(affine_space_map({o, at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)}, {at(1, 0, 0), at(1, 1, 0), at(1, 0, 1), at(2, 0, 0)}) == map_of(at(0, 0, 1), at(1, 0, 0), at(0, 1, 0), at(1, 0, 0)) && refused(affine_space_map({o, at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)}, {o, at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)})), "four points");
                  t.expect(space_map_after(third, space_translation(at(1, 0, 0))) == map_of(at(0, 0, 1), at(1, 0, 0), at(0, 1, 0), at(0, 1, 0)) && inverse_space_map(third) == space_map_after(third, third) && refused(inverse_space_map(flat)), "after and inverse");
              })
        .test("images",
              [&](TestContext& t) {
                  // Twice as long along x, and moved.
                  const SpaceMap f = map_of(at(-2, 0, 0), at(0, 1, 0), at(0, 0, 1), at(1, 0, 0));
                  t.with(map_plane(f, {.normal = at(1, 1, 0), .d = z(-1)}), "map_plane gives a value", [&](const SpacePlane& e) {
                      t.expect(side_of_plane(e, at(-1, 0, 0)) == 0 && side_of_plane(e, at(1, 1, 5)) == 0 && side_of_plane(e, at(-3, 0, 0)) == 1, "a plane");
                      t.with(map_space_line(f, diagonal), "map_space_line gives a value", [&](const SpaceLine& l) {
                          t.expect(l.origin == at(1, 0, 0) && l.direction == at(-2, 1, 1) && refused(map_space_line(f, {.origin = o, .direction = o})), "a line");
                      });
                      t.expect_that(space_scaling(o, z(-3)), [&](const auto& value) {
                          return refused(map_sphere(f, {.centre = o, .squared_radius = z(1)})) && map_sphere(value, {.centre = at(1, 0, 0), .squared_radius = z(2)}) == SpaceSphere{.centre = at(-3, 0, 0), .squared_radius = z(18)};
                      }, "a sphere");
                      t.expect_that(uniform_solid(UniformSolid::cube).and_then([&](const auto& value) { return map_polyhedron(f, value); }), [&](const auto& got) {
                          return polyhedron_volume(got) == z(16) && refused(map_polyhedron(f, {})) && refused(map_plane(flat, e)) && volume_factor(f) == z(-2);
                      }, "a cube");
                  });
              })
        .test("motions",
              [&](TestContext& t) {
                  // Up along (1, 1, 1) and across: a screw about a line beside the origin.
                  t.with(space_motion(map_of(at(0, 0, 1), at(1, 0, 0), at(0, 1, 0), at(3, 0, 0))), "space_motion gives a value", [&](const SpaceMotion& screw) {
                      t.expect(screw.kind == SpaceMapKind::screw && screw.step == at(1, 1, 1) && screw.angle == angle_of_steps(8) && screw.axis.direction == at(1, 1, 1) && screw.axis.origin == at(1, 0, -1), "screw");
                  });
                  t.with(space_motion(map_of(at(-1, 0, 0), at(0, -1, 0), at(0, 0, 1), at(2, 4, 0))), "space_motion gives a value", [&](const SpaceMotion& turn) {
                      t.expect(turn.kind == SpaceMapKind::rotation && turn.angle == angle_of_steps(12) && turn.axis.origin == at(1, 2, 0) && turn.axis.direction == at(0, 0, 2), "half a turn");
                  });
                  t.with(space_motion(map_of(at(1, 0, 0), at(0, 1, 0), at(0, 0, -1), at(1, 2, 6))), "space_motion gives a value", [&](const SpaceMotion& glide) {
                      t.expect(glide.kind == SpaceMapKind::glide_reflection && glide.step == at(1, 2, 0) && side_of_plane(glide.mirror, at(7, 8, 3)) == 0, "glide reflection");
                  });
                  t.with(space_motion(map_of(at(0, -1, 0), at(1, 0, 0), at(0, 0, -1), at(0, 2, 2))), "space_motion gives a value", [&](const SpaceMotion& both) {
                      t.expect(both.kind == SpaceMapKind::rotary_reflection && both.centre == at(-1, 1, 1) && both.angle == angle_of_steps(6) && both.axis.direction.z.sign() > 0 && side_of_plane(both.mirror, at(5, 6, 1)) == 0, "rotary reflection");
                  });
                  // -1 times a third of a turn is a sixth the other way with a reflection.
                  t.with(space_motion(map_of(at(0, 0, -1), at(-1, 0, 0), at(0, -1, 0), o)), "space_motion gives a value", [&](const SpaceMotion& sixth) {
                      t.expect(sixth.kind == SpaceMapKind::rotary_reflection && sixth.angle == angle_of_steps(4) && sixth.axis.direction == at(-1, -1, -1) && sixth.centre == o, "a sixth of a turn");
                  });
                  t.expect_that(zip_results(space_scaling(at(1, 2, 3), z(-1)).and_then([&](const auto& value) { return space_motion(value); }), space_scaling(o, z(2)), space_stretch({.normal = at(1, 2, 3), .d = z(1)}, z(2))), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first.centre == at(1, 2, 3) && space_map_kind(second) == SpaceMapKind::similarity && refused(space_motion(second)) && space_map_kind(flat) == kDomain && space_map_kind(space_translation(o)) == SpaceMapKind::identity && space_map_kind(third) == SpaceMapKind::affine;
                  }, "kinds");
                  t.expect(space_fixed_point(third) == kDomain && space_fixed_point(map_of(at(2, 0, 0), at(0, 3, 0), at(0, 0, -1), at(1, 2, 4))) == at(-1, -1, 2), "fixed points");
              })
        .run();
}
