// Tests for nimblecas.plane_maps, against maps worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.plane_maps;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.conics;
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
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }
auto map_of(std::array<std::int64_t, 9> m) -> PlaneMap { return {.rows = {{{z(m[0]), z(m[1]), z(m[2])}, {z(m[3]), z(m[4]), z(m[5])}, {z(m[6]), z(m[7]), z(m[8])}}}}; }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

}  // namespace

auto main() -> int {
    const PlaneMap quarter = plane_rotation(at(1, 2), angle_of_steps(6));
    const PlaneMap perspective = map_of({1, 0, 0, 0, 1, 0, 1, 0, 1});  // (x, y) / (x + 1)
    return TestSuite("nimblecas.plane_maps")
        .test("made",
              [&](TestContext& t) {
                  t.expect(map_point(quarter, at(4, 2)) == at(1, 5) && map_point(plane_translation(at(3, -1)), at(1, 1)) == at(4, 0), "motions");
                  t.expect_that(zip_results(plane_stretch(line(1, 1, 0), z(-1)), plane_stretch(line(0, 1, -1), z(3)), plane_shear(line(0, 1, 0), z(2)), plane_scaling(at(1, 1), z(-2))), [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      return map_point(first, at(3, 1)) == at(-1, -3) && map_point(second, at(5, 2)) == at(5, 4) && map_point(third, at(1, 3)) == at(7, 3) && map_point(fourth, at(2, 3)) == at(-1, -3);
                  }, "stretch, shear, scaling");
                  t.expect(refused(plane_stretch(line(1, 0, 0), z(0))) && refused(plane_scaling(at(0, 0), z(0))) && refused(plane_shear(line(0, 0, 1), z(1))), "no maps");
                  t.with(affine_plane_map({at(0, 0), at(1, 0), at(0, 1)}, {at(1, 2), at(3, 3), at(0, 5)}), "affine_plane_map gives a value", [&](const PlaneMap& f) {
                      t.expect(same_plane_map(f, map_of({2, -1, 1, 1, 3, 2, 0, 0, 1})) == true && refused(affine_plane_map({at(0, 0), at(1, 1), at(2, 2)}, {at(0, 0), at(1, 0), at(0, 1)})), "affine");
                      // (1, 0), (0, 1), (1, 1), (0, 0) to the images under the perspective map.
                      t.with(projective_plane_map({at(1, 0), at(0, 1), at(1, 1), at(0, 0)}, {plane_point(q(1, 2), q(0)), at(0, 1), plane_point(q(1, 2), q(1, 2)), at(0, 0)}), "projective_plane_map gives a value", [&](const PlaneMap& g) {
                          t.expect(same_plane_map(g, perspective) == true && same_plane_map(g, f) == false && refused(projective_plane_map({at(0, 0), at(1, 1), at(2, 2), at(0, 1)}, {at(0, 0), at(1, 0), at(0, 1), at(1, 1)})), "projective");
                      });
                      t.expect_that(zip_results(plane_map_after(quarter, plane_translation(at(1, 0))), inverse_plane_map(f)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return same_plane_map(first, map_of({0, -1, 3, 1, 0, 2, 0, 0, 1})) == true && same_plane_map(second, map_of({3, 1, -5, -1, 2, -3, 0, 0, 7})) == true;
                      }, "after and inverse");
                  });
              })
        .test("images",
              [&](TestContext& t) {
                  t.expect(map_point(perspective, at(1, 4)) == plane_point(q(1, 2), q(2)) && map_point(perspective, at(-1, 4)) == kDomain && map_point(map_of({1, 2, 3, 2, 4, 6, 0, 0, 1}), at(0, 0)) == kDomain, "points");
                  t.expect_that(map_line(quarter, line(0, 1, -2)), [&](const auto& value) {
                      return same_line(value, line(1, 0, -1)) == true && refused(map_line(perspective, line(1, 0, 1)));
                  }, "lines");
                  // The parabola y = x^2 goes to x^2 + x y - y = 0, a hyperbola.
                  t.with(map_conic(perspective, {.a = z(1), .b = {}, .c = {}, .d = {}, .e = z(-1), .f = {}}), "map_conic gives a value", [&](const PlaneConic& k) {
                      t.expect(conic_kind(k) == ConicKind::hyperbola && k.b == k.a && k.e == -k.a && k.c.is_zero() && k.d.is_zero() && k.f.is_zero(), "conics");
                  });
              })
        .test("kinds",
              [&](TestContext& t) {
                  t.expect(plane_map_kind(map_of({2, 0, 0, 0, 2, 0, 0, 0, 2})) == PlaneMapKind::identity && plane_map_kind(plane_translation(at(1, 0))) == PlaneMapKind::translation && plane_map_kind(quarter) == PlaneMapKind::rotation && plane_map_kind(map_of({1, 2, 0, 2, -1, 0, 0, 0, 1})) == PlaneMapKind::similarity && plane_map_kind(map_of({1, 1, 0, 0, 1, 0, 0, 0, 1})) == PlaneMapKind::affine && plane_map_kind(perspective) == PlaneMapKind::projective && plane_map_kind(map_of({1, 1, 0, 1, 1, 0, 0, 0, 1})) == kDomain, "kind");
                  t.with(plane_motion(quarter), "plane_motion gives a value", [&](const PlaneMotion& turn) {
                      t.expect(turn.kind == PlaneMapKind::rotation && turn.centre == at(1, 2) && turn.angle == angle_of_steps(6), "rotation");
                  });
                  // (x, y) to (y + 3, x + 1): the line x - y = 1 and the step (2, 2).
                  t.with(plane_motion(map_of({0, 1, 3, 1, 0, 1, 0, 0, 1})), "plane_motion gives a value", [&](const PlaneMotion& glide) {
                      t.expect(glide.kind == PlaneMapKind::glide_reflection && glide.step == at(2, 2) && same_line(glide.axis, line(1, -1, -1)) == true, "glide reflection");
                  });
                  t.with(plane_motion(map_of({-1, 0, 4, 0, 1, 0, 0, 0, 1})), "plane_motion gives a value", [&](const PlaneMotion& mirror) {
                      t.expect(mirror.kind == PlaneMapKind::reflection && same_line(mirror.axis, line(1, 0, -2)) == true && refused(plane_motion(map_of({2, 0, 0, 0, 2, 0, 0, 0, 1}))), "reflection");
                  });
                  t.expect(area_factor(map_of({1, 2, 0, 2, -1, 0, 0, 0, 1})) == z(-5) && area_factor(perspective) == kDomain && affine_fixed_point(map_of({2, 0, 1, 0, 3, 4, 0, 0, 1})) == at(-1, -2) && affine_fixed_point(plane_translation(at(1, 0))) == kDomain, "area and fixed point");
              })
        .test("cross ratio",
              [&](TestContext& t) {
                  t.expect(plane_cross_ratio(at(0, 0), at(1, 1), at(2, 2), at(3, 3)) == z(4, 3) && plane_cross_ratio(at(0, 0), at(1, 1), at(2, 2), at(3, 4)) == kDomain && plane_cross_ratio(at(0, 0), at(1, 1), at(1, 1), at(3, 3)) == kDomain, "four points");
                  t.expect(harmonic_point(at(0, 0), at(0, 6), at(0, 2)) == at(0, -6) && harmonic_point(at(0, 0), at(0, 6), at(0, 3)) == kDomain && harmonic_point(at(0, 0), at(0, 6), at(0, 0)) == kDomain, "the harmonic point");
              })
        .run();
}
