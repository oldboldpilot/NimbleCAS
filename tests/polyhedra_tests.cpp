// Tests for nimblecas.polyhedra. The numbers of corners, edges and faces of the uniform solids and their
// volumes for the edge 1 are the known ones; the integrals over the pyramid are from sympy.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.polyhedra;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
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
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).value_or(RootSum::from_int(-987654321)); }
auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
auto flat(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kOverflow = std::unexpected(MathError::overflow);

struct Known {
    UniformSolid solid;
    std::array<std::size_t, 3> counts;  // corners, edges, faces
    std::array<std::int64_t, 4> volume;  // (a + b sqrt(c)) / d for the edge 1
};
constexpr std::array kKnown{
    Known{UniformSolid::tetrahedron, {4, 6, 4}, {0, 1, 2, 12}},
    Known{UniformSolid::cube, {8, 12, 6}, {1, 0, 2, 1}},
    Known{UniformSolid::octahedron, {6, 12, 8}, {0, 1, 2, 3}},
    Known{UniformSolid::dodecahedron, {20, 30, 12}, {15, 7, 5, 4}},
    Known{UniformSolid::icosahedron, {12, 30, 20}, {15, 5, 5, 12}},
    Known{UniformSolid::truncated_tetrahedron, {12, 18, 8}, {0, 23, 2, 12}},
    Known{UniformSolid::cuboctahedron, {12, 24, 14}, {0, 5, 2, 3}},
    Known{UniformSolid::truncated_cube, {24, 36, 14}, {21, 14, 2, 3}},
    Known{UniformSolid::truncated_octahedron, {24, 36, 14}, {0, 8, 2, 1}},
    Known{UniformSolid::rhombicuboctahedron, {24, 48, 26}, {12, 10, 2, 3}},
    Known{UniformSolid::truncated_cuboctahedron, {48, 72, 26}, {22, 14, 2, 1}},
    Known{UniformSolid::icosidodecahedron, {30, 60, 32}, {45, 17, 5, 6}},
    Known{UniformSolid::truncated_dodecahedron, {60, 90, 32}, {495, 235, 5, 12}},
    Known{UniformSolid::truncated_icosahedron, {60, 90, 32}, {125, 43, 5, 4}},
    Known{UniformSolid::rhombicosidodecahedron, {60, 120, 62}, {60, 29, 5, 3}},
    Known{UniformSolid::truncated_icosidodecahedron, {120, 180, 62}, {95, 50, 5, 1}},
};

}  // namespace

auto main() -> int {
    return uniform_solid(UniformSolid::cube).transform([&](const Polyhedron& cube) -> int {
        return pyramid_over(std::array{flat(0, 0), flat(2, 0), flat(2, 2), flat(0, 2)}, at(1, 3, 4)).transform([&](const Polyhedron& pyramid) -> int {
            // The base (0, 0), (2, 0), (2, 2), (1, 1), (0, 2) with a corner of 3/4 turn.
            const std::array notched{flat(0, 0), flat(2, 0), flat(2, 2), flat(1, 1), flat(0, 2)};
            return prism_over(notched, z(3)).transform([&](const Polyhedron& prism) -> int {
                return TestSuite("nimblecas.polyhedra")
                    .test("uniform solids",
                          [&](TestContext& t) {
                              for (const Known& known : kKnown) {
                                  t.with(uniform_solid(known.solid), "uniform_solid gives a value", [&](const Polyhedron& p) {
                                      t.with(polyhedron_edges(p), "polyhedron_edges gives a value", [&](const auto& edges) {
                                          const auto length = [&](const PolyhedronEdge& e) { return squared_space_distance(p.corners.at(e.corners[0]), p.corners.at(e.corners[1])); };
                                          const RootSum square = length(edges.front());
                                          const RootSum unit = (z(known.volume[0]) + z(known.volume[1]) * root(known.volume[2])).scale(q(1, known.volume[3]));
                                          t.with(polyhedron_volume(p), "polyhedron_volume gives a value", [&](const RootSum& volume) {
                                              t.expect(std::array{p.corners.size(), edges.size(), p.faces.size()} == known.counts && std::ranges::all_of(edges, [&](const PolyhedronEdge& e) { return length(e) == square; }) && volume.sign() > 0 && volume * volume == unit * unit * square * square * square, std::format("solid {}", std::to_underlying(known.solid)));
                                          });
                                      });
                                  });
                              }
                          })
                    .test("hull",
                          [&](TestContext& t) {
                              // The corners of a cube with its centre, the middle of a face and a corner again.
                              std::vector points = cube.corners;
                              points.insert(points.begin(), {at(0, 0, 0), at(1, 0, 0), cube.corners.back()});
                              t.with(convex_polyhedron(points), "convex_polyhedron gives a value", [&](const Polyhedron& hull) {
                                  t.expect(hull.corners.size() == 8 && hull.corners.front() == cube.corners.back() && hull.faces.size() == 6 && polyhedron_volume(hull) == z(8), "a cube");
                                  // The middles of all edges are on the hull, but no corners of it.
                                  t.with(polyhedron_edges(cube), "polyhedron_edges gives a value", [&](const auto& value) {
                                      for (const PolyhedronEdge& e : value) {
                                          points.push_back(space_point_between(cube.corners.at(e.corners[0]), cube.corners.at(e.corners[1]), z(1, 2)));
                                      }
                                  });
                                  const auto same = convex_polyhedron(points);
                                  t.expect(same && same->corners == hull.corners && same->faces.size() == 6 && is_convex_polyhedron(*same) == true, "points on the edges");
                              });
                              t.expect(convex_polyhedron({}) == kDomain && convex_polyhedron(std::array{at(0, 0, 0), at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)}) == kDomain && convex_polyhedron(std::vector(1001, at(0, 0, 0))) == kOverflow, "limits");
                          })
                    .test("other solids",
                          [&](TestContext& t) {
                              t.expect(polyhedron_volume(prism) == z(9) && polyhedron_surface(prism) == z(24) + root(72) && is_convex_polyhedron(prism) == false && is_convex_polyhedron(pyramid) == true, "prism");
                              t.expect_that(zip_results(prism_over(notched, z(-3)), pyramid_over(notched, at(9, 9, -2))), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return polyhedron_volume(first) == z(9) && prism_over(notched, z(0)) == kDomain && pyramid_over(notched, at(1, 1, 0)) == kDomain && polyhedron_volume(second) == z(2);
                              }, "below the plane");
                              t.expect_that(zip_results(parallelepiped(at(1, 1, 1), at(1, 2, 0), at(0, 1, 3), at(2, 0, 1)), parallelepiped(at(1, 1, 1), at(0, 1, 3), at(1, 2, 0), at(2, 0, 1))), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return polyhedron_volume(first) == z(13) && polyhedron_volume(second) == z(13) && parallelepiped(at(0, 0, 0), at(1, 0, 0), at(0, 1, 0), at(1, 1, 0)) == kDomain;
                              }, "parallelepiped");
                              t.with(dual_polyhedron(cube, at(0, 0, 0)), "dual_polyhedron gives a value", [&](const Polyhedron& dual) {
                                  t.expect(dual.corners.size() == 6 && dual.faces.size() == 8 && polyhedron_volume(dual) == z(4, 3) && dual_polyhedron(cube, at(1, 0, 0)) == kDomain && dual_polyhedron(prism, at(1, 0, 1)) == kDomain, "dual");
                              });
                              // A cube of edge 2 without 8 corners of volume 1/6, or 1/48.
                              t.expect_that(zip_results(truncated_polyhedron(cube, z(1, 2)), truncated_polyhedron(cube, z(1, 4))), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return polyhedron_volume(first) == z(20, 3) && polyhedron_volume(second) == z(47, 6) && truncated_polyhedron(cube, z(2, 3)) == kDomain && truncated_polyhedron(cube, z(0)) == kDomain;
                              }, "truncated");
                          })
                    .test("shape",
                          [&](TestContext& t) {
                              t.expect(edge_angle(cube, 0, 1) == angle_of_steps(6), "a cube has right angles");
                              // The corner (1, 1) is number 3 and, above, 8.
                              t.expect(edge_angle(prism, 3, 8) == angle_of_steps(18) && edge_angle(prism, 2, 7) == angle_of_steps(3) && edge_angle(prism, 0, 1) == angle_of_steps(6) && edge_angle(prism, 0, 2) == kDomain, "angles at edges");
                              t.expect_that(zip_results(corner_angle(prism, 3), corner_angle(cube, 0)), [&](const auto& made) {
                                  const auto& [first, second] = made;
                                  return std::abs(first - 1.5 * std::numbers::pi) < 1e-14 && std::abs(second - 0.5 * std::numbers::pi) < 1e-14 && corner_angle(cube, 8) == kDomain;
                              }, "angles at corners");
                              t.expect(place_in_polyhedron(prism, at(1, 1, 1)) == Place::boundary && place_in_polyhedron(prism, space_point(q(1), q(1, 2), q(1))) == Place::inside && place_in_polyhedron(prism, space_point(q(1), q(3, 2), q(1))) == Place::outside && place_in_polyhedron(prism, space_point(q(1), q(3, 2), q(3))) == Place::outside && place_in_polyhedron(prism, at(0, 0, 0)) == Place::boundary && place_in_polyhedron(prism, at(0, 0, 4)) == Place::outside, "places");
                              // From here the direction (1, 1, 1) goes through two faces of the cube.
                              t.expect(place_in_polyhedron(cube, space_point(q(-2), q(-3, 2), q(-5, 4))) == Place::outside, "a point before the cube");
                          })
                    .test("measures",
                          [&](TestContext& t) {
                              t.expect(polyhedron_volume(pyramid) == z(16, 3) && polyhedron_centroid(pyramid) == space_point(q(1), q(3, 2), q(1)) && polyhedron_moment(pyramid, 0, 2, 0) == z(208, 15) && polyhedron_moment(pyramid, 2, 3, 1) == z(40472, 945), "a pyramid");
                              t.expect(polyhedron_inertia(pyramid, at(0, 0, 0)) == std::array{space_point(q(112, 5), q(-8), q(-16, 3)), space_point(q(-8), q(224, 15), q(-48, 5)), space_point(q(-16, 3), q(-48, 5), q(304, 15))}, "inertia");
                              t.expect(polyhedron_moment(cube, 6, 6, 1) == kOverflow && polyhedron_moment(cube, std::numeric_limits<std::size_t>::max(), 1, 0) == kOverflow, "limits");
                          })
                    .test("what is no polyhedron",
                          [&](TestContext& t) {
                              Polyhedron open = cube;
                              open.faces.pop_back();
                              Polyhedron turned = cube;
                              std::ranges::reverse(turned.faces.front());
                              Polyhedron bent = cube;
                              bent.corners.front() = at(5, 6, 7);
                              Polyhedron wrong = cube;
                              wrong.faces.front().front() = 8;
                              t.expect(polyhedron_volume(open) == kDomain && polyhedron_volume(turned) == kDomain && polyhedron_volume(bent) == kDomain && polyhedron_volume(wrong) == kDomain && polyhedron_volume({}) == kDomain && polyhedron_surface({.corners = std::vector(2001, at(0, 0, 0)), .faces = {}}) == kOverflow, "refused");
                          })
                    .run();
            }).value_or(std::numeric_limits<int>::min());
        }).value_or(std::numeric_limits<int>::min());
    }).value_or(std::numeric_limits<int>::min());
}
