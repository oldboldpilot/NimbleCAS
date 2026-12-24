// Tests for nimblecas.plane_regions, against regions worked out by hand and areas from Shapely 2.2.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plane_regions;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::geometry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Points = std::vector<PlanePoint>;
using Loops = std::vector<Points>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto box(std::int64_t x, std::int64_t y, std::int64_t u, std::int64_t v) -> Points { return {at(x, y), at(u, y), at(u, v), at(x, v)}; }
auto region(const Loops& loops, FillRule rule = FillRule::nonzero) -> PlaneRegion { return PlaneRegion::make(loops, rule).transform([&](const auto& value) -> PlaneRegion { return value; }).value_or(PlaneRegion{}); }
auto near(const Result<RootSum>& x, double want) -> bool { return x.and_then([](const RootSum& v) { return v.approximate(); }).transform([&](const auto& value) -> bool { return std::abs(value - want) < 1e-12 * want; }).value_or(false); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kOverflow = std::unexpected(MathError::overflow);

}  // namespace

auto main() -> int {
    const PlaneRegion square = region({box(0, 0, 4, 4)});
    const PlaneRegion frame = region({box(0, 0, 4, 4), box(1, 1, 3, 3)}, FillRule::odd);
    return TestSuite("nimblecas.plane_regions")
        .test("made",
              [&](TestContext& t) {
                  // Clockwise, with one corner twice and one on a side.
                  t.expect(region({{at(0, 4), at(4, 4), at(4, 0), at(4, 0), at(2, 0), at(0, 0)}}) == square && square.loops() == Loops{box(0, 0, 4, 4)}, "a square");
                  // The star of five corners goes twice round its middle.
                  const Loops star{{at(0, 5), at(6, 5), at(1, 0), at(3, 7), at(5, 0)}};
                  t.expect(region(star).loops().size() == 1 && region(star).loops().front().size() == 10 && region(star, FillRule::odd).loops().size() == 5 && locate_in_region(region(star), at(3, 4)) == Place::inside && locate_in_region(region(star, FillRule::odd), at(3, 4)) == Place::outside, "a star");
                  t.expect(frame.loops() == Loops{box(0, 0, 4, 4), {at(1, 1), at(1, 3), at(3, 3), at(3, 1)}} && region({box(0, 0, 4, 4), box(1, 1, 3, 3)}) == square, "a frame");
                  // The first corner of the hole is straight above a corner of the outline.
                  const Loops diamond{{at(0, 3), at(3, 0), at(6, 3), at(3, 6)}, {at(3, 2), at(3, 4), at(4, 4), at(4, 2)}};
                  t.expect(region(diamond, FillRule::odd).loops() == diamond && region(diamond, FillRule::positive).loops() == diamond, "a corner below a hole");
                  // Two boxes in opposite senses.
                  const Loops opposite{box(0, 0, 2, 2), {at(1, 0), at(1, 2), at(3, 2), at(3, 0)}};
                  t.expect(region(opposite, FillRule::positive).loops() == Loops{box(0, 0, 1, 2)} && region(opposite).loops() == Loops{box(0, 0, 1, 2), box(2, 0, 3, 2)}, "senses");
                  t.expect(PlaneRegion::make(Loops{{at(0, 0), at(1, 1)}}, FillRule::odd) == kDomain && region({{at(0, 0), at(1, 1), at(2, 2)}}).is_empty() && PlaneRegion::make(Loops{Points(2001, at(0, 0))}, FillRule::odd) == kOverflow, "refused and flat");
              })
        .test("sets",
              [&](TestContext& t) {
                  // Two outlines with five corners that cross many times; numbers from Shapely.
                  const PlaneRegion a = region({{at(0, 0), at(7, 1), at(6, 6), at(3, 2), at(1, 7)}});
                  const PlaneRegion b = region({{at(-1, 3), at(8, 2), at(5, 5), at(4, 3), at(2, 8)}});
                  t.with(zip_results(plane_intersection(a, b), plane_union(a, b), plane_difference(a, b), plane_symmetric_difference(a, b)), "plane_intersection, plane_union, plane_difference and plane_symmetric_difference give values", [&](const auto& made) {
                      const auto& [both, any, rest, one] = made;
                      t.expect_that(region_parts(both), [&](const auto& value) {
                          return near(plane_region_area(both), 9.834536327760542) && near(plane_region_perimeter(both), 20.595602718418327) && value.size() == 2;
                      }, "intersection");
                      t.expect_that(region_parts(any), [&](const auto& value) {
                          return near(plane_region_area(any), 34.16546367223944) && near(plane_region_perimeter(any), 35.78092773077621) && any.loops().size() == 2 && value.size() == 1;
                      }, "union");
                      t.expect_that(zip_results(region_parts(rest), region_parts(one)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return near(plane_region_area(rest), 14.665463672239454) && near(plane_region_perimeter(rest), 28.250889760035086) && first.size() == 4 && near(plane_region_area(one), 24.330927344478912) && near(plane_region_perimeter(one), 56.37653044919454) && second.size() == 8;
                      }, "differences");
                  });
                  const PlaneRegion right = region({box(4, 0, 6, 4)});
                  t.expect_that(zip_results(plane_union(square, right), plane_intersection(square, right), plane_difference(square, square)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return first.loops() == Loops{box(0, 0, 6, 4)} && second.is_empty() && third.is_empty() && plane_symmetric_difference(square, right) == plane_union(square, right);
                  }, "a common side");
                  t.expect(plane_difference(square, region({box(1, 1, 3, 3)})) == frame && plane_union(frame, region({box(1, 1, 3, 3)})) == square, "a hole");
                  t.expect_that(zip_results(region_beside_line(square, {.a = z(1), .b = z(1), .c = z(-2)}), region_beside_line(square, {.a = z(-100), .b = {}, .c = z(100)})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.loops() == Loops{{at(0, 2), at(2, 0), at(4, 0), at(4, 4), at(0, 4)}} && second.loops() == Loops{box(0, 0, 1, 4)} && region_beside_line(square, {}) == kDomain;
                  }, "beside a line");
                  t.expect(is_region_within(frame, square) == true && is_region_within(square, frame) == false && is_region_within({}, frame) == true, "within");
                  const PlaneRegion arrow = region({{at(4, 2), at(6, 1), at(6, 3)}});
                  t.expect(regions_meet(square, arrow) == true && regions_meet(arrow, square) == true, "a corner on a side");
                  t.expect(regions_meet(square, right) == true && regions_meet(square, region({box(4, 4, 5, 5)})) == true && regions_meet(frame, region({box(2, 2, 3, 3)})) == true && regions_meet(region({box(2, 2, 3, 3)}), region({box(0, 0, 1, 1)})) == false, "touching");
              })
        .test("points and parts",
              [&](TestContext& t) {
                  t.expect(locate_in_region(frame, at(2, 2)) == Place::outside && locate_in_region(frame, at(3, 2)) == Place::boundary && locate_in_region(frame, plane_point(q(1, 2), q(2))) == Place::inside && locate_in_region({}, at(0, 0)) == Place::outside, "places");
                  // An island that touches the inner side of the frame in four points, and a box outside.
                  const PlaneRegion island = region({{at(1, 2), at(2, 1), at(3, 2), at(2, 3)}});
                  const PlaneRegion beside = region({box(4, 4, 5, 5)});
                  t.with(plane_union(frame, island).and_then([&](const auto& value) { return plane_union(value, beside); }), "plane_union gives a value", [&](const PlaneRegion& three) {
                      t.expect(region_parts(three) == std::vector{frame, island, beside}, "parts that touch in corners");
                      // A frame in the hole of a wider one: each has its own hole.
                      const PlaneRegion wide = region({box(-3, -3, 7, 7), box(-2, -2, 6, 6)}, FillRule::odd);
                      t.expect_that(plane_union(wide, frame), [&](const auto& value) {
                          return region_parts(value) == std::vector{wide, frame} && without_holes(value) == region({box(-3, -3, 7, 7)});
                      }, "a frame in a frame");
                      t.expect_that(zip_results(region_parts({}), holes_of_region(square)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return without_holes(three) == plane_union(square, beside) && holes_of_region(frame) == region({box(1, 1, 3, 3)}) && first.empty() && second.is_empty();
                      }, "holes");
                  });
              })
        .test("measures",
              [&](TestContext& t) {
                  t.expect_that(plane_difference(square, region({box(0, 0, 2, 2)})), [&](const auto& value) {
                      return plane_region_area(frame) == z(12) && plane_region_perimeter(frame) == z(24) && plane_region_centroid(value) == plane_point(q(7, 3), q(7, 3));
                  }, "area, perimeter and centroid");
                  t.expect(plane_region_moment(frame, 2, 0) == z(4 * 64 - 2 * 26, 3) && plane_region_moment(frame, 24, 1) == kOverflow && plane_region_area({}) == z(0) && plane_region_perimeter({}) == z(0) && plane_region_centroid({}) == kDomain, "moments and nothing");
                  // A square and the same one turned by an eighth: the regular octagon with the side 2 (sqrt(2) - 1).
                  t.with(RootSum::root_of(q(2)), "root_of gives a value", [&](const RootSum& r) {
                      const PlaneRegion turned = region({{{.x = r, .y = {}}, {.x = {}, .y = r}, {.x = -r, .y = {}}, {.x = {}, .y = -r}}});
                      t.with(plane_intersection(region({box(-1, -1, 1, 1)}), turned), "plane_intersection gives a value", [&](const PlaneRegion& octagon) {
                          t.expect(octagon.loops().front().size() == 8 && plane_region_area(octagon) == (r - z(1)).scale(q(8)) && plane_region_perimeter(octagon) == (r - z(1)).scale(q(16)), "an octagon");
                      });
                  });
              })
        .run();
}
