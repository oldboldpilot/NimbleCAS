// Tests for nimblecas.plane_geometry. The points of intersection, the circle, the foot and the tangents
// are from sympy.geometry, the rest is worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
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
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }
auto circle(PlanePoint centre, std::int64_t square) -> PlaneCircle { return {.centre = std::move(centre), .squared_radius = z(square)}; }
auto has(const Result<std::vector<PlaneLine>>& lines, const PlaneLine& l) -> bool {
    return lines && std::ranges::any_of(*lines, [&](const PlaneLine& m) { return same_line(l, m) == true; });
}
// A result that holds a value, and nothing.
template <class T>
auto is(const Result<std::optional<T>>& r, const T& want) -> bool { return r && r->has_value() && **r == want; }
template <class T>
auto nothing(const Result<std::optional<T>>& r) -> bool { return r && !r->has_value(); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.plane_geometry")
        .test("points",
              [](TestContext& t) {
                  t.expect(midpoint(at(0, 0), at(3, 1)) == plane_point(q(3, 2), q(1, 2)) && point_between(at(1, 1), at(4, 7), z(1, 3)) == at(2, 3), "between");
                  t.expect(distance_between(at(1, 2), at(4, 6)) == z(5) && distance_between(at(0, 0), at(1, 1)) == root(2) && squared_distance(at(1, 2), at(4, 6)) == z(25), "distance");
                  t.expect(turn_of(at(0, 0), at(1, 0), at(1, 1)) == 1 && turn_of(at(0, 0), at(1, 1), at(1, 0)) == -1 && on_one_line(std::array{at(0, 0), at(1, 2), at(-2, -4)}) && !on_one_line(std::array{at(0, 0), at(0, 0), at(1, 2), at(2, 3)}), "lines");
                  t.expect(on_one_circle(std::array{at(5, 0), at(3, 4), at(-4, 3), at(0, -5), at(5, 0)}) && !on_one_circle(std::array{at(5, 0), at(3, 4), at(-4, 3), at(0, -4)}) && !on_one_circle(std::array{at(0, 0), at(1, 1), at(2, 2)}) && on_one_circle(std::array{at(0, 0), at(1, 1), at(1, 1)}), "circles");
                  t.expect(on_one_line({}) && on_one_circle({}), "no points");
              })
        .test("segments",
              [](TestContext& t) {
                  using Points = std::vector<PlanePoint>;
                  t.expect(common_segment(at(0, 0), at(5, 3), at(1, 4), at(4, -1)) == Points{plane_point(q(5, 2), q(3, 2))} && common_segment(at(0, 0), at(1, 1), at(3, 0), at(0, 3)) == Points{}, "a point");
                  t.expect(common_segment(at(0, 0), at(4, 4), at(6, 6), at(1, 1)) == Points{at(1, 1), at(4, 4)} && common_segment(at(0, 0), at(1, 1), at(2, 2), at(1, 1)) == Points{at(1, 1)} && common_segment(at(0, 0), at(1, 1), at(2, 2), at(3, 3)) == Points{} && common_segment(at(0, 0), at(2, 0), at(0, 1), at(2, 1)) == Points{}, "parallel");
                  t.expect(common_segment(at(1, 1), at(1, 1), at(0, 0), at(3, 3)) == Points{at(1, 1)} && common_segment(at(1, 1), at(1, 1), at(1, 1), at(1, 1)) == Points{at(1, 1)}, "a point as a segment");
                  t.expect(nearest_on_segment(at(1, 1), at(4, 3), at(0, 5)) == plane_point(q(28, 13), q(23, 13)) && nearest_on_segment(at(1, 1), at(4, 3), at(9, 9)) == at(4, 3) && nearest_on_segment(at(1, 1), at(4, 3), at(0, 0)) == at(1, 1) && nearest_on_segment(at(1, 1), at(1, 1), at(0, 0)) == at(1, 1), "nearest");
              })
        .test("lines",
              [](TestContext& t) {
                  t.with(line_through(at(1, 1), at(4, 3)), "line_through gives a value", [&](const PlaneLine& l) {
                      t.expect(same_line(l, line(2, -3, 1)) == true && side_of_line(l, at(0, 5)) == 1 && side_of_line(l, at(7, 5)) == 0 && line_through(at(1, 1), at(1, 1)).has_value() == false, "through");
                      t.expect(foot_on_line(l, at(0, 5)) == plane_point(q(28, 13), q(23, 13)) && mirror_in_line(l, at(0, 5)) == plane_point(q(56, 13), q(-19, 13)) && squared_distance_to_line(l, at(0, 5)) == z(196, 13), "foot");
                      t.expect_that(zip_results(parallel_through(l, at(0, 1)), perpendicular_through(l, at(1, 1)), perpendicular_bisector(at(0, 0), at(2, 4))), [&](const auto& made) {
                          const auto& [first, second, third] = made;
                          return same_line(first, line(2, -3, 3)) == true && same_line(second, line(3, 2, -5)) == true && same_line(third, line(1, 2, -5)) == true;
                      }, "parallel and perpendicular");
                      t.expect(parallel_lines(l, line(4, -6, 9)) == true && parallel_lines(l, line(1, 1, 1)) == false && perpendicular_lines(l, line(3, 2, 7)) == true && perpendicular_lines(l, l) == false && same_line(l, line(4, -6, 9)) == false, "relations");
                      t.expect(is(common_point(line(1, 1, -3), line(1, -1, -1)), at(2, 1)) && nothing(common_point(l, line(4, -6, 9))) && common_point(l, l) == kDomain && common_point(l, line(0, 0, 1)) == kDomain, "common point");
                  });
                  t.expect(concurrent_lines(std::array{line(1, 0, -1), line(0, 1, -2), line(1, 1, -3)}) == true && concurrent_lines(std::array{line(1, 0, -1), line(0, 1, -2), line(1, 1, -4)}) == false && concurrent_lines(std::array{line(1, 0, 0), line(1, 0, 1)}) == false && concurrent_lines(std::array{line(1, 0, 1), line(2, 0, 2)}) == true && concurrent_lines({}) == true, "concurrent");
              })
        .test("bisectors",
              [](TestContext& t) {
                  const auto both = angle_bisectors(line(1, 0, 0), line(0, 1, 0));
                  t.expect(both && both->size() == 2 && has(both, line(1, 1, 0)) && has(both, line(1, -1, 0)), "axes");
                  const auto middle = angle_bisectors(line(0, 1, 0), line(0, -2, 8));
                  t.expect(middle && middle->size() == 1 && has(middle, line(0, 1, -2)) && !angle_bisectors(line(1, 0, 0), line(2, 0, 0)), "parallel");
                  // The rays to (1, 0) and (1, sqrt(3)): 30 degrees.
                  const auto l = bisector_at(at(1, 0), at(0, 0), {.x = z(1), .y = root(3)});
                  t.expect(l && side_of_line(*l, {.x = root(3), .y = z(1)}) == 0, "sixty degrees");
                  t.expect_that(zip_results(bisector_at(at(-2, 0), at(0, 0), at(1, 0)), bisector_at(at(2, 1), at(0, 0), at(4, 2))), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return same_line(first, line(1, 0, 0)) == true && same_line(second, line(1, -2, 0)) == true && !bisector_at(at(0, 0), at(0, 0), at(1, 0));
                  }, "half a turn and none");
              })
        .test("circles",
              [](TestContext& t) {
                  const PlaneCircle k = circle(at(1, 2), 9);
                  t.expect(circle_through(at(0, 0), at(7, 1), at(2, 5)) == PlaneCircle{.centre = plane_point(q(221, 66), q(103, 66)), .squared_radius = z(29725, 2178)} && circle_through(at(0, 0), at(1, 1), at(2, 2)) == kDomain, "through three points");
                  t.expect(circle_on_diameter(at(0, 0), at(2, 4)) == circle(at(1, 2), 5) && power_of_point(k, at(5, 5)) == z(16) && power_of_point(circle(at(0, 0), -1), at(5, 5)) == kDomain, "power");
                  const auto p = line_meets_circle(line(1, -3, 0), k);
                  t.expect(p && p->size() == 2 && p->front() == PlanePoint{.x = z(3, 2) - root(65).scale(q(3, 10)), .y = z(1, 2) - root(65).scale(q(1, 10))} && p->back().x == z(3, 2) + root(65).scale(q(3, 10)), "line");
                  t.expect_that(zip_results(line_meets_circle(line(0, 1, -5), k), line_meets_circle(line(0, 1, -6), k)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.size() == 1 && second.empty() && line_meets_circle(line(0, 0, 1), k) == kDomain;
                  }, "touching and missing");
                  const auto m = circle_meets_circle(k, circle(at(4, 3), 4));
                  t.expect(m && m->size() == 2 && m->front() == PlanePoint{.x = z(13, 4) - root(15).scale(q(3, 20)), .y = z(11, 4) + root(15).scale(q(9, 20))}, "circle");
                  t.expect_that(circle_meets_circle(k, circle(at(1, 2), 4)), [&](const auto& value) {
                      return value.empty() && circle_meets_circle(k, k) == kDomain && circle_meets_circle(k, circle(at(6, 2), 4)) == std::vector{at(4, 2)};
                  }, "the same centre, and touching");
                  t.expect_that(radical_axis(k, circle(at(4, 3), 4)), [&](const auto& value) {
                      return same_line(value, line(6, 2, -25)) == true && !radical_axis(k, circle(at(1, 2), 4));
                  }, "radical axis");
              })
        .test("tangents",
              [](TestContext& t) {
                  const PlaneCircle k = circle(at(1, 2), 9);
                  // x (31 - 9 sqrt(31)) - y (93 + 3 sqrt(31)) + 155 + 75 sqrt(31) = 0
                  const auto l = tangents_from(k, at(7, 4));
                  t.expect(l && l->size() == 2 && has(l, {.a = z(31) - root(31).scale(q(9)), .b = z(-93) - root(31).scale(q(3)), .c = z(155) + root(31).scale(q(75))}), "from outside");
                  t.expect_that(zip_results(tangents_from(k, at(1, 5)), tangents_from(k, at(1, 1))), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.size() == 1 && has(tangents_from(k, at(1, 5)), line(0, 1, -5)) && second.empty() && !tangents_from(circle(at(0, 0), 0), at(1, 1));
                  }, "on and inside");
                  const auto four = common_tangents(circle(at(0, 0), 1), circle(at(4, 0), 1));
                  t.expect(four && four->size() == 4 && has(four, line(0, 1, 1)) && has(four, line(0, 1, -1)) && has(four, {.a = z(1), .b = root(3), .c = z(-2)}) && has(four, {.a = z(1), .b = -root(3), .c = z(-2)}), "four");
                  t.expect_that(zip_results(common_tangents(circle(at(0, 0), 1), circle(at(5, 0), 16)), common_tangents(circle(at(0, 0), 1), circle(at(2, 0), 9)), common_tangents(circle(at(0, 0), 1), circle(at(1, 0), 9)), common_tangents(circle(at(0, 0), 1), circle(at(1, 0), 1))), [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      return first.size() == 3 && second.size() == 1 && third.empty() && fourth.size() == 2;
                  }, "three to none");
              })
        .test("polars",
              [](TestContext& t) {
                  const PlaneCircle k = circle(at(0, 0), 4);
                  t.expect_that(polar_of(k, at(3, 1)), [&](const auto& value) {
                      return same_line(value, line(3, 1, -4)) == true && pole_of(k, line(3, 1, -4)) == at(3, 1) && polar_of(k, at(0, 0)).has_value() == false && pole_of(k, line(1, 1, 0)) == kDomain;
                  }, "polar and pole");
                  t.expect(invert_in_circle(k, at(4, 4)) == plane_point(q(1, 2), q(1, 2)) && invert_in_circle(k, at(0, 0)) == kDomain && invert_in_circle(circle(at(1, 1), 4), at(3, 1)) == at(3, 1), "inversion");
              })
        .test("angles",
              [](TestContext& t) {
                  const auto a = angle_at(at(7, 1), at(0, 0), at(2, 5));
                  t.expect_that(a, [&](const auto& got) { return got.cosine == root(58).scale(q(19, 290)) && got.sine.sign() == 1 && std::abs(angle_in_radians(got).value_or(std::nan("")) - 1.0483928950783679) < 1e-15; }, "at a corner");
                  t.expect_that(angle_at(at(1, 0), at(0, 0), {.x = z(-1), .y = -root(3)}), [&](const auto& value) {
                      return is(angle_over_pi(value), q(4, 3)) && nothing(angle_over_pi(*a)) && angle_over_pi({.cosine = z(1), .sine = z(1)}) == kDomain;
                  }, "240 degrees");
                  t.expect(sum_of_angles(angle_of_steps(1), angle_of_steps(2)) == angle_of_steps(3) && angle_of_steps(-1) == angle_of_steps(23) && angle_of_steps(7).cosine == (root(2) - root(6)).scale(q(1, 4)) && angle_of_steps(18).sine == z(-1), "steps");
                  t.expect(is(arccos_over_pi((z(1) + root(5)).scale(q(1, 4))), q(1, 5)) && is(arccos_over_pi((root(5) - z(1)).scale(q(1, 4))), q(2, 5)) && is(arccos_over_pi((z(1) - root(5)).scale(q(1, 4))), q(3, 5)) && is(arccos_over_pi((z(-1) - root(5)).scale(q(1, 4))), q(4, 5)), "fifths");
                  t.expect_that(angle_of_cosine(z(3, 5)), [&](const auto& value) {
                      return is(arccos_over_pi(z(-1)), q(1)) && nothing(arccos_over_pi(z(1, 3))) && arccos_over_pi(z(2)) == kDomain && value.sine == z(4, 5) && angle_of_cosine(z(2)) == kDomain;
                  }, "arccos");
              })
        .run();
}
