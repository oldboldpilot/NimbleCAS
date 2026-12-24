// Tests for nimblecas.conics, against conics worked out by hand from their eigenvalues, or their focus and
// directrix.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.conics;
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
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).value_or(RootSum::from_int(-987654321)); }
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }
auto conic(std::array<std::int64_t, 6> k) -> PlaneConic { return {.a = z(k[0]), .b = z(k[1]), .c = z(k[2]), .d = z(k[3]), .e = z(k[4]), .f = z(k[5])}; }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

}  // namespace

auto main() -> int {
    // Eigenvalues 4 and 9: x^2 / 9 + y^2 / 4 = 1 with the major axis along (2, -1).
    const PlaneConic ellipse = conic({5, 4, 8, 0, 0, -36});
    const PlaneConic product = conic({0, 1, 0, 0, 0, -1});  // x y = 1
    const PlaneConic circle = conic({1, 0, 1, 0, 0, -25});
    return TestSuite("nimblecas.conics")
        .test("kinds",
              [&](TestContext& t) {
                  t.expect(conic_kind(ellipse) == ConicKind::ellipse && conic_kind(circle) == ConicKind::circle && conic_kind(product) == ConicKind::hyperbola && conic_kind(conic({1, 2, 1, 0, 1, 0})) == ConicKind::parabola && conic_kind(conic({-1, 0, -2, 0, 0, -1})) == ConicKind::no_real_point, "proper conics");
                  t.expect(conic_kind(conic({1, 0, -1, 0, 0, 0})) == ConicKind::crossing_lines && conic_kind(conic({1, 0, 0, 0, 0, -1})) == ConicKind::parallel_lines && conic_kind(conic({1, 2, 1, 2, 2, 1})) == ConicKind::double_line && conic_kind(conic({1, 0, 1, -2, 0, 1})) == ConicKind::point && conic_kind(conic({0, 0, 1, 0, 0, 1})) == ConicKind::no_real_line && conic_kind(conic({0, 0, 0, 1, 1, 1})) == kDomain, "conics made of lines");
                  const ConicInvariants i = conic_invariants(ellipse);
                  t.expect(i.trace == z(13) && i.minor == z(36) && i.determinant == z(-1296), "invariants");
              })
        .test("made",
              [&](TestContext& t) {
                  t.with(conic_through({at(3, 4), at(5, 0), at(-3, 4), at(0, -5), at(4, 3)}), "conic_through gives a value", [&](const PlaneConic& k) {
                      t.expect(conic_kind(k) == ConicKind::circle && conic_value(k, at(-4, 3)).is_zero() && !conic_value(k, at(0, 0)).is_zero(), "through five points");
                  });
                  t.expect(refused(conic_through({at(0, 0), at(1, 1), at(2, 2), at(3, 3), at(0, 1)})) && refused(conic_through({at(0, 0), at(0, 0), at(2, 1), at(3, 3), at(0, 1)})), "not one conic");
                  t.expect(conic_value(conic_of_circle({.centre = at(1, 2), .squared_radius = z(25)}), at(4, 6)).is_zero() && conic_value(conic_of_lines(line(1, 1, -2), line(1, 0, 1)), at(-1, 7)).is_zero(), "of a circle and of lines");
                  // The foot of the focus on the directrix is (-1, 0), the vertex half way.
                  t.with(conic_of_focus(at(1, 2), line(1, 1, 1), z(1)), "conic_of_focus gives a value", [&](const PlaneConic& parabola) {
                      t.expect(conic_kind(parabola) == ConicKind::parabola && conic_foci(parabola) == Points{at(1, 2)} && parabola_vertex(parabola) == at(0, 1) && squared_eccentricity(parabola) == z(1), "of a focus");
                  });
                  t.expect(refused(conic_of_focus(at(0, 0), line(1, 1, 0), z(1))) && refused(conic_of_focus(at(0, 0), line(1, 1, 1), z(0))), "no focus");
              })
        .test("axes and foci",
              [&](TestContext& t) {
                  t.with(conic_axes(ellipse), "conic_axes gives a value", [&](const ConicAxes& axes) {
                      t.expect(axes.squared_semi_major == z(9) && axes.squared_semi_minor == z(4) && same_line(axes.major, line(1, 2, 0)) == true && same_line(axes.minor, line(2, -1, 0)) == true, "an ellipse");
                  });
                  t.expect(conic_foci(ellipse) == Points{at(-2, 1), at(2, -1)} && squared_eccentricity(ellipse) == z(5, 9) && ellipse_area_over_pi(ellipse) == z(6) && conic_centre(ellipse) == at(0, 0), "its foci");
                  t.with(conic_axes(product), "conic_axes gives a value", [&](const ConicAxes& other) {
                      t.expect(other.squared_semi_major == z(2) && other.squared_semi_minor == z(2) && conic_foci(product) == Points{{.x = -root(2), .y = -root(2)}, {.x = root(2), .y = root(2)}} && squared_eccentricity(product) == z(2) && ellipse_area_over_pi(product) == kDomain, "a hyperbola");
                  });
                  t.expect(conic_foci(circle) == Points{at(0, 0)} && squared_eccentricity(circle) == z(0) && ellipse_area_over_pi(circle) == z(25), "a circle");
                  // The axes of 2 x^2 + 2 x y + y^2 = 1 have the slopes (-1 +- sqrt(5)) / 2.
                  const PlaneConic turned = conic({2, 2, 1, 0, 0, -1});
                  t.expect_that(conic_axes(turned), [&](const auto& value) {
                      return value.squared_semi_major == (z(3) + root(5)).scale(q(1, 2)) && conic_foci(turned) == std::unexpected(MathError::not_implemented);
                  }, "nested roots");
                  t.expect(refused(conic_axes(conic({1, 0, 0, 0, 1, 0}))) && conic_centre(conic({1, 0, 0, 0, 1, 0})) == kDomain && parabola_vertex(circle) == kDomain && conic_foci(conic({1, 0, -1, 0, 0, 0})) == kDomain && squared_eccentricity(conic({1, 0, 1, 0, 0, 1})) == kDomain, "without");
              })
        .test("lines",
              [&](TestContext& t) {
                  t.expect(line_meets_conic(line(1, 0, -3), circle) == Points{at(3, -4), at(3, 4)} && line_meets_conic(line(1, 0, 0), product) == Points{} && line_meets_conic(line(1, 0, -2), product) == Points{plane_point(q(2), q(1, 2))} && line_meets_conic(line(1, -1, 0), conic({1, 0, -1, 0, 0, 0})) == kDomain, "a line and a conic");
                  // From (7, 1) two tangents touch the circle in (3, 4) and (4, -3).
                  t.with(conic_tangents(circle, at(7, 1)), "conic_tangents gives a value", [&](const auto& tangents) {
                      t.expect_that(zip_results(conic_tangents(circle, at(1, 1)), conic_tangents(circle, at(0, 0)), conic_tangents(circle, at(3, 4))), [&](const auto& made) {
                          const auto& [first, second, third] = made;
                          return tangents.size() == 2 && same_line(tangents[0], line(3, 4, -25)) == true && same_line(tangents[1], line(4, -3, -25)) == true && first.empty() && second.empty() && same_line(third.front(), line(3, 4, -25)) == true;
                      }, "tangents");
                  });
                  t.expect_that(conic_polar(circle, at(7, 1)), [&](const auto& value) {
                      return same_line(value, line(7, 1, -25)) == true && conic_pole(circle, line(7, 1, -25)) == at(7, 1) && refused(conic_polar(circle, at(0, 0))) && conic_pole(circle, line(1, 1, 0)) == kDomain && refused(conic_tangents(conic({1, 0, -1, 0, 0, 0}), at(1, 2)));
                  }, "poles");
                  t.with(conic_lines(conic({1, 1, -2, 1, 5, -2})), "conic_lines gives a value", [&](const auto& both) {  // (x - y + 2)(x + 2 y - 1)
                      t.expect_that(conic_lines(conic({1, 0, 1, 0, 0, 0})), [&](const auto& value) {
                          return both.size() == 2 && same_line(both[0], line(1, -1, 2)) != same_line(both[1], line(1, -1, 2)) && same_line(both[0], line(1, 2, -1)) != same_line(both[1], line(1, 2, -1)) && refused(conic_lines(circle)) && value.empty();
                      }, "the lines of a conic");
                  });
              })
        .test("two conics",
              [&](TestContext& t) {
                  t.expect(conic_meets_conic(circle, conic({0, 1, 0, 0, 0, -12})) == Points{at(-4, -3), at(-3, -4), at(3, 4), at(4, 3)}, "four points");
                  const PlaneConic up = conic({1, 0, 0, 0, -1, 0});
                  t.expect(conic_meets_conic(up, conic({0, 0, 1, -1, 0, 0})) == Points{at(0, 0), at(1, 1)}, "two parabolas");
                  t.expect(conic_meets_conic(circle, conic({1, 0, 1, -8, 0, 7})) == Points{at(4, -3), at(4, 3)} && conic_meets_conic(circle, conic({1, 0, 1, 0, 0, -9})) == Points{} && conic_meets_conic(circle, conic({2, 0, 2, 0, 0, -50})) == kDomain, "circles");
                  // Equal conics have a finite number of common points when they have no more of their own.
                  const PlaneConic none = conic({1, 0, 0, -2, 0, 3});
                  t.expect(conic_meets_conic(none, none) == Points{} && conic_meets_conic(conic({1, 0, 1, 0, 0, 1}), conic({2, 0, 2, 0, 0, 2})) == Points{} &&
                               conic_meets_conic(conic({1, 0, 2, -2, 0, 1}), conic({1, 0, 2, -2, 0, 1})) == Points{at(1, 0)}, "equal conics without a curve");
                  // x^4 + x - 1 = 0 has no solution with square roots of rational numbers.
                  t.expect(conic_meets_conic(up, conic({0, 0, 1, 1, 0, -1})) == std::unexpected(MathError::not_implemented) && conic_meets_conic(conic({1, 0, -1, 0, 0, 0}), conic({1, 0, 1, -2, -2, 0})) == Points{at(0, 0), at(2, 2)} && conic_meets_conic(conic({1, 0, -1, 0, 0, 0}), conic({1, -1, 0, 1, -1, 0})) == kDomain, "limits");
              })
        .run();
}
