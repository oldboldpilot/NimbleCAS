// Tests for nimblecas.projective_algebra with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: coordinates worked by hand; the theorem of Mozzi and Chasles; C. Gunn, arXiv:2002.04509, for the form of points and
// planes. The fuzz tests compare with nimblecas.space_geometry and nimblecas.space_maps.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.projective_algebra;
import nimblecas.quaternion;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using T3 = std::array<BigRational, 3>;
constexpr double kPi = std::numbers::pi;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto t3(std::int64_t x, std::int64_t y, std::int64_t z) -> T3 { return {r(x), r(y), r(z)}; }
auto point(std::int64_t x, std::int64_t y, std::int64_t z) -> E { return pga_point(t3(x, y, z)).value_or(E{}); }
auto plane(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) -> E { return pga_plane<BigRational>({r(a), r(b), r(c), r(d)}).value_or(E{}); }
auto line(const T3& p, const T3& u) -> E { return pga_line(p, u).value_or(E{}); }
auto close(const std::array<double, 3>& a, const std::array<double, 3>& b) -> bool {
    return std::ranges::equal(a, b, [](double x, double y) { return std::abs(x - y) < 1e-13; });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.projective_algebra")
        .test("intersections",
              [](TestContext& t) {
                  // x = 1, y = 2, z = 3 meet in (1, 2, 3).
                  const auto meet = plane(1, 0, 0, -1).outer(plane(0, 1, 0, -2)).and_then([](const E& l) { return l.outer(plane(0, 0, 1, -3)); });
                  t.expect_eq(meet, point(1, 2, 3), "three planes");
                  t.expect_eq(meet.and_then(pga_coordinates<BigRational>), t3(1, 2, 3), "its coordinates");
                  t.expect_eq(plane(1, 0, 0, -1).outer(plane(0, 1, 0, -2)), line(t3(1, 2, 0), t3(0, 0, 1)), "x = 1 and y = 2: a line along z");
                  t.expect_eq(plane(1, 1, 1, -6).outer(point(1, 2, 3)).transform(&E::is_zero), true, "a point on a plane");
                  t.expect_error(pga_direction(t3(1, 0, 0)).and_then(pga_coordinates<BigRational>), MathError::domain_error, "a point at infinity");
              })
        .test("joins",
              [](TestContext& t) {
                  t.with(pga_line_through(point(1, 0, 0), point(0, 1, 0)), "a line", [&](const E& l) {
                      t.expect_that(pga_line_parts(l), [](const auto& p) { return p.direction == t3(-1, 1, 0) && p.point == T3{r(1, 2), r(1, 2), r(0)}; }, "from (1, 0, 0) to (0, 1, 0)");
                      t.expect_eq(pga_plane_through(point(0, 0, 1), l), plane(1, 1, 1, -1), "x + y + z = 1");
                  });
                  t.expect_eq(pga_line_through(point(1, 2, 3), point(1, 2, 3)).transform(&E::is_zero), true, "equal points");
                  t.expect_error(pga_line_through(point(1, 2, 3), plane(1, 0, 0, 0)), MathError::domain_error, "a plane for a point");
                  t.expect_error(pga_line_parts(E::from_terms(pga_algebra(), {{3U, r(1)}, {12U, r(1)}}).value_or(E{})), MathError::domain_error, "e12 + e34 is no line");
              })
        .test("projections",
              [](TestContext& t) {
                  t.expect_eq(pga_project(point(1, 2, 5), plane(0, 0, 2, 0)).and_then(pga_coordinates<BigRational>), t3(1, 2, 0), "a point on z = 0");
                  t.expect_eq(pga_project(point(3, 4, 5), line(t3(0, 0, 1), t3(1, 0, 0))).and_then(pga_coordinates<BigRational>), t3(3, 0, 1), "a point on a line");
                  t.expect_that(pga_project(line(t3(0, 0, 1), t3(1, 0, 1)), plane(0, 0, 1, 0)).and_then(pga_line_parts<BigRational>),
                                [](const auto& p) { return p.direction == t3(1, 0, 0) && p.point == t3(0, 0, 0); }, "the shadow of a line");
                  t.expect_eq(pga_project(plane(1, 0, 0, 0), point(4, 5, 6)), plane(1, 0, 0, -4), "the parallel plane through a point");
                  t.expect_eq(pga_project(line(t3(0, 0, 0), t3(0, 0, 1)), plane(0, 0, 1, 0)).transform(&E::is_zero), true, "a line at right angles");
                  t.expect_error(pga_project(point(1, 0, 0), point(0, 0, 0)), MathError::domain_error, "two points");
                  t.expect_error(pga_project(point(1, 0, 0), plane(0, 0, 0, 1)), MathError::division_by_zero, "the plane at infinity");
              })
        .test("distances",
              [](TestContext& t) {
                  t.expect_eq(pga_squared_distance(point(1, 2, 3), point(4, 6, 3)), r(25), "two points");
                  t.expect_eq(zip_results(point(1, 2, 3).scale(r(2)), point(4, 6, 3).scale(r(-3))).and_then([](const auto& p) { return pga_squared_distance(std::get<0>(p), std::get<1>(p)); }), r(25), "with weights");
                  t.expect_eq(pga_squared_distance(point(1, 2, 3), plane(0, 0, 2, 0)), r(9), "a point and a plane");
                  t.expect_eq(pga_squared_distance(line(t3(0, 0, 0), t3(0, 0, 2)), point(3, 4, 9)), r(25), "a line and a point");
                  t.expect_eq(pga_squared_distance(line(t3(0, 0, 0), t3(1, 0, 0)), line(t3(5, 5, 7), t3(0, 3, 0))), r(49), "skew lines");
                  t.expect_eq(pga_squared_distance(line(t3(0, 0, 0), t3(1, 0, 0)), line(t3(5, 3, 4), t3(-2, 0, 0))), r(25), "parallel lines");
                  t.expect_error(pga_squared_distance(plane(1, 0, 0, 0), plane(1, 0, 0, 1)), MathError::domain_error, "two planes");
              })
        .test("motions",
              [](TestContext& t) {
                  const auto moved = [](const Result<E>& m, const E& x) { return m.and_then([&](const E& v) { return apply_versor(v, x); }); };
                  t.expect_eq(moved(pga_translator(t3(1, 2, 3)), point(1, 1, 1)), point(2, 3, 4), "a translation of a point");
                  t.expect_eq(moved(pga_translator(t3(1, 2, 3)), plane(1, 0, 0, 0)), plane(1, 0, 0, -1), "of a plane");
                  // A quarter turn about the line x = 1, y = 0 along z: (2, 0, 5) -> (1, 1, 5).
                  t.expect_eq(moved(pga_rotation_by_tangent(line(t3(1, 0, 0), t3(0, 0, 1)), r(1)), point(2, 0, 5)).and_then(pga_coordinates<BigRational>), t3(1, 1, 5), "a quarter turn");
                  t.expect_that(pga_rotation_by_tangent(line(t3(1, 0, 0), t3(0, 0, 1)), r(1)).and_then(pga_motion_matrix<BigRational>), [](const auto& m) {
                      return m == std::vector<std::vector<BigRational>>{{r(0), r(-1), r(0), r(1)}, {r(1), r(0), r(0), r(-1)}, {r(0), r(0), r(1), r(0)}, {r(0), r(0), r(0), r(1)}};
                  }, "its matrix");
                  t.expect_that(pga_motion_matrix(plane(1, 0, 0, -1)), [](const auto& m) {
                      return m == std::vector<std::vector<BigRational>>{{r(-1), r(0), r(0), r(2)}, {r(0), r(1), r(0), r(0)}, {r(0), r(0), r(1), r(0)}, {r(0), r(0), r(0), r(1)}};
                  }, "the mirror x = 1");
                  t.with(pga_motion_matrix(plane(1, 2, 2, -1)), "a mirror", [&](const auto& m) { t.expect_eq(pga_versor_of_matrix(m).and_then(pga_motion_matrix<BigRational>), m, "there and back"); });
                  t.expect_error(pga_versor_of_matrix<BigRational>({{r(1)}}), MathError::domain_error, "a small matrix");
              })
        .test("screws",
              [](TestContext& t) {
                  const auto axis = pga_line<double>({1.0, 2.0, 0.0}, {0.0, 0.0, 3.0});
                  t.with(axis.and_then([](const D& l) { return pga_screw(l, 1.25, 0.5); }), "a screw", [&](const D& m) {
                      t.expect_that(pga_screw_of(m), [](const PgaScrew& s) {
                          return close(s.point, {1.0, 2.0, 0.0}) && close(s.direction, {0.0, 0.0, 1.0}) && std::abs(s.angle - 1.25) < 1e-14 && std::abs(s.step - 0.5) < 1e-14;
                      }, "Mozzi and Chasles");
                      t.expect_that(m.scale(-7.0).and_then(pga_screw_of), [](const PgaScrew& s) { return std::abs(s.angle - 1.25) < 1e-14; }, "of another norm and sign");
                  });
                  t.expect_that(axis.and_then([](const D& l) { return pga_screw(l, kPi, 0.0); }).and_then([](const D& m) {
                      return pga_point<double>({2.0, 2.0, 4.0}).and_then([&](const D& p) { return apply_versor(m, p); });
                  }).and_then(pga_coordinates<double>), [](const auto& x) { return close(x, {0.0, 2.0, 4.0}); }, "half a turn");
                  t.expect_that(pga_translator<double>({0.0, 3.0, 4.0}).and_then(pga_screw_of), [](const PgaScrew& s) {
                      return s.angle == 0.0 && std::abs(s.step - 5.0) < 1e-14 && close(s.direction, {0.0, 0.6, 0.8});
                  }, "a translation");
                  t.expect_error(pga_screw_of(D{}), MathError::domain_error, "a number");
              })
        .test("dual_quaternions",
              [](TestContext& t) {
                  using Q = Quaternion<BigRational>;
                  const auto one = Q::make(r(1), r(0), r(0), r(0));
                  const auto half_step = Q::make(r(0), r(1, 2), r(1), r(3, 2));
                  t.expect_eq(zip_results(one, half_step).and_then([](const auto& q) { return pga_motor_of_dual_quaternion(std::get<0>(q), std::get<1>(q)); }), pga_translator(t3(1, 2, 3)), "a translation");
                  t.with(pga_rotation_by_tangent(line(t3(1, 2, 3), t3(1, 1, 0)), r(1, 3)), "a rotation", [&](const E& m) {
                      t.expect_eq(dual_quaternion_of_pga_motor(m).and_then([](const auto& q) { return pga_motor_of_dual_quaternion(q.first, q.second); }), m, "there and back");
                  });
                  t.expect_error(dual_quaternion_of_pga_motor(plane(1, 0, 0, 0)), MathError::domain_error, "a plane");
              })
        .run();
}
