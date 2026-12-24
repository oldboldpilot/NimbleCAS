// Tests for nimblecas.conformal_algebra with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: coordinates worked by hand from the equations of spheres and planes; the inversion x -> x / x^2. The fuzz tests compare
// with nimblecas.space_geometry.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.conformal_algebra;
import nimblecas.projective_algebra;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using T3 = std::array<BigRational, 3>;
using Object = CgaObject<BigRational>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto t3(std::int64_t x, std::int64_t y, std::int64_t z) -> T3 { return {r(x), r(y), r(z)}; }
auto point(std::int64_t x, std::int64_t y, std::int64_t z) -> E { return cga_point(t3(x, y, z)).value_or(E{}); }
auto sphere(const T3& c, std::int64_t square) -> E { return cga_sphere(c, r(square)).value_or(E{}); }
auto plane(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) -> E { return cga_plane<BigRational>({r(a), r(b), r(c), r(d)}).value_or(E{}); }
auto parallel(const T3& a, const T3& b) -> bool {
    return a[0].multiply(b[1]) == a[1].multiply(b[0]) && a[1].multiply(b[2]) == a[2].multiply(b[1]) && a[0].multiply(b[2]) == a[2].multiply(b[0]);
}
auto common(const std::vector<E>& objects) -> Result<Object> {
    return try_fold(objects | std::views::drop(1), objects.front(), [](const E& a, const E& b) { return a.outer(b); }).and_then(cga_describe<BigRational>);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.conformal_algebra")
        .test("objects",
              [](TestContext& t) {
                  t.expect_eq(point(1, 2, 2).multiply(point(1, 2, 2)).transform(&E::is_zero), true, "a point is a null vector");
                  t.expect_eq(point(0, 0, 0).scalar_product(point(3, 4, 0)), r(-25, 2), "p . q = -|p - q|^2 / 2");
                  t.expect_that(cga_describe(sphere(t3(1, 2, 3), 4)), [](const Object& o) { return o.kind == CgaKind::sphere && o.centre == t3(1, 2, 3) && o.squared_radius == r(4); }, "a sphere");
                  t.expect_that(cga_describe(plane(0, 0, 2, -6)), [](const Object& o) { return o.kind == CgaKind::plane && o.centre == t3(0, 0, 3) && o.direction == t3(0, 0, 2); }, "the plane z = 3");
                  t.expect_that(cga_describe(point(5, 6, 7)), [](const Object& o) { return o.kind == CgaKind::point && o.centre == t3(5, 6, 7); }, "a point");
                  t.expect_error(cga_infinity<BigRational>().and_then(cga_describe<BigRational>), MathError::domain_error, "infinity");
                  t.expect_error(cga_describe(E{}), MathError::domain_error, "a number");
                  t.expect_error(cga_describe(E::from_terms(cga_algebra(), {{3U, r(1)}, {12U, r(1)}}).value_or(E{})), MathError::domain_error, "e12 + e34 is no blade");
              })
        .test("intersections",
              [](TestContext& t) {
                  t.expect_that(common({sphere(t3(0, 0, 0), 25), plane(0, 0, 1, -3)}), [](const Object& o) {
                      return o.kind == CgaKind::circle && o.centre == t3(0, 0, 3) && o.squared_radius == r(16) && parallel(o.direction, t3(0, 0, 1));
                  }, "a sphere and a plane");
                  t.expect_that(common({sphere(t3(0, 0, 0), 1), plane(0, 0, 1, -3)}), [](const Object& o) { return o.squared_radius == r(-8); }, "that do not meet");
                  t.expect_that(common({sphere(t3(0, 0, 0), 25), sphere(t3(6, 0, 0), 25)}), [](const Object& o) {
                      return o.kind == CgaKind::circle && o.centre == t3(3, 0, 0) && o.squared_radius == r(16);
                  }, "two spheres");
                  t.expect_that(common({plane(1, 0, 0, -1), plane(0, 1, 0, -2)}), [](const Object& o) {
                      return o.kind == CgaKind::line && o.centre == t3(1, 2, 0) && parallel(o.direction, t3(0, 0, 1));
                  }, "two planes");
                  t.expect_that(common({plane(1, 0, 0, -1), plane(0, 1, 0, -2), plane(0, 0, 1, -3)}), [](const Object& o) { return o.kind == CgaKind::flat_point && o.centre == t3(1, 2, 3); }, "three planes");
                  t.expect_that(common({plane(1, 0, 0, 0), plane(0, 1, 0, 0), sphere(t3(0, 0, 1), 9)}), [](const Object& o) {
                      return o.kind == CgaKind::point_pair && o.centre == t3(0, 0, 1) && o.squared_radius == r(9) && parallel(o.direction, t3(0, 0, 1));
                  }, "a line and a sphere");
              })
        .test("through_points",
              [](TestContext& t) {
                  t.expect_that(cga_through(std::vector{point(1, 0, 0), point(0, 1, 0), point(-1, 0, 0)}).and_then(cga_describe<BigRational>), [](const Object& o) {
                      return o.kind == CgaKind::circle && o.centre == t3(0, 0, 0) && o.squared_radius == r(1);
                  }, "the unit circle");
                  t.expect_that(cga_through(std::vector{point(0, 0, 0), point(1, 1, 0), point(2, 2, 0)}).and_then(cga_describe<BigRational>), [](const Object& o) { return o.kind == CgaKind::line; }, "three points of a line");
                  t.expect_that(cga_through(std::vector{point(1, 0, 0), point(0, 1, 0), point(0, 0, 1), point(-1, 0, 0)}).and_then(cga_describe<BigRational>), [](const Object& o) {
                      return o.kind == CgaKind::sphere && o.centre == t3(0, 0, 0) && o.squared_radius == r(1);
                  }, "the unit sphere");
                  t.expect_error(cga_through(std::vector{point(1, 0, 0), point(1, 0, 0)}), MathError::domain_error, "equal points");
                  t.expect_error(cga_through(std::vector{point(1, 0, 0)}), MathError::domain_error, "one point");
                  t.expect_eq(cga_contains(sphere(t3(0, 0, 0), 9), t3(1, 2, 2)), true, "(1, 2, 2) is at the distance 3");
                  t.expect_eq(cga_contains(sphere(t3(0, 0, 0), 9), t3(1, 2, 3)), false, "(1, 2, 3) is not");
              })
        .test("point_pairs",
              [](TestContext& t) {
                  const auto pair = zip_results(cga_point<double>({1.0, 2.0, 3.0}), cga_point<double>({3.0, 2.0, 3.0})).and_then([](const auto& p) { return cga_through(std::vector{std::get<0>(p), std::get<1>(p)}); });
                  t.expect_that(pair.and_then(cga_points_of_pair), [](const auto& p) {
                      const double low = std::min(p[0][0], p[1][0]);
                      const double high = std::max(p[0][0], p[1][0]);
                      return std::abs(low - 1.0) < 1e-14 && std::abs(high - 3.0) < 1e-14 && std::abs(p[0][1] - 2.0) < 1e-14 && std::abs(p[1][2] - 3.0) < 1e-14;
                  }, "(1, 2, 3) and (3, 2, 3)");
                  t.expect_error(cga_sphere<double>({0.0, 0.0, 0.0}, 1.0).and_then(cga_points_of_pair), MathError::domain_error, "a sphere");
              })
        .test("versors",
              [](TestContext& t) {
                  const auto image = [](const Result<E>& v, const E& x) { return v.and_then([&](const E& w) { return apply_versor(w, x); }).and_then(cga_describe<BigRational>); };
                  t.expect_that(image(sphere(t3(0, 0, 0), 1), point(2, 0, 0)), [](const Object& o) { return o.kind == CgaKind::point && o.centre == T3{r(1, 2), r(0), r(0)}; }, "the inversion of (2, 0, 0)");
                  t.expect_that(image(sphere(t3(0, 0, 0), 1), plane(0, 0, 1, -1)), [](const Object& o) { return o.kind == CgaKind::sphere && o.centre == T3{r(0), r(0), r(1, 2)} && o.squared_radius == r(1, 4); },
                                "the plane z = 1 becomes a sphere");
                  t.expect_that(image(cga_dilator(t3(1, 1, 1), r(3)), point(2, 1, 0)), [](const Object& o) { return o.centre == t3(4, 1, -2); }, "a dilation about (1, 1, 1)");
                  t.expect_that(image(cga_dilator(t3(1, 1, 1), r(-1)), sphere(t3(2, 1, 0), 4)), [](const Object& o) { return o.centre == t3(0, 1, 2) && o.squared_radius == r(4); }, "the inversion in a point");
                  t.expect_error(cga_dilator(t3(0, 0, 0), r(0)), MathError::domain_error, "the factor 0");
                  t.expect_that(image(pga_translator(t3(1, 2, 3)).and_then(cga_of_pga<BigRational>), sphere(t3(1, 1, 1), 2)), [](const Object& o) { return o.centre == t3(2, 3, 4) && o.squared_radius == r(2); }, "a translation");
                  t.expect_error(cga_of_pga(point(0, 0, 0)), MathError::domain_error, "from another algebra");
              })
        .run();
}
