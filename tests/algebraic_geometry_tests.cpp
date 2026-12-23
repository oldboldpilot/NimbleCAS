// Tests for nimblecas.algebraic_geometry.
// @author Olumuyiwa Oluwasanmi
//
// Known answers: Fulton, "Algebraic Curves", section 3.3 (the multiplicity 14), checked with
// sympy 1.14 as the dimension of Q[x, y] / (f, g, m^N); point counts over F_p by brute force in
// Python; the curve 11.a of the LMFDB (discriminant, j-invariant, 5-torsion); Bachet's doubling
// on y^2 = x^3 - 2; the rest by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.groebner;
import nimblecas.algebraic_geometry;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const MvPoly x = MvPoly::variable("x");
const MvPoly y = MvPoly::variable("y");
const MvPoly z = MvPoly::variable("z");
const MvPoly t = MvPoly::variable("t");
const MvPoly one = MvPoly::one();

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto k(std::int64_t n) -> MvPoly { return MvPoly::constant(q(n)); }
auto at(std::int64_t a, std::int64_t b) -> PlanePoint { return {q(a), q(b)}; }
auto point(std::int64_t a, std::int64_t b) -> EllipticPoint {
    return EllipticPoint::at(q(a), q(b));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.algebraic_geometry")
        .test("homogenization",
              [](TestContext& c) {
                  const auto f = y.pow(2) - x.pow(3) - x - one;
                  const auto h = homogenize(f, "z");
                  c.expect(h && *h == y.pow(2) * z - x.pow(3) - x * z.pow(2) - z.pow(3), "cubic");
                  c.expect(h && dehomogenize(*h, "z") == f, "and back");
                  c.expect(!homogenize(f, "x"), "variable already in use");
              })
        .test("singular_points",
              [](TestContext& c) {
                  const auto node = singular_points(y.pow(2) - x.pow(2) - x.pow(3), "x", "y");
                  c.expect(node && node->finite && node->distinct == 1 &&
                               node->rational == std::vector<PlanePoint>{at(0, 0)},
                           "node");
                  const auto smooth = singular_points(x.pow(2) + y.pow(2) - one, "x", "y");
                  c.expect(smooth && smooth->distinct == 0, "circle");
                  const auto doubled = singular_points((x - y).pow(2), "x", "y");
                  c.expect(doubled && !doubled->finite, "double line");
                  // (x^2 - 2)^2 = y^2 (y + 1) has nodes at (+-sqrt 2, 0), both irrational.
                  const auto irrational = singular_points((x.pow(2) - k(2)).pow(2) - y.pow(2) -
                                                              y.pow(3),
                                                          "x", "y");
                  c.expect(irrational && irrational->distinct == 2 && irrational->rational.empty(),
                           "irrational singular points");
                  const auto cusp = projective_singular_points(y * z.pow(2) - x.pow(3), "x", "y",
                                                               "z");
                  c.expect(cusp && cusp->distinct == 1 &&
                               cusp->rational ==
                                   std::vector<ProjectivePoint>{{q(0), q(1), q(0)}},
                           "cusp at infinity");
                  const auto corner = projective_singular_points(x * y.pow(2) - z.pow(3), "x",
                                                                 "y", "z");
                  c.expect(corner && corner->rational ==
                                         std::vector<ProjectivePoint>{{q(1), q(0), q(0)}},
                           "at (1 : 0 : 0)");
                  c.expect(!projective_singular_points(x - one, "x", "y", "z"), "inhomogeneous");
                  c.expect(!singular_points(z, "x", "y"), "foreign variable");
              })
        .test("local_data_and_tangents",
              [](TestContext& c) {
                  const auto node = local_data(y.pow(2) - x.pow(2) - x.pow(3), "x", "y", at(0, 0));
                  c.expect(node && node->multiplicity == 2 &&
                               node->tangent_cone == y.pow(2) - x.pow(2),
                           "node");
                  const auto off = local_data(x, "x", "y", at(3, 0));
                  c.expect(off && off->multiplicity == 0 && off->tangent_cone == k(3), "off");
                  const auto line = tangent_line(x.pow(2) + y.pow(2) - k(25), "x", "y", at(3, 4));
                  c.expect(line && *line == k(6) * x + k(8) * y - k(50), "tangent to the circle");
                  c.expect(!tangent_line(x * y, "x", "y", at(0, 0)), "singular point");
              })
        .test("intersection_multiplicity",
              [](TestContext& c) {
                  const auto i = [](const MvPoly& f, const MvPoly& g) {
                      const auto m = intersection_multiplicity(f, g, "x", "y", at(0, 0));
                      return m ? static_cast<int>(*m) : -1;
                  };
                  const auto cusp = y.pow(2) - x.pow(3);
                  c.expect(i(y - x.pow(2), y) == 2 && i(cusp, x) == 2 && i(cusp, y) == 3 &&
                               i(cusp, y.pow(2) - k(2) * x.pow(3)) == 6 && i(x, y) == 1 &&
                               i(x, y - one) == 0 &&
                               i(y.pow(2) - x.pow(2) - x.pow(3), y - x) == 3,
                           "small cases");
                  const auto r2 = x.pow(2) + y.pow(2);
                  c.expect(i(r2.pow(2) + k(3) * x.pow(2) * y - y.pow(3),
                             r2.pow(3) - k(4) * x.pow(2) * y.pow(2)) == 14,
                           "Fulton's example");
                  c.expect(i(x * (x - one), (x - one) * y) == 1, "common factor elsewhere");
                  const auto common = intersection_multiplicity(x * y, x, "x", "y", at(0, 0));
                  c.expect(!common && common == std::unexpected(MathError::undefined_value),
                           "common component");
              })
        .test("bezout",
              [](TestContext& c) {
                  const auto circle = x.pow(2) + y.pow(2) - one;
                  const auto r = rational_intersections(circle, y - x.pow(2) + one, "x", "y");
                  c.expect(r && r->bezout == 4 && r->rational.size() == 3, "circle and parabola");
                  std::size_t total = 0;
                  for (const auto& p : r ? r->rational : std::vector<Intersection>{}) {
                      total += p.multiplicity;
                      c.expect(p.multiplicity == (p.point.y == q(-1) ? 2U : 1U), "tangency");
                  }
                  c.expect(total == 4, "all rational");
                  const auto parallel = rational_intersections(x, x - one, "x", "y");
                  c.expect(parallel && parallel->rational.size() == 1 &&
                               parallel->rational[0].point == ProjectivePoint{q(0), q(1), q(0)},
                           "parallel lines meet at infinity");
                  const auto concentric =
                      rational_intersections(circle, x.pow(2) + y.pow(2) - k(4), "x", "y");
                  c.expect(concentric && concentric->rational.empty() && concentric->bezout == 4,
                           "the circular points are not rational");
                  // Two triples of lines: nine rational points. Once too slow to finish in 5 s.
                  const auto nine = rational_intersections(
                      (k(2) * x - y) * (k(2) * x - y - k(2)) * (y + k(2)),
                      (k(2) - x - k(2) * y) * (k(2) - x) * (x - k(2) * y - one), "x", "y");
                  c.expect(nine && nine->bezout == 9 && nine->rational.size() == 9, "nine points");
                  c.expect(!bezout_number(x * y, x, "x", "y"), "common component");
                  const auto n = bezout_number(circle, y.pow(3) - x, "x", "y");
                  c.expect(n && *n == 6, "2 * 3");
              })
        .test("genus_and_conics",
              [](TestContext& c) {
                  const auto genus = [](const MvPoly& f) {
                      const auto g = genus_of_smooth_curve(f, "x", "y");
                      return g ? static_cast<int>(*g) : -1;
                  };
                  c.expect(genus(x + y) == 0 && genus(x.pow(2) + y.pow(2) - one) == 0 &&
                               genus(y.pow(2) - x.pow(3) - x - one) == 1 &&
                               genus(x.pow(4) + y.pow(4) - one) == 3,
                           "smooth curves");
                  const auto nodal = genus_of_smooth_curve(y.pow(2) - x.pow(2) - x.pow(3), "x", "y");
                  c.expect(!nodal && nodal == std::unexpected(MathError::not_implemented), "node");
                  c.expect(genus(y - x.pow(3)) == -1, "singular only at infinity");
                  c.expect(!genus_of_smooth_curve(one, "x", "y"), "constant");
                  const auto p = parametrize_conic(x.pow(2) + y.pow(2) - one, "x", "y",
                                                   at(-1, 0), "t");
                  c.expect(p && p->x_numerator == one - t.pow(2) && p->y_numerator == k(2) * t &&
                               p->denominator == one + t.pow(2),
                           "the circle");
                  c.expect(!parametrize_conic(x * y, "x", "y", at(0, 0), "t"), "two lines");
                  c.expect(!parametrize_conic(x.pow(2) - y, "x", "y", at(1, 0), "t"), "off");
              })
        .test("elliptic_curves_over_q",
              [](TestContext& c) {
                  const auto e = EllipticCurve::short_weierstrass(q(0), q(17));
                  const auto sum = e ? e->add(point(-2, 3), point(2, 5))
                                     : make_error<EllipticPoint>(MathError::domain_error);
                  c.expect(sum && *sum == EllipticPoint::at(q(1, 4), q(-33, 8)), "chord");
                  const auto bachet = EllipticCurve::short_weierstrass(q(0), q(-2));
                  const auto twice = bachet->multiply(point(3, 5), 2);
                  c.expect(twice && *twice == EllipticPoint::at(q(129, 100), q(-383, 1000)),
                           "doubling");
                  const auto infinite = bachet->torsion_order(point(3, 5));
                  c.expect(infinite && !infinite->has_value(), "infinite order");
                  const auto big = bachet->multiply(point(3, 5), 129);
                  c.expect(!big && big == std::unexpected(MathError::overflow), "too large a multiple");
                  const auto six = EllipticCurve::short_weierstrass(q(0), q(1));
                  c.expect(six->torsion_order(point(2, 3)).value_or(0) == 6 &&
                               six->torsion_order(point(0, 1)).value_or(0) == 3 &&
                               six->torsion_order(point(-1, 0)).value_or(0) == 2 &&
                               six->torsion_order(EllipticPoint{}).value_or(0) == 1,
                           "torsion of y^2 = x^3 + 1");
                  c.expect(six->multiply(point(2, 3), std::numeric_limits<std::int64_t>::min())
                                   .value_or(point(9, 9)) == *six->multiply(point(2, 3), -2),
                           "torsion multiples of any size");
                  c.expect(*six->j_invariant() == q(0) &&
                               *EllipticCurve::short_weierstrass(q(1), q(0))->j_invariant() ==
                                   q(1728),
                           "j = 0 and 1728");
                  const auto eleven = EllipticCurve::make(q(0), q(-1), q(1), q(-10), q(-20));
                  c.expect(eleven && eleven->discriminant() == q(-161051) &&
                               *eleven->j_invariant() == q(-122023936, 161051) &&
                               eleven->torsion_order(point(5, 5)).value_or(0) == 5,
                           "11.a");
                  c.expect(!EllipticCurve::short_weierstrass(q(-3), q(2)), "singular");
                  c.expect(!six->add(point(1, 1), point(2, 3)), "off the curve");
              })
        .test("elliptic_curves_over_fp",
              [](TestContext& c) {
                  const auto count = [](std::int64_t p, std::int64_t a1, std::int64_t a2,
                                        std::int64_t a3, std::int64_t a4, std::int64_t a6) {
                      const auto e = FiniteEllipticCurve::make(p, a1, a2, a3, a4, a6);
                      return e ? e->count() : 0U;
                  };
                  c.expect(count(5, 0, 0, 0, 1, 1) == 9 && count(2, 0, 0, 1, 0, 0) == 3 &&
                               count(3, 0, 0, 0, -1, 0) == 4 && count(97, 0, 0, 0, 2, 3) == 100 &&
                               count(101, 1, 0, 1, -1, 0) == 102,
                           "point counts");
                  const auto e = FiniteEllipticCurve::make(5, 0, 0, 0, 1, 1);
                  // (0,1) doubled: slope 1 / 2 = 3, x = 9 = 4, y = -(1 + 3 * 4) = 2.
                  c.expect(e && e->add(FpPoint::at(0, 1), FpPoint::at(0, 1)).value_or(FpPoint{}) ==
                                    FpPoint::at(4, 2),
                           "doubling");
                  c.expect(e && !e->add(FpPoint::at(1, 0), FpPoint{}), "off the curve");
                  c.expect(!FiniteEllipticCurve::make(9, 0, 0, 0, 1, 1), "composite");
                  c.expect(!FiniteEllipticCurve::make(5, 0, 0, 0, 2, 2), "singular mod 5");
                  const auto huge = FiniteEllipticCurve::make(1000003, 0, 0, 0, 1, 1);
                  c.expect(!huge && huge == std::unexpected(MathError::not_implemented), "too large");
              })
        .run();
}
