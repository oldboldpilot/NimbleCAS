// Tests for nimblecas.celestial: symbolic celestial mechanics and astrodynamics.
// Every exact expected value below was re-derived independently (rational arithmetic on the
// Bessel / Lagrange formulas, cross-checked against the textbook expansions).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.latex;
import nimblecas.celestial;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::MathError;
using nimblecas::PowerSeries;
using nimblecas::Rational;
using nimblecas::simplify;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
namespace cel = nimblecas::celestial;

namespace {

[[nodiscard]] auto R(std::int64_t n, std::int64_t d = 1) -> Rational {
    return Rational::make(n, d).value();
}
[[nodiscard]] auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
[[nodiscard]] auto I(std::int64_t n) -> Expr { return Expr::integer(n); }
[[nodiscard]] auto ipow(const Expr& b, std::int64_t e) -> Expr { return Expr::power(b, I(e)); }

// Every listed (power, harmonic, coefficient) matches exactly, and nothing else is present.
auto expect_terms(TestContext& t, const cel::EccentricitySeries& s,
                  std::vector<std::tuple<std::size_t, std::size_t, Rational>> want,
                  std::string_view what) -> void {
    for (const auto& [p, k, c] : want) {
        t.expect(s.coefficient(p, k) == c,
                 std::format("{}: e^{} harmonic {} = {}, got {}", what, p, k, c.to_string(),
                             s.coefficient(p, k).to_string()));
    }
    t.expect(s.terms().size() == want.size(),
             std::format("{}: {} terms, got {}", what, want.size(), s.terms().size()));
}

// Newton solution of Kepler's equation (numeric reference for cross-checks only).
[[nodiscard]] auto solve_kepler(double e, double M) -> double {
    double E = M;
    for (int i = 0; i < 100; ++i) {
        E -= (E - e * std::sin(E) - M) / (1.0 - e * std::cos(E));
    }
    return E;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.celestial")
        .test("kepler_eccentric_anomaly_series",
              [&](TestContext& t) {
                  auto s = cel::eccentric_anomaly_series(5);
                  t.expect(s.has_value(), "E - M series builds");
                  if (!s) {
                      return;
                  }
                  // E - M = e sinM + e^2/2 sin2M + e^3/8 (3 sin3M - sinM)
                  //       + e^4/6 (2 sin4M - sin2M) + e^5/384 (125 sin5M - 81 sin3M + 2 sinM)
                  expect_terms(t, *s,
                               {{1, 1, R(1)}, {2, 2, R(1, 2)}, {3, 1, R(-1, 8)}, {3, 3, R(3, 8)},
                                {4, 2, R(-1, 6)}, {4, 4, R(1, 3)}, {5, 1, R(1, 192)},
                                {5, 3, R(-27, 128)}, {5, 5, R(125, 384)}},
                               "E - M");
                  // Order-2 truncation as an Expr: e sin M + (1/2) e^2 sin(2M).
                  auto s2 = cel::eccentric_anomaly_series(2);
                  const Expr want = simplify(Expr::sum(
                      {Expr::product({sym("e"), Expr::apply("sin", {sym("M")})}),
                       Expr::product({Expr::rational(1, 2).value(), ipow(sym("e"), 2),
                                      Expr::apply("sin", {Expr::product({I(2), sym("M")})})})}))
                                        .value();
                  t.expect(s2.has_value() && s2->to_expr().is_equivalent_to(want),
                           "order-2 Expr form");
                  // Numeric cross-check against Newton at e = 0.1, M = 1, inside the bound.
                  const double e = 0.1;
                  const double M = 1.0;
                  const double err = std::abs(solve_kepler(e, M) - M - s->evaluate(e, M));
                  auto bound = cel::eccentric_anomaly_remainder_bound(5, e);
                  t.expect(bound.has_value() && err <= *bound && *bound < 1e-5,
                           std::format("|E - M - S5| = {:.3e} <= bound {:.3e}", err,
                                       bound ? *bound : -1.0));
                  // The bound is finite inside e < 1 but grows past the Laplace limit
                  // (0.6627...), where the e-power series stops converging at M = pi/2.
                  auto b7 = cel::eccentric_anomaly_remainder_bound(5, 0.7);
                  t.expect(b7.has_value() && *b7 > *bound, "bound at e = 0.7 is much weaker");
                  t.expect(cel::eccentric_anomaly_remainder_bound(5, 1.0).error() ==
                               MathError::domain_error,
                           "no bound at e = 1 (parabolic)");
              })
        .test("equation_of_centre_and_radius_series",
              [&](TestContext& t) {
                  auto nu = cel::equation_of_centre_series(5);
                  t.expect(nu.has_value(), "equation of the centre builds");
                  if (nu) {
                      // ν - M = 2e sinM + 5/4 e^2 sin2M + e^3 (13/12 sin3M - 1/4 sinM)
                      //       + e^4 (103/96 sin4M - 11/24 sin2M)
                      //       + e^5 (1097/960 sin5M - 43/64 sin3M + 5/96 sinM)
                      expect_terms(t, *nu,
                                   {{1, 1, R(2)}, {2, 2, R(5, 4)}, {3, 1, R(-1, 4)},
                                    {3, 3, R(13, 12)}, {4, 2, R(-11, 24)}, {4, 4, R(103, 96)},
                                    {5, 1, R(5, 96)}, {5, 3, R(-43, 64)}, {5, 5, R(1097, 960)}},
                                   "nu - M");
                      const double e = 0.1;
                      const double M = 1.0;
                      const double E = solve_kepler(e, M);
                      const double nu_true = 2.0 * std::atan2(std::sqrt(1 + e) * std::sin(E / 2),
                                                              std::sqrt(1 - e) * std::cos(E / 2));
                      t.expect(std::abs(nu_true - M - nu->evaluate(e, M)) < 1e-5,
                               "equation of the centre agrees numerically at e = 0.1");
                  }
                  auto ra = cel::radius_series(5);
                  t.expect(ra.has_value(), "r/a builds");
                  if (ra) {
                      // r/a = 1 + e^2/2 - e cosM - e^2/2 cos2M + 3e^3/8 (cosM - cos3M) + ...
                      expect_terms(t, *ra,
                                   {{0, 0, R(1)}, {1, 1, R(-1)}, {2, 0, R(1, 2)}, {2, 2, R(-1, 2)},
                                    {3, 1, R(3, 8)}, {3, 3, R(-3, 8)}, {4, 2, R(1, 3)},
                                    {4, 4, R(-1, 3)}, {5, 1, R(-5, 192)}, {5, 3, R(45, 128)},
                                    {5, 5, R(-125, 384)}},
                                   "r/a");
                  }
                  auto ar = cel::inverse_radius_series(5);
                  t.expect(ar.has_value(), "a/r builds");
                  if (ar) {
                      expect_terms(t, *ar,
                                   {{0, 0, R(1)}, {1, 1, R(1)}, {2, 2, R(1)}, {3, 1, R(-1, 8)},
                                    {3, 3, R(9, 8)}, {4, 2, R(-1, 3)}, {4, 4, R(4, 3)},
                                    {5, 1, R(1, 192)}, {5, 3, R(-81, 128)}, {5, 5, R(625, 384)}},
                                   "a/r");
                      const double e = 0.1;
                      const double E = solve_kepler(e, 1.0);
                      t.expect(std::abs(1.0 / (1.0 - e * std::cos(E)) - ar->evaluate(e, 1.0)) < 1e-5,
                               "a/r agrees numerically at e = 0.1");
                  }
                  // J_1(e) = e/2 - e^3/16 + e^5/384.
                  auto j1 = cel::bessel_j_series(1, 1, 5);
                  t.expect(j1.has_value() && j1->coefficient(1) == R(1, 2) &&
                               j1->coefficient(3) == R(-1, 16) && j1->coefficient(5) == R(1, 384),
                           "J_1 series");
                  // J_{-1} = -J_1.
                  auto jm1 = cel::bessel_j_series(-1, 1, 5);
                  t.expect(jm1.has_value() && jm1->coefficient(1) == R(-1, 2), "J_{-1} = -J_1");
              })
        .test("f_and_g_series",
              [&](TestContext& t) {
                  auto fg = cel::fg_series(4);
                  t.expect(fg.has_value(), "f and g build");
                  if (!fg) {
                      return;
                  }
                  const Expr u = sym("u");
                  const Expr p = sym("p");
                  const Expr q = sym("q");
                  const auto same = [](const Expr& a, const Expr& b) {
                      return nimblecas::expand(a).value().is_equivalent_to(nimblecas::expand(b).value());
                  };
                  // f = 1 - u t^2/2 + u p t^3/2 + u(u - 15p^2 + 3q) t^4/24
                  t.expect(fg->F[1] == I(0), "F_1 = 0");
                  t.expect(same(fg->F[2], Expr::product({I(-1), u})), "F_2 = -u");
                  t.expect(same(fg->F[3], Expr::product({I(3), u, p})), "F_3 = 3up");
                  t.expect(same(fg->F[4], Expr::sum({ipow(u, 2),
                                                     Expr::product({I(-15), u, ipow(p, 2)}),
                                                     Expr::product({I(3), u, q})})),
                           "F_4 = u^2 - 15up^2 + 3uq");
                  // g = t - u t^3/6 + u p t^4/4
                  t.expect(fg->G[1] == I(1) && fg->G[2] == I(0), "G_1 = 1, G_2 = 0");
                  t.expect(same(fg->G[3], Expr::product({I(-1), u})), "G_3 = -u");
                  t.expect(same(fg->G[4], Expr::product({I(6), u, p})), "G_4 = 6up");
                  auto gt = fg->g();
                  const Expr g_want = Expr::sum(
                      {sym("t"), Expr::product({Expr::rational(-1, 6).value(), u, ipow(sym("t"), 3)}),
                       Expr::product({Expr::rational(1, 4).value(), u, p, ipow(sym("t"), 4)})});
                  t.expect(gt.has_value() && same(*gt, g_want), "g(t) through t^4");
              })
        .test("stumpff_functions",
              [&](TestContext& t) {
                  auto C = cel::stumpff_series(2, 4);
                  auto S = cel::stumpff_series(3, 4);
                  t.expect(C.has_value() && C->coefficient(0) == R(1, 2) &&
                               C->coefficient(1) == R(-1, 24) && C->coefficient(2) == R(1, 720) &&
                               C->coefficient(3) == R(-1, 40320),
                           "C(z) = 1/2 - z/24 + z^2/720 - ...");
                  t.expect(S.has_value() && S->coefficient(0) == R(1, 6) &&
                               S->coefficient(1) == R(-1, 120) && S->coefficient(2) == R(1, 5040),
                           "S(z) = 1/6 - z/120 + z^2/5040 - ...");
                  // c_k(z) = 1/k! - z c_{k+2}(z), checked as exact PowerSeries identities.
                  auto c4 = cel::stumpff_series(4, 4);
                  auto z = PowerSeries::variable(5);
                  if (C && c4 && z) {
                      auto zc4 = z->multiply(*c4).value();
                      auto rhs = PowerSeries::constant(R(1, 2), 5).value().subtract(zc4).value();
                      t.expect(rhs.is_equal(*C), "C = 1/2 - z c_4");
                  }
                  // Closed forms agree with the series (numeric, both branches).
                  const auto eval = [](const PowerSeries& s, double x) {
                      double acc = 0.0;
                      for (std::size_t k = 0; k < s.order(); ++k) {
                          const Rational c = s.coefficient(k);
                          acc += static_cast<double>(c.numerator()) /
                                 static_cast<double>(c.denominator()) * std::pow(x, k);
                      }
                      return acc;
                  };
                  const Expr C_ell = cel::stumpff_c(sym("z"), cel::StumpffBranch::elliptic);
                  const Expr S_hyp = cel::stumpff_s(sym("z"), cel::StumpffBranch::hyperbolic);
                  auto c_cpp = nimblecas::to_cpp(C_ell);
                  t.expect(c_cpp.has_value() &&
                               c_cpp->find("std::cos(std::sqrt(z))") != std::string::npos,
                           "C(z) exports to C++");
                  if (C && S) {
                      const double zc = 0.25;
                      t.expect(std::abs((1 - std::cos(std::sqrt(zc))) / zc - eval(*C, zc)) < 1e-10,
                               "elliptic C closed form matches the series at z = 1/4");
                      const double zh = -0.25;
                      const double w = -zh;
                      t.expect(std::abs((std::sinh(std::sqrt(w)) - std::sqrt(w)) / std::pow(w, 1.5) -
                                        eval(*S, zh)) < 1e-12,
                               "hyperbolic S closed form matches the series at z = -1/4");
                      t.expect(S_hyp.size() > 0, "hyperbolic S is built");
                  }
              })
        .run();
}
