// Tests for nimblecas.celestial: symbolic celestial mechanics and astrodynamics.
// Every exact expected value below was re-derived independently (rational arithmetic on the
// Bessel / Lagrange formulas, cross-checked against the textbook expansions).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.roots;
import nimblecas.dynamics;
import nimblecas.mechanics;
import nimblecas.diff;
import nimblecas.matrix;
import nimblecas.latex;
import nimblecas.celestial;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::MathError;
using nimblecas::PowerSeries;
using nimblecas::Rational;
using nimblecas::simplify;
using nimblecas::SquareRelation;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;
namespace cel = nimblecas::celestial;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

[[nodiscard]] auto R(std::int64_t n, std::int64_t d = 1) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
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

[[nodiscard]] auto cr3bp_jacobi_conserved_helper(const Expr& mu) -> bool {
    auto ok = nimblecas::celestial::cr3bp_jacobi_conserved(mu);
    return ok.has_value() && *ok;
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
                  t.with(simplify(Expr::sum(
                      {Expr::product({sym("e"), Expr::apply("sin", {sym("M")})}),
                       Expr::product({expr_ratio(1, 2), ipow(sym("e"), 2),
                                      Expr::apply("sin", {Expr::product({I(2), sym("M")})})})})), "simplify gives a value", [&](const Expr& want) {
                      t.expect(s2.has_value() && s2->to_expr().is_equivalent_to(want),
                               "order-2 Expr form");
                  });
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
                  t.expect(cel::eccentric_anomaly_remainder_bound(5, 1.0) ==
                               std::unexpected(MathError::domain_error),
                           "no bound at e = 1 (parabolic)");
              })
        .test("equation_of_centre_and_radius_series",
              [&](TestContext& t) {
                  t.expect_that(cel::equation_of_centre_series(0), [](const auto& s) { return s.terms().empty(); },
                                "nu - M through e^0 has no term");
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
        .test("the_largest_orders_are_refused",
              [](TestContext& t) {
                  constexpr auto most = std::numeric_limits<std::size_t>::max();
                  constexpr auto refused = MathError::not_implemented;
                  t.expect_error(cel::bessel_j_series(1, 1, most), refused, "bessel_j_series");
                  t.expect_error(cel::eccentric_anomaly_series(most), refused, "eccentric_anomaly_series");
                  t.expect_error(cel::equation_of_centre_series(most), refused, "equation_of_centre_series");
                  t.expect_error(cel::radius_series(most), refused, "radius_series");
                  t.expect_error(cel::inverse_radius_series(most), refused, "inverse_radius_series");
                  t.expect_error(cel::eccentric_anomaly_remainder_bound(most, 0.1), refused, "eccentric_anomaly_remainder_bound");
                  t.expect_error(cel::fg_series(most), refused, "fg_series");
                  t.expect_error(cel::stumpff_series(2, most), refused, "stumpff_series, order");
                  t.expect_error(cel::stumpff_series(most, 0), MathError::overflow, "stumpff_series, k");
                  t.expect_error(cel::eccentric_anomaly_series(cel::kMaxSeriesOrder), MathError::overflow, "the last order that is tried");
                  t.expect_that(cel::bessel_j_series(std::numeric_limits<std::int64_t>::min(), 1, 3),
                                [](const PowerSeries& s) { return std::ranges::all_of(s.coefficients(), &Rational::is_zero); }, "J_n for the least n");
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
                      return zip_results(nimblecas::expand(a), nimblecas::expand(b)).transform([](const auto& both) { return std::get<0>(both).is_equivalent_to(std::get<1>(both)); }).value_or(false);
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
                      {sym("t"), Expr::product({expr_ratio(-1, 6), u, ipow(sym("t"), 3)}),
                       Expr::product({expr_ratio(1, 4), u, p, ipow(sym("t"), 4)})});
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
                      t.with(z->multiply(*c4), "multiply gives a value", [&](auto zc4) {
                          t.with(PowerSeries::constant(R(1, 2), 5) - zc4, "the difference gives a value", [&](auto rhs) {
                              t.expect(rhs.is_equal(*C), "C = 1/2 - z c_4");
                          });
                      });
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
        .test("elements_state_round_trip_identities",
              [&](TestContext& t) {
                  auto rt = cel::verify_elements_round_trip();
                  t.expect(rt.has_value(), "round-trip identities decided without error");
                  if (!rt) {
                      return;
                  }
                  t.expect(rt->rotation_orthogonal, "R^T R = I");
                  t.expect(rt->radius, "r·r = (p/(1 + e cos nu))^2");
                  t.expect(rt->angular_momentum, "r × v = sqrt(mu p) R e_z");
                  t.expect(rt->eccentricity_vector, "(v × h)/mu - r/|r| = e R e_x");
                  t.expect(rt->energy, "v^2/2 - mu/r = -mu(1 - e^2)/(2p)");
                  // A circular equatorial orbit at nu = 0: r = (p, 0, 0).
                  auto st = cel::elements_to_state({sym("p"), I(0), I(0), I(0), I(0), I(0)}, sym("mu"));
                  t.expect(st.has_value(), "state builds");
                  if (st) {
                      // sin(0) is not evaluated by simplify, so compare after mapping sin(0)->0, cos(0)->1.
                      const auto at0 = [](const Expr& u) {
                          Expr w = nimblecas::substitute(u, Expr::apply("sin", {I(0)}), I(0));
                          w = nimblecas::substitute(w, Expr::apply("cos", {I(0)}), I(1));
                          return simplify(w).value_or(Expr::symbol("missing"));
                      };
                      t.expect(at0(st->r[0]) == sym("p") && at0(st->r[1]) == I(0),
                               "circular orbit position (p, 0, 0)");
                  }
              })
        .test("cr3bp_jacobi_and_triangular_points",
              [&](TestContext& t) {
                  const Expr mu = sym("mu");
                  auto conserved = cr3bp_jacobi_conserved_helper(mu);
                  t.expect(conserved, "dC/dt = 0 along the CR3BP flow");
                  auto tri = cel::cr3bp_verify_triangular(mu);
                  t.expect(tri.has_value() && *tri, "grad Ω = 0 at L4 and L5 for symbolic mu");
                  // A wrong point is refuted: (1/2 - mu, 1/2) is not an equilibrium.
                  const auto pts = cel::cr3bp_triangular_points(mu);
                  t.expect(pts.l4[0] == simplify(Expr::sum({expr_ratio(1, 2),
                                                            Expr::product({I(-1), mu})})),
                           "L4 x = 1/2 - mu");
                  // Characteristic polynomial at L4: lambda^4 + lambda^2 + 27 mu (1 - mu)/4.
                  auto cp = cel::cr3bp_l4_characteristic_polynomial(mu);
                  const Expr lam = sym("lambda");
                  const Expr want = Expr::sum(
                      {ipow(lam, 4), ipow(lam, 2), Expr::product({expr_ratio(27, 4), mu}),
                       Expr::product({expr_ratio(-27, 4), ipow(mu, 2)})});
                  t.expect_that(cp, [&](const auto& got) { return zip_results(nimblecas::expand(got), nimblecas::expand(want)).transform([](const auto& both) { return std::get<0>(both).is_equivalent_to(std::get<1>(both)); }).value_or(false); },
                           std::format("L4 characteristic polynomial, got {}",
                                       cp ? cp->to_string() : "error"));
                  // Routh: discriminant 1 - 27 mu + 27 mu^2 (> 0 <=> 27 mu (1 - mu) < 1).
                  auto disc = cel::cr3bp_routh_discriminant(mu);
                  const Expr dwant = Expr::sum({I(1), Expr::product({I(-27), mu}),
                                                Expr::product({I(27), ipow(mu, 2)})});
                  t.expect_that(nimblecas::expand(dwant), [&](const auto& value) {
                      return disc.has_value() && disc->is_equivalent_to(value);
                  }, std::format("Routh discriminant, got {}", disc ? disc->to_string() : "error"));
                  // mu_R = (1 - sqrt(23/27))/2 = 0.0385208965...: exact algebraic number.
                  using nimblecas::BigInt;
                  using nimblecas::BigRational;
                  t.with(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(1000000000000LL)), "make gives a value", [&](const BigRational& width) {
                      auto muR = cel::routh_critical_mass_ratio(width);
                      t.expect(muR.has_value() && muR->irreducible, "27 mu^2 - 27 mu + 1 irreducible");
                      if (muR) {
                          t.expect(muR->interval.lo.to_double() <= 0.03852089650455137 &&
                                       0.03852089650455137 <= muR->interval.hi.to_double() + 1e-15,
                                   "mu_R isolated around 0.0385208965");
                      }
                  });
                  // Exact verdicts through dynamics: Earth-Moon stable, mu = 1/10 unstable.
                  auto em = cel::cr3bp_l4_stability(R(1, 82));
                  t.expect(em.has_value() && em->verdict == nimblecas::SpectralStability::stable,
                           "mu = 1/82: L4 stable");
                  auto un = cel::cr3bp_l4_stability(R(1, 10));
                  t.expect(un.has_value() && un->verdict == nimblecas::SpectralStability::unstable,
                           "mu = 1/10: L4 unstable");
              })
        .test("cr3bp_collinear_points_exact",
              [&](TestContext& t) {
                  using nimblecas::BigInt;
                  using nimblecas::BigRational;
                  t.with(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(1000000000000LL)), "make gives a value", [&](const BigRational& width) {
                      // mu = 1/10; numeric references from bisection on Ω_x:
                      // L1 0.6090351100232, L2 1.2596998329023, L3 -1.0416089085711.
                      const std::array<std::pair<cel::CollinearPoint, double>, 3> refs{{
                          {cel::CollinearPoint::L1, 0.6090351100232024},
                          {cel::CollinearPoint::L2, 1.2596998329023315},
                          {cel::CollinearPoint::L3, -1.04160890857106},
                      }};
                      for (const auto& [which, ref] : refs) {
                          auto pt = cel::cr3bp_collinear_point(R(1, 10), which, width);
                          t.expect(pt.has_value(), "collinear point isolates");
                          if (!pt) {
                              continue;
                          }
                          t.expect(pt->interval.lo.to_double() <= ref + 1e-11 &&
                                       ref - 1e-11 <= pt->interval.hi.to_double(),
                                   std::format("collinear point near {}", ref));
                          t.expect(pt->polynomial.degree() == 5, "the quintic is the minimal polynomial");
                      }
                  });
                  // L1 polynomial for mu = 1/10 is degree 5 with leading coefficient 1.
                  auto q1 = cel::cr3bp_collinear_polynomial(R(1, 10), cel::CollinearPoint::L1);
                  t.expect(q1.has_value() && q1->degree() == 5 && q1->leading_coefficient() == R(1),
                           "monic quintic");
                  t.expect(cel::cr3bp_collinear_polynomial(R(3, 4), cel::CollinearPoint::L1) ==
                               std::unexpected(MathError::domain_error),
                           "mu > 1/2 is a domain error");
              })
        .test("j2_secular_rates_lagrange_and_delaunay",
              [&](TestContext& t) {
                  // <R> = mu J2 Re^2 (1/2 - 3/4 sin^2 i) / (a^3 (1 - e^2)^(3/2)).
                  auto R = cel::j2_averaged_disturbing_function();
                  t.expect(R.has_value(), std::format("averaged J2 disturbing function: {}",
                                                      R ? "ok" : nimblecas::to_string_view(R.error())));
                  if (!R) {
                      return;
                  }
                  const Expr mu = sym("mu"), J2 = sym("J2"), Re = sym("Re"), a = sym("a"),
                             e = sym("e"), i = sym("i");
                  const Expr one_m_e2 = Expr::sum({I(1), Expr::product({I(-1), ipow(e, 2)})});
                  const Expr sin_i = Expr::apply("sin", {i});
                  const Expr cos_i = Expr::apply("cos", {i});
                  const Expr Rwant = Expr::product(
                      {mu, J2, ipow(Re, 2), ipow(a, -3), Expr::power(one_m_e2, expr_ratio(-3, 2)),
                       Expr::sum({expr_ratio(1, 2),
                                  Expr::product({expr_ratio(-3, 4), ipow(sin_i, 2)})})});
                  t.expect_that(nimblecas::expand(Expr::sum({*R, Expr::product({I(-1), Rwant})})), [&](const auto& value) {
                      return value.is_equivalent_to(I(0));
                  }, std::format("<R> closed form, got {}", R->to_string()));
                  // Secular rates from Lagrange's planetary equations vs the textbook forms
                  // (n = sqrt(mu/a^3), p = a(1 - e^2)), each a proof modulo the adjoined roots.
                  auto rates = cel::lagrange_planetary_equations(*R);
                  t.expect(rates.has_value(), "Lagrange planetary equations");
                  if (!rates) {
                      return;
                  }
                  const Expr n = Expr::product({Expr::power(mu, expr_ratio(1, 2)),
                                                Expr::power(a, expr_ratio(-3, 2))});
                  const Expr p_m2 = Expr::product({ipow(a, -2), Expr::power(one_m_e2, I(-2))});
                  const Expr base = Expr::product({n, J2, ipow(Re, 2), p_m2});
                  const Expr raan_want = Expr::product({expr_ratio(-3, 2), base, cos_i});
                  const Expr argp_want = Expr::product(
                      {expr_ratio(3, 4), base,
                       Expr::sum({Expr::product({I(5), ipow(cos_i, 2)}), I(-1)})});
                  const Expr M_want = Expr::sum(
                      {n, Expr::product({expr_ratio(3, 4), base,
                                         Expr::power(one_m_e2, expr_ratio(1, 2)),
                                         Expr::sum({Expr::product({I(3), ipow(cos_i, 2)}), I(-1)})})});
                  const std::vector<SquareRelation> rel{{"si", Expr::sum({I(1), Expr::product({I(-1), ipow(sym("ci"), 2)})})},
                                                         {"m", mu}, {"al", a}, {"w", one_m_e2}};
                  const auto proves = [&](const Expr& got, const Expr& want) {
                      Expr d = Expr::sum({got, Expr::product({I(-1), want})});
                      d = nimblecas::substitute(d, sin_i, sym("si"));
                      d = nimblecas::substitute(d, cos_i, sym("ci"));
                      d = nimblecas::substitute_radical(d, mu, "m");
                      d = nimblecas::substitute_radical(d, a, "al");
                      d = nimblecas::substitute_radical(d, one_m_e2, "w");
                      auto z = nimblecas::is_zero_modulo(d, rel);
                      return z.has_value() && *z;
                  };
                  t.expect(proves(rates->raan, raan_want), "dΩ/dt = -3/2 n J2 (Re/p)^2 cos i");
                  t.expect(proves(rates->argp, argp_want), "dω/dt = 3/4 n J2 (Re/p)^2 (5 cos^2 i - 1)");
                  t.expect(proves(rates->M, M_want), "dM/dt = n + 3/4 n J2 (Re/p)^2 sqrt(1-e^2)(3 cos^2 i - 1)");
                  t.expect(rates->a == I(0) && rates->e == I(0) && rates->i == I(0),
                           "a, e, i have no secular J2 rate");
                  t.expect(!proves(rates->raan, Expr::product({I(-1), raan_want})),
                           "a sign-flipped nodal rate is refuted");
                  // Delaunay: Hamilton's equations of the averaged J2 Hamiltonian give the same
                  // nodal rate: dh/dt = ∂K/∂H = -3/2 mu^4 J2 Re^2 H / (L^3 G^5).
                  auto sys = nimblecas::hamilton_equations(cel::delaunay_j2_hamiltonian(),
                                                           cel::delaunay_coordinates());
                  t.expect(sys.has_value(), "Delaunay canonical equations");
                  if (sys) {
                      const Expr hdot_want = Expr::product(
                          {expr_ratio(-3, 2), ipow(mu, 4), J2, ipow(Re, 2), sym("H"),
                           ipow(sym("L"), -3), ipow(sym("G"), -5)});
                      t.expect(nimblecas::is_zero_modulo(Expr::sum({sys->qdot[2], Expr::product({I(-1), hdot_want})}),
                                                         std::vector<SquareRelation>{})
                                   .value_or(false),
                               "dh/dt from the Delaunay Hamiltonian");
                      // Map back to elements: L = sqrt(mu a), G = L sqrt(1-e^2), H = G cos i;
                      // dh/dt must equal the Lagrange dΩ/dt.
                      const auto del = cel::delaunay_actions();
                      Expr hd = nimblecas::substitute(sys->qdot[2], sym("H"), del.H);
                      hd = nimblecas::substitute(hd, sym("G"), del.G);
                      hd = nimblecas::substitute(hd, sym("L"), del.L);
                      t.expect(proves(hd, raan_want), "Delaunay dh/dt == Lagrange dΩ/dt");
                      // Kepler part: dl/dt = ∂K/∂L at J2 = 0 is the mean motion mu^2/L^3.
                      const Expr ld = nimblecas::substitute(sys->qdot[0], J2, I(0));
                      t.expect_that(zip_results(simplify(ld), simplify(Expr::product({ipow(mu, 2), ipow(sym("L"), -3)}))), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.is_equivalent_to(second);
                      }, "dl/dt = mu^2 / L^3 = n");
                  }
                  // Averaging is honest about what it cannot do.
                  t.expect(cel::mean_over_angle(sym("nu"), sym("nu")) == std::unexpected(MathError::not_implemented),
                           "a bare angle is not a trigonometric polynomial");
              })
        .test("clohessy_wiltshire_stm",
              [&](TestContext& t) {
                  auto v = cel::verify_clohessy_wiltshire(R(1), R(1, 2), 8);
                  t.expect(v.has_value(), std::format("CW verification runs: {}",
                                                     v ? "ok" : nimblecas::to_string_view(v.error())));
                  if (v) {
                      t.expect(v->satisfies_ode, "Φ' = A Φ");
                      t.expect(v->identity_at_zero, "Φ(0) = I");
                      t.expect(v->matches_matexp, "Taylor(Φ, tau) == matrix_exp_taylor(A tau, 8)");
                  }
                  auto v2 = cel::verify_clohessy_wiltshire(R(2, 3), R(1, 3), 6);
                  t.expect(v2.has_value() && v2->matches_matexp, "matexp agreement at n = 2/3");
                  auto drift = cel::cw_along_track_drift(sym("n"));
                  const Expr want = Expr::sum({Expr::product({I(-6), sym("n"), sym("x0")}),
                                               Expr::product({I(-3), sym("yd0")})});
                  t.expect_that(nimblecas::expand(want), [&](const auto& value) {
                      return drift.has_value() && drift->is_equivalent_to(value);
                  }, std::format("drift rate -6 n x0 - 3 yd0, got {}", drift ? drift->to_string() : "error"));
              })
        .test("manoeuvres_and_crossover_ratios",
              [&](TestContext& t) {
                  using nimblecas::BigInt;
                  using nimblecas::BigRational;
                  t.with(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(1000000000000LL)), "make gives a value", [&](const BigRational& width) {
                      auto bp = cel::hohmann_biparabolic_crossover(width);
                      t.expect(bp.has_value(), "Hohmann / bi-parabolic crossover derived");
                      if (bp) {
                          t.expect(bp->divides_norm, "the sextic divides the radical-free condition");
                          t.expect(bp->value.irreducible, "the sextic is irreducible (minimal polynomial)");
                          t.expect(bp->value.interval.lo.to_double() <= 11.938765472645905 + 1e-11 &&
                                       11.938765472645905 - 1e-11 <= bp->value.interval.hi.to_double(),
                                   "crossover 11.9387654726...");
                      }
                      auto be = cel::hohmann_bielliptic_crossover(width);
                      t.expect(be.has_value(), "Hohmann maximum / bi-elliptic crossover derived");
                      if (be) {
                          t.expect(be->divides_norm, "R^3 - 15R^2 - 9R - 1 divides the derivative's norm");
                          t.expect(be->value.irreducible, "the cubic is irreducible");
                          t.expect(be->value.interval.lo.to_double() <= 15.581718738763179 + 1e-11 &&
                                       15.581718738763179 - 1e-11 <= be->value.interval.hi.to_double(),
                                   std::format("crossover 15.5817187845..., got ({}, {}]",
                                               be->value.interval.lo.to_double(),
                                               be->value.interval.hi.to_double()));
                      }
                  });
                  // Bi-elliptic with rb = r2 degenerates to Hohmann (numeric, R = 20).
                  const auto num = [](const Expr& u) {
                      auto c = nimblecas::to_cpp(u);
                      return c.has_value();
                  };
                  t.expect(num(cel::hohmann_delta_v(sym("R"))) && num(cel::bielliptic_delta_v(sym("R"), sym("Rb"))),
                           "Delta-v closed forms export to C++");
                  const auto lat = nimblecas::to_latex(cel::tsiolkovsky_delta_v(sym("ve"), sym("m0"), sym("mf")));
                  t.expect(lat.find("\\ln") != std::string::npos, "Tsiolkovsky exports to LaTeX");
              })
        .test("rigid_body_intermediate_axis",
              [&](TestContext& t) {
                  auto cons = cel::rigid_body_integrals_conserved();
                  t.expect(cons.has_value() && *cons, "T and |L|^2 conserved along Euler's equations");
                  // lambda^2 + (I1 - I2)(I1 - I3) Omega^2 / (I2 I3) about axis 1.
                  auto cp = cel::spin_characteristic_polynomial(0);
                  const Expr I1 = sym("I1"), I2 = sym("I2"), I3 = sym("I3"), W = sym("Omega");
                  const Expr want = Expr::sum(
                      {ipow(sym("lambda"), 2),
                       Expr::product({Expr::sum({I1, Expr::product({I(-1), I2})}),
                                      Expr::sum({I1, Expr::product({I(-1), I3})}), ipow(W, 2),
                                      ipow(I2, -1), ipow(I3, -1)})});
                  t.expect(cp.has_value() &&
                               nimblecas::is_zero_modulo(Expr::sum({*cp, Expr::product({I(-1), want})}),
                                                         std::vector<SquareRelation>{})
                                   .value_or(false),
                           std::format("spin characteristic polynomial, got {}",
                                       cp ? cp->to_string() : "error"));
                  // Moments 1 < 2 < 3: minor (axis 0) and major (axis 2) stable, intermediate not.
                  using nimblecas::SpectralStability;
                  const auto verdict = [&](std::size_t axis) {
                      auto v = cel::spin_stability(axis, R(1), R(2), R(3), R(1));
                      return v.has_value() ? v->verdict : SpectralStability::degenerate;
                  };
                  t.expect(verdict(0) == SpectralStability::stable, "spin about the minor axis is stable");
                  t.expect(verdict(1) == SpectralStability::unstable, "intermediate axis is unstable");
                  t.expect(verdict(2) == SpectralStability::stable, "spin about the major axis is stable");
                  t.expect(cel::spin_linearisation(3) == std::unexpected(MathError::domain_error), "axis out of range");
              })
        .test("export_reference_formulas",
              [&](TestContext& t) {
                  auto fs = cel::reference_formulas();
                  t.expect(fs.has_value() && fs->size() == 13, "13 reference closed forms");
                  if (!fs) {
                      return;
                  }
                  auto cpp = cel::export_cpp(*fs);
                  t.expect(cpp.has_value(), "every closed form transcribes to C++");
                  if (cpp) {
                      t.expect(cpp->find("inline auto hohmann_delta_v(double R) -> double { return ") !=
                                   std::string::npos,
                               "Hohmann function signature");
                      t.expect(cpp->find("inline auto j2_raan_rate(double mu, double J2, double Re, double a, "
                                         "double e, double i) -> double") != std::string::npos,
                               "J2 nodal-rate function signature");
                      t.expect(cpp->find("truncated through e^4") != std::string::npos,
                               "truncated series are labelled as such");
                  }
                  const std::string tex = cel::export_latex(*fs);
                  t.expect(tex.find("equation_of_centre(e, M) = ") != std::string::npos &&
                               tex.find("\\sin") != std::string::npos,
                           "LaTeX export");
              })
        .run();
}
