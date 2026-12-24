// Tests for the nimblecas.special completions of backlog BL-002b.
// @author Olumuyiwa Oluwasanmi
//
// Expected values are independent: computed with mpmath 1.3.0 at 30-120 digits (and
// cross-checked against scipy 1.16.3) and rounded, never copied from this implementation.
//   Coulomb      mpmath coulombf / coulombg
//   Weierstrass  Laurent series + duplication formulae at 120 digits
//   Mathieu      dense mpmath eigsy of the Fourier matrices; DLMF 28.24 Bessel products
//   Spheroidal   dense mpmath eigsy of the Legendre recurrence; spherical Bessel series;
//                for R^(2) near the singular point / origin, reduction of order with the
//                Wronskian (scipy's radial functions are inaccurate there)

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr double kTol = 1e-12;

auto close_rel(TestContext& t, const Result<double>& r, double expected, double tol,
               std::string_view label) -> void {
    t.expect(r.has_value(), std::format("{} succeeds", label));
    if (r) {
        t.expect(std::abs(*r - expected) <= tol * std::abs(expected),
                 std::format("{}: got {:.17g}, expected {:.17g}", label, *r, expected));
    }
}

template <class T>
auto refused(TestContext& t, const Result<T>& r, MathError why, std::string_view label) -> void {
    t.expect(!r.has_value() && r.error() == why, std::format("{} is refused", label));
}

// Central difference, for identity checks only.
template <class F>
auto slope(const F& f, double x, double h) -> double {
    const auto up = f(x + h);
    const auto down = f(x - h);
    return (up && down) ? (*up - *down) / (2.0 * h) : std::numeric_limits<double>::quiet_NaN();
}

struct CoulombRef {
    int ell;
    double eta, rho, f, fp, g, gp;
};
struct WeierRef {
    double z, g2, g3, p, dp, zeta, sigma;
};
struct CvRef {
    int n;
    double q, a, b;
};
struct MathieuRef {
    bool cosine;
    int n;
    double q, x, value;
};
struct SphCvRef {
    int m, n;
    double c, prolate, oblate;
};
struct AngRef {
    bool oblate;
    int m, n;
    double c, eta, value;
};
struct RadRef {
    int kind;
    bool oblate;
    int m, n;
    double c, xi, value;
};

auto radial(int kind, bool oblate, SpheroidalIndex idx, double c, double xi) -> Result<double> {
    if (oblate) {
        return kind == 1 ? oblate_radial1(idx, c, xi) : oblate_radial2(idx, c, xi);
    }
    return kind == 1 ? prolate_radial1(idx, c, xi) : prolate_radial2(idx, c, xi);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.special (BL-002b)")
        .test("coulomb_wave_reference_values",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      CoulombRef{0, 0.0, 1.0, 0.841470984807896507, 0.540302305868139717, 0.540302305868139717, -0.841470984807896507},
                      CoulombRef{0, 1.0, 0.5, 0.083154045350220233, 0.226938746162227876, 3.10600692795488751, -3.54915603871992424},
                      CoulombRef{0, 5.0, 1.0, 2.04130121257175596e-5, 6.76154025386396912e-5, 8085.52560573986251, -22206.1265941410621},
                      CoulombRef{2, -5.0, 3.0, -0.411441233358630071, 1.11848998049213673, 0.594708714713235968, 0.813783923766438856},
                      CoulombRef{3, 2.5, 10.0, 1.04054268097771961, -0.49095149172016151, -0.711523507413965278, -0.625324154920546515},
                      CoulombRef{10, 1.0, 2.0, 3.24610733615351877e-8, 1.7866401266006095e-7, 2.93428974571839707e+6, -1.46559546698914715e+7},
                      CoulombRef{5, -20.0, 0.1, 2.19335983587443982e-5, 0.00124075725242061861, 445.419755551128906, -20395.2949539706117},
                      CoulombRef{0, 20.0, 100.0, -0.755990030498472781, 0.658288644161533084, 0.848187945967097929, 0.584197528059935995},
                      CoulombRef{1, 0.5, 500.0, -0.92295031509912902, 0.385835999532622914, 0.386223029324071355, 0.922022819123075092},
                      CoulombRef{50, -10.0, 30.0, 2.93691773730002699e-4, 3.27396722345941106e-4, 1578.02912326751548, -1645.80175718553967},
                      CoulombRef{0, -50.0, 0.001, 0.0168529567018331102, 15.9958982465373401, 0.0675301564125125228, 4.75913585766095004},
                      CoulombRef{30, 8.0, 0.5, 3.66616752530090824e-58, 2.28217582642961172e-56, 2.22651618271724393e+55, -1.34164588953000918e+57},
                  };
                  const auto one = [&t](double got, double want, std::string_view label) {
                      t.expect(std::abs(got - want) <= kTol * std::abs(want),
                               std::format("{}: got {:.17g}, expected {:.17g}", label, got, want));
                  };
                  for (const auto& r : refs) {
                      const auto w = coulomb_wave(r.ell, r.eta, r.rho);
                      const auto label =
                          std::format("coulomb({}, {}, {})", r.ell, r.eta, r.rho);
                      t.expect(w.has_value(), label);
                      if (w) {
                          one(w->f, r.f, label + " F");
                          one(w->fp, r.fp, label + " F'");
                          one(w->g, r.g, label + " G");
                          one(w->gp, r.gp, label + " G'");
                      }
                  }
              })
        .test("coulomb_wave_wronskian_and_refusals",
              [](TestContext& t) {
                  for (const double eta : {-30.0, -2.0, 0.0, 0.7, 12.0}) {
                      for (const double rho : {0.01, 1.3, 8.0, 40.0, 300.0}) {
                          for (const int ell : {0, 3, 20}) {
                              const auto w = coulomb_wave(ell, eta, rho);
                              if (w) {
                                  t.expect(std::abs(w->fp * w->g - w->f * w->gp - 1.0) < 1e-11,
                                           std::format("F'G - FG' = 1 at ({}, {}, {})", ell, eta,
                                                       rho));
                              }
                          }
                      }
                  }
                  refused(t, coulomb_wave(-1, 0.0, 1.0), MathError::domain_error, "ell < 0");
                  refused(t, coulomb_wave(0, 0.0, 0.0), MathError::domain_error, "rho = 0");
                  refused(t, coulomb_wave(0, std::nan(""), 1.0), MathError::domain_error, "nan");
                  refused(t, coulomb_wave(51, 0.0, 1.0), MathError::not_implemented, "ell = 51");
                  refused(t, coulomb_wave(0, 51.0, 1.0), MathError::not_implemented, "eta = 51");
                  refused(t, coulomb_wave(0, 0.0, 501.0), MathError::not_implemented, "rho = 501");
                  refused(t, coulomb_wave(0, 0.0, 1e-7), MathError::not_implemented, "rho = 1e-7");
                  refused(t, coulomb_wave(50, 0.0, 1e-6), MathError::overflow, "G overflows");
              })
        .test("weierstrass_reference_values",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      WeierRef{0.001, 4.0, 1.0, 1.00000000000019996e+6, -1.99999999999959987e+9, 999.999999999933313, 9.99999999999983354e-4},
                      WeierRef{0.5, 4.0, 1.0, 4.05244860453633934, -15.7795106343874074, 1.9914281252561228, 0.499469671434973059},
                      WeierRef{1.0, 4.0, 0.0, 1.21375598633877464, -1.51572252794172191, 0.931390453665224114, 0.983234215644589353},
                      WeierRef{-0.8, 10.0, -1.0, 1.88958198245764888, 3.015185190439865, -1.16453361819364511, -0.786513568221574126},
                      WeierRef{3.0, 0.0, 1.0, 278.630903952741816, 9301.94824960172808, -15.5067154164094218, 0.342265964980861084},
                      WeierRef{1.7, -4.0, 3.0, 0.753928974587673385, 1.3152473725475041, 0.584001774261832507, 1.77980527782875751},
                      WeierRef{5.5, 1.0, -1.0, 38.8439640366808298, 484.150355713096908, -4.22433544133161887, 34.1618824433531047},
                      WeierRef{-9.0, -30.0, 0.5, 320.258796725666877, 11462.9784060075448, -29.0751808714846225, -5.37848810934294857e+20},
                      WeierRef{0.7, 1.0, 7.0, 2.12577314305158974, -5.41285038501292398, 1.41441745721995852, 0.698613093431392826},
                      WeierRef{2.0, 0.5, -7.0, -1.21955115759932452, 0.595312786814000569, 1.50226017381784754, 2.98841854250257852},
                      WeierRef{25.0, 60.0, 0.0, 10.3965616692350417, 62.2189769830494073, 41.6544272746544555, 4.4006396738600371e+239},
                      WeierRef{1.2, 12.0, 7.999, 2.92827353052172966, 7.56960973898710687, 0.236489352936682564, 1.0365400734569413},
                  };
                  for (const auto& r : refs) {
                      const WeierstrassInvariants inv{r.g2, r.g3};
                      const auto at = std::format("({}, {}, {})", r.z, r.g2, r.g3);
                      close_rel(t, weierstrass_p(r.z, inv), r.p, kTol, "wp" + at);
                      close_rel(t, weierstrass_p_prime(r.z, inv), r.dp, kTol, "wp'" + at);
                      close_rel(t, weierstrass_zeta(r.z, inv), r.zeta, kTol, "zeta" + at);
                      close_rel(t, weierstrass_sigma(r.z, inv), r.sigma, kTol, "sigma" + at);
                  }
              })
        .test("weierstrass_identities_and_refusals",
              [](TestContext& t) {
                  for (const auto inv : {WeierstrassInvariants{4.0, 1.0},
                                         WeierstrassInvariants{-4.0, 3.0},
                                         WeierstrassInvariants{1.0, 7.0},
                                         WeierstrassInvariants{8.0, -2.0}}) {
                      for (const double z : {0.3, -1.1, 4.7}) {
                          const auto p = weierstrass_p(z, inv);
                          const auto dp = weierstrass_p_prime(z, inv);
                          const auto zeta = weierstrass_zeta(z, inv);
                          const auto sigma = weierstrass_sigma(z, inv);
                          t.expect(p && dp && zeta && sigma, "all four succeed");
                          if (!(p && dp && zeta && sigma)) {
                              continue;
                          }
                          const double rhs = 4.0 * *p * *p * *p - inv.g2 * *p - inv.g3;
                          t.expect(std::abs(*dp * *dp - rhs) <=
                                       1e-11 * (std::abs(4.0 * *p * *p * *p) + std::abs(inv.g2 * *p) +
                                                std::abs(inv.g3)),
                                   "wp'^2 = 4 wp^3 - g2 wp - g3");
                          const double dz = slope(
                              [inv](double x) { return weierstrass_zeta(x, inv); }, z, 1e-5);
                          t.expect(std::abs(dz + *p) <= 1e-6 * (1.0 + std::abs(*p)), "zeta' = -wp");
                          const double ds = slope(
                              [inv](double x) { return weierstrass_sigma(x, inv); }, z, 1e-5);
                          t.expect(std::abs(ds / *sigma - *zeta) <= 1e-6 * (1.0 + std::abs(*zeta)),
                                   "sigma'/sigma = zeta");
                      }
                  }
                  const WeierstrassInvariants inv{4.0, 1.0};
                  refused(t, weierstrass_p(0.0, inv), MathError::domain_error, "pole of wp");
                  refused(t, weierstrass_p_prime(0.0, inv), MathError::domain_error, "pole of wp'");
                  refused(t, weierstrass_zeta(0.0, inv), MathError::domain_error, "pole of zeta");
                  const auto origin = weierstrass_sigma(0.0, inv);
                  t.expect(origin && *origin == 0.0, "sigma(0) = 0");
                  refused(t, weierstrass_p(1.0, {3.0, 1.0}), MathError::domain_error,
                          "zero discriminant");
                  refused(t, weierstrass_sigma(0.0, {3.0, 1.0}), MathError::domain_error,
                          "zero discriminant (sigma)");
                  refused(t, weierstrass_p(1.0, {3.0, 1.0 + 1e-9}), MathError::not_implemented,
                          "nearly degenerate");
                  refused(t, weierstrass_p(std::nan(""), inv), MathError::domain_error, "nan z");
                  refused(t, weierstrass_zeta(1e6, inv), MathError::not_implemented, "huge z");
              })
        .test("mathieu_characteristic_values",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      CvRef{0, 0.001, -4.99999945312512608e-7, 0.998999875015624349},
                      CvRef{0, 5.0, -5.80004602085150842, -5.79008059863777104},
                      CvRef{0, 400.0, -760.251592635155218, -760.251592635155218},
                      CvRef{1, 5.0, 1.85818754154775089, -5.79008059863777104},
                      CvRef{1, -25.0, -40.2567789846841593, -21.3148996906657269},
                      CvRef{2, 1.0, 4.37130098273508566, 3.91702477299847119},
                      CvRef{5, 25.0, 40.050190985807712, 28.0627658994543364},
                      CvRef{13, 100.0, 207.634551394205144, 200.313958683276756},
                      CvRef{40, -40.0, 1600.5004109218787, 1600.5004109218787},
                      CvRef{60, 400.0, 3622.31530558848734, 3622.31530558848734},
                  };
                  for (const auto& r : refs) {
                      close_rel(t, mathieu_a(r.n, r.q), r.a, kTol,
                                std::format("a_{}({})", r.n, r.q));
                      close_rel(t, mathieu_b(std::max(r.n, 1), r.q), r.b, kTol,
                                std::format("b_{}({})", std::max(r.n, 1), r.q));
                  }
                  for (int n = 1; n <= 6; ++n) {
                      close_rel(t, mathieu_a(n, 0.0), static_cast<double>(n * n), 1e-15, "a_n(0)");
                      close_rel(t, mathieu_b(n, 0.0), static_cast<double>(n * n), 1e-15, "b_n(0)");
                  }
                  refused(t, mathieu_a(-1, 1.0), MathError::domain_error, "a_{-1}");
                  refused(t, mathieu_b(0, 1.0), MathError::domain_error, "b_0");
                  refused(t, mathieu_a(61, 1.0), MathError::not_implemented, "n = 61");
                  refused(t, mathieu_a(1, 401.0), MathError::not_implemented, "q = 401");
              })
        .test("mathieu_angular",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      MathieuRef{true, 0, 1.0, 0.0, 0.384827829301299076},
                      MathieuRef{true, 0, 25.0, 1.5707963267948966, 1.65751029832347448},
                      MathieuRef{true, 1, 5.0, 0.3, 0.352397949391432209},
                      MathieuRef{true, 2, -5.0, 1.0, -0.91799073551173264},
                      MathieuRef{true, 5, 25.0, 2.2, 0.54973974476284138},
                      MathieuRef{true, 8, 100.0, -0.7, 1.31536983352437598},
                      MathieuRef{true, 60, 5.0, 2.2, 0.995487199037624516},
                      MathieuRef{false, 1, 1.0, 0.3, 0.212178073040594029},
                      MathieuRef{false, 2, 25.0, 1.0, 0.893815771719309821},
                      MathieuRef{false, 3, -25.0, 4.0, 0.989460797459805066},
                      MathieuRef{false, 13, 40.0, -5.0, -0.14934542384211552},
                      MathieuRef{false, 4, 400.0, 1.4, -0.588586699819283649},
                      MathieuRef{true, 0, 10.0, 0.0, 0.00762651757093576507},
                      MathieuRef{true, 3, 0.5, 100.0, 0.0624211845165465939},
                  };
                  for (const auto& r : refs) {
                      close_rel(t, r.cosine ? mathieu_ce(r.n, r.q, r.x) : mathieu_se(r.n, r.q, r.x),
                                r.value, kTol,
                                std::format("{}_{}({}, {})", r.cosine ? "ce" : "se", r.n, r.q, r.x));
                  }
                  // int_0^{2 pi} ce^2 = int se^2 = pi (the trapezoid rule is exact here).
                  for (const double q : {-7.0, 3.0, 60.0}) {
                      for (const int n : {1, 2, 5}) {
                          double c2 = 0.0;
                          double s2 = 0.0;
                          constexpr int kPoints = 128;
                          for (int i = 0; i < kPoints; ++i) {
                              const double x = 2.0 * std::numbers::pi * i / kPoints;
                              const auto c = mathieu_ce(n, q, x);
                              const auto s = mathieu_se(n, q, x);
                              if (c) {
                                  c2 += *c * *c;
                              }
                              if (s) {
                                  s2 += *s * *s;
                              }
                          }
                          t.expect(std::abs(c2 * 2.0 / kPoints - 1.0) < 1e-6, "norm of ce");
                          t.expect(std::abs(s2 * 2.0 / kPoints - 1.0) < 1e-6, "norm of se");
                      }
                  }
                  close_rel(t, mathieu_ce(3, 0.0, 0.4), std::cos(1.2), 1e-15, "ce_3(q = 0)");
                  refused(t, mathieu_se(0, 1.0, 0.4), MathError::domain_error, "se_0");
                  refused(t, mathieu_ce(0, 1.0, std::nan("")), MathError::domain_error, "nan x");
                  refused(t, mathieu_ce(0, 1.0, 2e3), MathError::not_implemented, "huge x");
                  // Deep in the evanescent region the series cancels: refused, not guessed.
                  refused(t, mathieu_ce(0, 25.0, 0.0), MathError::not_implemented, "tiny ce_0");
              })
        .test("mathieu_radial",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      MathieuRef{true, 0, 1.0, 0.0, 0.674028677538513985},
                      MathieuRef{true, 0, 0.001, 2.0, 0.986392576911433301},
                      MathieuRef{true, 1, 5.0, 0.3, 0.316540261413970119},
                      MathieuRef{true, 2, 25.0, 1.0, -0.214011568706309657},
                      MathieuRef{true, 5, 25.0, -0.7, -0.271389892095780059},
                      MathieuRef{true, 8, 400.0, 3.0, 0.00690111623464875405},
                      MathieuRef{true, 20, 100.0, 4.0, 0.016604274100711189},
                      MathieuRef{false, 1, 1.0, 0.3, 0.260250959586503982},
                      MathieuRef{false, 2, 25.0, 1.0, -0.174976687482695045},
                      MathieuRef{false, 3, 5.0, -0.7, -0.418885439510620128},
                      MathieuRef{false, 4, 10.0, 0.4, 0.35561479579568162},
                      MathieuRef{false, 13, 40.0, 2.0, -0.0758485519764644456},
                  };
                  for (const auto& r : refs) {
                      close_rel(t, r.cosine ? mathieu_mc1(r.n, r.q, r.x) : mathieu_ms1(r.n, r.q, r.x),
                                r.value, kTol,
                                std::format("{}1_{}({}, {})", r.cosine ? "Mc" : "Ms", r.n, r.q, r.x));
                  }
                  const auto zero = mathieu_ms1(2, 5.0, 0.0);
                  t.expect(zero && *zero == 0.0, "Ms is odd");
                  refused(t, mathieu_mc1(0, 0.0, 1.0), MathError::domain_error, "q = 0");
                  refused(t, mathieu_mc1(0, -1.0, 1.0), MathError::domain_error, "q < 0");
                  refused(t, mathieu_ms1(0, 1.0, 1.0), MathError::domain_error, "Ms_0");
                  refused(t, mathieu_mc1(0, 1.0, 10.0), MathError::not_implemented,
                          "sqrt(q) e^x > 1000");
                  refused(t, mathieu_mc1(0, 1e-9, 1.0), MathError::not_implemented, "tiny q");
              })
        .test("spheroidal_characteristic_values",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      SphCvRef{0, 0, 1.0, 0.31900005514689274, -0.348602399470269089},
                      SphCvRef{0, 1, 5.0, 12.9117032450438398, -16.0504126788901065},
                      SphCvRef{1, 1, 10.0, 10.2877687673914682, -62.1193501043805468},
                      SphCvRef{2, 5, 0.5, 30.1089903505176764, 29.8910419602430505},
                      SphCvRef{0, 10, 20.0, 351.263881737749816, -36.1375188015303954},
                      SphCvRef{10, 30, 3.0, 934.018065724943035, 925.984177704589217},
                      SphCvRef{3, 8, 17.0, 184.080050153454957, -49.9579348889259457},
                  };
                  for (const auto& r : refs) {
                      close_rel(t, prolate_cv({r.m, r.n}, r.c), r.prolate, kTol,
                                std::format("prolate_cv({}, {}, {})", r.m, r.n, r.c));
                      close_rel(t, oblate_cv({r.m, r.n}, r.c), r.oblate, kTol,
                                std::format("oblate_cv({}, {}, {})", r.m, r.n, r.c));
                  }
                  close_rel(t, prolate_cv({2, 7}, 0.0), 56.0, 1e-15, "cv at c = 0");
                  refused(t, prolate_cv({2, 1}, 1.0), MathError::domain_error, "m > n");
                  refused(t, prolate_cv({-1, 1}, 1.0), MathError::domain_error, "m < 0");
                  refused(t, oblate_cv({0, 0}, -1.0), MathError::domain_error, "c < 0");
                  // Beyond the reach of doubles (mpmath with 250 digits).
                  close_rel(t, prolate_cv({11, 12}, 1.0), 156.11098520788231523, kTol, "m = 11");
                  close_rel(t, prolate_cv({0, 21}, 1.0), 462.50033897546806402, kTol, "n - m = 21");
                  close_rel(t, oblate_cv({0, 0}, 20.5), -380.26283576314874073, kTol, "c = 20.5");
                  close_rel(t, oblate_cv({1, 1}, 250.25), -61626.066520157500411, kTol, "c = 250.25");
                  refused(t, prolate_cv({0, 301}, 1.0), MathError::not_implemented, "n = 301");
                  refused(t, oblate_cv({0, 0}, 317.0), MathError::not_implemented, "c = 317");
              })
        .test("spheroidal_angular",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      AngRef{false, 0, 0, 1.0, 0.0, 1.0},
                      AngRef{false, 0, 1, 5.0, 0.5, 0.310366432997780631},
                      AngRef{false, 1, 1, 1.0, 0.5, 0.845042455256524371},
                      AngRef{false, 2, 5, 10.0, -0.9, -2.32966901984111494},
                      AngRef{false, 3, 10, 3.0, 0.999, 2.11428009140766628},
                      AngRef{false, 2, 22, 10.0, -0.924, 0.571618810880034148},
                      AngRef{true, 0, 0, 1.0, 0.5, 1.04413369695422851},
                      AngRef{true, 1, 2, 5.0, -0.3, -1.0400062846692365},
                      AngRef{true, 5, 6, 15.0, 0.999, 4.65390076629087031},
                      AngRef{true, 0, 3, 10.0, 0.1, -0.162139122672117204},
                      AngRef{true, 2, 4, 0.5, 0.7, 9.27326082714941605},
                      AngRef{false, 1, 2, 0.0, 0.5, 1.29903810567665797},
                  };
                  for (const auto& r : refs) {
                      const SpheroidalIndex idx{r.m, r.n};
                      close_rel(t,
                                r.oblate ? oblate_angular(idx, r.c, r.eta)
                                         : prolate_angular(idx, r.c, r.eta),
                                r.value, kTol,
                                std::format("{} S_{}{}({}, {})", r.oblate ? "oblate" : "prolate",
                                            r.m, r.n, r.c, r.eta));
                  }
                  refused(t, prolate_angular({0, 0}, 1.0, 1.0), MathError::domain_error, "eta = 1");
                  refused(t, oblate_angular({0, 0}, 1.0, -1.5), MathError::domain_error,
                          "eta < -1");
                  // S(0) of the oblate ground state is exponentially small against S(1) for large c, so that
                  // doubles cannot normalize it (mpmath with 250 digits).
                  close_rel(t, oblate_angular({0, 0}, 12.0, 0.3), 13.939658404543991906, kTol, "oblate c = 12");
                  close_rel(t, oblate_angular({0, 0}, 15.0, 0.0), 1.0, kTol, "oblate c = 15 at 0");
                  close_rel(t, oblate_angular({0, 0}, 15.0, 0.7), 10519.256600286107296, kTol, "oblate c = 15");
                  close_rel(t, oblate_angular({0, 0}, 300.0, 0.9), 4.7794954061300985385e+116, kTol, "oblate c = 300");
              })
        .test("spheroidal_radial",
              [](TestContext& t) {
                  static constexpr std::array refs{
                      RadRef{1, false, 0, 0, 1.0, 1.000001, 0.948371628275447583},
                      RadRef{1, false, 1, 1, 1.0, 1.5, 0.321567973802872839},
                      RadRef{1, false, 2, 5, 10.0, 3.0, 0.0127639151332359752},
                      RadRef{1, false, 0, 3, 5.0, 8.0, -0.0171793601425534976},
                      RadRef{1, true, 0, 0, 1.0, 0.0, 0.895646984596884663},
                      RadRef{1, true, 0, 2, 5.0, 0.05, 0.329253719081544364},
                      RadRef{1, true, 0, 5, 10.0, 0.05, 0.0293503588074115653},
                      RadRef{1, true, 1, 2, 2.0, 1.0, 0.236393833471472329},
                      RadRef{1, true, 3, 3, 0.1, 3.0, 2.99518445123540169e-4},
                      RadRef{1, false, 0, 1, 10.0, 1.3, 0.0997662299505010297},
                      RadRef{2, false, 3, 6, 10.0, 1.3, 0.100205063488469376},
                      RadRef{2, false, 0, 10, 0.1, 1.3, -3.67515088207014798e+19},
                      RadRef{2, false, 3, 5, 10.0, 1.9, 0.0510374915025781612},
                      RadRef{2, false, 0, 2, 5.0, 2.0, -0.108269738606653551},
                      RadRef{2, false, 10, 15, 20.0, 8.0, 0.00246456836254771666},
                      RadRef{2, false, 1, 3, 4.0, 3.0, -0.0360057206432021949},
                      RadRef{2, true, 1, 2, 2.0, 3.0, 0.155056218355432705},
                      RadRef{2, true, 0, 1, 3.0, 8.0, 0.0354570950661178632},
                      RadRef{2, false, 0, 0, 1.0, 1.001, -3.69031081792007448},
                      RadRef{2, false, 1, 2, 2.0, 1.00001, -235.82060931714252},
                      RadRef{2, false, 2, 3, 3.0, 1.01, -18.5231742841988939},
                      RadRef{2, true, 0, 0, 1.0, 0.0, -1.25233607446546471},
                      RadRef{2, true, 0, 0, 1.0, 0.5, -0.689090574563152903},
                      RadRef{2, true, 1, 2, 2.0, 0.3, -1.2872225339614353},
                      RadRef{2, true, 2, 3, 3.0, 1.0, -0.265437007694420973},
                      RadRef{2, true, 0, 1, 0.5, 0.01, -11.9400881572641186},
                  };
                  for (const auto& r : refs) {
                      close_rel(t, radial(r.kind, r.oblate, {r.m, r.n}, r.c, r.xi), r.value, kTol,
                                std::format("{} R{}_{}{}({}, {})", r.oblate ? "oblate" : "prolate",
                                            r.kind, r.m, r.n, r.c, r.xi));
                  }
              })
        .test("spheroidal_radial_wronskian_and_refusals",
              [](TestContext& t) {
                  // R1 R2' - R1' R2 = 1 / (c (xi^2 -+ 1)), on both sides of the point where
                  // R2 changes from series to ODE continuation.
                  for (const bool oblate : {false, true}) {
                      for (const double xi : {1.2, 1.9, 2.5, 6.0}) {
                          for (const auto idx : {SpheroidalIndex{0, 0}, SpheroidalIndex{1, 3},
                                                 SpheroidalIndex{3, 4}}) {
                              constexpr double c = 2.5;
                              const auto r1 = radial(1, oblate, idx, c, xi);
                              const auto r2 = radial(2, oblate, idx, c, xi);
                              t.expect(r1 && r2, "R1 and R2 succeed");
                              if (!(r1 && r2)) {
                                  continue;
                              }
                              const auto first = [&](double x) {
                                  return radial(1, oblate, idx, c, x);
                              };
                              const auto second = [&](double x) {
                                  return radial(2, oblate, idx, c, x);
                              };
                              const double w = *r1 * slope(second, xi, 1e-5) -
                                               slope(first, xi, 1e-5) * *r2;
                              const double want = 1.0 / (c * (xi * xi + (oblate ? 1.0 : -1.0)));
                              t.expect(std::abs(w - want) <= 1e-6 * want,
                                       std::format("Wronskian {} {}{} at {}: {} vs {}", oblate,
                                                   idx.m, idx.n, xi, w, want));
                          }
                      }
                  }
                  refused(t, prolate_radial1({0, 0}, 1.0, 1.0), MathError::domain_error, "xi = 1");
                  refused(t, prolate_radial2({0, 0}, 1.0, 0.5), MathError::domain_error, "xi < 1");
                  refused(t, oblate_radial1({0, 0}, 1.0, -0.1), MathError::domain_error, "xi < 0");
                  refused(t, oblate_radial2({0, 0}, 0.0, 1.0), MathError::domain_error, "c = 0");
                  close_rel(t, prolate_radial1({0, 0}, 1e-4, 2.0), 0.99999999444444445402, kTol, "tiny c");
                  close_rel(t, prolate_radial1({0, 0}, 20.0, 30.0), 0.00058976914897051938976, kTol, "c xi > 500");
                  close_rel(t, prolate_radial2({0, 0}, 1.0, 1.0000000001), -12.189434990639244657, kTol, "xi - 1 < 1e-8");
                  close_rel(t, oblate_radial1({0, 0}, 1.0, 1e-9), 0.8956469845968846629, kTol, "tiny xi");
                  refused(t, prolate_radial1({0, 0}, 300.0, 1000.0), MathError::not_implemented, "c xi > 1e5");
                  const auto odd = oblate_radial1({0, 1}, 1.0, 0.0);
                  t.expect(odd && *odd == 0.0, "odd n - m: oblate R1(0) = 0");
              })
        .run();
}
