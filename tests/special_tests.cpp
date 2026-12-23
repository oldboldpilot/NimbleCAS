// Tests for nimblecas.special: A&S / DLMF special functions and norms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto expect_close(TestContext& t, const Result<double>& r, double expected, double tol,
                  std::string_view msg) -> void {
    t.expect(r.has_value(), std::format("{} succeeds", msg));
    if (r) {
        t.expect(std::abs(*r - expected) <= tol,
                 std::format("{}: got {}, expected {}", msg, *r, expected));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.special")
        .test("lambert_w_all_branches_and_wright_omega",
              [](TestContext& t) {
                  constexpr double kInvE = 1.0 / std::numbers::e;
                  expect_close(t, lambert_w0(0.0), 0.0, 1e-15, "W_0(0) == 0");
                  expect_close(t, lambert_w0(std::numbers::e), 1.0, 1e-14, "W_0(e) == 1");
                  expect_close(t, lambert_w0(-kInvE), -1.0, 1e-14, "W_0(-1/e) == -1");
                  expect_close(t, lambert_wm1(-kInvE), -1.0, 1e-14, "W_{-1}(-1/e) == -1");
                  expect_close(t, lambert_wm1(-0.5 * std::numbers::ln2), -std::log(4.0), 1e-13,
                               "W_{-1}(-ln(2)/2) == -ln(4)");

                  // Domain errors
                  t.expect(!lambert_w0(-0.5).has_value() &&
                               lambert_w0(-0.5) == std::unexpected(MathError::domain_error),
                           "W_0(-0.5) -> domain_error");
                  t.expect(!lambert_wm1(0.0).has_value() &&
                               lambert_wm1(0.0) == std::unexpected(MathError::domain_error),
                           "W_{-1}(0) -> domain_error");
                  t.expect(!lambert_w(1, {0.0, 0.0}).has_value(),
                           "W_1(0) -> domain_error");

                  // Defining identity W_k(z) * exp(W_k(z)) == z across branches k in {-2..2}
                  const std::array<std::complex<double>, 3> zs{
                      std::complex<double>{1.0, 2.0},
                      std::complex<double>{-0.3, 0.1},
                      std::complex<double>{-2.0, 0.0},
                  };
                  for (const auto& z : zs) {
                      std::vector<std::complex<double>> branch_vals;
                      for (std::int64_t k = -2; k <= 2; ++k) {
                          auto w = lambert_w(k, z);
                          t.expect(w.has_value(),
                                   std::format("W_{}({}+{}i) succeeds", k, z.real(), z.imag()));
                          if (w) {
                              const auto residual = std::abs((*w) * std::exp(*w) - z);
                              t.expect(residual < 1e-12 * std::max(1.0, std::abs(z)),
                                       std::format("W_{} defining identity residual {}", k, residual));
                              for (const auto& prev : branch_vals) {
                                  t.expect(std::abs(*w - prev) > 1e-3,
                                           "distinct k give distinct branches");
                              }
                              branch_vals.push_back(*w);
                          }
                      }
                  }

                  // Wright omega: omega(1) == 1, omega(0) == W_0(1), and omega(z) + ln(omega(z)) == z
                  expect_close(t, wright_omega(1.0), 1.0, 1e-14, "omega(1) == 1");
                  expect_close(t, wright_omega(0.0), *lambert_w0(1.0), 1e-14, "omega(0) == W_0(1)");
                  auto wc = wright_omega(std::complex<double>{1.5, 1.0});
                  t.expect(wc.has_value(), "omega(1.5+i) succeeds");
                  if (wc) {
                      t.expect(std::abs(*wc + std::log(*wc) - std::complex<double>{1.5, 1.0}) < 1e-13,
                               "omega(z) + ln(omega(z)) == z");
                  }
              })
        .test("exp_and_trig_integrals_as5",
              [](TestContext& t) {
                  expect_close(t, e1(1.0), 0.21938393439552027, 1e-13, "E1(1)");
                  expect_close(t, ei(1.0), 1.8951178163559368, 1e-13, "Ei(1)");
                  expect_close(t, ei(-0.5), -(*e1(0.5)), 1e-14, "Ei(-0.5) == -E1(0.5)");
                  expect_close(t, ei(-2.5), -(*e1(2.5)), 1e-14, "Ei(-2.5) == -E1(2.5)");
                  expect_close(t, en(2, 0.0), 1.0, 1e-15, "E2(0) == 1");
                  expect_close(t, en(4, 0.0), 1.0 / 3.0, 1e-15, "E4(0) == 1/3");
                  // Recurrence n*E_{n+1}(x) + x*E_n(x) = exp(-x)
                  for (const double x : {0.7, 3.5}) {
                      auto e2 = en(2, x);
                      auto e3 = en(3, x);
                      t.expect(e2.has_value() && e3.has_value(), "E2/E3 succeed");
                      if (e2 && e3) {
                          t.expect(std::abs(2.0 * (*e3) + x * (*e2) - std::exp(-x)) < 1e-13,
                                   "E_n recurrence holds");
                      }
                  }
                  expect_close(t, li(2.0), 1.0451637801174928, 1e-13, "li(2)");
                  t.expect(!li(1.0).has_value() && li(1.0) == std::unexpected(MathError::domain_error),
                           "li(1) -> domain_error");

                  expect_close(t, si(0.0), 0.0, 1e-15, "Si(0) == 0");
                  expect_close(t, si(std::numbers::pi), 1.8519370519824662, 1e-13, "Si(pi)");
                  expect_close(t, si(-2.5), -(*si(2.5)), 1e-14, "Si odd");
                  expect_close(t, si(20.0), 1.548241701043435, 1e-12, "Si(20) asymptotic");
                  expect_close(t, ci(1.0), 0.33740392290096813, 1e-13, "Ci(1)");
                  expect_close(t, ci(20.0), 0.04441982084535332, 1e-12, "Ci(20) asymptotic");
                  expect_close(t, shi(1.0), 1.0572508753757285, 1e-13, "Shi(1)");
                  expect_close(t, chi(1.0), 0.8378669409802082, 1e-13, "Chi(1)");
              })
        .test("gamma_polygamma_incomplete_as6",
              [](TestContext& t) {
                  constexpr double kGamma = 0.57721566490153286;
                  expect_close(t, digamma(1.0), -kGamma, 1e-13, "digamma(1) == -gamma");
                  expect_close(t, digamma(2.0), 1.0 - kGamma, 1e-13, "digamma(2) == 1 - gamma");
                  expect_close(t, digamma(0.5), -kGamma - 2.0 * std::numbers::ln2, 1e-13,
                               "digamma(1/2)");
                  t.expect(!digamma(0.0).has_value() && !digamma(-2.0).has_value(),
                           "digamma poles -> domain_error");
                  expect_close(t, polygamma(1, 1.0), (std::numbers::pi * std::numbers::pi) / 6.0,
                               1e-13, "trigamma(1) == pi^2/6");
                  expect_close(t, polygamma(2, 1.0), -2.4041138063191885, 1e-13,
                               "tetragamma(1) == -2*zeta(3)");
                  expect_close(t, beta(2.0, 3.0), 1.0 / 12.0, 1e-14, "B(2,3) == 1/12");

                  expect_close(t, gammainc_p(1.0, 2.0), 1.0 - std::exp(-2.0), 1e-14,
                               "P(1, 2) == 1 - e^-2");
                  expect_close(t, gammainc_q(1.0, 2.0), std::exp(-2.0), 1e-14,
                               "Q(1, 2) == e^-2");
                  expect_close(t, betainc(2.0, 1.0, 0.4), 0.16, 1e-14, "I_{0.4}(2, 1) == 0.16");
                  expect_close(t,
                               *betainc(2.3, 3.7, 0.65) + *betainc(3.7, 2.3, 0.35),
                               1.0, 1e-13, "I_x(a,b) + I_{1-x}(b,a) == 1");
                  expect_close(t, pochhammer(3.0, 4), 360.0, 1e-12, "(3)_4 == 360");
                  // References from mpmath at 40 digits.
                  const auto near = [&t](const Result<double>& v, double expected, double tolerance,
                                         std::string_view what) {
                      t.expect(v && std::abs(*v / expected - 1.0) < tolerance, what);
                  };
                  near(gammainc_q(1e4, 1e4), 0.49867019166004480, 1e-13, "Q at its mean");
                  near(gammainc_q(1e8, 1.0003e8), 1.3510801016019577e-3, 1e-11, "Q, a = 1e8");
                  near(gammainc_p(81856435799.98668, 81854996071.07599), 2.4245818193957e-7, 1e-10,
                       "P, a = 8e10, five deviations below the mean");
                  near(gammainc_q(1e-10, 0.1), 1.8229239583260838e-10, 1e-13, "Q, tiny a");
                  near(betainc_ratio_tails(5e11, 500.0, 2e-9, std::log(2e-9))
                           .transform([](const TailPair& p) { return p.lower; }),
                       4.143679633574067673e-69, 1e-12, "I_x(5e11, 500) beside x = 1");
                  near(student_t_cdf(1e14, -0.5), 0.5 * 0.61707507745197493, 1e-13,
                       "t with 1e14 degrees of freedom");
                  near(f_dist_cdf(3.0, 0.01, 1e308), 1.0 - 0.02811533079986406, 1e-13, "F far out");
                  near(beta(1e8, 2.0), 1.0 / (1e8 * (1e8 + 1.0)), 1e-14, "B(1e8, 2)");
                  // mpmath, 50 digits.
                  t.expect(std::abs(log_gamma_correction(20.0) / 0.0041663196919969225 - 1.0) < 1e-14 &&
                               std::abs(log_gamma_correction(0.5) / 0.15342640972002735 - 1.0) < 1e-13,
                           "the error of Stirling's formula");
                  t.expect(std::abs(deviance_term(1e8 + 1.0, 1e8, 1.0) / 4.9999999833333334e-9 - 1.0) < 1e-14 &&
                               std::abs(deviance_term(3.0, 7.0, -4.0) / 1.4581064188383892 - 1.0) < 1e-14 &&
                               deviance_term(0.0, 7.0, -7.0) == 7.0,
                           "deviance terms");
                  near(log_beta_function(1e9, 2e9), -1909542514.1244002865, 1e-14, "log B(1e9, 2e9)");
              })
        .test("error_function_family_as7",
              [](TestContext& t) {
                  expect_close(t, erfi(0.0), 0.0, 1e-15, "erfi(0) == 0");
                  expect_close(t, erfi(1.0), 1.6504257587975429, 1e-12, "erfi(1)");
                  expect_close(t, erfcx(0.0), 1.0, 1e-15, "erfcx(0) == 1");
                  expect_close(t, erfcx(30.0), 0.018795888861416754, 1e-14, "erfcx(30) asymptotic");
                  expect_close(t, dawson(1.0), 0.5380795069127684, 1e-13, "dawson(1)");
                  expect_close(t, dawson(5.0), 0.1021340744237868, 1e-12, "dawson(5)");
                  expect_close(t, fresnel_c(1.0), 0.7798934003768228, 1e-13, "C(1)");
                  expect_close(t, fresnel_s(1.0), 0.4382591473903548, 1e-13, "S(1)");
                  expect_close(t, fresnel_c(5.0), 0.5636311887040122, 1e-13, "C(5)");
                  expect_close(t, fresnel_s(5.0), 0.4991913819171168, 1e-13, "S(5)");
              })
        .test("elliptic_and_agm_as16_17",
              [](TestContext& t) {
                  expect_close(t, agm(1.0, std::numbers::sqrt2), 1.1981402347355922, 1e-13,
                               "agm(1, sqrt(2))");
                  expect_close(t, elliptic_k(0.0), 0.5 * std::numbers::pi, 1e-14, "K(0) == pi/2");
                  expect_close(t, elliptic_e(0.0), 0.5 * std::numbers::pi, 1e-14, "E(0) == pi/2");
                  expect_close(t, elliptic_e(1.0), 1.0, 1e-15, "E(1) == 1");
                  // Legendre's relation: E(m)K(1-m) + E(1-m)K(m) - K(m)K(1-m) == pi/2
                  const double m = 0.3;
                  const double leg = (*elliptic_e(m)) * (*elliptic_k(1.0 - m)) +
                                     (*elliptic_e(1.0 - m)) * (*elliptic_k(m)) -
                                     (*elliptic_k(m)) * (*elliptic_k(1.0 - m));
                  t.expect(std::abs(leg - 0.5 * std::numbers::pi) < 1e-13,
                           "Legendre elliptic relation");

                  expect_close(t, carlson_rf(4.0, 4.0, 4.0), 0.5, 1e-14, "RF(4,4,4) == 1/2");
                  expect_close(t, carlson_rd(4.0, 4.0, 4.0), 0.125, 1e-14, "RD(4,4,4) == 1/8");
                  expect_close(t, carlson_rj(4.0, 4.0, 4.0, 4.0), 0.125, 1e-14,
                               "RJ(4,4,4,4) == 1/8");

                  auto j = jacobi_elliptic(0.7, 0.4);
                  t.expect(j.has_value(), "jacobi_elliptic(0.7, 0.4) succeeds");
                  if (j) {
                      t.expect(std::abs(j->sn * j->sn + j->cn * j->cn - 1.0) < 1e-14,
                               "sn^2 + cn^2 == 1");
                      t.expect(std::abs(j->dn * j->dn + 0.4 * j->sn * j->sn - 1.0) < 1e-14,
                               "dn^2 + m*sn^2 == 1");
                  }
              })
        .test("zeta_eta_dilog_as23",
              [](TestContext& t) {
                  expect_close(t, riemann_zeta(0.0), -0.5, 1e-14, "zeta(0) == -1/2");
                  expect_close(t, riemann_zeta(-2.0), 0.0, 1e-15, "zeta(-2) == 0");
                  expect_close(t, riemann_zeta(-1.0), -1.0 / 12.0, 1e-13, "zeta(-1) == -1/12");
                  expect_close(t, riemann_zeta(2.0), (std::numbers::pi * std::numbers::pi) / 6.0,
                               1e-13, "zeta(2) == pi^2/6");
                  expect_close(t, riemann_zeta(4.0), std::pow(std::numbers::pi, 4) / 90.0,
                               1e-13, "zeta(4) == pi^4/90");
                  t.expect(!riemann_zeta(1.0).has_value() &&
                               riemann_zeta(1.0) == std::unexpected(MathError::domain_error),
                           "zeta(1) -> domain_error");

                  expect_close(t, dirichlet_eta(1.0), std::numbers::ln2, 1e-13, "eta(1) == ln 2");
                  expect_close(t, dilog(1.0), (std::numbers::pi * std::numbers::pi) / 6.0, 1e-14,
                               "Li2(1) == pi^2/6");
                  expect_close(t, dilog(-1.0), -(std::numbers::pi * std::numbers::pi) / 12.0, 1e-14,
                               "Li2(-1) == -pi^2/12");
                  expect_close(t, dilog(0.5),
                               (std::numbers::pi * std::numbers::pi) / 12.0 -
                                   0.5 * std::numbers::ln2 * std::numbers::ln2,
                               1e-14, "Li2(1/2)");
                  expect_close(t, *dilog(-2.0) + *dilog(-0.5),
                               -(std::numbers::pi * std::numbers::pi) / 6.0 -
                                   0.5 * std::numbers::ln2 * std::numbers::ln2,
                               1e-13, "Li2(-2) + Li2(-1/2) inversion identity");
              })
        .test("vector_and_matrix_norms",
              [](TestContext& t) {
                  const std::array<double, 2> v{3.0, -4.0};
                  expect_close(t, vector_norm_p(v, 1.0), 7.0, 1e-14, "||v||_1 == 7");
                  expect_close(t, vector_norm_p(v, 2.0), 5.0, 1e-14, "||v||_2 == 5");
                  expect_close(t, vector_norm_p(v, std::numeric_limits<double>::infinity()), 4.0,
                               1e-14, "||v||_inf == 4");
                  t.expect(!vector_norm_p(v, 0.5).has_value(), "p < 1 -> domain_error");

                  // Overflow-safe scaling for large entries
                  const std::array<double, 2> big{1e200, 1e200};
                  expect_close(t, vector_norm_p(big, 2.0), std::numbers::sqrt2 * 1e200, 1e186,
                               "scaled ||big||_2 avoids intermediate overflow");

                  const std::array<std::complex<double>, 2> cv{{{3.0, 4.0}, {0.0, 12.0}}};
                  expect_close(t, complex_vector_norm_p(cv, 1.0), 17.0, 1e-14, "||cv||_1 == 17");

                  const std::array<double, 4> m{1.0, -2.0, 3.0, 4.0};
                  expect_close(t, matrix_frobenius_norm(m, 2, 2), std::sqrt(30.0), 1e-14,
                               "||M||_F == sqrt(30)");
                  expect_close(t, matrix_norm_1(m, 2, 2), 6.0, 1e-14, "||M||_1 == 6");
                  expect_close(t, matrix_norm_inf(m, 2, 2), 7.0, 1e-14, "||M||_inf == 7");
              })
        .test("barnes_faddeeva_voigt_legendre_dlmf",
              [](TestContext& t) {
                  expect_close(t, barnes_g(1.0), 1.0, 1e-14, "G(1) == 1");
                  expect_close(t, barnes_g(2.0), 1.0, 1e-14, "G(2) == 1");
                  expect_close(t, barnes_g(5.0), 12.0, 1e-12, "G(5) == 12");
                  expect_close(t, barnes_g(6.0), 288.0, 1e-11, "G(6) == 288");
                  expect_close(t, barnes_g(-2.0), 0.0, 1e-15, "G(-2) == 0");

                  // w(i*y) == erfcx(y)
                  for (const double y : {1.5, 8.0}) {
                      auto w = faddeeva_w(std::complex<double>{0.0, y});
                      auto ex = erfcx(y);
                      t.expect(w.has_value() && ex.has_value(), "faddeeva/erfcx succeed");
                      if (w && ex) {
                          t.expect(std::abs(w->real() - *ex) < 1e-12 && std::abs(w->imag()) < 1e-12,
                                   std::format("w(i*{}) == erfcx({})", y, y));
                      }
                  }
                  expect_close(t, voigt_profile(0.0, 2.0, 0.0),
                               1.0 / (2.0 * std::sqrt(2.0 * std::numbers::pi)), 1e-13,
                               "Voigt Gaussian limit");

                  const double x = 0.6;
                  expect_close(t, assoc_legendre_p(2, 0, x), 0.5 * (3.0 * x * x - 1.0), 1e-14,
                               "P_2^0");
                  expect_close(t, assoc_legendre_p(2, 1, x), 3.0 * x * std::sqrt(1.0 - x * x),
                               1e-14, "P_2^1");
                  expect_close(t, assoc_legendre_p(2, 2, x), 3.0 * (1.0 - x * x), 1e-14, "P_2^2");
                  expect_close(t, legendre_p_gen(2.0, x), 0.5 * (3.0 * x * x - 1.0), 1e-13,
                               "legendre_p_gen(2, x)");
                  auto y10 = spherical_harmonic(1, 0, 0.7, 1.2);
                  t.expect(y10.has_value() &&
                               std::abs(y10->real() -
                                        std::sqrt(3.0 / (4.0 * std::numbers::pi)) * std::cos(0.7)) <
                                   1e-14,
                           "Y_1^0");
              })
        .test("bessel_hankel_airy_kelvin_struve_dlmf",
              [](TestContext& t) {
                  // Half-integer closed forms
                  for (const double x : {0.8, 5.4}) {
                      const double p = std::sqrt(2.0 / (std::numbers::pi * x));
                      expect_close(t, bessel_j(0.5, x), p * std::sin(x), 1e-13, "J_{1/2}");
                      expect_close(t, bessel_y(0.5, x), -p * std::cos(x), 1e-13, "Y_{1/2}");
                      expect_close(t, bessel_i(0.5, x), p * std::sinh(x), 1e-13, "I_{1/2}");
                      expect_close(t, bessel_k(0.5, x),
                                   std::sqrt(std::numbers::pi / (2.0 * x)) * std::exp(-x), 1e-13,
                                   "K_{1/2}");
                      expect_close(t, sph_bessel_j(0, x), std::sin(x) / x, 1e-13, "j_0");
                      expect_close(t, sph_bessel_y(0, x), -std::cos(x) / x, 1e-13, "y_0");
                      expect_close(t, struve_h(0.5, x), p * (1.0 - std::cos(x)), 1e-13, "H_{1/2}");
                      expect_close(t, struve_l(0.5, x), p * (std::cosh(x) - 1.0), 1e-13, "L_{1/2}");
                  }
                  // Wronskians at non-integer order
                  for (const auto [nu, x] : {std::pair{1.3, 0.8}, std::pair{2.7, 5.4}}) {
                      const double w_jy = (*bessel_j(nu, x)) * (*bessel_y(nu + 1.0, x)) -
                                          (*bessel_j(nu + 1.0, x)) * (*bessel_y(nu, x));
                      t.expect(std::abs(w_jy + 2.0 / (std::numbers::pi * x)) < 1e-12,
                               "J/Y Wronskian");
                      const double w_ik = (*bessel_i(nu, x)) * (*bessel_k(nu + 1.0, x)) +
                                          (*bessel_i(nu + 1.0, x)) * (*bessel_k(nu, x));
                      t.expect(std::abs(w_ik - 1.0 / x) < 1e-12, "I/K Wronskian");
                  }
                  auto h1 = hankel_1(0.5, 1.2);
                  auto h2 = hankel_2(0.5, 1.2);
                  t.expect(h1.has_value() && h2.has_value() &&
                               std::abs(*h1 - std::conj(*h2)) < 1e-14,
                           "H1 == conj(H2) for real args");

                  // Airy Wronskian Ai*Bi' - Ai'*Bi == 1/pi
                  for (const double ax : {-3.0, 0.0, 2.5}) {
                      const double w_ai = (*airy_ai(ax)) * (*airy_bi_prime(ax)) -
                                          (*airy_ai_prime(ax)) * (*airy_bi(ax));
                      t.expect(std::abs(w_ai - 1.0 / std::numbers::pi) < 1e-12,
                               std::format("Airy Wronskian at x={}", ax));
                  }

                  expect_close(t, kelvin_ber(2.0), 0.7517341827138082, 1e-13, "ber(2)");
                  expect_close(t, kelvin_bei(2.0), 0.9722916273066612, 1e-13, "bei(2)");
                  expect_close(t, kelvin_ker(2.0), -0.0416645139913514, 1e-12, "ker(2)");
                  expect_close(t, kelvin_kei(2.0), -0.2024000677646818, 1e-13, "kei(2)");
              })
        .test("hypergeom_elliptic_theta_orthopoly_dlmf",
              [](TestContext& t) {
                  expect_close(t, hypergeom_1f1(1.5, 1.5, 2.0), std::exp(2.0), 1e-13, "M(a,a,x)=e^x");
                  expect_close(t, hypergeom_1f1(1.0, 2.0, -1.5), (std::exp(-1.5) - 1.0) / -1.5,
                               1e-13, "M(1,2,-1.5)");
                  expect_close(t, hypergeom_u(1.5, 2.5, 2.5), std::pow(2.5, -1.5), 1e-13,
                               "U(a,a+1,x)=x^-a");
                  expect_close(t, hypergeom_2f1(1.0, 1.0, 2.0, 0.5), -std::log(0.5) / 0.5, 1e-13,
                               "2F1(1,1,2,0.5)");
                  expect_close(t, hypergeom_2f1(1.0, 1.0, 2.0, -2.0), -std::log(3.0) / -2.0, 1e-13,
                               "2F1(1,1,2,-2) via Pfaff");

                  expect_close(t, elliptic_f(0.5 * std::numbers::pi, 0.3), *elliptic_k(0.3), 1e-13,
                               "F(pi/2, m) == K(m)");
                  expect_close(t, elliptic_e_inc(0.5 * std::numbers::pi, 0.3), *elliptic_e(0.3),
                               1e-13, "E(pi/2, m) == E(m)");
                  expect_close(t, elliptic_pi(0.0, 0.3), *elliptic_k(0.3), 1e-13, "Pi(0,m) == K(m)");
                  expect_close(t, elliptic_pi_inc(0.0, 0.7, 0.3), *elliptic_f(0.7, 0.3), 1e-13,
                               "Pi(0,phi,m) == F(phi,m)");

                  // Jacobi theta identity: theta3(0,q)^4 == theta2(0,q)^4 + theta4(0,q)^4
                  const double q = 0.25;
                  const double t2 = *jacobi_theta(2, 0.0, q);
                  const double t3 = *jacobi_theta(3, 0.0, q);
                  const double t4 = *jacobi_theta(4, 0.0, q);
                  t.expect(std::abs(std::pow(t3, 4) - std::pow(t2, 4) - std::pow(t4, 4)) < 1e-12,
                           "theta3^4 == theta2^4 + theta4^4");

                  expect_close(t, parabolic_cylinder_u(-0.5, 1.5), std::exp(-1.5 * 1.5 / 4.0),
                               1e-13, "U(-1/2, x) == exp(-x^2/4)");

                  const double x = 0.7;
                  t.expect(jacobi_poly(23, -0.99, -0.99, 0.0) == 0.0, "an odd polynomial at 0");
                  expect_close(t, jacobi_poly(2, 0.0, 0.0, x), 0.5 * (3.0 * x * x - 1.0), 1e-14,
                               "P_2^(0,0)");
                  expect_close(t, gegenbauer_poly(2, 1.0, x), 4.0 * x * x - 1.0, 1e-14, "C_2^(1)");
                  expect_close(t, gen_laguerre_poly(2, 0.0, x), 0.5 * (x * x - 4.0 * x + 2.0),
                               1e-14, "L_2^(0)");
                  expect_close(t, chebyshev_v(2, x), 4.0 * x * x - 2.0 * x - 1.0, 1e-14, "V_2");
                  expect_close(t, chebyshev_w(2, x), 4.0 * x * x + 2.0 * x - 1.0, 1e-14, "W_2");
              })
        .test("number_theoretic_prob_debye_dlmf",
              [](TestContext& t) {
                  expect_close(t, hurwitz_zeta(2.0, 1.0),
                               (std::numbers::pi * std::numbers::pi) / 6.0, 1e-13, "zeta(2,1)");
                  expect_close(t, hurwitz_zeta(2.0, 0.5),
                               (std::numbers::pi * std::numbers::pi) / 2.0, 1e-13, "zeta(2,1/2)");
                  expect_close(t, dirichlet_beta(1.0), 0.25 * std::numbers::pi, 1e-13,
                               "beta(1) == pi/4");
                  expect_close(t, dirichlet_beta(2.0), 0.915965594177219, 1e-13,
                               "beta(2) == Catalan G");
                  expect_close(t, polylog(1, 0.5), std::numbers::ln2, 1e-14, "Li1(1/2) == ln2");
                  expect_close(t, polylog(-1, 0.5), 2.0, 1e-14, "Li_{-1}(1/2) == 2");
                  expect_close(t, polylog(3, 1.0), 1.2020569031595942, 1e-13, "Li3(1) == zeta(3)");
                  expect_close(t, clausen_2(std::numbers::pi / 3.0), 1.0149416064096536, 1e-12,
                               "Cl2(pi/3)");
                  expect_close(t, clausen_2(std::numbers::pi), 0.0, 1e-15, "Cl2(pi) == 0");

                  expect_close(t, normal_quantile(*normal_cdf(1.96)), 1.96, 1e-13,
                               "Phi^{-1}(Phi(1.96))");
                  expect_close(t, chi2_cdf(2.0, 2.0), 1.0 - std::exp(-1.0), 1e-14,
                               "chi2_cdf(2, 2)");
                  expect_close(t, student_t_cdf(1.0, 1.0), 0.75, 1e-13, "Cauchy CDF(1) == 3/4");
                  expect_close(t, f_dist_cdf(2.0, 2.0, 1.0), 0.5, 1e-13, "F(2,2) median == 1");
                  expect_close(t, debye(1, 0.0), 1.0, 1e-15, "D_1(0) == 1");
                  expect_close(t, debye(3, 1.0), 0.6744155640774657, 1e-12, "D_3(1)");
              })
        .test("normal_quantile_digits",
              [](TestContext& t) {
                  // mpmath with 60 digits: the root of ncdf(x) - p for the double p.
                  for (const auto& [p, x] : {std::pair{0.4999999999990905, -2.2797651350911116e-12}, std::pair{0.4999, -0.00025066283008800747}, std::pair{0.3, -0.5244005127080408}, std::pair{0.25, -0.6744897501960817}, std::pair{0.1, -1.2815515655446004}, std::pair{0.02425, -1.972961051311885}, std::pair{0.001, -3.0902323061678136}, std::pair{1e-10, -6.361340902404057}, std::pair{1e-100, -21.273453560965326}, std::pair{1e-300, -37.0470962993612}}) {
                      t.expect_that(nimblecas::normal_quantile(p), [x](double got) { return std::abs(got - x) <= 1e-15 * std::abs(x); },
                                    std::format("the quantile of {}", p));
                      const double upper = 1.0 - p;
                      t.expect(upper == 1.0 || nimblecas::normal_quantile(upper) == nimblecas::normal_quantile(1.0 - upper).transform(std::negate{}),
                               "the halves are mirror images");
                  }
              })
        .run();
}
