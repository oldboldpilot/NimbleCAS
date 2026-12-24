// NimbleCAS Abramowitz & Stegun / NIST DLMF Special-Function Catalogue & Norms
// (ROADMAP 7.1).
// @author Olumuyiwa Oluwasanmi
//
// Provides high-accuracy IEEE-754 double & std::complex<double> implementations of the
// A&S / DLMF special functions and vector/matrix norms not covered by <cmath>:
//   - DLMF 4.13: Lambert W across ALL integer branches k in Z, plus Wright omega.
//   - A&S 5:     Exponential and trigonometric/hyperbolic integrals (Ei, E1, En, li, Si, Ci, Shi, Chi).
//   - A&S 6:     Digamma, polygamma, beta, regularized incomplete gamma (P, Q) and beta (I_x), Pochhammer.
//   - A&S 7:     erfi, erfcx, Dawson's integral, Fresnel C and S.
//   - A&S 16-17: AGM, Carlson symmetric elliptic integrals (RC, RF, RD, RJ), complete K/E, Jacobi sn/cn/dn.
//   - A&S 23:    Riemann zeta, Dirichlet eta, dilogarithm Li_2.
//   - Norms:     Real & complex vector p-norms (1 <= p <= inf), matrix Frobenius, 1-, and inf-norms.
//
// HONESTY BOUNDARY: every result here is NUMERICAL (IEEE-754 double / complex<double>).
// All domain violations, poles, non-finite inputs, and overflows return an honest
// MathError on the Result<T> railway; nothing throws and nothing returns a silent NaN.

export module nimblecas.special;

import std;
import nimblecas.core;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// DLMF 4.13: Lambert W (all branches k in Z) and Wright omega
// ---------------------------------------------------------------------------

// Complex Lambert W_k(z) solving w * exp(w) = z on branch k in Z.
// Returns domain_error for non-finite z or (z == 0 && k != 0).
[[nodiscard]] auto lambert_w(std::int64_t k, std::complex<double> z) -> Result<std::complex<double>>;

// Real principal branch W_0(x) for x >= -1/e. Returns domain_error for x < -1/e or non-finite.
[[nodiscard]] auto lambert_w0(double x) -> Result<double>;

// Real lower branch W_{-1}(x) for -1/e <= x < 0. Returns domain_error outside [-1/e, 0).
[[nodiscard]] auto lambert_wm1(double x) -> Result<double>;

// Complex Wright omega function omega(z) solving w + ln(w) = z (unwrapped Lambert W).
[[nodiscard]] auto wright_omega(std::complex<double> z) -> Result<std::complex<double>>;

// Real Wright omega function omega(x) for finite x.
[[nodiscard]] auto wright_omega(double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 5: Exponential, logarithmic, and trigonometric/hyperbolic integrals
// ---------------------------------------------------------------------------

[[nodiscard]] auto e1(double x) -> Result<double>;
[[nodiscard]] auto ei(double x) -> Result<double>;
[[nodiscard]] auto en(int n, double x) -> Result<double>;
[[nodiscard]] auto li(double x) -> Result<double>;
[[nodiscard]] auto si(double x) -> Result<double>;
[[nodiscard]] auto ci(double x) -> Result<double>;
[[nodiscard]] auto shi(double x) -> Result<double>;
[[nodiscard]] auto chi(double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 6: Digamma, polygamma, beta, incomplete gamma/beta, Pochhammer
// ---------------------------------------------------------------------------

[[nodiscard]] auto digamma(double x) -> Result<double>;
[[nodiscard]] auto polygamma(int n, double x) -> Result<double>;
[[nodiscard]] auto beta(double a, double b) -> Result<double>;
// log B(a, b), without the difference of large log gamma functions.
[[nodiscard]] auto log_beta_function(double a, double b) -> Result<double>;
// log gamma(a) - [(a - 1/2) log a - a + log(2 pi) / 2] for a > 0, the error of Stirling's formula.
// With it a ratio of gamma functions of large arguments can be written without cancellation.
[[nodiscard]] auto log_gamma_correction(double a) -> double;
// y log(y / mu) - d for y >= 0 and mu > 0, where d = y - mu is given apart because the caller often
// knows it better than the difference. Accurate when y is close to mu.
[[nodiscard]] auto deviance_term(double y, double mu, double d) -> double;
// The regularized incomplete gamma functions P(a, x) and Q(a, x), and the incomplete beta function
// I_x(a, b). not_converged when a parameter is too large for the terms allowed.
[[nodiscard]] auto gammainc_p(double a, double x) -> Result<double>;
[[nodiscard]] auto gammainc_q(double a, double x) -> Result<double>;
[[nodiscard]] auto betainc(double a, double b, double x) -> Result<double>;
// Both at once. The smaller one is computed directly, so that it keeps its relative accuracy.
struct TailPair {
    double lower;  // P(a, x) or I_x(a, b)
    double upper;  // 1 - lower
};
[[nodiscard]] auto gammainc_tails(double a, double x) -> Result<TailPair>;
// `y` is 1 - x, given apart because it can be far below the rounding of x.
[[nodiscard]] auto betainc_tails(double a, double b, double x, double y) -> Result<TailPair>;
// At x = 1 / (1 + r), the form in which the tails of the F and t distributions come. `log_r` is
// log(r), and is used where r is infinite.
[[nodiscard]] auto betainc_ratio_tails(double a, double b, double r, double log_r)
    -> Result<TailPair>;
[[nodiscard]] auto pochhammer(double x, int n) -> Result<double>;
[[nodiscard]] auto barnes_g(double z) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 7: Error-function family completions
// ---------------------------------------------------------------------------

[[nodiscard]] auto erfi(double x) -> Result<double>;
[[nodiscard]] auto erfcx(double x) -> Result<double>;
[[nodiscard]] auto dawson(double x) -> Result<double>;
[[nodiscard]] auto fresnel_c(double x) -> Result<double>;
[[nodiscard]] auto fresnel_s(double x) -> Result<double>;
[[nodiscard]] auto faddeeva_w(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto voigt_profile(double x, double sigma, double gamma) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 8 / DLMF 14: Legendre & spherical harmonics
// ---------------------------------------------------------------------------

// P_l^m(x) on [-1, 1] WITHOUT the Condon-Shortley phase: this is (-1)^m times the Ferrers
// function of DLMF 14.3.1. spherical_harmonic applies its own phase.
[[nodiscard]] auto assoc_legendre_p(int l, int m, double x) -> Result<double>;
[[nodiscard]] auto legendre_p_gen(double nu, double x) -> Result<double>;
[[nodiscard]] auto spherical_harmonic(int l, int m, double theta, double phi)
    -> Result<std::complex<double>>;

// ---------------------------------------------------------------------------
// A&S 9-11 / DLMF 10: Bessel, Hankel, spherical Bessel, Airy, Kelvin
// ---------------------------------------------------------------------------

[[nodiscard]] auto bessel_j(double nu, double x) -> Result<double>;
[[nodiscard]] auto bessel_y(double nu, double x) -> Result<double>;
[[nodiscard]] auto bessel_i(double nu, double x) -> Result<double>;
[[nodiscard]] auto bessel_k(double nu, double x) -> Result<double>;
[[nodiscard]] auto hankel_1(double nu, double x) -> Result<std::complex<double>>;
[[nodiscard]] auto hankel_2(double nu, double x) -> Result<std::complex<double>>;
[[nodiscard]] auto sph_bessel_j(int n, double x) -> Result<double>;
[[nodiscard]] auto sph_bessel_y(int n, double x) -> Result<double>;
[[nodiscard]] auto airy_ai(double x) -> Result<double>;
[[nodiscard]] auto airy_bi(double x) -> Result<double>;
[[nodiscard]] auto airy_ai_prime(double x) -> Result<double>;
[[nodiscard]] auto airy_bi_prime(double x) -> Result<double>;
[[nodiscard]] auto kelvin_ber(double x) -> Result<double>;
[[nodiscard]] auto kelvin_bei(double x) -> Result<double>;
[[nodiscard]] auto kelvin_ker(double x) -> Result<double>;
[[nodiscard]] auto kelvin_kei(double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 12 / DLMF 11: Struve
// ---------------------------------------------------------------------------

[[nodiscard]] auto struve_h(double nu, double x) -> Result<double>;
[[nodiscard]] auto struve_l(double nu, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 13 & 15 / DLMF 13 & 15: Confluent & Gauss hypergeometric
// ---------------------------------------------------------------------------

[[nodiscard]] auto hypergeom_1f1(double a, double b, double x) -> Result<double>;
[[nodiscard]] auto hypergeom_u(double a, double b, double x) -> Result<double>;
[[nodiscard]] auto hypergeom_2f1(double a, double b, double c, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 16-18: AGM, Carlson elliptic, complete/incomplete K/E/Pi, Jacobi, Theta
// ---------------------------------------------------------------------------

[[nodiscard]] auto agm(double a, double b) -> Result<double>;
[[nodiscard]] auto carlson_rc(double x, double y) -> Result<double>;
[[nodiscard]] auto carlson_rf(double x, double y, double z) -> Result<double>;
[[nodiscard]] auto carlson_rd(double x, double y, double z) -> Result<double>;
// not_implemented for p < 0: complex_carlson_rj of nimblecas.elliptic_integrals has the principal value.
[[nodiscard]] auto carlson_rj(double x, double y, double z, double p) -> Result<double>;
[[nodiscard]] auto elliptic_k(double m) -> Result<double>;
[[nodiscard]] auto elliptic_e(double m) -> Result<double>;
[[nodiscard]] auto elliptic_f(double phi, double m) -> Result<double>;
[[nodiscard]] auto elliptic_e_inc(double phi, double m) -> Result<double>;
[[nodiscard]] auto elliptic_pi(double n, double m) -> Result<double>;
[[nodiscard]] auto elliptic_pi_inc(double n, double phi, double m) -> Result<double>;
[[nodiscard]] auto jacobi_theta(int index, double z, double q) -> Result<double>;

struct JacobiElliptic {
    double sn;
    double cn;
    double dn;
};
[[nodiscard]] auto jacobi_elliptic(double u, double m) -> Result<JacobiElliptic>;

// ---------------------------------------------------------------------------
// A&S 19: Parabolic cylinder
// ---------------------------------------------------------------------------

[[nodiscard]] auto parabolic_cylinder_u(double a, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 22: General orthogonal polynomials
// ---------------------------------------------------------------------------

[[nodiscard]] auto jacobi_poly(int n, double alpha, double beta_p, double x) -> Result<double>;
[[nodiscard]] auto gegenbauer_poly(int n, double lambda, double x) -> Result<double>;
[[nodiscard]] auto gen_laguerre_poly(int n, double alpha, double x) -> Result<double>;
[[nodiscard]] auto chebyshev_v(int n, double x) -> Result<double>;
[[nodiscard]] auto chebyshev_w(int n, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 23: Riemann/Hurwitz zeta, Dirichlet eta/beta, polylogarithm, Clausen
// ---------------------------------------------------------------------------

[[nodiscard]] auto dirichlet_eta(double s) -> Result<double>;
[[nodiscard]] auto dirichlet_beta(double s) -> Result<double>;
[[nodiscard]] auto riemann_zeta(double s) -> Result<double>;
[[nodiscard]] auto hurwitz_zeta(double s, double a) -> Result<double>;
[[nodiscard]] auto dilog(double x) -> Result<double>;
[[nodiscard]] auto polylog(int s, double x) -> Result<double>;
[[nodiscard]] auto clausen_2(double theta) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 26: Probability CDFs & quantiles
// ---------------------------------------------------------------------------

[[nodiscard]] auto normal_cdf(double x) -> Result<double>;
// The x with normal_cdf(x) = p, to a few units in the last place; a relative error of 1e-9 for p below 1e-300.
// domain_error unless 0 < p < 1.
[[nodiscard]] auto normal_quantile(double p) -> Result<double>;
[[nodiscard]] auto chi2_cdf(double k, double x) -> Result<double>;
[[nodiscard]] auto student_t_cdf(double nu, double t) -> Result<double>;
[[nodiscard]] auto f_dist_cdf(double d1, double d2, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// A&S 27: Debye functions
// ---------------------------------------------------------------------------

[[nodiscard]] auto debye(int n, double x) -> Result<double>;

// ---------------------------------------------------------------------------
// Vector & matrix norms (1 <= p <= inf, Frobenius, induced 1 / inf)
// ---------------------------------------------------------------------------

[[nodiscard]] auto vector_norm_p(std::span<const double> v, double p) -> Result<double>;
[[nodiscard]] auto complex_vector_norm_p(std::span<const std::complex<double>> v, double p)
    -> Result<double>;
[[nodiscard]] auto matrix_frobenius_norm(std::span<const double> a, std::size_t rows,
                                         std::size_t cols) -> Result<double>;
[[nodiscard]] auto matrix_norm_1(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double>;
[[nodiscard]] auto matrix_norm_inf(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double>;

// ===========================================================================
// Catalogue completions (backlog BL-002). Declarations only: the bodies live in the
// implementation units special_real.cpp (BL-002a), special_families.cpp (BL-002b) and
// special_complex.cpp (BL-002c), so a change to a body recompiles one object, not every
// importer of this interface (Code Policy Rule 72).
//
// Conventions are DLMF's unless stated, and coincide with mpmath / scipy.special, which
// the tests use as the independent reference. Every function is NUMERICAL (IEEE-754
// double); a domain violation, pole, non-finite input, overflow, or an input outside the
// region where the implementation's accuracy has been verified returns an honest
// MathError -- never a NaN, never a value of unknown accuracy.
// ===========================================================================

// ---- DLMF 14: Legendre functions of the second kind -----------------------
// Ferrers Q_l(x) on (-1, 1) and the Legendre function Q_l(x) on (1, inf) (DLMF 14.3.7,
// 14.7.1); x = +-1 is a pole (domain_error). l >= 0.
[[nodiscard]] auto legendre_q(int l, double x) -> Result<double>;
// Ferrers associated Q_l^m(x), -1 < x < 1, 0 <= m, l >= 0 (DLMF 14.3.2 / 14.10.1).
[[nodiscard]] auto assoc_legendre_q(int l, int m, double x) -> Result<double>;

// ---- DLMF 10.47-10.49: modified spherical Bessel, spherical Hankel ----------
// i_n(x) = sqrt(pi/(2x)) I_{n+1/2}(x)  (DLMF 10.47.7, "i_n^(1)"), n >= 0.
[[nodiscard]] auto sph_bessel_i(int n, double x) -> Result<double>;
// k_n(x) = sqrt(pi/(2x)) K_{n+1/2}(x)  (DLMF 10.47.9; scipy spherical_kn), x > 0.
[[nodiscard]] auto sph_bessel_k(int n, double x) -> Result<double>;
// h_n^(1,2)(x) = j_n(x) +- i y_n(x), x > 0.
[[nodiscard]] auto sph_hankel_1(int n, double x) -> Result<std::complex<double>>;
[[nodiscard]] auto sph_hankel_2(int n, double x) -> Result<std::complex<double>>;

// ---- A&S 11 / DLMF 10.22: integrals of Bessel functions ---------------------
// int_0^x J_nu(t) dt, nu > -1, x >= 0.
[[nodiscard]] auto bessel_j_integral(double nu, double x) -> Result<double>;
// int_0^x Y_0(t) dt, int_0^x I_0(t) dt, int_0^x K_0(t) dt (x >= 0; the K_0 and Y_0
// integrands are integrable at 0).
[[nodiscard]] auto bessel_y0_integral(double x) -> Result<double>;
[[nodiscard]] auto bessel_i0_integral(double x) -> Result<double>;
[[nodiscard]] auto bessel_k0_integral(double x) -> Result<double>;
// int_0^x (1 - J_0(t)) / t dt  (A&S 11.1.20 integrand), x >= 0.
[[nodiscard]] auto bessel_j0_complement_integral(double x) -> Result<double>;

// ---- DLMF 11.10: Anger and Weber functions ---------------------------------
// J_nu(x) = (1/pi) int_0^pi cos(nu t - x sin t) dt,  E_nu(x) = (1/pi) int_0^pi sin(nu t - x sin t) dt.
[[nodiscard]] auto anger_j(double nu, double x) -> Result<double>;
[[nodiscard]] auto weber_e(double nu, double x) -> Result<double>;

// ---- DLMF 13.14: Whittaker functions (z > 0) --------------------------------
// M_{kappa,mu}(z) = e^{-z/2} z^{mu+1/2} M(mu-kappa+1/2, 1+2mu, z);
// W_{kappa,mu}(z) = e^{-z/2} z^{mu+1/2} U(mu-kappa+1/2, 1+2mu, z).
// 1 + 2mu a non-positive integer is a pole of M (domain_error).
[[nodiscard]] auto whittaker_m(double kappa, double mu, double z) -> Result<double>;
[[nodiscard]] auto whittaker_w(double kappa, double mu, double z) -> Result<double>;

// ---- DLMF 12: parabolic cylinder V(a, x) and Whittaker's D_nu(x) = U(-nu-1/2, x)
[[nodiscard]] auto parabolic_cylinder_v(double a, double x) -> Result<double>;
[[nodiscard]] auto parabolic_cylinder_d(double nu, double x) -> Result<double>;

// ---- DLMF 25.14: Lerch transcendent Phi(z, s, a) = sum_{n>=0} z^n / (n + a)^s ----
// Defined here for a > 0 and either |z| < 1 (any real s), or z = 1 with s > 1 (Hurwitz
// zeta), or z = -1 with s > 0. Anything else is domain_error.
[[nodiscard]] auto lerch_phi(double z, double s, double a) -> Result<double>;

// ---- DLMF 16.2: generalized hypergeometric pFq(a; b; x) ---------------------
// Convergent cases only: p <= q (entire); p == q + 1 with |x| < 1, or x == 1 when
// sum(b) - sum(a) > 0, or x == -1 when sum(b) - sum(a) > -1; any p when some a_i is a
// non-positive integer (a polynomial). A non-positive-integer b_j that is not cancelled
// by an earlier terminating a_i is a pole (domain_error). Divergent series: domain_error.
[[nodiscard]] auto hypergeom_pfq(std::span<const double> a, std::span<const double> b, double x)
    -> Result<double>;

// ---- DLMF 25.12.14-16: complete Fermi-Dirac and Bose-Einstein integrals ------
// F_j(x) = 1/Gamma(j+1) int_0^inf t^j / (e^{t-x} + 1) dt, j > -1, any finite x.
[[nodiscard]] auto fermi_dirac(double j, double x) -> Result<double>;
// G_j(x) = 1/Gamma(j+1) int_0^inf t^j / (e^{t-x} - 1) dt = Li_{j+1}(e^x),
// j > -1 and x < 0, or x == 0 with j > 0 (then zeta(j + 1)).
[[nodiscard]] auto bose_einstein(double j, double x) -> Result<double>;

// ---- A&S 27.1, 27.4, 27.5: Einstein, Sievert and Abramowitz functions -------
// The four Einstein functions, index 1..4 (A&S 27.1.2-27.1.5), x > 0:
//   1: x^2 e^x / (e^x - 1)^2   2: x / (e^x - 1)   3: ln(1 - e^{-x})   4: (2) - (3).
[[nodiscard]] auto einstein(int index, double x) -> Result<double>;
// Sievert integral int_0^theta exp(-x sec t) dt, 0 <= theta <= pi/2, x >= 0.
[[nodiscard]] auto sievert(double theta, double x) -> Result<double>;
// Abramowitz function f_m(x) = int_0^inf t^m exp(-t^2 - x/t) dt, m >= 0, x >= 0.
[[nodiscard]] auto abramowitz_f(int m, double x) -> Result<double>;

// ---- A&S 16 / DLMF 22.2: the nine Glaisher ratios of sn, cn, dn --------------
// pq(u, m) for the twelve Jacobi functions minus sn, cn, dn (which jacobi_elliptic
// returns). A zero denominator is a pole (domain_error).
enum class JacobiRatio { ns, nc, nd, sc, sd, cd, cs, ds, dc };
[[nodiscard]] auto jacobi_elliptic_ratio(JacobiRatio which, double u, double m) -> Result<double>;

// ---- A&S 26 / DLMF 8.2, 8.17: inverse regularized incomplete gamma / beta and the
// remaining quantile functions. p in (0, 1); p = 0 / 1 return the support endpoint
// when it is finite, else domain_error.
[[nodiscard]] auto gammainc_p_inverse(double a, double p) -> Result<double>;
[[nodiscard]] auto betainc_inverse(double a, double b, double p) -> Result<double>;
[[nodiscard]] auto chi2_quantile(double k, double p) -> Result<double>;
[[nodiscard]] auto student_t_quantile(double nu, double p) -> Result<double>;
[[nodiscard]] auto f_dist_quantile(double d1, double d2, double p) -> Result<double>;

// ---- DLMF 33: Coulomb wave functions -----------------------------------------
// F_L(eta, rho), G_L(eta, rho) and their rho-derivatives, L >= 0 integer, rho > 0.
struct CoulombWave {
    double f;
    double fp;
    double g;
    double gp;
};
[[nodiscard]] auto coulomb_wave(int ell, double eta, double rho) -> Result<CoulombWave>;

// ---- DLMF 23: Weierstrass elliptic functions for real invariants ----------------
// (wp')^2 = 4 wp^3 - g2 wp - g3; the discriminant g2^3 - 27 g3^2 must be non-zero.
// z real; a lattice point (a pole of wp, zeta) is domain_error.
struct WeierstrassInvariants {
    double g2;
    double g3;
};
[[nodiscard]] auto weierstrass_p(double z, WeierstrassInvariants inv) -> Result<double>;
[[nodiscard]] auto weierstrass_p_prime(double z, WeierstrassInvariants inv) -> Result<double>;
[[nodiscard]] auto weierstrass_zeta(double z, WeierstrassInvariants inv) -> Result<double>;
[[nodiscard]] auto weierstrass_sigma(double z, WeierstrassInvariants inv) -> Result<double>;

// ---- DLMF 28: Mathieu functions (x in radians; DLMF normalization, = scipy's) ---
// Characteristic values a_n(q) (n >= 0) and b_n(q) (n >= 1).
[[nodiscard]] auto mathieu_a(int n, double q) -> Result<double>;
[[nodiscard]] auto mathieu_b(int n, double q) -> Result<double>;
// ce_n(x, q), se_n(x, q): int_0^{2pi} ce_n^2 = pi, ce_n(0, q) > 0, se_n'(0, q) > 0.
[[nodiscard]] auto mathieu_ce(int n, double q, double x) -> Result<double>;
[[nodiscard]] auto mathieu_se(int n, double q, double x) -> Result<double>;
// Radial (modified) functions of the first kind Mc_n^(1)(x, q), Ms_n^(1)(x, q), q > 0.
[[nodiscard]] auto mathieu_mc1(int n, double q, double x) -> Result<double>;
[[nodiscard]] auto mathieu_ms1(int n, double q, double x) -> Result<double>;

// ---- DLMF 30: spheroidal wave functions (Flammer normalization, = scipy's) ------
// 0 <= m <= n <= 300 and c <= 316, else not_implemented. Doubles are used for c <= 20, m <= 10 and n - m <= 20 where they keep
// their digits, and nimblecas.spheroidal_functions with 512 bits for the rest.
struct SpheroidalIndex {
    int m;
    int n;
};
[[nodiscard]] auto prolate_cv(SpheroidalIndex idx, double c) -> Result<double>;
[[nodiscard]] auto oblate_cv(SpheroidalIndex idx, double c) -> Result<double>;
// Angular functions S_mn^(1)(c, eta), -1 < eta < 1.
[[nodiscard]] auto prolate_angular(SpheroidalIndex idx, double c, double eta) -> Result<double>;
[[nodiscard]] auto oblate_angular(SpheroidalIndex idx, double c, double eta) -> Result<double>;
// Radial functions R_mn^(1), R_mn^(2): prolate xi > 1, oblate xi >= 0.
[[nodiscard]] auto prolate_radial1(SpheroidalIndex idx, double c, double xi) -> Result<double>;
[[nodiscard]] auto prolate_radial2(SpheroidalIndex idx, double c, double xi) -> Result<double>;
[[nodiscard]] auto oblate_radial1(SpheroidalIndex idx, double c, double xi) -> Result<double>;
[[nodiscard]] auto oblate_radial2(SpheroidalIndex idx, double c, double xi) -> Result<double>;

// ---- Complex arguments (DLMF principal branches) --------------------------------
// Gamma, the principal branch of log Gamma (continuous off the negative real axis, as in
// DLMF 5.4 / mpmath.loggamma), digamma. Non-positive integers are poles.
[[nodiscard]] auto complex_gamma(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_log_gamma(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_digamma(std::complex<double> z) -> Result<std::complex<double>>;
// Riemann zeta on C \ {1}; polylogarithm Li_s(z) for integer s (principal branch, cut
// [1, inf) for s >= 1).
[[nodiscard]] auto complex_zeta(std::complex<double> s) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_polylog(int s, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_erf(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_erfc(std::complex<double> z) -> Result<std::complex<double>>;
// Bessel and Hankel functions of real order nu and complex argument z (principal
// branches, cut along the negative real axis).
[[nodiscard]] auto complex_bessel_j(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_bessel_y(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_bessel_i(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_bessel_k(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_hankel_1(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_hankel_2(double nu, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_airy_ai(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_airy_bi(std::complex<double> z) -> Result<std::complex<double>>;
// Confluent 1F1(a; b; z) (entire in z) and Gauss 2F1(a, b; c; z) on |z| < 1 and wherever
// a DLMF 15.8 transformation maps z into the unit disc (principal branch, cut [1, inf)).
[[nodiscard]] auto complex_hypergeom_1f1(double a, double b, std::complex<double> z)
    -> Result<std::complex<double>>;
[[nodiscard]] auto complex_hypergeom_2f1(double a, double b, double c, std::complex<double> z)
    -> Result<std::complex<double>>;
// Principal branches of the reciprocal inverse functions (DLMF 4.23.7-4.23.9,
// 4.37.7-4.37.9): acot(z) = atan(1/z), asec(z) = acos(1/z), acsc(z) = asin(1/z),
// acoth(z) = atanh(1/z), asech(z) = acosh(1/z), acsch(z) = asinh(1/z); z = 0 is a
// singularity (domain_error) except where the limit is finite and DLMF defines it
// (acot(0) = pi/2).
[[nodiscard]] auto complex_acot(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_asec(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_acsc(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_acoth(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_asech(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_acsch(std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
