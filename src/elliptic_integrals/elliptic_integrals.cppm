// The elliptic integrals of DLMF chapter 19 that nimblecas.special does not have: complex arguments,
// Carlson's R_G and R_{-a}, the Legendre integral D, the integrals of Bulirsch, and the inverses of the functions
// of Jacobi.
// @author Olumuyiwa Oluwasanmi
//
// m is the parameter k^2, as in nimblecas.special. Values are computed with 512 bits by Carlson's
// duplication and then rounded, so a result has a relative error of a few units of 2^-53 in each
// part, except for carlson_r. domain_error: an argument that is not finite, or outside the domain
// stated. overflow: the value is above the range of double. not_implemented: an argument where the
// algorithm is not proved to give the principal value, or where too many digits cancel.

export module nimblecas.elliptic_integrals;

import std;
import nimblecas.core;
import nimblecas.widefloat;

export namespace nimblecas {

// --- Symmetric integrals (DLMF 19.16) ----------------------------------------
// Complex arguments lie in the plane cut along (-inf, 0); at most one of x, y, z may be 0.

[[nodiscard]] auto complex_carlson_rf(std::complex<double> x, std::complex<double> y, std::complex<double> z)
    -> Result<std::complex<double>>;
// y != 0. A real y < 0 with a real x >= 0 gives the Cauchy principal value (19.2.20).
[[nodiscard]] auto complex_carlson_rc(std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>;
// z != 0.
[[nodiscard]] auto complex_carlson_rd(std::complex<double> x, std::complex<double> y, std::complex<double> z)
    -> Result<std::complex<double>>;
// p != 0. A real p < 0 gives the Cauchy principal value (19.20.14).
[[nodiscard]] auto complex_carlson_rj(std::complex<double> x, std::complex<double> y, std::complex<double> z,
                                      std::complex<double> p) -> Result<std::complex<double>>;
// Any number of zeros.
[[nodiscard]] auto complex_carlson_rg(std::complex<double> x, std::complex<double> y, std::complex<double> z)
    -> Result<std::complex<double>>;
// x, y, z >= 0.
[[nodiscard]] auto carlson_rg(double x, double y, double z) -> Result<double>;

// R_{-a}(b_1 .. b_n; z_1 .. z_n) of 19.16.9, for z_j > 0 and 0 < a < b_1 + .. + b_n; a b_j may be
// negative. Relative error below 1e-13. domain_error also when the lists differ in length or are
// empty; not_implemented when a or a' = sum(b) - a is below 0.01, the |b_j| add up to more than 200, or a z_j
// is outside 1e-100 .. 1e100.
[[nodiscard]] auto carlson_r(double a, std::span<const double> b, std::span<const double> z) -> Result<double>;

// --- Legendre's integrals (DLMF 19.2) ----------------------------------------

// D(m) = (K(m) - E(m)) / m, for m < 1.
[[nodiscard]] auto elliptic_d(double m) -> Result<double>;
// D(phi | m) = (F - E) / m, for any phi when m < 1, and otherwise for |phi| < pi/2, m sin^2 phi < 1.
[[nodiscard]] auto elliptic_d_inc(double phi, double m) -> Result<double>;

// Principal values: the cuts are m in [1, inf), whose values are those from below (Im m -> 0-).
// domain_error at m = 1 (K, D, Pi) and n = 1. A real n > 1 gives the Cauchy principal value of Pi.
// D(m) = (K(m) - E(m)) / m.
[[nodiscard]] auto complex_elliptic_k(std::complex<double> m) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_elliptic_e(std::complex<double> m) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_elliptic_d(std::complex<double> m) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_elliptic_pi(std::complex<double> n, std::complex<double> m) -> Result<std::complex<double>>;
// For |Re phi| <= pi/2 the integrals along the segment from 0 to phi, wherever that does not meet a
// branch point; elsewhere F(phi + k pi) = F(phi) + 2 k K, and the same for E, D and Pi. not_implemented
// when 1 - m sin^2 phi is negative or 0, |phi| > 1e6 or |Im phi| > 300.
[[nodiscard]] auto complex_elliptic_f(std::complex<double> phi, std::complex<double> m) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_elliptic_e_inc(std::complex<double> phi, std::complex<double> m) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_elliptic_d_inc(std::complex<double> phi, std::complex<double> m) -> Result<std::complex<double>>;
// Pi(phi, n | m) by 19.25.14 with the principal R_J, so that the poles 1 = n sin^2 phi begin cuts where n sin^2 phi > 1.
// There real arguments give the Cauchy principal value, and others are not_implemented. domain_error at a pole.
[[nodiscard]] auto complex_elliptic_pi_inc(std::complex<double> phi, std::complex<double> n, std::complex<double> m) -> Result<std::complex<double>>;

// --- Bulirsch's integrals (DLMF 19.2(iii)) -------------------------------------
// All arguments are real, and kc != 0.

// Integral over 0 .. pi/2 of (a cos^2 + b sin^2) / ((cos^2 + p sin^2) sqrt(cos^2 + kc^2 sin^2)).
// p != 0; the Cauchy principal value for p < 0.
[[nodiscard]] auto bulirsch_cel(double kc, double p, double a, double b) -> Result<double>;
// From 0 to arctan x: of 1 / sqrt(cos^2 + kc^2 sin^2) ..
[[nodiscard]] auto bulirsch_el1(double x, double kc) -> Result<double>;
// .. of (a + b tan^2) / sqrt((1 + tan^2) (1 + kc^2 tan^2)) ..
[[nodiscard]] auto bulirsch_el2(double x, double kc, double a, double b) -> Result<double>;
// .. and of 1 / ((cos^2 + p sin^2) sqrt(cos^2 + kc^2 sin^2)). domain_error at 1 + p x^2 = 0; the
// Cauchy principal value when 1 + p x^2 < 0.
[[nodiscard]] auto bulirsch_el3(double x, double kc, double p) -> Result<double>;

// --- Inverse functions of Jacobi (DLMF 22.15) ------------------------------------

enum class JacobiInverse { sn, cn, dn, ns, nc, nd, sc, sd, cd, cs, ds, dc };

// The u with pq(u, k) = x for m = k^2, for the real x and m for which it is real. For 0 <= m <= 1 it has the range of
// 22.15: arccn, arccd, arcnc, arcdc and arccs in [0, 2K], arcdn and arcnd in [0, K], and the others in [-K, K].
// domain_error when there is no such u, when it is infinite, and where pq is 1 for every u (dn, nd at m = 0; cd, dc at m = 1).
[[nodiscard]] auto inverse_jacobi(JacobiInverse which, double x, double m) -> Result<double>;
// The continuation from the real case by 19.25.32 to 19.25.34 with the principal R_F for Re x >= 0, and for Re x < 0 by the
// symmetry of pq: -u, 2K - u, or u + 2iK' for dn and nd. not_implemented where an argument of R_F is on its cut.
[[nodiscard]] auto complex_inverse_jacobi(JacobiInverse which, std::complex<double> x, std::complex<double> m) -> Result<std::complex<double>>;

}  // namespace nimblecas

namespace nimblecas {
// R_F for arguments that are not on the cut, at most one of them 0, to about 110 bits.
auto wide_carlson_rf(const WideComplex& x, const WideComplex& y, const WideComplex& z) -> WideComplex;
}  // namespace nimblecas
