// Lame functions (DLMF 29): the eigenvalues a_nu^m(k^2) and b_nu^m(k^2) of w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0,
// the simply periodic solutions Ec and Es, and the eight kinds of Lame polynomials, for real nu, 0 < k^2 < 1
// and real or complex z.
//
// Accuracy: within 4 units of the last place of the result, near the zeros too. not_implemented for |nu| > 300 or
// m > 300, and when the Fourier series needs more than 1024 terms, which happens for 1 - k^2 below about 0.002.
//
// Errors: domain_error for an argument that is not finite, k^2 outside of (0, 1), m < 0 (m < 1 for b and Es),
// and for a polynomial unless 0 <= m <= n.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.lame_functions;

import std;
import nimblecas.core;
import nimblecas.lame_equation;

export namespace nimblecas {

[[nodiscard]] auto lame_a(double nu, int m, double k2) -> Result<double>;
[[nodiscard]] auto lame_b(double nu, int m, double k2) -> Result<double>;
// With int_0^K dn(x) w^2 dx = pi/4, Ec(K) > 0 and Es'(K) < 0 (29.3(iv)).
[[nodiscard]] auto lame_ec(double nu, int m, double k2, double z) -> Result<double>;
[[nodiscard]] auto lame_es(double nu, int m, double k2, double z) -> Result<double>;

// The polynomials in sn, cn and dn of 29.12: uE_(2n), sE_(2n+1), cE_(2n+1), dE_(2n+1), scE_(2n+2), sdE_(2n+2),
// cdE_(2n+2) and scdE_(2n+3), each for m = 0, .., n.
enum class LamePolynomial { u, s, c, d, sc, sd, cd, scd };
[[nodiscard]] auto lame_polynomial(LamePolynomial kind, int n, int m, double k2, double z) -> Result<double>;
// The h of the polynomial in Lame's equation.
[[nodiscard]] auto lame_polynomial_eigenvalue(LamePolynomial kind, int n, int m, double k2) -> Result<double>;

// The same functions of complex z, continued from the point Re z of the real axis along the vertical line. Lame's equation
// has singular points at 2 p K + (2 q + 1) i K', and the functions have cuts from 2 p K +- i K' away from the axis (only
// poles for a polynomial). domain_error on a cut that is hit exactly, at Re z = 0; not_implemented when z is too close to a
// singular point, or |Im z| is so large that the way needs more than 40 steps.
[[nodiscard]] auto complex_lame_ec(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_lame_es(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_lame_polynomial(LamePolynomial kind, int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;

// The equation of a polynomial in 512 bits, and the polynomial and its derivative at z = 0, for other modules.
struct WideLamePolynomial {
    LameEquation equation;
    LameJet at_zero;
};
[[nodiscard]] auto wide_lame_polynomial(LamePolynomial kind, int n, int m, double k2) -> Result<WideLamePolynomial>;

}  // namespace nimblecas
