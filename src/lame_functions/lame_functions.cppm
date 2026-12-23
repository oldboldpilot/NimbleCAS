// Lame functions (DLMF 29): the eigenvalues a_nu^m(k^2) and b_nu^m(k^2) of w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0,
// the simply periodic solutions Ec and Es, and the eight kinds of Lame polynomials, for real nu, 0 < k^2 < 1
// and real z.
//
// Accuracy: within 4 units of the last place of the result, near the zeros too. not_implemented for |nu| > 300 or
// m > 300, and when the Fourier series needs more than 1024 terms, which happens for 1 - k^2 below about 0.002.
// Complex z is not covered.
//
// Errors: domain_error for an argument that is not finite, k^2 outside of (0, 1), m < 0 (m < 1 for b and Es),
// and for a polynomial unless 0 <= m <= n.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.lame_functions;

import std;
import nimblecas.core;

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

}  // namespace nimblecas
