// The other solutions of Lame's equation w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0 of DLMF 29.17: the second solution beside a
// Lame polynomial, the algebraic Lame functions for nu = n + 1/2, and the Lame-Wangerin functions.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented where 512 bits do
// not reach, for n, m or |nu| above 300, for 1 - k^2 below about 0.002, and when the way to z needs too many steps.
//
// Errors: domain_error for an argument that is not finite, k^2 outside of (0, 1), and the ranges at the functions; overflow above the
// range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.lame_other_solutions;

import std;
import nimblecas.core;
import nimblecas.lame_functions;

export namespace nimblecas {

// F(z) = E(z) int_(i K')^z du / E(u)^2 for the Lame polynomial E (29.17.1), with 0 <= m <= n. It solves the equation of E, with
// E F' - E' F = 1, and is meromorphic; it is the solution that is 0 at i K'. For real z it is complex.
[[nodiscard]] auto lame_polynomial_second(LamePolynomial kind, int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;

// For nu = n + 1/2, n >= 0, there are n + 1 numbers h for which all solutions are algebraic functions of sn, cn and dn, with the
// period 8 K. The eigenvalue with the number m, 0 <= m <= n, from below.
[[nodiscard]] auto lame_algebraic_eigenvalue(int n, int m, double k2) -> Result<double>;
// The solution that is even in z - K, with the value 1 at K, and the odd one, with the derivative -1 at K. For complex z continued from
// Re z along the vertical line: the poles 2 p K +- i K' of sn^2 are branch points, with cuts from there away from the real axis.
// domain_error on a cut that is hit exactly, at Re z = 0.
[[nodiscard]] auto lame_algebraic_ec(int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto lame_algebraic_es(int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>;

// The Lame-Wangerin functions: solutions for which (sn z)^(1/2) w(z) is bounded on the line from i K' to 2 K + i K', for real
// nu >= -1/2. They exist for the eigenvalues h_0 < h_1 < .., with h_m = (nu + m + 1)^2 at k = 0. The function is
// W(x) = w(i K' + x) for 0 <= x <= 2 K, a real solution of W'' + (h - nu(nu+1) / sn^2(x, k)) W = 0, with W(x) x^(-nu-1) -> 1 for
// x -> 0. It has m zeros between 0 and 2 K, and W(2 K - x) = (-1)^m W(x). domain_error for other nu and x, and for m < 0.
[[nodiscard]] auto lame_wangerin_eigenvalue(double nu, int m, double k2) -> Result<double>;
[[nodiscard]] auto lame_wangerin(double nu, int m, double k2, double x) -> Result<double>;

}  // namespace nimblecas
