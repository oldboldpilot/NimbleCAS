// Spheroidal wave functions in the normalization of DLMF 30, for the equation
//   ((1 - z^2) w')' + (lambda + gamma^2 (1 - z^2) - m^2 / (1 - z^2)) w = 0
// with integers 0 <= m <= n. gamma^2 > 0 is the prolate and gamma^2 < 0 the oblate case; complex gamma^2 occur for waves in
// absorbing media. nimblecas.special
// has a faster path for those in the normalization of Flammer.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented for
// n > 300, |gamma^2| > 1e5 and |gamma z| > 1e5, and where 512 bits do not reach: the functions span e^(2 |gamma|),
// so that this happens from |gamma| near 100 on for some arguments.
//
// Errors: domain_error for an argument that is not finite, unless 0 <= m <= n, and outside of the domains below;
// overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.spheroidal_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// The eigenvalue lambda_n^m(gamma^2), with lambda_n^m(0) = n (n + 1).
[[nodiscard]] auto spheroidal_lambda(int n, int m, double gamma2) -> Result<double>;

// Ps_n^m(x, gamma^2) for -1 <= x <= 1 and Qs_n^m(x, gamma^2) for -1 < x < 1, which are the Ferrers functions
// P_n^m(x) and Q_n^m(x) at gamma = 0.
[[nodiscard]] auto spheroidal_ps(int n, int m, double gamma2, double x) -> Result<double>;
[[nodiscard]] auto spheroidal_qs(int n, int m, double gamma2, double x) -> Result<double>;

// For complex gamma^2. The eigenvalues are the branches of one function: lambda_n^m is continued from gamma = 0 along the straight
// line to gamma^2, so that its cuts run outwards from the branch points, where two eigenvalues are equal. On a cut the value is that
// of the points with a smaller |arg gamma^2|. The functions follow their eigenvalue from the Ferrers functions at gamma = 0 on, with
// the norm 30.4.6 without conjugates. not_implemented within about 1e-7 |gamma^2| of a branch point, where they have no norm.
[[nodiscard]] auto complex_spheroidal_lambda(int n, int m, std::complex<double> gamma2) -> Result<std::complex<double>>;
[[nodiscard]] auto spheroidal_ps_of_complex_gamma(int n, int m, std::complex<double> gamma2, double x) -> Result<std::complex<double>>;
[[nodiscard]] auto spheroidal_qs_of_complex_gamma(int n, int m, std::complex<double> gamma2, double x) -> Result<std::complex<double>>;

// The functions of 30.6 for complex z off the cut (-inf, 1], which are P_n^m(z) and Q_n^m(z) at gamma = 0. domain_error for real
// z <= 1. Qs falls and Ps grows with |z|, so that Qs is not_implemented for large n and |z|.
[[nodiscard]] auto complex_spheroidal_ps(int n, int m, std::complex<double> gamma2, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_spheroidal_qs(int n, int m, std::complex<double> gamma2, std::complex<double> z) -> Result<std::complex<double>>;

// The radial functions S_n^(m(kind))(z, gamma) of 30.11, kind = 1 to 4, for gamma not 0, and
// z not in [-1, 1], where the factor (1 - 1 / z^2)^(m/2) has its cut. For large z they behave as the spherical Bessel
// functions j_n, y_n, h_n^(1), h_n^(2) of gamma z. The oblate functions of a real variable x have z = i x and
// gamma = -i c.
[[nodiscard]] auto spheroidal_radial(int kind, int n, int m, std::complex<double> gamma, std::complex<double> z) -> Result<std::complex<double>>;

// The functions in the normalization of C. Flammer (1957), for the parameter c >= 0 and gamma^2 = c^2 (prolate) or -c^2 (oblate).
// nimblecas.special has them with a fast path for c <= 20, n - m <= 20 and m <= 10, and takes these for the rest.
enum class Spheroid : std::uint8_t { prolate, oblate };
// The characteristic value lambda_n^m(gamma^2) + gamma^2.
[[nodiscard]] auto flammer_lambda(Spheroid kind, int n, int m, double c) -> Result<double>;
// S_mn^(1)(c, eta) for -1 < eta < 1. At 0 it has the value, or for odd n - m the derivative, of (-1)^m P_n^m(0). It is computed
// from there outwards, so that nothing cancels where S(0) is exponentially small against S(1).
[[nodiscard]] auto flammer_angular(Spheroid kind, int n, int m, double c, double eta) -> Result<double>;
// R_mn^(k)(c, xi), k = 1 or 2, for c > 0: prolate xi > 1, oblate xi >= 0.
[[nodiscard]] auto flammer_radial(Spheroid kind, int k, int n, int m, double c, double xi) -> Result<double>;

}  // namespace nimblecas
