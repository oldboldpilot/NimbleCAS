// Functions of a real symmetric m x m matrix T (DLMF 35): the multivariate gamma and beta functions, zonal
// polynomials, the hypergeometric functions pFq(a; b; T), and the functions of Bessel, Laguerre, Jacobi and Tricomi.
// They depend on the eigenvalues t_1, .., t_m of T only, which are the argument here, in any order.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too, except for
// matrix_bessel_b and matrix_tricomi_psi with m = 2, which have a relative error up to 1e-12 from an integral over
// the positive definite matrices. not_implemented when the sum over partitions needs more than a million pairs of
// partitions or, for m = 2, a degree above 900 (500 for p = q + 1), and for those two functions with m > 2. 1F1 was found to
// reach max |t_j| = 200 for m = 2, 9 for m = 3, 2 for m = 4 and 1 for m = 5, and 2F1 0.9, 0.6 and 0.4 for m = 2, 3 and 4.
// The largest take a few seconds. 0F0 and 1F0 have closed forms without a limit.
//
// Errors: domain_error for an argument that is not finite, for an empty list of eigenvalues, and in the cases below; overflow above the
// range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.matrix_argument_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// Gamma_m(a) (35.3.4), its form with m parameters s_1, .., s_m (35.3.5), and B_m(a, b) (35.3.7).
// domain_error at the poles and for m < 1; not_implemented for m > 1000.
[[nodiscard]] auto multivariate_gamma(int m, std::complex<double> a) -> Result<std::complex<double>>;
[[nodiscard]] auto multivariate_gamma(std::span<const std::complex<double>> s) -> Result<std::complex<double>>;
[[nodiscard]] auto multivariate_beta(int m, std::complex<double> a, std::complex<double> b) -> Result<std::complex<double>>;

// [a]_kappa = prod_j (a - (j - 1) / 2)_(k_j) (35.4.1). domain_error unless k_1 >= k_2 >= .. >= 0.
[[nodiscard]] auto partitional_shifted_factorial(std::complex<double> a, std::span<const int> kappa) -> Result<std::complex<double>>;
// Z_kappa(T) with sum_(|kappa| = k) Z_kappa(T) = (tr T)^k (35.4.6); 0 when kappa has more than m parts.
// domain_error unless k_1 >= k_2 >= .. >= 0; not_implemented for |kappa| > 400, and before for many parts.
[[nodiscard]] auto zonal_polynomial(std::span<const int> kappa, std::span<const double> eigenvalues) -> Result<double>;

// pFq(a; b; T) (35.8.1). domain_error for p > q + 1, for p = q + 1 unless all |t_j| < 1 (for 2F1 it is enough that
// all t_j < 1), and when
// b_i - (j - 1) / 2 is 0, -1, .. for some j <= m.
[[nodiscard]] auto matrix_hypergeometric(std::span<const double> a, std::span<const double> b, std::span<const double> eigenvalues) -> Result<double>;

// A_nu(T) (35.5.2). domain_error where the series has poles: nu + (m + 1 - j) / 2 + 1/2 = 0, -1, .. for some j <= m.
[[nodiscard]] auto matrix_bessel_a(double nu, std::span<const double> eigenvalues) -> Result<double>;
// B_nu(T) (35.5.3) for T > 0.
[[nodiscard]] auto matrix_bessel_b(double nu, std::span<const double> eigenvalues) -> Result<double>;
// Psi(a; b; T) (35.6.2) for T > 0 and a > (m - 1) / 2.
[[nodiscard]] auto matrix_tricomi_psi(double a, double b, std::span<const double> eigenvalues) -> Result<double>;
// L_nu^(gamma)(T) (35.6.3), and P_nu^(gamma,delta)(T) (35.7.2) for t_j < 1. domain_error at the poles of the factor in
// front.
[[nodiscard]] auto matrix_laguerre(double nu, double gamma, std::span<const double> eigenvalues) -> Result<double>;
[[nodiscard]] auto matrix_jacobi(double nu, double gamma, double delta, std::span<const double> eigenvalues) -> Result<double>;

}  // namespace nimblecas
