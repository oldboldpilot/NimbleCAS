# `nimblecas.matrix_argument_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/matrix_argument_functions/matrix_argument_functions.cppm`

Functions of a real symmetric m x m matrix T, DLMF chapter 35. They depend only on the eigenvalues t_1, ..., t_m of T, which are the arguments here, in any order. The module has the multivariate gamma and beta functions, zonal polynomials, the hypergeometric function pFq(a; b; T), and the functions of Bessel, Laguerre, Jacobi and Tricomi of a matrix argument. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `multivariate_gamma` | `auto multivariate_gamma(int m, std::complex<double> a) -> Result<std::complex<double>>` | Gamma_m(a), DLMF 35.3.4 |
| `multivariate_gamma` | `auto multivariate_gamma(std::span<const std::complex<double>> s) -> Result<std::complex<double>>` | Gamma_m with m parameters s_1, ..., s_m, DLMF 35.3.5 |
| `multivariate_beta` | `auto multivariate_beta(int m, std::complex<double> a, std::complex<double> b) -> Result<std::complex<double>>` | B_m(a, b), DLMF 35.3.7 |
| `partitional_shifted_factorial` | `auto partitional_shifted_factorial(std::complex<double> a, std::span<const int> kappa) -> Result<std::complex<double>>` | [a]_kappa = prod_j (a - (j - 1) / 2)_(k_j), DLMF 35.4.1 |
| `zonal_polynomial` | `auto zonal_polynomial(std::span<const int> kappa, std::span<const double> eigenvalues) -> Result<double>` | Z_kappa(T), DLMF 35.4.6. The sum of Z_kappa over partitions of size k is (tr T)^k. The value is 0 when kappa has more than m parts. |
| `matrix_hypergeometric` | `auto matrix_hypergeometric(std::span<const double> a, std::span<const double> b, std::span<const double> eigenvalues) -> Result<double>` | pFq(a; b; T), DLMF 35.8.1 |
| `matrix_bessel_a` | `auto matrix_bessel_a(double nu, std::span<const double> eigenvalues) -> Result<double>` | A_nu(T), DLMF 35.5.2 |
| `matrix_bessel_b` | `auto matrix_bessel_b(double nu, std::span<const double> eigenvalues) -> Result<double>` | B_nu(T), DLMF 35.5.3, for T > 0 |
| `matrix_tricomi_psi` | `auto matrix_tricomi_psi(double a, double b, std::span<const double> eigenvalues) -> Result<double>` | Psi(a; b; T), DLMF 35.6.2, for T > 0 and a > (m - 1) / 2 |
| `matrix_laguerre` | `auto matrix_laguerre(double nu, double gamma, std::span<const double> eigenvalues) -> Result<double>` | L_nu^(gamma)(T), DLMF 35.6.3 |
| `matrix_jacobi` | `auto matrix_jacobi(double nu, double gamma, double delta, std::span<const double> eigenvalues) -> Result<double>` | P_nu^(gamma, delta)(T), DLMF 35.7.2, for t_j < 1 |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result. This holds near the zeros too. There is one exception. For `matrix_bessel_b` and `matrix_tricomi_psi` with m = 2, the relative error can reach 1e-12. Those two functions are computed from an integral over positive definite matrices.

The module returns `not_implemented` in these cases:

- the sum over partitions needs more than a million pairs of partitions;
- m = 2 and the degree is above 900, or above 500 for p = q + 1;
- `matrix_bessel_b` or `matrix_tricomi_psi` with m > 2;
- `zonal_polynomial` with |kappa| > 400, and before that for many parts.

For 1F1 it was found to reach max |t_j| = 200 for m = 2, 9 for m = 3, 2 for m = 4 and 1 for m = 5. For 2F1 it reaches 0.9, 0.6 and 0.4 for m = 2, 3 and 4. The largest of these take a few seconds. The functions 0F0 and 1F0 have closed forms and no limit.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; there is no eigenvalue; `multivariate_gamma` is at a pole or m < 1; `multivariate_beta` is at a pole; `partitional_shifted_factorial` or `zonal_polynomial` has a kappa without k_1 >= k_2 >= ... >= 0; `matrix_hypergeometric` has p > q + 1, or p = q + 1 unless all abs(t_j) < 1 (for 2F1, all t_j < 1), or some b_i - (j - 1) / 2 is 0, -1, ...; `matrix_bessel_a` has a pole of its series, where nu + (m + 1 - j) / 2 + 1/2 = 0, -1, ... for some j; `matrix_bessel_b` has an eigenvalue that is not positive; `matrix_tricomi_psi` has an eigenvalue that is not positive, or a <= (m - 1) / 2; `matrix_laguerre` and `matrix_jacobi` are at a pole of the factor in front |
| `not_implemented` | m > 1000 for `multivariate_gamma`; kappa too large for `zonal_polynomial`; the partition sum is too large; m = 2 and degree above 900 (500 for p = q + 1); m > 2 for `matrix_bessel_b` and `matrix_tricomi_psi` |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/matrix_argument_functions_tests.cpp`: `multivariate_gamma(1, {0.5, 0.0})` is 1.772453850905516027. The test checks it to a relative error of 1e-15.

```cpp
import nimblecas.core;
import nimblecas.matrix_argument_functions;

auto g = nimblecas::multivariate_gamma(1, {0.5, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/matrix_argument_functions_tests.cpp` checks the functions against reference values. These come from determinants and Pfaffians of integrals, from series of zonal polynomials computed by another recurrence, and from integrals over eigenvalues. The zonal polynomials of degree 1 to 3 are checked against the formulas of Muirhead, 7.2.4. The file checks Z_(4,2,1) at the identity. It checks the shifted factorial [a]_kappa and the special values of pFq. These are 0F0, 1F0, the cases where equal parameters cancel, and the scalar case m = 1. It checks the values of B and Psi, and the values at T = 0 of L and P. The refusals are checked too.

`tests/fuzz/matrix_argument_functions_fuzz.cpp` checks identities of DLMF 35. For the gamma and beta functions, it checks the relation that lowers m by one, the value for equal parameters, the symmetry of B, and 35.3.7. For the zonal polynomials it checks that their sum over partitions of k is (tr T)^k. For m = 1 it checks the closed form. For pFq it checks Kummer's transformation 35.6.7, the value of 0F0, Euler's transformation 35.7.6, and symmetry under reversing the eigenvalues. It checks the functions L, P and A against pFq, and the Bessel function B against the case of negative order. It also checks the Tricomi function under Kummer's transformation. The harness also calls each function on arbitrary arguments.
