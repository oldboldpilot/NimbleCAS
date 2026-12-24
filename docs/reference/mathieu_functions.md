# `nimblecas.mathieu_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mathieu_functions/mathieu_functions.cppm`

Mathieu functions of real order and real parameter q, for a complex argument (DLMF 28.12), the second solutions fe_n and ge_n (28.5), the modified functions (28.20) and their joining factors (28.22). The functions ce, se and the radial functions also take integer orders, since the other functions need them. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `mathieu_lambda` | `auto mathieu_lambda(double nu, double q) -> Result<double>` | the eigenvalue lambda_nu(q) (28.12.1); a_n for nu = n = 0, 1, .., and b_n for nu = -n = -1, -2, .. |
| `mathieu_me` | `auto mathieu_me(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | me_nu(z, q), normalized by 28.12.5; for an integer, me_n = sqrt(2) ce_n and me_-n = -sqrt(2) i se_n (28.12.11) |
| `mathieu_ce_of_order` | `auto mathieu_ce_of_order(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | ce_nu (28.12.12); for an integer n this is ce_n, which is not the limit |
| `mathieu_se_of_order` | `auto mathieu_se_of_order(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | se_nu (28.12.13); for an integer n this is se_n, which is not the limit |
| `mathieu_fe` | `auto mathieu_fe(int n, double q, std::complex<double> z) -> Result<std::complex<double>>` | fe_n = C_n (z ce_n + f_n), normalized by 28.5.5 |
| `mathieu_ge` | `auto mathieu_ge(int n, double q, std::complex<double> z) -> Result<std::complex<double>>` | ge_n = S_n (z se_n + g_n), normalized by 28.5.5 |
| `mathieu_modified_ce` | `auto mathieu_modified_ce(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | Ce_nu(z) = ce_nu(iz) (28.20.3) |
| `mathieu_modified_se` | `auto mathieu_modified_se(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | Se_nu(z) = -i se_nu(iz) (28.20.4) |
| `mathieu_modified_me` | `auto mathieu_modified_me(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>` | Me_nu(z) = me_nu(-iz) (28.20.5) |
| `mathieu_modified_fe` | `auto mathieu_modified_fe(int n, double q, std::complex<double> z) -> Result<std::complex<double>>` | Fe_n(z) = -i fe_n(iz) (28.20.6) |
| `mathieu_modified_ge` | `auto mathieu_modified_ge(int n, double q, std::complex<double> z) -> Result<std::complex<double>>` | Ge_n(z) = ge_n(iz) (28.20.7) |
| `mathieu_m` | `auto mathieu_m(int kind, double nu, double h, std::complex<double> z) -> Result<std::complex<double>>` | the radial function M_nu^(j) for q = h^2 (28.20.9 to 28.20.12), of kind j = 1 to 4 |
| `mathieu_mc` | `auto mathieu_mc(int kind, int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Mc_n^(j) = M_n^(j) |
| `mathieu_ms` | `auto mathieu_ms(int kind, int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Ms_n^(j) = (-1)^n M_-n^(j) |
| `mathieu_ie` | `auto mathieu_ie(int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Ie_n for q = -h^2, as I of 2 h cosh z (28.20.17 to 28.20.20) |
| `mathieu_io` | `auto mathieu_io(int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Io_n for q = -h^2, as I of 2 h cosh z (28.20.17 to 28.20.20) |
| `mathieu_ke` | `auto mathieu_ke(int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Ke_n for q = -h^2, as K of 2 h cosh z (28.20.17 to 28.20.20) |
| `mathieu_ko` | `auto mathieu_ko(int n, double h, std::complex<double> z) -> Result<std::complex<double>>` | Ko_n for q = -h^2, as K of 2 h cosh z (28.20.17 to 28.20.20) |
| `mathieu_joining_ge` | `auto mathieu_joining_ge(int n, double h) -> Result<double>` | the joining factor g_(e,n) (28.22.5 to 28.22.10) |
| `mathieu_joining_go` | `auto mathieu_joining_go(int n, double h) -> Result<double>` | the joining factor g_(o,n) (28.22.5 to 28.22.10) |
| `mathieu_joining_fe` | `auto mathieu_joining_fe(int n, double h) -> Result<double>` | the joining factor f_(e,n) (28.22.5 to 28.22.10) |
| `mathieu_joining_fo` | `auto mathieu_joining_fo(int n, double h) -> Result<double>` | the joining factor f_(o,n) (28.22.5 to 28.22.10) |
| `complex_mathieu_lambda` | `auto complex_mathieu_lambda(double nu, std::complex<double> q) -> Result<std::complex<double>>` | the eigenvalue lambda_nu(q) for complex q |
| `complex_mathieu_me` | `auto complex_mathieu_me(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>` | me_nu(z, q) for complex q |
| `complex_mathieu_ce` | `auto complex_mathieu_ce(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>` | ce_nu(z, q) for complex q |
| `complex_mathieu_se` | `auto complex_mathieu_se(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>` | se_nu(z, q) for complex q |
| `complex_mathieu_fe` | `auto complex_mathieu_fe(int n, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>` | fe_n for complex q |
| `complex_mathieu_ge` | `auto complex_mathieu_ge(int n, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>` | ge_n for complex q |
| `complex_mathieu_m` | `auto complex_mathieu_m(int kind, double nu, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>` | M_nu^(j) for complex h with Re h > 0 |
| `complex_mathieu_mc` | `auto complex_mathieu_mc(int kind, int n, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>` | Mc_n^(j) for complex h with Re h > 0 |
| `complex_mathieu_ms` | `auto complex_mathieu_ms(int kind, int n, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>` | Ms_n^(j) for complex h with Re h > 0 |

The functions for the second solutions, the modified functions and the radial functions take the order as `double nu` where the order is real, and as `int n` or `int kind` where it is an integer, as shown above.

## Relation to `nimblecas.special`

The module `nimblecas.special` has the real functions of integer order in double precision: a_n, b_n, ce_n, se_n, Mc_n^(1) and Ms_n^(1). This module gives the same functions for complex arguments, and the other functions listed above.

The characteristic exponent is treated in `nimblecas.floquet`.

## Complex parameters

The functions `complex_mathieu_lambda`, `complex_mathieu_me`, `complex_mathieu_ce`, `complex_mathieu_se`, `complex_mathieu_fe`, `complex_mathieu_ge`, `complex_mathieu_m`, `complex_mathieu_mc` and `complex_mathieu_ms` take complex q or complex h with Re h > 0.

The eigenvalues a_n and b_n are branches of one function continued from q = 0 along the straight line to q, so that their cuts run outwards from the branch points. For a_0 and a_2 the branch points are at q = ± 1.4688 i. On a cut the value is that of the points with a smaller |arg q|.

The functions follow their eigenvalue and keep the normalizations given above, which hold without conjugates: the integral of ce_n^2 over a period is pi. So they agree with the real functions for real q and h, and the value for the conjugate arguments is the conjugate.

The signs are those by continuation from q = 0: ce_n approaches cos(n z), se_n approaches sin(n z), C_n f_n approaches sin(n z) and S_n g_n approaches cos(n z), and C_0 f_0 approaches sin(2 z) for Re q >= 0, -sin(2 z) for Re q < 0.

The functions refuse within about 1e-7 |q| of a branch point, where the normalization does not exist.

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses where 512 bits do not reach. This happens when sqrt|q| exp|Im z| exceeds about 120, or sqrt|q| exp|Re z| for the modified functions. It also happens for |order| > 300, for |q| > 10^5, for an order within about 1e-12 of an integer when the two solutions cannot be told apart, and for fe_n and ge_n when |a_n - b_n| is below about 2^-300.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; n < 0 (n < 1 for se, ge, Ms, Io and Ko); h <= 0; a kind that is not 1, 2, 3 or 4 |
| `not_implemented` | the bits do not reach, as in the note on limits above |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/mathieu_functions_tests.cpp`: `mathieu_lambda(0.5, 1.0)` is -0.3072853506319686691. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.mathieu_functions;

auto lambda = nimblecas::mathieu_lambda(0.5, 1.0);  // Result<double>
```

## Tests

`tests/mathieu_functions_tests.cpp` checks the eigenvalues lambda_nu(q); me, ce and se of real order; the second solutions fe and ge; the modified functions; the radial functions of all four kinds, with their integer orders; the functions I and K; and the joining factors. The reference values come from a separate mpmath program with 50 digits, which computes the radial functions from the series of 28.23 and the second solutions from the differential equation. The file also checks the values at q = 0 and the behaviour of lambda_nu next to an integer order, and it checks the refusals.

The values for complex q or h come from a separate mpmath program that follows the eigenvalues from q = 0 along the line to q. For the second solutions fe and ge it solves the inhomogeneous recurrence of their coefficients. For the radial functions it sums the series of DLMF 28.23.6 to 28.23.13.

The fuzz harness `tests/fuzz/mathieu_functions_fuzz.cpp` checks the symmetries of lambda and of me in order and parameter, the pseudoperiod of me, the agreement of lambda at integer orders with the characteristic values of `nimblecas.special`, the relation between me, ce and se, the secular terms of fe and ge, the rotations of 28.20.3 to 28.20.7, the continuation of the radial functions by pi i, the relations of I and K under z to z + pi i, and the joining factors at z = 0 and for f_o. For complex parameters it checks the pseudoperiod, the symmetries in order and parameter, the conjugates, the secular terms, the continuation by pi i, the Wronskian 2/pi of the radial functions, and the agreement with the real functions beside the real axis. Each identity is checked against the size of its largest term.
