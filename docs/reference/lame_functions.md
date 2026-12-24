# `nimblecas.lame_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/lame_functions/lame_functions.cppm`

Lame functions of DLMF chapter 29: the eigenvalues a_nu^m(k^2) and b_nu^m(k^2) of w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0, the simply periodic solutions Ec and Es, and the eight kinds of Lame polynomials of 29.12. The order nu is real, 0 < k^2 < 1, and z is real, or complex for the three functions with `complex_`. The other solutions of DLMF 29.17 are in `nimblecas.lame_other_solutions`. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `lame_a` | `auto lame_a(double nu, int m, double k2) -> Result<double>` | the eigenvalue a_nu^m(k^2) of the equation above |
| `lame_b` | `auto lame_b(double nu, int m, double k2) -> Result<double>` | the eigenvalue b_nu^m(k^2) of the same equation; m >= 1 |
| `lame_ec` | `auto lame_ec(double nu, int m, double k2, double z) -> Result<double>` | Ec, the simply periodic solution for a_nu^m(k^2), normalized so that the integral of dn(x) w^2 from 0 to K is pi/4, and Ec(K) > 0 (29.3(iv)) |
| `lame_es` | `auto lame_es(double nu, int m, double k2, double z) -> Result<double>` | Es, the simply periodic solution for b_nu^m(k^2), normalized in the same way, with Es'(K) < 0 (29.3(iv)); m >= 1 |
| `LamePolynomial` | `enum class LamePolynomial { u, s, c, d, sc, sd, cd, scd }` | the kind of polynomial, as in the table below |
| `lame_polynomial` | `auto lame_polynomial(LamePolynomial kind, int n, int m, double k2, double z) -> Result<double>` | the polynomial of the given kind and index m, at z; it is a product of the factors sn, cn and dn named by the kind and a polynomial of degree n in sn^2 |
| `complex_lame_ec` | `auto complex_lame_ec(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | Ec for complex z, continued from the point Re z of the real axis along the vertical line |
| `complex_lame_es` | `auto complex_lame_es(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | Es for complex z, in the same way |
| `complex_lame_polynomial` | `auto complex_lame_polynomial(LamePolynomial kind, int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | the polynomials for complex z, which are meromorphic |
| `lame_polynomial_eigenvalue` | `auto lame_polynomial_eigenvalue(LamePolynomial kind, int n, int m, double k2) -> Result<double>` | the eigenvalue h of the polynomial of the given kind and index m |
| `WideLamePolynomial` | `struct WideLamePolynomial { LameEquation equation; LameJet at_zero; }` | the equation and the polynomial and its derivative at z = 0, in 512 bits |
| `wide_lame_polynomial` | `auto wide_lame_polynomial(LamePolynomial kind, int n, int m, double k2) -> Result<WideLamePolynomial>` | the equation of a polynomial and its start at z = 0, for other modules |

The polynomial kinds are these. Each is taken for m = 0, .., n.

| Kind | Polynomial | Kind | Polynomial |
|---|---|---|---|
| `u` | uE_(2n) | `sd` | sdE_(2n+2) |
| `s` | sE_(2n+1) | `cd` | cdE_(2n+2) |
| `c` | cE_(2n+1) | `scd` | scdE_(2n+3) |
| `d` | dE_(2n+1) | `sc` | scE_(2n+2) |

## Limits and accuracy

The results are within 4 units of the last place of the result, and this holds near the zeros too.

The computation refuses where the Fourier series needs more than 1024 terms. This happens for 1 - k^2 below about 0.002. It also refuses for |nu| > 300, for m > 300, for a polynomial with n > 300, and for |z| > 1e15.

For complex z, the equation has singular points at 2pK + (2q + 1) i K', and Ec and Es have cuts from the points 2pK + i K' and 2pK - i K' away from the real axis. For a polynomial these points are only poles. The computation refuses when z is too close to a singular point, or when |Im z| is so large that the way needs more than 40 steps, for example |Im z| = 200 for k^2 = 0.5.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; k^2 is outside of (0, 1); m < 0 (m < 1 for b and Es); for a polynomial, m is not in 0 <= m <= n; for Ec and Es of complex z, Re z = 0 and abs(Im z) >= K', which is on a cut |
| `not_implemented` | abs(nu) > 300; m > 300; n > 300 for a polynomial; abs(z) > 1e15; the Fourier series needs more than 1024 terms, as in the note on limits above |

## Example

From `tests/lame_functions_tests.cpp`: `lame_a(2.5, 0, 0.5)` is 1.665171372289977895. The test checks it to a relative error of 4e-16.

```cpp
import nimblecas.core;
import nimblecas.lame_functions;

auto a = nimblecas::lame_a(2.5, 0, 0.5);  // Result<double>
```

## Tests

`tests/lame_functions_tests.cpp` checks the eigenvalues a_nu^m and b_nu^m, the functions Ec and Es, and the eight polynomial kinds with their eigenvalues. The reference values come from a separate mpmath program with 34 digits. They come from eigenvectors of the trigonometric recurrences, with the normalization by a quadrature. Most values are accepted when their error is at most 4e-16 relative to the modulus. The checks of a_0^2 and b_(-1)^2 use 1e-15, and that of a_3^9 against b_3^9 uses 1e-6.

The special values check the case nu = 0, where a_0^2 and b_(-1)^2 equal (pi / K)^2 for k^2 = 1/2. They also check the polynomials sE_1, cE_1 and dE_1, which have the eigenvalues 1 + k^2, 1 and k^2, and the eigenvalues a_1^1, b_1^1 and a_1^0. They check that Ec and Es vanish at z = 0 where they are odd, that Ec depends on nu only through nu(nu+1), and a_3^9 against b_3^9 at one value of k^2. The file also checks the refusals.

The fuzz harness `tests/fuzz/lame_functions_fuzz.cpp` checks Lame's equation by differences for Ec, Es and the polynomials, with the parity of Ec and Es. It checks that the eigenvalues grow with m, that a_nu^m is unchanged under nu to -1 - nu, and the sums of the eigenvalues for integer nu from 29.3(i) and (ii). It checks that each polynomial is a polynomial of degree n in sn^2 times its factors, and that the polynomial eigenvalue solves the equation. For complex z it checks the equation by differences in the real direction, the reflections z to -z and to the conjugate, and the polynomials of degree 0 against products of sn, cn and dn. The harness also calls each function on arbitrary arguments. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
