# `nimblecas.spheroidal_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/spheroidal_functions/spheroidal_functions.cppm`

Spheroidal wave functions of DLMF chapter 30, in the normalization of DLMF 30, for the equation

((1 - z^2) w')' + (lambda + gamma^2 (1 - z^2) - m^2 / (1 - z^2)) w = 0,

with integers 0 <= m <= n and real gamma^2. The case gamma^2 > 0 is the prolate case and gamma^2 < 0 the oblate case. The module gives the eigenvalue lambda_n^m(gamma^2), the angular functions Ps and Qs, and the radial functions S of 30.11. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `spheroidal_lambda` | `auto spheroidal_lambda(int n, int m, double gamma2) -> Result<double>` | the eigenvalue lambda_n^m(gamma^2), with lambda_n^m(0) = n (n + 1) |
| `spheroidal_ps` | `auto spheroidal_ps(int n, int m, double gamma2, double x) -> Result<double>` | Ps_n^m(x, gamma^2) for -1 <= x <= 1; at gamma = 0 it is the Ferrers function P_n^m(x) |
| `spheroidal_qs` | `auto spheroidal_qs(int n, int m, double gamma2, double x) -> Result<double>` | Qs_n^m(x, gamma^2) for -1 < x < 1; at gamma = 0 it is the Ferrers function Q_n^m(x) |
| `complex_spheroidal_ps` | `auto complex_spheroidal_ps(int n, int m, double gamma2, std::complex<double> z) -> Result<std::complex<double>>` | the function Ps_n^m(z, gamma^2) of DLMF 30.6 for z off the cut (-inf, 1]; at gamma = 0 it is P_n^m(z) |
| `complex_spheroidal_qs` | `auto complex_spheroidal_qs(int n, int m, double gamma2, std::complex<double> z) -> Result<std::complex<double>>` | the function Qs_n^m(z, gamma^2) of DLMF 30.6 for z off the cut (-inf, 1]; at gamma = 0 it is Q_n^m(z) |
| `spheroidal_radial` | `auto spheroidal_radial(int kind, int n, int m, std::complex<double> gamma, std::complex<double> z) -> Result<std::complex<double>>` | the radial function S_n^(m(kind))(z, gamma) of 30.11, for kind = 1 to 4, where gamma is real or imaginary but not 0, and z is not in [-1, 1] |
| `flammer_lambda` | `auto flammer_lambda(Spheroid kind, int n, int m, double c) -> Result<double>` | the characteristic value lambda_n^m(gamma^2) + gamma^2 in the normalization of Flammer, for kind = prolate or oblate |
| `flammer_angular` | `auto flammer_angular(Spheroid kind, int n, int m, double c, double eta) -> Result<double>` | S_mn^(1)(c, eta) in the Flammer normalization for -1 < eta < 1 |
| `flammer_radial` | `auto flammer_radial(Spheroid kind, int k, int n, int m, double c, double xi) -> Result<double>` | R_mn^(k)(c, xi) in the Flammer normalization for k = 1 or 2, prolate xi > 1, oblate xi >= 0 |

The radial function has the factor (1 - 1 / z^2)^(m/2), with its cut on [-1, 1]. For large z, the kinds 1, 2, 3 and 4 behave as the spherical Bessel functions j_n, y_n, h_n^(1) and h_n^(2) of gamma z, in this order. For an oblate function of a real variable x, use z = i x and gamma = -i c.

## Relation to `nimblecas.special`

`nimblecas.special` has a faster path in doubles for the functions of Flammer for c <= 20, m <= 10 and n - m <= 20, where they keep their digits. For the rest it takes the results of this module. It does not provide Qs, S^(3) and S^(4).

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses for n > 300, for |gamma^2| > 1e5, and for |gamma| max(|z|, 3) > 1e5, which is |gamma z| > 1e5 when |z| >= 3. It also refuses where 512 bits do not reach. `complex_spheroidal_qs` falls with |z| while the other solution grows, so it refuses for a large n together with a large |z|, for example n = 40 at |z| = 10. The functions span e^(2 |gamma|), so this happens from |gamma| near 100 on for some arguments.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; m or n is not in 0 <= m <= n; x is outside of [-1, 1] for Ps, or outside of (-1, 1) for Qs; z is real and z <= 1 for the complex functions; for the radial functions, kind is not 1 to 4, gamma is 0 or is neither real nor imaginary, or z is in [-1, 1]; for `flammer_lambda`, `flammer_angular` and `flammer_radial`, c is negative or not finite; for `flammer_angular`, eta is outside of (-1, 1); for `flammer_radial`, k is not 1 or 2, c = 0, or xi <= 1 for prolate or xi < 0 for oblate |
| `not_implemented` | n > 300; abs(gamma^2) > 1e5; abs(gamma) max(abs(z), 3) > 1e5; the bits do not reach, as in the note on limits above; for `flammer_radial`, c * max(xi, 3) > 1e5 |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/spheroidal_functions_tests.cpp`: `spheroidal_lambda(0, 0, 1.0)` is -0.6809999448531072602. The test checks it to a relative error of 4e-16.

```cpp
import nimblecas.core;
import nimblecas.spheroidal_functions;

auto lambda = nimblecas::spheroidal_lambda(0, 0, 1.0);  // Result<double>
```

## Tests

`tests/spheroidal_functions_tests.cpp` checks the eigenvalues lambda_n^m, the functions Ps and Qs, and the radial functions of the four kinds, against tables from a separate mpmath program with 45 digits. The tables come from expansions in Ferrers and spherical Bessel functions. Each value is accepted when its error is at most 4e-16 relative to the modulus, unless the test gives a larger tolerance.

The special values check that lambda is 56 at gamma = 0 for n = 7 and m = 3. They check P_1, P_1^1 and Q_0 at gamma = 0, and that Ps vanishes at x = 1 for n = 3, m = 1 and at x = 0 for n = 3, m = 0. They check that S^(3) at z = 1e4 agrees with its leading asymptotic form to a relative 1e-3. They check S^(3) = S^(1) + i S^(2) of 30.11.6. The file also checks the refusals.

The Flammer functions are tested against tables from a separate mpmath program with 250 digits, computed as sums of Legendre and spherical Bessel functions.

The fuzz harness `tests/fuzz/spheroidal_functions_fuzz.cpp` checks that the eigenvalues increase with n and agree with the characteristic values of `nimblecas.special`, shifted by gamma^2. It checks the differential equation of Ps and Qs by differences, the parity of Ps and Qs, and the Wronskian of Ps and Qs, which is constant. For the radial functions it checks the sums 30.11.6 and 30.11.7, the reflection z to -z, and the Wronskian of kinds 1 and 2. For the Flammer functions, it checks that S is a multiple of Ps, that the characteristic value is lambda + gamma^2, and the Wronskian of the radial functions. The harness also calls each function on arbitrary arguments. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
