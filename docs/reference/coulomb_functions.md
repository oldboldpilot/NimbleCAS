# `nimblecas.coulomb_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/coulomb_functions/coulomb_functions.cppm`

The Coulomb functions of DLMF chapter 33: H_l^+ and H_l^- of the repulsive and the attractive case, and the functions f, h, s and c of 33.14, which are analytic at the threshold energy. H_l^+ is G_l + i F_l and H_l^- is G_l - i F_l (33.2.7 and 33.2.11), for rho > 0. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The function f is entire in epsilon and r, and h is given by 33.14.7 for r not zero. At epsilon = 0, h is defined by its limit in 33.20.

| Function | Signature | Definition |
|---|---|---|
| `coulomb_h_plus` | `auto coulomb_h_plus(int ell, double eta, double rho) -> Result<std::complex<double>>` | H_l^+(eta, rho), for rho > 0 |
| `coulomb_h_minus` | `auto coulomb_h_minus(int ell, double eta, double rho) -> Result<std::complex<double>>` | H_l^-(eta, rho), for rho > 0 |
| `complex_coulomb_f` | `auto complex_coulomb_f(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>` | F_l(eta, rho) for complex l, eta and rho, DLMF 33.13: 33.2.4 with C_l(eta) of 33.13.1. The cut is rho < 0. |
| `complex_coulomb_g` | `auto complex_coulomb_g(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>` | G_l = (H_l^+ + H_l^-) / 2 |
| `complex_coulomb_h_plus` | `auto complex_coulomb_h_plus(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>` | H_l^+ by 33.2.7 with the principal Whittaker function. The cut is rho = -i t for t > 0. |
| `complex_coulomb_h_minus` | `auto complex_coulomb_h_minus(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>` | H_l^- in the same way. The cut is rho = i t for t > 0. |
| `coulomb_f` | `auto coulomb_f(double epsilon, int ell, double r) -> Result<double>` | f of 33.14.4, a solution of w'' + (epsilon + 2/r - l(l+1)/r^2) w = 0 |
| `coulomb_h` | `auto coulomb_h(double epsilon, int ell, double r) -> Result<double>` | h of 33.14.7, the second solution, for r not zero |
| `coulomb_s` | `auto coulomb_s(double epsilon, int ell, double r) -> Result<double>` | s = (B/2)^(1/2) f, with B = B(epsilon, l) as in 33.14.9 |
| `coulomb_c` | `auto coulomb_c(double epsilon, int ell, double r) -> Result<double>` | c = (2B)^(-1/2) h, as in 33.14.9 |

For complex arguments the phase sigma_l is half of the difference of the continuous logarithms of Gamma(l + 1 + i eta) and Gamma(l + 1 - i eta). For Re rho > 0, H_l^+ = G_l + i F_l and H_l^- = G_l - i F_l.

## Relation to `nimblecas.special`

The function `coulomb_wave` of `nimblecas.special` gives F, G and their derivatives. This module gives H_l^+ and H_l^-, and the functions f, h, s and c.

DLMF 33.19.3 as printed lacks a factor 2 on its finite sum, and this module uses the corrected form.

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses where 512 bits do not reach. For f, h, s and c this happens when sqrt(8 |r|) + |r| sqrt|epsilon| exceeds about 150. For H it happens when |eta| or rho exceed some hundreds.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; for the complex functions, l + 1 + i eta or l + 1 - i eta is 0, -1, .., and rho = 0 for G and H; for the others, l < 0; rho <= 0 for H; r = 0 where the function is singular; for s, B(epsilon, l) < 0, which makes s imaginary; for c, also B = 0, which is epsilon = -1/k^2 with k = 1, .., l |
| `not_implemented` | l > 1000; for the complex functions, abs(l) or abs(eta) above 1000 or abs(rho) above 1e5; or the bits do not reach, as in the note on limits above |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/coulomb_functions_tests.cpp`: `coulomb_h_plus(0, 0.5, 2.0)` is 0.5322112059077912322 + 1.02112022429570365 i. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.coulomb_functions;

auto h = nimblecas::coulomb_h_plus(0, 0.5, 2.0);  // Result<std::complex<double>>
```

## Tests

`tests/coulomb_functions_tests.cpp` checks H_l^+ and H_l^-, f and s, and h and c against tables from mpmath with 50 digits, at a range of orders, energies and radii, including negative and large arguments. It checks the special values: H at eta = 0 is exp(i rho), f and s vanish at r = 0, f at epsilon = -1 is the ground state, and s and c at B = 0. It also checks the refusals. Each value is accepted when its error is at most 4e-16 relative to the modulus.

The fuzz harness `tests/fuzz/coulomb_functions_fuzz.cpp` checks the recurrences in l of H, the cross product of H_(l-1) with the conjugate of H_l, the recurrences of 33.17 for f and h together with their Wronskian, and the relation s c = f h / 2 of 33.14.9. Each identity is checked against the size of its largest term.
