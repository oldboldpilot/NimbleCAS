# `nimblecas.zeta_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/zeta_functions/zeta_functions.cppm`

The Hurwitz zeta function and its relatives for complex arguments, DLMF 25.11 to 25.15. The module has zeta(s, a), the polylogarithm of complex order, Lerch's transcendent, the periodic zeta function, and Dirichlet's L(s, chi). The real functions, zeta(s) for complex s, and the polylogarithm of integer order are in `nimblecas.special`. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `complex_hurwitz_zeta` | `auto complex_hurwitz_zeta(std::complex<double> s, std::complex<double> a) -> Result<std::complex<double>>` | zeta(s, a), the continuation in s of the sum of (n + a)^(-s) with principal powers, DLMF 25.11.1 |
| `polylog_of_order` | `auto polylog_of_order(std::complex<double> s, std::complex<double> z) -> Result<std::complex<double>>` | Li_s(z), on the principal branch with the cut [1, inf). The value on the cut is the limit from below, as in `nimblecas.special`. DLMF 25.12.10 to 25.12.13. |
| `complex_lerch_phi` | `auto complex_lerch_phi(std::complex<double> z, std::complex<double> s, std::complex<double> a) -> Result<std::complex<double>>` | Lerch's Phi(z, s, a), the sum of z^n (a + n)^(-s), DLMF 25.14.1, continued in z with the cut [1, inf). The value on the cut is the limit from below. |
| `periodic_zeta` | `auto periodic_zeta(double x, std::complex<double> s) -> Result<std::complex<double>>` | F(x, s) = Li_s(exp(2 pi i x)) for real x, DLMF 25.13.1 |
| `dirichlet_l` | `auto dirichlet_l(std::complex<double> s, const diophantine::DirichletCharacter& chi) -> Result<std::complex<double>>` | L(s, chi), DLMF 25.15.1, for a character of any modulus, primitive or not |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result. This holds near the zeros too. Where the function is 0 at an integer s <= 0, the result is exactly 0.

The module returns `not_implemented` in these cases:

- abs(s) > 1000;
- `complex_hurwitz_zeta` with Re a < -1000 or abs(Im a) > 1000;
- `complex_hurwitz_zeta` from about Re s = -75 downward, where 512 bits do not reach;
- `polylog_of_order` with abs(z) > 1, from about Re s = 45 on when s is not a whole number, and from about Re s = 150 on when s is a whole number;
- `complex_lerch_phi` with abs(s) > 200, abs(Im a) > 1000 or Re a < 2 abs(Im a) - 3000, and where 512 bits do not reach, as for abs(Im s) above about 120;
- `dirichlet_l` when the modulus times (abs(s) + 60) is above 40000.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; s = 1 or a = 0, -1, ... in `complex_hurwitz_zeta`; z = 1 for Re s <= 1 in `polylog_of_order`; a = 0, -1, ..., or z = 1 for Re s <= 1, in `complex_lerch_phi`; an integer x with Re s <= 1 in `periodic_zeta`; s = 1 for a principal character, or values that are not those of a character, in `dirichlet_l` |
| `not_implemented` | the limits listed above |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/zeta_functions_tests.cpp`: `complex_hurwitz_zeta(2, 1/4)` is 17.19732915450711074. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.zeta_functions;

auto z = nimblecas::complex_hurwitz_zeta({2.0, 0.0}, {0.25, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/zeta_functions_tests.cpp` checks zeta(s, a), the polylogarithms and the periodic zeta function against reference values from mpmath with 30 digits. For complex a the reference comes from a separate Euler-Maclaurin sum. The file checks large orders, and characters of several moduli. Some characters are built from a primitive root, and others are Jacobi symbols. The special-value tests check zeta(2, 1) = pi^2 / 6, the exact zeros at s = -4 and s = 0 with a = 1/2, and the value of L(1, chi) for the character modulo 3. They check the trivial zeros of L and the case of modulus 1, where L(-1) = -1/12. The refusals check the domain and the limits, and an overflow case.

`tests/fuzz/zeta_functions_fuzz.cpp` checks the functional equations and sums of DLMF 25.11 to 25.15. For zeta(s, a) it checks the step a to a + 1, the sum over parts (25.11.15), and the values at negative integers against the Bernoulli polynomials of `nimblecas.bernoulli_polynomials`. It checks zeta(s, 1) against the zeta function of `nimblecas.special`. For the polylogarithm it checks Li_s(z) + Li_s(-z) = 2^(1 - s) Li_s(z^2), and agreement with `nimblecas.special` at whole orders. For the periodic zeta function it checks the period 1 and a Fourier relation at integer orders. For Dirichlet's L it checks the sum over all characters of a modulus, and the functional equation 25.15.5 for primitive characters. The harness also calls each function on arbitrary arguments.
