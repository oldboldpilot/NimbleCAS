# `nimblecas.multiple_gamma` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/multiple_gamma/multiple_gamma.cppm`, `tests/multiple_gamma_tests.cpp`

The Barnes G function and its relatives: G(z), the hyperfactorial K(z), the double sine S_2(z), the multiple sine of arbitrary order, the Barnes double zeta, and the constant of Glaisher and Kinkelin. All values are in double precision with complex argument where stated. Depends on [`core`](core.md).

```cpp
import nimblecas.multiple_gamma;
```

## What is exact

Nothing: all functions compute in double precision floating point. The results are approximations, but the branch cuts follow mathematical convention (continuous off the negative real axis for logarithms), and the zeros and poles are detected exactly.

## Conventions

The Barnes G function satisfies G(z+1) = Gamma(z) G(z) with G(1) = 1, so G(n) = 0! 1! ⋯ (n-2)! for positive integers n. The hyperfactorial K(z) = Gamma(z)^(z-1) / G(z) gives K(n) = 1^1 2^2 ⋯ (n-1)^(n-1) for positive integers. The double sine S_2(z) = (2 pi)^(z-1) G(2 - z) / G(z) obeys S_2(z) S_2(2 - z) = 1 and S_2(z+1) = 2 sin(pi z) S_2(z). The multiple sine S_r(z) of order r generalizes: r = 1 is 2 sin(pi z), r = 2 is S_2(z). The Barnes double zeta is sum over non-negative integers m, n of (w + a m + b n)^(-s), computed by Euler-Maclaurin. All arguments are complex except barnes_zeta and glaisher_kinkelin.

## API

| Name | Type and meaning |
| :--- | :--- |
| `log_barnes_g(z)` | `Result<std::complex<double>>` for log G(z); branch continuous off the cut (-∞, 0]; domain_error at the zeros where G(0), G(-1), G(-2), … |
| `barnes_g(z)` | `Result<std::complex<double>>` for G(z) itself; overflow when \|G(z)\| exceeds the range of double |
| `log_hyperfactorial(z)` | `Result<std::complex<double>>` for log K(z) with the same branch as log G and log Gamma |
| `hyperfactorial(z)` | `Result<std::complex<double>>` for K(z) = Gamma(z)^(z-1) / G(z); overflow when \|K(z)\| exceeds double range |
| `double_sine(z)` | `Result<std::complex<double>>` for S_2(z) = (2 pi)^(z-1) G(2 - z) / G(z); domain_error at integers where S_2 has a zero or a pole |
| `multiple_sine(r, z)` | `Result<std::complex<double>>` for S_r(z); r = 1 gives 2 sin(pi z), r = 2 gives S_2(z); not_implemented for r = 0 or r >= 3 |
| `barnes_zeta(s, w, a, b)` | `Result<double>` for the double zeta sum over non-negative integers m, n of (w + a m + b n)^(-s); real s > 2 and w, a, b > 0 required; default a = b = 1 |
| `glaisher_kinkelin()` | `double` for the constant A = 1.2824271291…; limit of n^(-n^2/2 - n/2 - 1/12) e^(n^2/4) times 1^1 2^2 ⋯ n^n; accurate to about 1e-13 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Argument z is not finite; a pole of G, K, or S_r (G at non-positive integers, S_2 at integers); s <= 2 or w, a, b <= 0 for barnes_zeta; order r is 0 or negative for multiple_sine |
| `overflow` | \|barnes_g(z)\| or \|hyperfactorial(z)\| exceeds the range of double |
| `not_implemented` | multiple_sine with r = 0 or r >= 3 |

## Example

```cpp
const auto hyperfactorial_at_four = hyperfactorial({4.0, 0.0})
    .and_then([](auto k4) {
        return hyperfactorial({5.0, 0.0}).transform([k4](auto k5) {
            return std::make_pair(k4, k5);
        });
    })
    .transform([](const auto& pair) {
        return std::abs(std::get<0>(pair) - 108.0) < 1e-7 &&
               std::abs(std::get<1>(pair) - 27648.0) < 1e-3;
    });
// true if K(4) = 108 and K(5) ≈ 27648
```
