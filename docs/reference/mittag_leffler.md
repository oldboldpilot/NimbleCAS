# `nimblecas.mittag_leffler` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mittag_leffler/mittag_leffler.cppm`, `src/mittag_leffler/mittag_leffler.cpp`

Meromorphic functions written as sums of their principal parts: cotangent, cosecant, tangent, secant, digamma, and partial fraction expansions for user-specified poles. Depends on [`core`](core.md).

```cpp
import nimblecas.mittag_leffler;
```

## What is exact

The expansions are double-precision complex values. Each function sums a tail by the midpoint rule to accuracy of about 1e-11.

## Conventions

The classical expansions are pi times the trigonometric or hyperbolic function: π cot(π z), π / sin(π z), π tan(π z), π / cos(π z), or the digamma function ψ(z). Poles appear at integers or half-integers. User-supplied expansions use principal parts specified by their poles and residues or coefficients.

## API

| Name | Type and meaning |
| :--- | :--- |
| `SimplePole` | struct with fields `std::complex<double> location` and `std::complex<double> residue` |
| `Pole` | struct with fields `std::complex<double> location` and `std::vector<std::complex<double>> coefficients` |
| `cotangent_expansion(z)` | Result\<std::complex\<double\>\>; π cot(π z) with poles of residue 1 at every integer |
| `cosecant_expansion(z)` | Result\<std::complex\<double\>\>; π / sin(π z) with poles of residue (−1)^n at the integer n |
| `tangent_expansion(z)` | Result\<std::complex\<double\>\>; π tan(π z) with poles of residue −1 at the half-integers |
| `secant_expansion(z)` | Result\<std::complex\<double\>\>; π / cos(π z) with poles of residue (−1)^(n+1) at the half-integers n + 1/2 |
| `digamma_expansion(z)` | Result\<std::complex\<double\>\>; the digamma function ψ(z) with poles of residue −1 at 0, −1, −2, ... |
| `partial_fraction(poles, z, genus)` | Result\<std::complex\<double\>\>; finite sum of residue / (z − location) over poles, with genus subtracted powers of z at each pole; genus 0 is the plain sum |
| `mittag_leffler(poles, z)` | Result\<std::complex\<double\>\>; finite sum of the principal parts c_1 / (z − a) + c_2 / (z − a)^2 + ... over all poles |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Argument is not finite; at a pole; in `partial_fraction`: pole at 0 with genus > 0; in `mittag_leffler`: empty coefficient list |

## Example

```cpp
const auto evaluated = cotangent_expansion({0.3, 0.4})
    .and_then([](auto z) {
        return cosecant_expansion({0.3, 0.4}).transform([z](auto w) {
            return z + w;
        });
    });
// The sum of cotangent and cosecant expansions at 0.3 + 0.4i.
```
