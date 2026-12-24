# `nimblecas.heun_pairs` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/heun_pairs/heun_pairs.cppm`

Heun's functions of DLMF chapter 31 for pairs of neighbouring singular points of the equation

w'' + (gamma / z + delta / (z - 1) + epsilon / (z - a)) w' + (alpha beta z - q) / (z (z - 1) (z - a)) w = 0, with epsilon = alpha + beta + 1 - gamma - delta.

The functions are the solutions (s_1, s_2)Hf_m that are analytic at the two neighbouring singular points s_1 and s_2, one of which may be infinity. Every function returns a `Result` and reports a `MathError` for an argument outside its domain. The functions take `HeunRealParameters`.

| Function | Signature | Definition |
|---|---|---|
| `HeunPoint` | `enum class HeunPoint : std::uint8_t { zero, one, a, infinity }` | the four singular points of the equation |
| `heun_pair_eigenvalue` | `auto heun_pair_eigenvalue(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p) -> Result<double>` | q_m for the solutions analytic at `first` and `second`, where `first` is finite; at infinity this means z^(-alpha) times a series in 1/z, or z^(-beta) if alpha and beta are exchanged |
| `heun_pair` | `auto heun_pair(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>` | (first, second)Hf_m = 1 at `first`, analytic in the plane without a part of the real line |

## Pairs and normalization

Two of the points 0, 1, a, and infinity are neighbours when one of the two parts of the real line between them, closed at infinity, has no other. The function with the number m has m zeros inside this part. The first argument `first` must be finite; it is the point where the function equals 1. The second argument `second` may be finite or infinity. When `second` is infinity, the function takes the form z^(-alpha) times a series in 1/z. When both are finite, the function is analytic in the complex plane without a cut: for a third finite point that is not between the pair, the cut runs from that point to infinity and away from the pair; for infinity as the third and fourth, the cut runs from the point next to `first` on the other side, away from `first`.

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses where 512 bits do not reach. For the eigenvalues it also refuses when another singular point is closer to the part than about 0.03 of its length, seen from the pair at 0 and 1.

## Errors

| Error | When |
|---|---|
| `domain_error` | m < 0; an argument that is not finite; a = 0 or 1; the same point twice or infinity as the first; points that are not neighbours; alpha or beta is not positive; a parameter of the two points (gamma for 0, delta for 1, epsilon for a) that is not positive; for infinity, beta >= alpha + 1; for a finite second point, z on the real line between the pair or beyond the third finite point away from the pair; for infinity as second, z on the real line from the point next to `first` on, away from `first` |
| `not_implemented` | m > 300; another singular point is closer to the part than about 0.03 of its length; for infinity when the parameter of the point next to `first` on the other side is not below alpha + 1; where the bits do not reach |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/heun_pairs_tests.cpp`: `heun_pair(one, a, 0, p, 1.25)` for the parameters below is 0.93777800341586842088. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import std;
import nimblecas.core;
import nimblecas.heun_functions;
import nimblecas.heun_pairs;

using namespace nimblecas;

auto main() -> int {
    const HeunRealParameters p{2.0, 0.5, 0.75, 1.0, 0.5};
    auto hf = heun_pair(HeunPoint::one, HeunPoint::a, 0, p, {1.25, 0.0});  // Result<std::complex<double>>
    auto value = hf.value_or(std::complex<double>{});
    return 0;
}
```

## Tests

`tests/heun_pairs_tests.cpp` checks the eigenvalues and functions for all three orders of neighbouring pairs: (0, 1), (0, a), (1, a), and also (1, infinity), (a, infinity), and (one, zero). The reference values come from a separate mpmath program with 40 digits. Each value is accepted when its error is at most 4e-16 relative to the modulus.

The special values check that the eigenvalues and functions for the pair (0, 1) match those of `nimblecas.heun_functions` for the same parameters, that the functions equal 1 at the first point, and that the functions for a = 1.05 (close to 1) are computed where the power series of `nimblecas.heun_functions` has too few terms. The file also checks the refusals.

The fuzz harness `tests/fuzz/heun_pairs_fuzz.cpp` checks Heun's equation by differences for each pair. It checks that both orders of a pair give the same function up to a constant factor, that the eigenvalues are the same in both orders, that the function satisfies the conjugation property, and that the functions have the correct number of zeros between the two points. The harness also calls each function on arbitrary arguments. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
