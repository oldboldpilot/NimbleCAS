# `nimblecas.wavelet_design` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wavelet_design/` · Tests: `tests/wavelet_design_tests.cpp`,
`tests/fuzz/wavelet_design_fuzz.cpp`

Exact derivations from a wavelet filter, lifting factorization, finite-signal and stationary
transforms, denoising and best basis. It extends [`wavelets`](wavelets.md).

```cpp
import nimblecas.wavelet_design;
```

## Conventions

A `Filter` is the mask of phi(x) = 2 sum h_k phi(2x - k), so sum h = 1. Rational filters are
handled exactly over `BigRational`; the irrational CDF 9/7 pair is numeric.

## Limits

- Exact functions: at most 128 taps and 200-digit coefficients; `dyadic_values` needs a Sobolev
  exponent above 1/2, at most 49 taps, level 12 and (taps - 1) 2^level <= 1024.
- `sobolev_exponent` uses numerical eigenvalues of the transition matrix.
- `lifting_factorization` is exact, but the factorization of a long pair cancels heavily in
  `double`; `lifting_analysis` and `lifting_synthesis` then return `inexact`.
- `decompose`, the stationary transform and `best_basis` take orthonormal banks. `best_basis`
  and the stationary transform are periodic.
- Not provided: boundary-corrected filters on an interval, the dual-tree complex transform,
  multiwavelets, the inverse continuous transform, synchrosqueezing, wavelet coherence, spectral
  graph wavelets and the scattering transform.

## API

| Function | Purpose |
| :--- | :--- |
| `spline_filter`, `biorthogonal_spline`, `cdf97`, `high_pass` | Construction. |
| `is_perfect_reconstruction`, `reconstruction_defect`, `vanishing_moments` | Filter checks. |
| `scaling_moments`, `wavelet_moments`, `dyadic_values` | Exact values of phi and psi. |
| `sobolev_exponent`, `sobolev_exponent_numeric` | Regularity. |
| `lifting_factorization`, `lifting_analysis`, `lifting_synthesis` | Lifting. |
| `decompose`, `reconstruct` | Any length, with zero, symmetric, periodic or constant extension. |
| `stationary_decompose`, `stationary_reconstruct` | Undecimated transform and inverse. |
| `apply_threshold`, `noise_deviation`, `threshold_value`, `denoise` | Shrinkage. |
| `best_basis`, `from_basis` | Wavelet packet best basis. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty or non-finite input; a bank that is not orthonormal; a pair without perfect reconstruction. |
| `not_implemented` | Beyond the size limits. |
| `not_converged` | Eigenvalues of the transition matrix. |
| `undefined_value` | Point values of a function that need not be continuous. |
| `inexact` | A lifting scheme too ill conditioned for `double`. |
| `overflow` | A result outside the range of `double`. |

## Example

```cpp
using namespace nimblecas::wavelet_design;
const auto p = biorthogonal_spline(2, 2);            // the 5/3 pair, exact
const auto v = dyadic_values(*spline_filter(4), 0);  // 0, 1/6, 2/3, 1/6, 0
const auto s = sobolev_exponent(p->dual);            // 0.4408
```

## See also

- [Documentation hub](../Index.md) · [`wavelets`](wavelets.md)
