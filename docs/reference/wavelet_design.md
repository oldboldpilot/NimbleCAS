# `nimblecas.wavelet_design` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wavelet_design/` · Tests: `tests/wavelet_design_tests.cpp`,
`tests/fuzz/wavelet_design_fuzz.cpp`

Wavelet design: exact derivations from a wavelet filter, the lifting factorization, transforms of
finite signals, stationary transforms, thresholding (shrinking small coefficients to remove noise)
and the best basis of a wavelet packet tree. It extends [`wavelets`](wavelets.md).

```cpp
import nimblecas.wavelet_design;
```

## Conventions

A `Filter` holds the taps h_k of the refinement equation phi(x) = 2 sum_k h_k phi(2x - k), so that the
taps sum to 1. `taps[i]` belongs to k = `start` + i. Rational filters are handled exactly over
`BigRational`. The irrational CDF 9/7 pair is numeric.

## Limits

- Exact functions take at most 128 taps, and a coefficient whose numerator or denominator has more than 200 digits is refused.
- `dyadic_values` needs a Sobolev exponent above 1/2. It takes at most 49 taps, a level of at most 12,
  and (taps - 1) 2^level at most 1024. Exact arithmetic is slow beyond that.
- `sobolev_exponent` uses numerical eigenvalues of the transition matrix.
- `lifting_factorization` is exact. The factorization of a long spline pair cancels heavily in `double`,
  so `lifting_analysis` and `lifting_synthesis` can return `inexact`.
- `lifting_analysis` takes signals of even length up to 2^20.
- The length of a `best_basis` input is a multiple of 2^depth.
- `decompose` takes levels from 1 to 32.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `Filter` | Exact taps (`BigRational`) and `start`, the index k of the first tap. |
| `FilterPair` | A `primal` and a `dual` exact filter. |
| `NumericFilter` | Taps as `double` and `start`. |
| `NumericPair` | A `primal` and a `dual` numeric filter. |
| `DyadicValues` | `values` of phi at the points (first + i) / 2^level, and `first`. |
| `LiftingStep` | One lifting step: `updates_odd` (true when it changes the odd samples from the even ones, false for the reverse) and its `filter`. |
| `Lifting` | The `steps`, the scales `low_scale` and `high_scale`, the shifts `low_shift` and `high_shift`, and `swapped` (true when the low band is the odd one). |
| `Bands` | `approx` and `detail` signals of one lifting analysis. |
| `Extension` | How a finite signal is extended at its ends: `zero`, `symmetric` (the end sample is repeated, with half-sample symmetry), `periodic` or `constant`. |
| `Pyramid` | The `details` (finest first), the `approx`, and the `lengths` of the signal entering each level. |
| `Stationary` | The `details` and the `approx` of an undecimated transform. |
| `Shrink` | The thresholding kind: `hard` or `soft`. |
| `Rule` | The threshold rule: `universal` (sigma sqrt(2 ln n)), `sure` (the minimizer of Stein's unbiased risk for soft thresholding) or `bayes` (sigma^2 divided by the deviation of the signal, as in BayesShrink). |
| `PacketNode` | A node of the packet tree: its `level`, its `index` (of 2^level, in the order of `wavelets::wavelet_packet`) and its `coefficients`. |
| `Basis` | The chosen `nodes`, left to right, and their `cost`: -sum c^2 ln c^2 over all coefficients. |

### Construction (exact)

| Function | Meaning |
| :--- | :--- |
| `spline_filter(order)` | The B-spline filter of the given order (1 is Haar): binomial coefficients over 2^order, centred. |
| `biorthogonal_spline(order, dual_order)` | The Cohen-Daubechies-Feauveau pair with a spline primal of `order` and a dual with `dual_order` zeros at z = -1. `order` + `dual_order` is even, and both are at most 24. (2, 2) is the 5/3 pair. |
| `cdf97()` | The CDF 9/7 pair, irrational and so numeric. The primal has 7 taps and the dual 9. |
| `high_pass(other)` | The high-pass filter g_k = (-1)^k other_(1-k), which goes with the low-pass `other` of the opposite side. |

### Checks of a filter

| Function | Meaning |
| :--- | :--- |
| `is_perfect_reconstruction(h, dual)` | Whether sum_k h_k dual_(k+2m) equals delta_(m0) / 2 for every m, exactly. |
| `reconstruction_defect(h, dual)` | The largest value of |sum_k h_k dual_(k+2m) - delta_(m0) / 2| over m, for numeric filters. |
| `vanishing_moments(h)` | The multiplicity of the zero of the low-pass at z = -1: the vanishing moments of the wavelet on the other side. |
| `scaling_moments(h, count)` | The integrals of x^n phi, for n from 0 to `count` - 1. `count` is at most 32. The taps must sum to 1. |
| `wavelet_moments(h, g, count)` | The integrals of x^n psi, where psi(x) = 2 sum_k g_k phi(2x - k). |
| `sobolev_exponent(h)` | The Sobolev exponent of phi: L - log2(rho) / 2, where L is the number of zeros at -1 and rho the spectral radius of the transition matrix of the filter without them. phi is in L^2 only when it is positive, and continuous when the exponent exceeds 1/2. |
| `sobolev_exponent_numeric(h, zeros)` | The same for a numeric filter with `zeros` zeros at -1. `domain_error` if it does not have them. |
| `dyadic_values(h, level)` | The exact values of phi at the dyadic points over its support, at spacing 2^-level. `undefined_value` unless the Sobolev exponent is above 1/2. |

### Lifting

The lifting analysis is a[n] = sum_k h_k x[2n+k] and d[n] = sum_k g_k x[2n+k], periodic in x.

| Function | Meaning |
| :--- | :--- |
| `lifting_factorization(h, g)` | The Euclidean factorization of the polyphase matrix of a perfect reconstruction pair. `domain_error` when the determinant is not a monomial. |
| `lifting_analysis(scheme, x)` | The `Bands` of an even-length signal, by the lifting steps. `inexact` when the bound on the rounding error exceeds 1e-7 of the input. |
| `lifting_synthesis(scheme, bands)` | The signal from its bands. |

### Transforms of finite signals

These use an orthonormal bank of [`wavelets`](wavelets.md).

| Function | Meaning |
| :--- | :--- |
| `decompose(x, bank, levels, mode)` | A `Pyramid` for any length from 1 on, odd lengths included. Each level keeps floor((n + L - 1) / 2) coefficients per band, so the inverse is exact whatever the extension. `levels` is from 1 to 32. |
| `reconstruct(pyramid, bank)` | The signal from a `Pyramid`. |
| `stationary_decompose(x, bank, levels)` | The undecimated transform: the `wavelets::swt` applied level after level. |
| `stationary_reconstruct(s, bank)` | The exact inverse of `stationary_decompose`. |

### Thresholding and denoising

| Function | Meaning |
| :--- | :--- |
| `apply_threshold(values, threshold, kind)` | Shrinks each value towards zero by `threshold`, by `hard` or `soft` thresholding. |
| `noise_deviation(detail)` | The median of |d| divided by 0.6744897501960817. |
| `threshold_value(detail, sigma, rule)` | The threshold for the given noise deviation `sigma` and `rule`. |
| `denoise(x, bank, levels, rule, kind)` | Decomposes `x` with the symmetric extension, thresholds each detail band with the noise level of the finest one, and reconstructs. |

### Best basis

| Function | Meaning |
| :--- | :--- |
| `best_basis(x, bank, depth)` | Coifman and Wickerhauser's search of the periodic packet tree for the least entropy, returned as a `Basis`. The length must be a multiple of 2^depth, and `depth` is at most 16. |
| `from_basis(basis, bank)` | The signal from the coefficients of a `Basis`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty or non-finite input; parameters out of range; `lifting_factorization` when the determinant is not a monomial; `sobolev_exponent_numeric` when the filter lacks the stated zeros at -1. |
| `not_implemented` | Beyond the size limits above, such as more than 128 taps, more than 32 moments in `scaling_moments`, or a level above 12 in `dyadic_values`. |
| `undefined_value` | `dyadic_values` where the function need not be continuous (exponent at most 1/2). |
| `inexact` | A lifting scheme too ill conditioned for `double`. |

## Example

This is the test `derivation` in `tests/wavelet_design_tests.cpp`.

```cpp
using namespace nimblecas::wavelet_design;
const auto cubic = spline_filter(4);
const auto values = dyadic_values(*cubic, 0);
// values->values is 0, 1/6, 2/3, 1/6, 0: the cubic B-spline at the integers.
const auto p = biorthogonal_spline(2, 2);
const auto s = sobolev_exponent(p->dual);
// s is about 0.4408, checked to 5e-4.
```

## See also

- [Documentation hub](../Index.md) · [`wavelets`](wavelets.md)
