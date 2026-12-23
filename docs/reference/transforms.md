# `nimblecas.transforms` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/transforms/` · Tests: `tests/transforms_tests.cpp`, `tests/fuzz/transforms_fuzz.cpp`

Discrete transforms, convolution and correlation. It builds on [`fft`](fft.md), which provides the
power-of-two and Bluestein transform and linear convolution (`nimblecas::convolve`).

```cpp
import nimblecas.transforms;
```

Everything is in `nimblecas::transforms` and returns `Result`.

## Limits

- Numerical (`double`), except `ntt`, `inverse_ntt` and `exact_convolution`, which are exact.
- Errors are of order eps log(n) times the sum of the input magnitudes. Small values next to large
  ones have no relative accuracy.
- Length at most 2^24. The cosine and sine transforms take at most 2^21, `fractional_fourier` 256.
- Off the unit circle `chirp_z` is the direct O(nm) sum, at most 2^24 terms.
- `fractional_fourier` is one of several discrete definitions (Candan, Kutay and Ozaktas). It does
  not sample the continuous transform exactly.
- The truncation part of the `nufft` error bound is proved; the rounding part is an estimate.

## API and normalization

| Function | Definition and normalization |
| :--- | :--- |
| `dft` / `inverse_dft` | exp(-2 pi i jk/n), unnormalized / exp(+), divided by n. Any length. |
| `dft_nd` / `inverse_dft_nd` | The same along every axis of a row-major array; inverse divided by the size. |
| `real_dft` / `inverse_real_dft` | Bins 0..n/2 / real sequence, divided by n. |
| `dct`, `dst` (types one..four) | scipy.fft "backward": unnormalized, with the factor 2. |
| `inverse_dct`, `inverse_dst` | Exact inverses: divide by 2n, 2(n-1) (DCT-I) or 2(n+1) (DST-I). |
| `hartley` | cas kernel, unnormalized; applying it twice multiplies by n. |
| `chirp_z` | sum x_j a^-j w^jk, as `scipy.signal.czt`. |
| `goertzel` | One frequency in cycles per sample, unnormalized. |
| `sliding_dft` | The unnormalized dft of every window. |
| `analytic_signal`, `hilbert_transform` | As `scipy.signal.hilbert`, and its imaginary part. |
| `ntt` / `inverse_ntt` | Modulo a prime below 2^32; inverse includes 1/n. |
| `exact_convolution` | Integer linear convolution, or `overflow`. |
| `walsh_hadamard` / `inverse_walsh_hadamard` | Sylvester order, unnormalized / divided by n. |
| `fractional_fourier` | Unitary; order 1 is dft/sqrt(n), indices circular about 0. |
| `nufft_type1` / `nufft_type2` | exp(-imt) sum over points / exp(+imt) sum over modes, m from -floor(N/2); with `error_bound`. |
| `circular_convolution`, `circular_correlation` | Unnormalized, equal lengths. |
| `correlation` | Full linear cross-correlation, as `scipy.signal.correlate`. |
| `overlap_add` | Linear convolution by blocks. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; wrong shape, length or modulus; a spectrum with no real inverse; points beyond 4 pi. |
| `not_implemented` | Above the size limits, or an eigenvector check of `fractional_fourier` failed. |
| `overflow` | A result that does not fit `double` or, for `exact_convolution`, `int64`. |

## Example

```cpp
using namespace nimblecas::transforms;
const std::vector<double> x{1.0, 2.0, 3.0, 4.0};
const auto h = hartley(x);                      // {10, -4, -2, 0}
const std::vector<std::int64_t> a{1, -2, 3};
const std::vector<std::int64_t> b{4, 5};
const auto c = exact_convolution(a, b);         // {4, -3, 2, 15}
```

## See also

- [Documentation hub](../Index.md) · [`fft`](fft.md)
