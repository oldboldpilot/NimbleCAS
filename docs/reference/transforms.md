# `nimblecas.transforms` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/transforms/` · Tests: `tests/transforms_tests.cpp`, `tests/fuzz/transforms_fuzz.cpp`

Discrete transforms, convolution and correlation. A transform turns a list of samples into a list of
coefficients of waves (the spectrum), or into coefficients of another basis. The module builds on
[`fft`](fft.md), which provides the power-of-two and Bluestein transforms and linear convolution
(`nimblecas::convolve`).

```cpp
import nimblecas.transforms;
```

Everything is in `nimblecas::transforms` and returns `Result`.

## Limits

- Numerical (`double`), except `ntt`, `inverse_ntt` and `exact_convolution`, which are exact integer
  computations.
- Errors are of order eps log(n) times the sum of the input magnitudes (eps is the machine precision).
  Small values next to large ones have no relative accuracy.
- A length of at most 2^24. The cosine and sine transforms take at most 2^21, and `fractional_fourier` takes at most 256.
- Off the unit circle `chirp_z` is the direct sum, with at most 2^24 terms in all (length times `m`).
- `fractional_fourier` is one of several discrete definitions (Candan, Kutay and Ozaktas). It does
  not sample the continuous transform exactly.
- The truncation part of the `nufft` error bound is proved; the rounding part is an estimate.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `TrigType` | The type of a cosine or sine transform: `one`, `two`, `three` or `four`. |
| `NonUniformResult` | The `values` of a non-uniform transform, and an `error_bound`: a bound on the absolute error of every value. |

### Functions

| Function | Definition and normalization |
| :--- | :--- |
| `dft(x)` | exp(-2 pi i jk/n), not normalized, for any length. Mixed radix for prime factors up to 31; Bluestein's method (in `fft`) for a larger prime factor, so each length takes O(n log n). |
| `inverse_dft(spectrum)` | The inverse of `dft`: the sum with exp(+), divided by n. |
| `dft_nd(x, shape)` | The `dft` along every axis of a row-major array. The product of the extents must be `x.size()`. |
| `inverse_dft_nd(spectrum, shape)` | The inverse of `dft_nd`, divided by the number of entries. |
| `real_dft(x)` | Bins 0 to n/2 of the `dft` of a real sequence. Not normalized. |
| `inverse_real_dft(half, n)` | The real sequence of length `n` with these n/2 + 1 bins, divided by n. Refused when the count of bins is wrong, or when bin 0 (or bin n/2 for even n) has an imaginary part above 1e-9 of the sum of the magnitudes, because no real sequence has such a spectrum. |
| `dct(x, type)` | The cosine transform of the given type, in scipy.fft's unnormalized ("backward") form. Type I: y_k = x_0 + (-1)^k x_{n-1} + 2 sum x_j cos(pi jk/(n-1)), for n at least 2. Type II: y_k = 2 sum x_j cos(pi k(2j+1)/2n). Type III: y_k = x_0 + 2 sum_{j>=1} x_j cos(pi j(2k+1)/2n). Type IV: y_k = 2 sum x_j cos(pi(2k+1)(2j+1)/4n). |
| `inverse_dct(y, type)` | The inverse of `dct` of the same type. It divides by 2n, or by 2(n-1) for type I. |
| `dst(x, type)` | The sine transform of the given type. Type I: y_k = 2 sum x_j sin(pi(j+1)(k+1)/(n+1)). Type II: y_k = 2 sum x_j sin(pi(k+1)(2j+1)/2n). Type III: y_k = (-1)^k x_{n-1} + 2 sum_{j<n-1} x_j sin(pi(2k+1)(j+1)/2n). Type IV: y_k = 2 sum x_j sin(pi(2k+1)(2j+1)/4n). |
| `inverse_dst(y, type)` | The inverse of `dst` of the same type. It divides by 2(n+1) for type I, and by 2n otherwise. |
| `hartley(x)` | H_k = sum x_j (cos + sin)(2 pi jk/n). Not normalized; applying it twice multiplies by n. |
| `chirp_z(x, m, w, a)` | X_k = sum_j x_j a^(-j) w^(jk), for k from 0 to m-1, as `scipy.signal.czt`. With |w| = |a| = 1 it runs through an FFT. |
| `goertzel(x, frequency)` | The sum of x_j exp(-2 pi i f j) for one frequency `f` in cycles per sample. Uses Reinsch's form of the Goertzel recurrence, which is accurate near f = 0 and f = 1/2. |
| `sliding_dft(x, window)` | For every full window, the `dft` of its samples: `frames[t][k]`. The recurrence restarts every `window` frames to bound the drift. |
| `analytic_signal(x)` | x + i H(x), with the negative frequencies removed, as `scipy.signal.hilbert`. |
| `hilbert_transform(x)` | The imaginary part of `analytic_signal`. |
| `ntt(x, p)` | X_k = sum_j x_j g^(jk) mod p, exactly, where g is a root of unity of order n. The root is the first h^((p-1)/n) of order n for h = 2, 3, ... |
| `inverse_ntt(spectrum, p)` | The inverse of `ntt`, including the factor 1/n mod p. |
| `exact_convolution(a, b)` | The linear convolution of two integer sequences, exact. It is computed modulo three NTT primes and combined by the Chinese remainder theorem. |
| `walsh_hadamard(x)` | The Walsh-Hadamard transform in natural (Sylvester) order, not normalized. The length must be a power of two. |
| `inverse_walsh_hadamard(y)` | The inverse, divided by n. |
| `fractional_fourier(x, order)` | The discrete fractional Fourier transform of order `a` of Candan, Kutay and Ozaktas. It is unitary and additive in `a`; order 1 is the `dft` divided by sqrt(n); indices are circular about 0. It is built from eigenvectors of the matrix that commutes with the `dft`. O(n^3). |
| `nufft_type1(points, strengths, modes)` | F_m = sum_j strengths_j exp(-i m points_j), for m = -floor(modes/2) and the following integers, `modes` of them in all. Returns a `NonUniformResult`. |
| `nufft_type2(coefficients, points)` | f_j = sum_m coefficients_m exp(+i m points_j), with m numbered as in `nufft_type1`. Returns a `NonUniformResult`. |
| `circular_convolution(a, b)` | c_k = sum_j a_j b_((k-j) mod n). Unnormalized; equal lengths. |
| `circular_correlation(a, b)` | c_k = sum_j a_((j+k) mod n) b_j. Unnormalized; equal lengths. |
| `correlation(a, b)` | The full linear cross-correlation: c_i = sum_j a_(j+l) b_j with lag l = i - (b.size() - 1), as `scipy.signal.correlate` in full mode. |
| `overlap_add(x, h, block)` | The linear convolution of `x` and `h`, processing `x` in blocks of `block` samples. |

Linear convolution of two `double` sequences is `nimblecas::convolve`, in [`fft`](fft.md).

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An empty input; a NaN or infinite value; a wrong length or shape; a spectrum with no real inverse; points with a magnitude above 4 pi in `nufft_type1`; for `ntt`, a `p` that is not a prime below 2^32, an `n` that is not a power of two dividing p - 1, or a value `x_j` not below `p`. |
| `not_implemented` | A length above 2^24, or above 2^21 for the cosine and sine transforms; `fractional_fourier` on more than 256 samples, or a failed eigenvector check; `chirp_z` with more than 2^24 terms; `sliding_dft` with more than 2^24 values; `exact_convolution` with more than 2^24 output terms. |
| `overflow` | A result that does not fit a `double`. For `exact_convolution`: an entry that does not fit `int64`, or `min(length) * max|a| * max|b|` of 2^84 or more, beyond which the three primes do not determine the result. |

## Example

The values are those checked in `tests/transforms_tests.cpp`: the Hartley transform of 1, 2, 3, 4,
and the exact convolution of `1 - 2x + 3x^2` with `4 + 5x`.

```cpp
using namespace nimblecas::transforms;
const auto h = hartley(std::vector<double>{1.0, 2.0, 3.0, 4.0});   // {10, -4, -2, 0}
const auto c = exact_convolution(std::vector<std::int64_t>{1, -2, 3},
                                 std::vector<std::int64_t>{4, 5});  // {4, -3, 2, 15}
```

## See also

- [`fft`](fft.md), the power-of-two and Bluestein transforms and `convolve`
- [Documentation hub](../Index.md)
