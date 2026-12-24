# `nimblecas.multiwavelets` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/multiwavelets/` · Tests: `tests/multiwavelets_tests.cpp`, `tests/fuzz/multiwavelets_fuzz.cpp`

An orthogonal wavelet basis with one scaling function cannot be symmetric, short and continuous at the same time
(Haar is not continuous, all others are not symmetric). With several scaling functions, a multiwavelet, that is
possible. The filter coefficients are then small matrices, and a signal is first cut into cells of r samples.

The samples of each cell are changed into the r coefficients of a cell so that sampled polynomials of low degree
have no details. This change is not orthogonal; the transform of the coefficients is.

Legendre multiwavelets are piecewise polynomials with jumps, and their cells do not overlap. They suit integral
operators and signals with jumps, and the ends of a signal need no care.

```cpp
import nimblecas.multiwavelets;
```

## Conventions

r is the number of scaling functions (`multiplicity`). p is the number of vanishing moments (`moments`): all
polynomials of degree less than p have no details.

- phi(x) = sqrt(2) sum_k low[k] phi(2x - k) and psi(x) = sqrt(2) sum_k high[k] phi(2x - k), where phi and psi are
  vectors of r functions. All integer translates of all functions are orthonormal.
- The samples of a cell belong to the places (i + 1/2)/r, i = 0 .. r-1.
- Row n of a matrix of coefficients belongs to the cell n and has r numbers.
- The rows are continued periodically. Every level halves their number. `details` starts with the finest level.

## Accuracy and limits

- The filters of the three named bases are computed with 512 bits and rounded once to `double`.
- Sampled polynomials of degree less than min(p, r) have no details, except where the periodic continuation jumps
  within the reach of a filter. With Legendre multiwavelets there is no such place.
- The change from samples to coefficients loses digits when r is large, by the condition number of
  `from_samples`. Use few functions for samples.
- The number of cells is a positive multiple of 2^levels, with at most 32 levels.
- `multiwavelet_bank` takes up to 64 matrices of a size up to 32. It counts a detail of a power of x as 0 when it
  is below 1e-9 of its terms.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `MultiwaveletBank` | Scaling and wavelet filter matrices `low` and `high`, the number of functions `multiplicity` r, the number of vanishing moments `moments` p, and conversion matrices `from_samples` and `to_samples`. |
| `MultiPyramid` | Wavelet coefficients in `details` (finest level first), and the final scaling coefficients in `approx`. |

### Functions

| Function | Meaning |
| :--- | :--- |
| `multiwavelet_bank(low, high)` | The bank of given filters, with its moments and the change of samples. `domain_error` if the matrices differ in number or size, the translates are not orthonormal within 1e-9, the constants are not reproduced, or samples of polynomials do not determine the coefficients. |
| `geronimo_hardin_massopust()` | A predefined 2-function bank with continuous scaling functions and 2 moments. |
| `chui_lian()` | A predefined 2-function bank with one symmetric and one antisymmetric scaling function and 2 moments. |
| `legendre_multiwavelets(order)` | Legendre polynomials orthonormalized on [0, 1], r = order, p = order. `domain_error` for order not in 1 .. 20. The supports do not overlap. |
| `multiwavelet_coefficients(samples, bank)` | Rows of r coefficients from each cell of r samples. `domain_error` if the sample count is not a positive multiple of r or a sample is not finite. `overflow` as below. |
| `multiwavelet_samples(coefficients, bank)` | Samples from rows of r coefficients. `domain_error` if `coefficients` has the wrong multiplicity or contains non-finite values. |
| `multiwavelet_decompose(coefficients, bank, levels)` | A `MultiPyramid` from coefficients using periodic extension and given decomposition levels. `domain_error` if the row count is not a positive multiple of 2^levels, levels not in 1 .. 32, the multiplicity does not match, or any value is non-finite. `overflow` if a coefficient exceeds the range of `double`. |
| `multiwavelet_reconstruct(pyramid, bank)` | The coefficients from a `MultiPyramid`: the inverse. `domain_error` if pyramid structure is malformed or any value is non-finite. `overflow` if a value exceeds the range of `double`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Legendre order outside 1 .. 20; filter matrices not square, mismatched sizes, or not orthonormal; constants not reproduced; sample count not a positive multiple of r; decomposition levels outside 1 .. 32 or not dividing the row count; pyramid sizes inconsistent; any value is non-finite. |
| `overflow` | A coefficient or reconstructed value exceeds the range of `double`. |

## Example

```cpp
using namespace nimblecas;
using namespace nimblecas::multiwavelets;

const std::vector<double> samples{0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
const Result<MultiPyramid> pyramid = legendre_multiwavelets(2).and_then([&samples](const MultiwaveletBank& bank) {
    return multiwavelet_coefficients(samples, bank).and_then([&bank](const RealMatrix& c) { return multiwavelet_decompose(c, bank, 2); });
});
// Four cells of two samples. The samples lie on a line, so all details are 0 up to rounding.
```

## See also

- [Documentation hub](../Index.md) · [`wavelets`](wavelets.md) · [`dual_tree`](dual_tree.md) · [`interval_wavelets`](interval_wavelets.md)
- Geronimo, J. S., Hardin, D. P., and Massopust, P. R. Fractal functions and wavelet expansions based on
  several scaling functions. *Journal of Approximation Theory* 78 (1994), 373–401.
- Chui, C. K. and Lian, J. A study of orthonormal multi-wavelets. *Applied Numerical Mathematics* 20 (1996),
  273–298.
- Alpert, B. K. A class of bases in L² for the sparse representation of integral operators. *SIAM Journal on
  Mathematical Analysis* 24 (1993), 246–262.
