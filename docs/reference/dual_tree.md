# `nimblecas.dual_tree` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/dual_tree/` · Tests: `tests/dual_tree_tests.cpp`, `tests/fuzz/dual_tree_fuzz.cpp`

An ordinary wavelet transform changes strongly when the signal is shifted by one sample. This module runs two
of them side by side, with filters half a sample apart, and joins their real coefficients to one complex
coefficient. Its absolute value hardly changes with a shift, and its phase follows the shift. The transform has
twice as many real numbers as a signal and four times as many as an image. In an image it tells six directions
apart, where an ordinary transform tells three.

```cpp
import nimblecas.dual_tree;
```

## Conventions

K is the number of vanishing moments of both filters, L the flatness of the delay between them.

- The filters of a pair have 2(K + L) taps. Of all filters with the same absolute frequency response they are
  those with the zeros within the unit circle (minimum phase).
- Tree a uses the filter `first` on level 1 and `low_a` on the others. Tree b uses `first` one sample later, then `low_b`.
- A coefficient is the sum of the signal times (psi_a + i psi_b) / sqrt(2). To see a wavelet, reconstruct a
  pyramid with a single coefficient 1 (psi_a / sqrt(2)) or i (psi_b / sqrt(2)).
- The signal is continued periodically. Every level halves the length. `details` starts with the finest level.
- An image is transformed along its columns and its rows. For each level the bands 0, 1 hold structures near the
  vertical, 2, 3 near the horizontal, 4, 5 diagonal ones. The first of each two has frequencies of the same sign
  along rows and columns, the second of opposite signs.

## Accuracy and limits

- The filters are computed with 512 bits and rounded once to `double`. K and L are 1 .. 12.
- A length is a positive multiple of 2^levels, with at most 32 levels.
- The energy is kept, and the inverse gives the signal back, as well as `first` is orthonormal. The tables of
  `wavelets` hold about ten digits.
- The part of the energy of psi_a + i psi_b at negative frequencies is about a sixth on level 1, whatever the
  filters. From level 2 on it is below 1e-5 for K = L = 4, and on level 3 below 1e-7 for K = L = 6.
- The energy of a step on level 3 changes by less than a tenth when the step moves (K = L = 6); with one tree
  alone it changes by more than a factor 2.
- The pairs agree with the published filters K = L = 3 and K = L = 4 in all products of their frequency
  responses. The published ones have other zeros, so single taps differ.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `HilbertPair` | Two orthonormal low-pass filters `low_a` and `low_b`; their wavelets are nearly Hilbert transforms of each other. |
| `DualTreeBank` | The first-level filter and the `HilbertPair` for subsequent levels. |
| `ComplexPyramid` | Complex coefficients at each level in `details` (finest first), and the final approximation in `approx`. |
| `OrientedPyramid` | Six oriented detail matrices for each level in `details` (finest first), and two approximation matrices in `approx`. |

### Functions

| Function | Meaning |
| :--- | :--- |
| `hilbert_pair(moments, flatness)` | A `HilbertPair` with K and L both in 1 .. 12. `domain_error` for any other value. |
| `dual_tree_bank(first, moments, flatness)` | A `DualTreeBank` from an orthonormal low-pass filter. `domain_error` if `first` is not orthonormal or moments/flatness are out of range. |
| `dual_tree_decompose(x, bank, levels)` | The `ComplexPyramid` from a signal using periodic continuation. `domain_error` for bad bank, non-finite signal, or levels not in 1 .. 32 with length divisible by 2^levels. `overflow` when a coefficient exceeds the range of `double`. |
| `dual_tree_reconstruct(pyramid, bank)` | The signal whose coefficients are nearest to the given ones: the inverse, when they come from a signal. `domain_error` when pyramid sizes do not match or contain non-finite values. `overflow` as above. |
| `dual_tree_decompose_2d(x, bank, levels)` | The `OrientedPyramid` from a matrix. `domain_error` for bad bank, non-finite matrix, or levels not in 1 .. 32 with both dimensions divisible by 2^levels. `overflow` when a coefficient exceeds the range of `double`. |
| `dual_tree_reconstruct_2d(pyramid, bank)` | The same for an `OrientedPyramid`. `domain_error` when pyramid structure is malformed. `overflow` as above. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Moments or flatness outside 1 .. 12; first filter not orthonormal; signal or matrix is non-finite; decomposition levels out of range; pyramid malformed or bank invalid. |
| `overflow` | A coefficient or reconstructed value exceeds the range of `double`. |

## Example

```cpp
using namespace nimblecas;
using namespace nimblecas::dual_tree;

const std::vector<double> x{0, 1, 4, 2, 2, 4, 1, 0, 1, 4, 2, 2, 4, 1, 0, 1};
const Result<ComplexPyramid> pyramid =
    wavelets::daubechies(2)
        .and_then([](const wavelets::FilterBank& f) { return dual_tree_bank(f.analysis_lo, 3, 3); })
        .and_then([&x](const DualTreeBank& bank) { return dual_tree_decompose(x, bank, 2); });
// details of 8 and 4 coefficients, approx of 4. The first coefficient is 0.22548 - 1.52452 i.
```

## See also

- [Documentation hub](../Index.md) · [`wavelets`](wavelets.md) · [`wavelet_design`](wavelet_design.md)
- Kingsbury, N. G. Complex wavelets for shift invariant analysis and filtering of signals. *Applied and Computational Harmonic Analysis* 10 (2001), 234–253.
- Selesnick, I. W. The design of approximate Hilbert transform pairs of wavelet bases. *IEEE Transactions on Signal Processing* 50 (2002), 1144–1152.
