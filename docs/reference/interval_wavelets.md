# `nimblecas.interval_wavelets` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/interval_wavelets/` · Tests: `tests/interval_wavelets_tests.cpp`, `tests/fuzz/interval_wavelets_fuzz.cpp`

A wavelet transform of a finite signal that neither repeats the signal periodically nor extends it. Near the
ends special edge filters take the place of the interior filter, so n numbers become n coefficients. The
transform of the coefficients is orthogonal. For samples of a function the first and the last N numbers are
changed first, and then a polynomial of degree less than N has the details 0 up to the ends. The edge
filters are those of Cohen, Daubechies and Vial.

```cpp
import nimblecas.interval_wavelets;
```

## Conventions

N is the number of vanishing moments; the low-pass filter has 2N taps.

- Interior: the coefficient k of a band is the sum of `low[i] * x[2k - N + 1 + i]` over i, with `high` for the details.
- Edges: each end is counted from its outermost number inwards. Row k of `low` or `high` in `EdgeFilters`
  belongs to the edge function k with the support [0, N + k]. Its entries 0 .. N + 2k are the factors of the
  first numbers from that end; the entries behind are 0.
- Order in a band: left edge function 0 first, then 1 .. N-1, the interior, and the right edge
  functions N-1 .. 0. `details[l]` has n / 2^(l+1) entries, the finest level first.

## Accuracy and limits

- The filters are computed with 512 bits and rounded once to `double`.
- N is at most 10 (`kMaxMoments`).
- Every level halves an even length of at least 4N, so a signal has the length m 2^levels with m >= 2N.
- `EndValues::coefficients` is orthogonal, but a sampled polynomial has details at the ends.
- `EndValues::samples` is not orthogonal. The change of the ends has a condition number of about 3 for N = 2,
  150 for N = 4, 5e3 for N = 6 and 9e6 for N = 10, and as many digits are lost there. Use few moments for samples.
- A coiflet has fewer moments than half its length and is refused.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `EdgeFilters` | The edge scaling functions `low` (N x (3N - 1)), edge wavelets `high`, and the matrices `from_samples` and `to_samples` (each N x N) to convert between samples and edge coefficients. |
| `IntervalBank` | The number of `moments` N, the interior filter `low` (2N taps), the interior wavelet filter `high`, and the `EdgeFilters` for `left` and `right`. |
| `EndValues` | How to treat the first and last N signal values: `samples` (convert to edge coefficients, losing orthogonality) or `coefficients` (use directly, orthogonal). |

### Functions

| Function | Meaning |
| :--- | :--- |
| `interval_bank(low_pass)` | The `IntervalBank` from an orthogonal low-pass filter of 2N taps summing to √2, with N vanishing moments. The rounded taps are first made exact to 440 bits. `domain_error` for any other filter, `not_implemented` for N > `kMaxMoments`. |
| `interval_levels(n, moments)` | The maximum number of decomposition levels for a signal of n numbers with N moments: each halves an even length of at least 4N. |
| `interval_decompose(x, bank, levels, ends)` | The `wavelet_design::Pyramid` of the signal x using `levels` decomposition steps. `domain_error` unless 1 ≤ levels ≤ interval_levels(n, N) and all values are finite; `overflow` if intermediate values exceed double range. |
| `interval_reconstruct(pyramid, bank, ends)` | The signal from a `Pyramid`. `domain_error` when the lengths of the bands do not fit, `overflow` as above. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Filter length is odd or zero; filter values exceed 1 in magnitude; a coiflet; signal is non-finite; decomposition levels out of range; pyramid malformed or bank invalid. |
| `not_implemented` | N exceeds kMaxMoments (10). |
| `overflow` | A coefficient or a number of the signal exceeds the range of `double`. |

## Example

Haar has one moment and the taps 1/sqrt(2), 1/sqrt(2). The first line gives the approximation 4/sqrt(2),
12/sqrt(2) and the details -2/sqrt(2), -4/sqrt(2); the second gives the signal back.

```cpp
import nimblecas.wavelet_design;

using namespace nimblecas;
using namespace nimblecas::interval_wavelets;

const double r = std::numbers::sqrt2 / 2;
const std::vector<double> x{1, 3, 4, 8};
const Result<std::vector<double>> back = interval_bank(std::vector{r, r}).and_then([&x](const IntervalBank& bank) {
    return interval_decompose(x, bank, 1, EndValues::samples)
        .and_then([&bank](const wavelet_design::Pyramid& p) { return interval_reconstruct(p, bank, EndValues::samples); });
});
```

With three moments, from the filter of `wavelets`:

```cpp
import nimblecas.wavelets;

const Result<IntervalBank> bank = wavelets::daubechies(3).and_then([](const wavelets::FilterBank& f) { return interval_bank(f.analysis_lo); });
```

## See also

- [Documentation hub](../Index.md) · [`wavelets`](wavelets.md) · [`wavelet_design`](wavelet_design.md)
- Cohen, A.; Daubechies, I.; Vial, P. Wavelets on the interval and fast wavelet transforms. *Applied and Computational Harmonic Analysis* 1 (1993), 54–81.
