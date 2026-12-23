# `nimblecas.filters` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/filters/` · Tests: `tests/filters_tests.cpp`, `tests/fuzz/filters_fuzz.cpp`

Windows, IIR and FIR design, filter forms and conversions, responses, stability, filtering,
rate conversion and two-channel banks. The smaller [`dsp`](dsp.md) keeps its own basic designs.

```cpp
import nimblecas.filters;
```

Frequencies of digital filters are fractions of the Nyquist frequency in (0, 1); responses take
radians per sample. Digital coefficients are in powers of z^-1; analog ones (the input of
`impulse_invariance`) in descending powers of s.

## Limits

- Numerical (`double`), except `jury_stable` and `jury_stable_exact`, which decide exactly.
- IIR order at most 64 (Bessel 40). Use sections: the expanded form loses all digits at high
  orders, and `zpk_to_transfer` returns `inexact` when it cannot reproduce the response.
- `design_iir` returns `inexact` when a pole is within 1e-12 of the unit circle.
- `iir_order` gives a sufficient order; for bandstop not necessarily the smallest.
- `impulse_invariance` needs distinct poles (`not_implemented` otherwise), at most 24.
- `fir_minimax` handles piecewise constant targets and symmetric filters (no differentiators or
  Hilbert transformers). It returns taps only when their weighted error is certified to be within
  1.01 of the optimum, otherwise `not_converged`; very long filters with wide gaps can fail.
- `fir_least_squares` takes odd lengths only and returns `not_converged` on an ill-conditioned
  system.

## API

| Function | Purpose |
| :--- | :--- |
| `hann_window`, `hamming_window`, `blackman_window`, `blackman_harris_window`, `nuttall_window`, `flat_top_window`, `kaiser_window`, `tukey_window`, `gaussian_window`, `chebyshev_window` | Symmetric windows. |
| `dpss_windows` | Prolate spheroidal tapers and their concentrations. |
| `analog_prototype`, `to_lowpass`, `to_highpass`, `to_bandpass`, `to_bandstop`, `bilinear_transform` | Analog prototypes and maps. |
| `design_iir`, `iir_order`, `impulse_invariance`, `notch_filter`, `peak_filter` | Digital IIR design. |
| `zpk_to_transfer`, `transfer_to_zpk`, `zpk_to_sections`, `sections_to_zpk`, `transfer_to_state_space`, `state_space_to_transfer` | Conversions. |
| `sections_response`, `zpk_response`, `transfer_response`, `state_space_response`, `group_delay`, `impulse_response` | Responses. |
| `jury_stable`, `jury_stable_exact`, `sections_stable`, `minimum_phase` | Stability and phase. |
| `reflection_coefficients`, `from_reflection_coefficients`, `lattice_fir`, `lattice_all_pole` | Lattices. |
| `filter_sections`, `steady_state`, `filter_forward_backward`, `filter_transfer` | Filtering with state. |
| `fir_from_window`, `fir_frequency_sampling`, `fir_least_squares`, `fir_minimax` | FIR design. |
| `savitzky_golay_coefficients`, `savitzky_golay` | Polynomial smoothing and differentiation. |
| `upsample_filter_downsample`, `polyphase_components`, `resample`, `decimate`, `interpolate` | Rate conversion. |
| `orthogonal_bank`, `check_bank`, `bank_analysis`, `bank_synthesis` | Two-channel banks. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; a cutoff outside (0, 1); order 0; edges out of order; roots without their conjugates. |
| `not_implemented` | Beyond the size limits above; Bessel order estimation. |
| `inexact` | Poles indistinguishable from the circle; an expanded form that lost its digits; a bank that does not reconstruct. |
| `not_converged` | Root finding or an iterative design did not reach its check. |
| `undefined_value` | A response at a pole; group delay at a zero or pole on the circle; no steady state. |
| `overflow` | A result outside the range of `double`. |

## Example

```cpp
using namespace nimblecas::filters;
const auto order = iir_order(Family::elliptic, Band::lowpass, 0.2, 0, 0.3, 0, 1.0, 40.0);  // 4
const auto f = design_iir({.family = Family::elliptic, .order = order->order, .low = order->low,
                           .passband_ripple_db = 1.0, .stopband_db = 40.0});
const auto sections = zpk_to_sections(*f);
const auto y = filter_sections(*sections, x, {});   // y->output, y->state
```

## See also

- [Documentation hub](../Index.md) · [`dsp`](dsp.md) · [`transforms`](transforms.md)
