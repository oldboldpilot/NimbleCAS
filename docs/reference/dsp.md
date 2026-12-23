# `nimblecas.dsp` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/dsp/dsp.cppm` · Tests: `tests/dsp_tests.cpp`

Classical DSP filter design and filtering primitives: windowed FIR design, bilinear
Butterworth and Chebyshev Type I IIR biquad cascades, Direct Form II filtering, and
frequency response evaluation.

```cpp
import nimblecas.dsp;
```

Depends on [`core`](core.md).

## Honesty boundary

All routines are **numerical (`double`)**. Out-of-range normalised frequencies (outside
$(0, 1)$), even FIR tap counts, zero filter order, or singular denominators return
`MathError::domain_error` / `MathError::division_by_zero`.

Limits and ranges: NaN or infinite inputs are `domain_error`; a result that leaves the range of a
double is `overflow`; more than 2²² taps or window points, a filter order above 1000, or more than
2³⁰ multiply-adds in a filter or response is `not_implemented`. A cutoff or ripple so extreme that
a section has no gain left in double precision is `domain_error`.

## API

| Symbol | Role |
| :--- | :--- |
| `fir_window` | Rectangular, Hann, Hamming, and Blackman windows. |
| `fir_lowpass` / `fir_highpass` / `fir_bandpass` | Windowed-sinc odd-tap FIR filter design. |
| `butterworth_lowpass` / `chebyshev1_lowpass` | Pre-warped bilinear IIR lowpass `BiquadSection` cascades. |
| `fir_filter` / `biquad_filter` | Time-domain FIR and Direct Form II Transposed SOS filtering. |
| `freqz` / `freqz_sos` | Complex frequency response $H(e^{j\omega})$. |

## See also

- [Documentation hub](../Index.md) · [`fft`](fft.md) · [`wavelets`](wavelets.md)
