# `nimblecas.filters` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/filters/` · Tests: `tests/filters_tests.cpp`, `tests/fuzz/filters_fuzz.cpp`

Digital filters: windows, IIR and FIR design, filter forms and conversions, responses, stability,
filtering, rate conversion and two-channel banks. The smaller [`dsp`](dsp.md) module keeps its own
basic designs.

```cpp
import nimblecas.filters;
```

Frequencies of digital filters are fractions of the Nyquist frequency, in (0, 1). Responses take
radians per sample. The coefficients of a digital transfer function are in powers of z^-1. The
analog coefficients (the input of `impulse_invariance`) are in descending powers of s.

## Forms

| Name | Meaning |
| :--- | :--- |
| `Zpk` | Zeros, poles and a `gain`: gain times the product of (z - zero) over the product of (z - pole). Complex roots come with their conjugates. |
| `Section` | One second-order section (a biquad): `b0`, `b1`, `b2` in the numerator and `a1`, `a2` in the denominator, of (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2). A filter is the product of its sections. Compares equal field by field. |
| `TransferFunction` | Coefficient lists `b` (numerator) and `a` (denominator). |
| `StateSpace` | A state-space model: `a` (a list of rows), `b`, `c` and `d`, with x' = A x + B u and y = C x + D u. One input and one output. |

## API

### Windows

Each window is symmetric, with `n` points (as `scipy.signal.windows` with `sym=True`). `n` is from 1 to 2^20,
and a window of one point is `{1}`.

| Function | Meaning |
| :--- | :--- |
| `hann_window(n)`, `hamming_window(n)`, `blackman_window(n)`, `blackman_harris_window(n)`, `nuttall_window(n)`, `flat_top_window(n)` | The named cosine-sum windows. |
| `kaiser_window(n, beta)` | I0(beta sqrt(1 - r^2)) / I0(beta), with `beta` from 0 to 700. |
| `tukey_window(n, alpha)` | Cosine tapers over the fraction `alpha` (0 to 1) of the window. |
| `gaussian_window(n, deviation)` | A Gaussian window with the given `deviation`. |
| `chebyshev_window(n, attenuation_db)` | Dolph-Chebyshev: side lobes at `-attenuation_db` dB, with the attenuation from 0 to 300 dB. `n` is at most 2^16. |
| `Tapers` | `tapers` (each of unit energy, most concentrated first) and `concentrations` (the fraction of energy inside [-W, W]). |
| `dpss_windows(n, half_bandwidth, count)` | Discrete prolate spheroidal sequences, with half bandwidth W = `half_bandwidth` / n. `count` is from 1 to n, `n` from 2 to 4096, and 0 < `half_bandwidth` < n/2. Even-numbered tapers sum to a positive number; odd ones start positive. |

### IIR design

| Name | Meaning |
| :--- | :--- |
| `Family` | The filter family: `butterworth`, `chebyshev1`, `chebyshev2`, `elliptic` or `bessel`. |
| `Band` | The band: `lowpass`, `highpass`, `bandpass` or `bandstop`. |
| `IirSpec` | What `design_iir` makes: `family`, `band`, `order` (of the analog prototype, 1 to 64; Bessel up to 40; default 2), `low` (the cutoff, or the lower edge of a band; default 0.5), `high` (the upper edge, for a band only), `passband_ripple_db` (chebyshev1 and elliptic; default 1), and `stopband_db` (chebyshev2 and elliptic; default 40). |
| `analog_prototype(family, order, passband_ripple_db, stopband_db)` | The lowpass prototype with its edge at 1 rad/s. Butterworth and Bessel are at -3 dB there; chebyshev1 and elliptic at the passband ripple; chebyshev2 at the stopband attenuation. The DC gain is 1, or 10^(-ripple/20) for an even order of chebyshev1 or elliptic. |
| `to_lowpass(prototype, frequency)` | Moves the lowpass prototype to a lowpass with the given edge. |
| `to_highpass(prototype, frequency)` | Moves it to a highpass. |
| `to_bandpass(prototype, centre, bandwidth)` | Moves it to a bandpass. |
| `to_bandstop(prototype, centre, bandwidth)` | Moves it to a bandstop. |
| `bilinear_transform(analog, rate)` | The bilinear map s = 2 rate (z - 1) / (z + 1), which turns an analog filter into a digital one. |
| `impulse_invariance(analog, period)` | A digital filter whose impulse response is the sampled analog one, h[n] = period h_a(n period). The analog filter needs more poles than zeros and distinct poles. At most 24 poles. |
| `design_iir(spec)` | A digital IIR filter as a `Zpk`: the prototype, then the band change with the frequency pre-warped, then the bilinear map. |
| `OrderEstimate` | `order`, and the edges `low` and `high` to give to `design_iir`. |
| `iir_order(family, band, pass_low, pass_high, stop_low, stop_high, passband_db, stopband_db)` | The smallest order, at most 64, that keeps the loss up to the passband edges within `passband_db` and is at least `stopband_db` beyond the stopband edges. The high edges are used by bandpass and bandstop only. Bessel has no estimate. For bandstop the order is sufficient but may not be the smallest. |
| `notch_filter(frequency, quality)` | A second-order notch (as scipy `iirnotch`), as a `Section`. |
| `peak_filter(frequency, quality)` | A second-order peak (as scipy `iirpeak`), as a `Section`. |

### Conversions

| Function | Meaning |
| :--- | :--- |
| `zpk_to_transfer(f)` | The coefficients of the expanded products. At most 64 roots. |
| `transfer_to_zpk(f)` | The roots of a transfer function, from its companion matrix. |
| `zpk_to_sections(f)` | The second-order sections, pairing each pole with the nearest zeros, the sharpest pair last. At most 256 poles. Needs no more zeros than poles. With a pole at the distance d from z = 1, the response near that point keeps about 1e-16 / d^2 of relative accuracy, because the coefficients are doubles. |
| `sections_to_zpk(sections)` | The `Zpk` of a list of sections. |
| `transfer_to_state_space(f)` | The controllable canonical form. `a[0]` must not be zero. |
| `state_space_to_transfer(s)` | The transfer function of a state-space model, from the characteristic polynomials of A and A - B C. At most 32 states. |

### Responses, stability and phase

| Function | Meaning |
| :--- | :--- |
| `sections_response(sections, omega)` | H(exp(i w)) at each frequency `omega` (radians per sample), for sections. |
| `zpk_response(f, omega)` | The same for a `Zpk`. |
| `transfer_response(f, omega)` | The same for a `TransferFunction`. |
| `state_space_response(s, omega)` | The same for a `StateSpace`. |
| `group_delay(sections, omega)` | The group delay in samples at each frequency. |
| `impulse_response(sections, count)` | The first `count` samples of the impulse response of the sections. |
| `jury_stable(denominator)` | Whether every root of the polynomial `a0 z^n + ... + an` lies strictly inside the unit circle. Jury's recursion, exact on the doubles given; `a0` must not be zero, and `n` is at most 32. |
| `jury_stable_exact(denominator)` | The same, on exact `Rational` coefficients. |
| `sections_stable(sections)` | Whether every section is stable. |
| `minimum_phase(f)` | The zeros outside the unit circle are reflected inside. The magnitude response does not change. |
| `reflection_coefficients(polynomial)` | The reflection coefficients of a polynomial a0 + a1 z^-1 + .... |
| `from_reflection_coefficients(k)` | The monic polynomial with these reflection coefficients. At most 256. |
| `lattice_fir(k, x)` | The FIR lattice A(z), filtering `x` from a state of rest. |
| `lattice_all_pole(k, x)` | The all-pole lattice 1 / A(z), filtering `x` from a state of rest. |

### Filtering

| Name | Meaning |
| :--- | :--- |
| `Filtered` | `output` (the filtered samples) and `state` (one pair per section, in direct form II transposed). |
| `filter_sections(sections, x, state)` | Filters `x` through the sections. An empty `state` means a state of rest. Passing the returned `state` to the next call continues the signal. |
| `steady_state(sections)` | The state that a long run of ones leaves (as scipy `sosfilt_zi`). Refused with a pole at z = 1. |
| `filter_forward_backward(sections, x)` | Filters forwards and backwards, with odd extension at both ends (as scipy `sosfiltfilt`). The result has zero phase and the squared magnitude. `x` must be longer than the extension, 3 (2 sections + 1 - m) samples, where m is the smaller of the numbers of sections with `b2 = 0` and with `a2 = 0`. |
| `filter_transfer(f, x)` | Filters `x` by the transfer function from a state of rest: y[n] = (sum b[k] x[n-k] - sum_{k>0} a[k] y[n-k]) / a[0]. |

### FIR design

| Function | Meaning |
| :--- | :--- |
| `fir_from_window(window, cutoffs, pass_zero)` | The window method (as scipy `firwin`): the ideal filter with these cutoffs, times `window`. The length of `window` is the number of taps. The result has gain 1 in the first passband. `pass_zero` says whether DC is passed. An even number of taps cannot pass the Nyquist frequency. |
| `fir_frequency_sampling(taps, frequencies, gains)` | Frequency sampling, as scipy `firwin2` with a Hamming window. The frequencies run from 0 to 1 and do not decrease. An even number of taps needs gain 0 at 1. |
| `fir_least_squares(taps, edges, desired, weights)` | A linear-phase filter with an odd number of taps (at most 513), which minimizes the weighted squared error over the bands (as scipy `firls`). `edges` are pairs of band edges, `desired` the value at each edge, and `weights` one per band. |
| `MinimaxFir` | `taps`; `extrema` (the frequencies where the weighted error alternates); `max_error` (the largest weighted error on the bands); and `lower_bound`, a value that the error alternates over at the extrema, so that by de la Vallee Poussin's theorem no filter of this length has a smaller maximum. |
| `fir_minimax(taps, edges, desired, weights)` | Parks and McClellan: a linear-phase filter with symmetric taps (2 to 257), a constant `desired` and `weights` per band. An even number of taps cannot have a band reaching 1 with a non-zero value. The taps are returned only when `max_error` is at most 1.01 times `lower_bound`; otherwise the result is `not_converged`. |

### Smoothing

| Function | Meaning |
| :--- | :--- |
| `savitzky_golay_coefficients(window, degree, derivative)` | The weights that give the `derivative`-th derivative at the centre of the least-squares polynomial of degree `degree`, fitted over `window` points. `window` is odd and at most 1001; `degree` is less than `window`. Used as a convolution, with unit sample spacing (as scipy `savgol_coeffs`). |
| `savitzky_golay(x, window, degree, derivative)` | The filter applied to `x` as scipy `savgol_filter` with mode "interp". At the ends the polynomial fitted to the first and last window is used. `x` must be at least as long as `window`. |

### Multirate

| Function | Meaning |
| :--- | :--- |
| `upsample_filter_downsample(h, x, up, down)` | Inserts `up` - 1 zeros between samples, filters with `h`, and keeps every `down`-th sample, in polyphase form (as scipy `upfirdn`). At most 2^24 output samples. |
| `polyphase_components(taps, count)` | The taps split into `count` phases: `taps[i]` goes to phase `i mod count`. |
| `resample(x, up, down)` | A rational change of rate by `up` / `down`, with a Kaiser lowpass (beta 5) and no delay (as scipy `resample_poly`). The result has ceil(n up / down) samples. `up` and `down` are at most 4096. |
| `decimate(x, q)` | Keeps every `q`-th sample, after a zero-phase Hamming lowpass of 20 q + 1 taps. |
| `interpolate(x, factor)` | `resample(x, factor, 1)`. |

### Two-channel filter banks

| Name | Meaning |
| :--- | :--- |
| `FilterBank` | The four filters: `analysis_low`, `analysis_high`, `synthesis_low` and `synthesis_high`. |
| `BankCheck` | How well a bank reconstructs: `delay` (in samples), `gain` (of the delayed copy of the input), `distortion` (the largest other coefficient of (H0 G0 + H1 G1) / 2), and `alias` (the largest coefficient of (H0(-z) G0 + H1(-z) G1) / 2). |
| `Subbands` | The `low` and `high` sub-band signals. |
| `orthogonal_bank(h0)` | A bank made from the low-pass filter `h0`: `synthesis_low` is `h0` reversed, `analysis_high` is (-1)^n `synthesis_low`, and `synthesis_high` is -(-1)^n `h0`. It reconstructs when `h0` is orthogonal to its even shifts. |
| `check_bank(bank)` | The `BankCheck` of a bank. |
| `bank_analysis(bank, x)` | Filters the whole signal, then keeps every second sample, for any length. Returns the two `Subbands`. |
| `bank_synthesis(bank, bands, length)` | `length` samples of the reconstruction, with the bank's delay and gain removed. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; a cutoff outside (0, 1); an order of 0; edges out of order; a `Section` or `Zpk` whose zeros have no conjugate pairs; a bandpass with `low` above `high`; a window size of 0. |
| `not_implemented` | A size above a limit stated above; a Bessel order above 40; an IIR order estimate that needs more than 64; `impulse_invariance` on more than 24 poles; `fir_least_squares` with more than 513 taps; `fir_minimax` with more than 257 taps; `savitzky_golay` with a window above 1001 or a degree above 24; `decimate` with q above 400. |
| `inexact` | A pole closer than 1e-12 to the unit circle (`design_iir`); an expanded form that does not reproduce the response to 1e-6 relative (`zpk_to_transfer`); a bank that does not reconstruct (`bank_synthesis`, relative error above 1e-9). |
| `not_converged` | A root finding, or an iterative design, did not reach its check. `fir_least_squares` on a singular system; `fir_minimax` when its error is not within 1.01 of the lower bound. |
| `undefined_value` | A response at a pole; a group delay at a zero or pole on the circle; no steady state with a pole at z = 1. |
| `overflow` | A result outside the range of `double`. |

## Limits

- Numerical (`double`), except `jury_stable_exact`, which works exactly on `Rational` coefficients,
  and `jury_stable`, which is exact on the doubles it is given.
- IIR order at most 64 (Bessel 40). Use sections for high orders: the expanded form loses digits, and
  `zpk_to_transfer` returns `inexact` when it cannot reproduce the response.
- `iir_order` gives a sufficient order. For bandstop it need not be the smallest.
- `fir_minimax` handles piecewise constant targets and symmetric filters. It does not design
  differentiators or Hilbert transformers. Very long filters with wide gaps between bands can fail
  with `not_converged`.
- `fir_least_squares` takes an odd number of taps only.

## Example

This is the test `filtering` in `tests/filters_tests.cpp`. The signal is the 24 samples `kSignal` of
that test, and the result is the forward-backward filtered signal.

```cpp
using RV = std::vector<double>;

const RV kSignal{1, 4, 2, 8, 5, 7, 1, 3, 9, 6, 2, 5, 8, 4, 1, 7, 3, 6, 2, 9, 5, 1, 4, 8};

using namespace nimblecas::filters;
const auto f = design_iir({.order = 3, .low = 0.4});   // Butterworth lowpass, the default family
const auto sections = zpk_to_sections(*f);
const auto y = filter_forward_backward(*sections, kSignal);
// y[0] is 1.0017992572417427, y[23] is 8.001427095765989.
```

## See also

- [Documentation hub](../Index.md) · [`dsp`](dsp.md) · [`transforms`](transforms.md)
