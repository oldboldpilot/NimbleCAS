# `nimblecas.spectra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/spectra/` · Tests: `tests/spectra_tests.cpp`, `tests/fuzz/spectra_fuzz.cpp`

Spectral estimation: estimates of how the power of a signal is spread over frequency. The module also has
subspace methods (which find sinusoids in noise), time-frequency distributions, cepstra (the
spectrum of a log spectrum), mel features and line spectral frequencies. It builds on
[`transforms`](transforms.md) and [`filters`](filters.md).

```cpp
import nimblecas.spectra;
```

Frequencies are in the units of the sampling rate `rate`. A sample spacing is 1 / `rate`. A power
spectral density is the power per unit of frequency.

## Normalization

- `periodogram`, `welch`, `bartlett`, `multitaper`, `cross_spectrum`: one-sided densities, without
  detrending (as `scipy.signal` with `detrend=False`, `scaling="density"`). The sum of power times
  the bin width is the mean square of the window-weighted signal.
- `ar_spectrum`: 2 variance / (rate times the squared modulus of A), not doubled at 0 and at rate / 2.
- `capon`: order / (rate a^H R^-1 a). `music` is a pseudospectrum, with no units.
- `lomb_scargle`: unnormalized, at angular frequencies, as `scipy.signal.lombscargle`.
- `stft`: the unnormalized dft of each windowed frame.
- `wigner_ville`: bin k is the frequency k rate / (2n).

## Limits

- Numerical (`double`). Inputs are real signals.
- A length of at most 2^20 samples. Some methods are smaller:
  - the covariance methods, `music`, `root_music`, `esprit` and `capon` take an order of at most 64 and at most 2^16 samples;
  - `levinson_durbin`, `yule_walker` and `burg` take an order of at most 512 (for `burg`, with `order` times the samples at most 2^26);
  - `multitaper` takes at most 4096 samples and 64 tapers;
  - `wigner_ville` takes `n` at most 2048;
  - `stft` takes a window length of at most 65536;
  - `reassigned_spectrogram` takes a window length of at most 4096;
  - `mel_filterbank` takes at most 512 filters and a length of at most 65536;
  - `line_spectral_frequencies` takes at most 64 coefficients.
- The subspace methods assume real sinusoids in white noise. They return `not_converged` when the
  signal subspace does not stand out. They do not choose the number of sinusoids.
- `covariance_method` and `modified_covariance` may give unstable models.
- `complex_cepstrum` unwraps the phase from the samples given. A phase that turns faster than 0.9 pi
  per bin is `not_converged`.
- The Wigner-Ville distribution has cross terms between components. Smoothing reduces them.
- `reassigned_spectrogram` uses a Gaussian window.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `Spectrum` | `frequencies` and `power`, one entry per frequency. |
| `Multitaper` | A `spectrum` and the `degrees_of_freedom` at each frequency. |
| `CrossSpectrum` | `frequencies` and the complex cross `power`. |
| `ArModel` | `coefficients` (1, a1, ..., ap: x[n] + a1 x[n-1] + ... = e[n]), `variance` of e, and the `reflection` coefficients (empty for the covariance methods). |
| `Stft` | `frames` (frames[m][k], for k from 0 to L/2), the `window_length` L, the `hop` and the `signal_length`. |
| `OverlapSum` | The `mean` of the sum of the shifted windows, its largest `deviation` from the mean, and the `smallest_square_sum` (the sum of their squares). Inversion needs that to be above 0. |
| `Reassigned` | The reassigned `times` (in samples), `frequencies` (cycles per sample) and `power`. |
| `Cepstrum` | The `values` and the `delay` (samples of linear phase removed before the logarithm). |

### Non-parametric estimates

| Function | Meaning |
| :--- | :--- |
| `periodogram(x, window, rate)` | The one-sided density of the windowed signal at frequencies k rate / n, for k from 0 to n/2. |
| `welch(x, window, overlap, rate)` | The average of the periodograms of segments of `window.size()` samples, overlapping by `overlap` samples. |
| `bartlett(x, segment, rate)` | `welch` with a rectangular window and no overlap. |
| `multitaper(x, half_bandwidth, tapers, rate)` | Thomson's estimate with `tapers` prolate sequences of half bandwidth `half_bandwidth` bins, with his adaptive weights. Gives the degrees of freedom at each frequency. |
| `lomb_scargle(times, values, angular_frequencies)` | The Lomb-Scargle periodogram of samples at arbitrary times, at the given angular frequencies (above 0). The mean is not removed. At most 2^24 products of the counts. |

### Two signals

| Function | Meaning |
| :--- | :--- |
| `cross_spectrum(x, y, window, overlap, rate)` | Welch's average of conj(X) Y, as `scipy.signal.csd` with `detrend=False`. |
| `coherence(x, y, window, overlap, rate)` | The squared magnitude of Sxy divided by Sxx times Syy, in [0, 1]. Needs at least two segments. A bin where a signal has no power is `undefined_value`. |

### Autoregressive models

| Function | Meaning |
| :--- | :--- |
| `autocorrelation(x, lags)` | sum over n of x[n] x[n+k], divided by N, for k from 0 to `lags`. The biased estimate. |
| `levinson_durbin(r)` | The model whose Toeplitz system is the autocorrelation `r[0 .. order]`. `order` is at most 512. Refused when `r` is not a positive definite sequence. |
| `yule_walker(x, order)` | `levinson_durbin` of the biased autocorrelation of `x`: the autocorrelation method of linear prediction. The model is stable. |
| `burg(x, order)` | Burg's method. It is stable, and better on short records. |
| `covariance_method(x, order)` | Least squares on the forward prediction errors. May be unstable. |
| `modified_covariance(x, order)` | Least squares on forward and backward errors together. |
| `ar_spectrum(model, frequencies, rate)` | The one-sided density 2 variance / (rate times the squared modulus of A) at the frequencies. |

### Subspace and minimum-variance methods

These take `sinusoids` real sinusoids in noise. They use the forward-backward covariance matrix of size
`order`, with 2 * sinusoids < `order` <= 64, and `x` longer than `order`. They return `not_converged`
when the signal subspace does not stand out.

| Function | Meaning |
| :--- | :--- |
| `music(x, order, sinusoids, frequencies, rate)` | MUSIC: 1 / (the projection of the steering vector on the noise subspace)^2 at each frequency. A pseudospectrum, not a power. |
| `root_music(x, order, sinusoids, rate)` | The frequencies from the roots of the noise polynomial, in ascending order. |
| `esprit(x, order, sinusoids, rate)` | The frequencies from the rotational invariance of the signal subspace, in ascending order. |
| `capon(x, order, frequencies, rate)` | Capon's minimum-variance estimate, order / (rate a^H R^-1 a). The covariance matrix R must be positive definite. |

### Short-time transform

| Function | Meaning |
| :--- | :--- |
| `stft(x, window, hop)` | The short-time Fourier transform. Each frame `m` is the unnormalized dft of the window times the samples around `m hop`, with zero outside the signal. Returns a `Stft`. |
| `inverse_stft(transform, window)` | The weighted overlap-add inverse. It is exact when the sum of the squared shifted windows is nowhere zero. Otherwise it is `undefined_value`. Also the least-squares inverse of a changed transform. |
| `overlap_add_sums(window, hop)` | The `OverlapSum` of a window at a hop. |

### Time-frequency distributions

| Function | Meaning |
| :--- | :--- |
| `wigner_ville(x)` | The Wigner-Ville distribution of the analytic signal z: W[t][k] = sum over tau of z[t+tau] conj(z[t-tau]) exp(-2 pi i tau k / n). The sum over k of W[t] is n times the squared modulus of z[t]. Rows are times, columns are frequencies k rate / (2n). `n` is at most 2048. |
| `smoothed_wigner_ville(x, time_window, lag_window)` | The same, smoothed by a lag window and a time window. Both have odd length and are centred. |
| `reassigned_spectrogram(x, length, deviation, hop, floor)` | The reassigned spectrogram (Auger and Flandrin), with a Gaussian window of `length` samples (odd) and the standard deviation `deviation`. One point per bin and frame is kept when its power is above `floor` times the largest. |

### Cepstrum

| Function | Meaning |
| :--- | :--- |
| `real_cepstrum(x)` | The inverse dft of the logarithm of the magnitude of X, of the same length. A zero of the spectrum is `undefined_value`. |
| `complex_cepstrum(x)` | The inverse dft of log X, with the phase unwrapped. `not_converged` when the phase turns too fast to unwrap from these samples. A signal whose mean is negative is refused (`domain_error`): negate it first. |
| `inverse_complex_cepstrum(c)` | The signal from a `Cepstrum`. |

### Mel features

| Function | Meaning |
| :--- | :--- |
| `hertz_to_mel(hertz)` | mel = 2595 log10(1 + f / 700). |
| `mel_to_hertz(mel)` | The inverse of `hertz_to_mel`. |
| `mel_filterbank(filters, length, rate, low, high)` | Triangles of peak 1, with centres equally spaced in mel from `low` to `high`, over the bins k rate / `length`, for k from 0 to length/2. |
| `mel_cepstrum(frame, filters, coefficients, rate)` | The unnormalized type-II cosine transform of the log mel energies of one frame. The energies are the power spectrum passed through the filterbank from 0 to rate / 2. |

### Line spectral frequencies

| Function | Meaning |
| :--- | :--- |
| `line_spectral_frequencies(a)` | The angles in (0, pi), ascending, of the roots of A(z) +- z^-(p+1) A(1/z). `a` must be monic (a0 = 1 after scaling) and minimum phase. At most 64 coefficients. |
| `from_line_spectral_frequencies(omega)` | The polynomial A(z) from its line spectral frequencies. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; wrong sizes; `levinson_durbin` on a sequence that is not positive definite; a polynomial that is not minimum phase; `complex_cepstrum` of a signal with a negative mean; `esprit` with an order too small for the sinusoids. |
| `not_implemented` | Beyond the size limits above. |
| `not_converged` | Dependent regressors; no clear signal subspace; a phase that cannot be unwrapped. |
| `undefined_value` | A zero of the spectrum (in `real_cepstrum`); a bin with no power (`coherence`); a singular covariance (`capon`); a sample that no `stft` window covers (`inverse_stft`). |
| `overflow` | A result outside the range of `double`. |

## Example

This is the test `subspace` in `tests/spectra_tests.cpp`. The signal is `tones(64)` of that test: two
sinusoids at 0.11 and 0.23 cycles per sample. With a rate of 100 the frequencies are in hertz.

```cpp
using RV = std::vector<double>;
constexpr double kPi = std::numbers::pi;

[[nodiscard]] auto tones(std::size_t n) -> RV {
    RV x;
    for (std::size_t i = 0; i < n; ++i) {
        const auto t = static_cast<double>(i);
        x.push_back(std::sin(2.0 * kPi * 0.11 * t + 0.4) + 0.7 * std::cos(2.0 * kPi * 0.23 * t));
    }
    return x;
}

using namespace nimblecas::spectra;
const auto hertz = esprit(tones(64), 12, 2, 100.0);   // {11.0, 23.0}, to 1e-6
```

For the short-time transform, the test `time_frequency` checks that `inverse_stft(*stft(x, window, hop), window)`
gives back `x` for several hops.

## See also

- [Documentation hub](../Index.md) · [`transforms`](transforms.md) · [`filters`](filters.md)
