# `nimblecas.spectra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/spectra/` · Tests: `tests/spectra_tests.cpp`, `tests/fuzz/spectra_fuzz.cpp`

Spectral estimation, subspace methods, time-frequency analysis, cepstrum, mel features and line
spectral frequencies. It builds on [`transforms`](transforms.md) and [`filters`](filters.md).

```cpp
import nimblecas.spectra;
```

## Normalization

- `periodogram`, `welch`, `bartlett`, `multitaper`, `cross_spectrum`: one-sided densities,
  power per unit frequency, without detrending (`scipy.signal` with `detrend=False`).
- `ar_spectrum`: 2 var / (rate |A|^2), not doubled at 0 and rate/2.
- `capon`: order / (rate a^H R^-1 a). `music`: a pseudospectrum without units.
- `lomb_scargle`: unnormalized, angular frequencies, as `scipy.signal.lombscargle`.
- `stft`: unnormalized dft of each windowed frame.
- `wigner_ville`: sum over tau of z[t+tau] conj z[t-tau] exp(-2 pi i tau k/n); bin k is the
  frequency k rate/(2n).

## Limits

- Numerical (`double`); at most 2^20 samples, less where a method is quadratic or cubic.
- Real signals only.
- The subspace methods assume real sinusoids in white noise and return `not_converged` when the
  signal subspace does not stand out. They do not choose the number of sinusoids.
- `covariance_method` and `modified_covariance` may give unstable models.
- `complex_cepstrum` unwraps the phase from the samples given; a phase that turns faster than
  0.9 pi per bin is `not_converged`, but a turn of almost 2 pi per bin cannot be seen.
- The Wigner-Ville distribution has cross terms between components; smoothing reduces them.
- `reassigned_spectrogram` uses a Gaussian window.

## API

| Function | Purpose |
| :--- | :--- |
| `periodogram`, `welch`, `bartlett`, `multitaper`, `lomb_scargle` | Non-parametric estimates. |
| `cross_spectrum`, `coherence` | Two signals. |
| `autocorrelation`, `levinson_durbin`, `yule_walker`, `burg`, `covariance_method`, `modified_covariance`, `ar_spectrum` | Autoregressive models and linear prediction. |
| `music`, `root_music`, `esprit`, `capon` | Subspace and minimum-variance methods. |
| `stft`, `inverse_stft`, `overlap_add_sums` | Short-time transform and its exact inverse. |
| `wigner_ville`, `smoothed_wigner_ville`, `reassigned_spectrogram` | Time-frequency distributions. |
| `real_cepstrum`, `complex_cepstrum`, `inverse_complex_cepstrum` | Cepstra. |
| `hertz_to_mel`, `mel_to_hertz`, `mel_filterbank`, `mel_cepstrum` | Mel features. |
| `line_spectral_frequencies`, `from_line_spectral_frequencies` | Line spectral pairs. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; wrong sizes; a sequence that is not positive definite; a polynomial that is not minimum phase. |
| `not_implemented` | Beyond the size limits. |
| `not_converged` | Dependent regressors; no clear signal subspace; phase that cannot be unwrapped. |
| `undefined_value` | A zero of the spectrum (cepstrum), a silent bin (coherence), a singular covariance (Capon), a sample no STFT window covers. |
| `overflow` | A result outside the range of `double`. |

## Example

```cpp
using namespace nimblecas::spectra;
const auto f = esprit(x, 12, 2, 1.0);        // two sinusoids at {0.11, 0.23} cycles per sample
const auto s = stft(x, window, 4);
const auto y = inverse_stft(*s, window);     // x again
```

## See also

- [Documentation hub](../Index.md) · [`transforms`](transforms.md) · [`filters`](filters.md)
