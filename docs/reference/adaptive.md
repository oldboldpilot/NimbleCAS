# `nimblecas.adaptive` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/adaptive/` · Tests: `tests/adaptive_tests.cpp`, `tests/fuzz/adaptive_fuzz.cpp`

Adaptive filters (filters whose weights change as data arrive), Wiener filters, a Kalman smoother,
detection, and analog and digital modulation. The Kalman filters themselves are in [`kalman`](kalman.md).

```cpp
import nimblecas.adaptive;
```

## Conventions

- The regressor at time n is u = (x[n], x[n-1], ..., x[n-taps+1]), with zeros before the start.
- `output[n]` = w^T u and `error[n]` = d[n] - `output[n]`. Both are taken before the weights are
  updated with sample n.
- `x` and `d` have the same length. `taps` is at most 1024 for `lms`, `nlms` and `affine_projection`,
  256 for `rls` and 512 for `wiener_fir`. The number of samples times `taps` is at most 2^26.

## Limits

- Numerical (`double`). The adaptive filters are real-valued.
- A filter that diverges ends in `overflow`.
- `am_demodulate` uses the envelope of the analytic signal. It is exact for periodic records whose
  message band lies below the carrier, and approximate near the ends otherwise.
- FM and PM are complex baseband only.
- `bit_error_rate` assumes white Gaussian noise, perfect timing and phase, and the Gray labelling of
  `constellation`. It is valid for an Eb/N0 from -30 to 40 dB. PSK is computed by a Simpson rule with 8192 steps.
- The smoother takes a constant model, with a state dimension up to 16 and at most 2^16 measurements.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `Adaptation` | `output`, `error` and the `weights` after the last sample. |
| `Detector` | The `threshold` and the `detection_probability`. |
| `Scheme` | A modulation family: `ask`, `psk` or `qam`. |

### Adaptive filters

| Function | Meaning |
| :--- | :--- |
| `lms(x, d, taps, step)` | Least mean squares: w += step e u, with `step` above 0. |
| `nlms(x, d, taps, step, regularization)` | Normalized LMS: w += step e u / (regularization + u^T u). `step` is from 0 to 2 (exclusive), and `regularization` is above 0. |
| `affine_projection(x, d, taps, order, step, regularization)` | Affine projection over the last `order` regressors (1 to 32), as columns of a matrix U: w += step U (U^T U + regularization I)^-1 (d - U^T w). Order 1 is `nlms`. |
| `rls(x, d, taps, forgetting, delta)` | Exponentially weighted recursive least squares, in the inverse square-root (QR) form, which keeps the inverse correlation matrix positive definite. `forgetting` is from 0 (exclusive) to 1, and `delta` is above 0. After n samples the weights minimize the sum of forgetting^(n-1-i) e_i^2 plus forgetting^n delta |w|^2. |

### Wiener filtering

| Function | Meaning |
| :--- | :--- |
| `wiener_fir(x, d, taps)` | The FIR Wiener filter from the biased correlation estimates of the two records. `taps` is at most 512. `not_converged` when the autocorrelation matrix of `x` is numerically singular. |
| `wiener_gain(signal_power, noise_power)` | S / (S + N) at each frequency, for non-negative power spectra. The gain is 0 where both are 0. |

### Kalman smoother

| Function | Meaning |
| :--- | :--- |
| `kalman_smoother(initial, measurements, f, h, q, r)` | Rauch-Tung-Striebel smoothing of the linear model of [`kalman`](kalman.md). `initial` is the state before the first measurement, and each measurement follows one prediction. The covariances use the Joseph form. Returns the smoothed `KalmanState` values. |

### Detection

| Function | Meaning |
| :--- | :--- |
| `matched_filter(x, pattern)` | y[n] = sum_k template[k] x[n - m + 1 + k], for n from 0 to size(x) + m - 2. A copy of the pattern that starts at sample s peaks at n = s + m - 1. This is `correlation` of [`transforms`](transforms.md). |
| `neyman_pearson(false_alarm, signal_energy, sigma)` | For a known signal of the given energy in white Gaussian noise of deviation `sigma`: the detector compares sum x[n] s[n] with the threshold. `false_alarm` is between 0 and 1 (exclusive). |
| `energy_detector(false_alarm, samples, snr)` | For a white Gaussian signal of power `snr` times sigma^2: compares sum x[n]^2 / sigma^2 with the threshold, which follows a chi-square distribution with `samples` degrees of freedom. `samples` is at most 65536, and `false_alarm` is from 1e-300 to 1 (exclusive). |

### Analog modulation

Carrier frequencies and deviations are in cycles per sample.

| Function | Meaning |
| :--- | :--- |
| `am_modulate(message, carrier, depth)` | (1 + depth m[n]) cos(2 pi carrier n). The magnitude of `depth` times the message is at most 1. |
| `am_demodulate(signal, depth)` | Recovers the message from the envelope of the analytic signal (see Limits). |
| `fm_modulate(message, deviation)` | Complex baseband exp(i phi), with phi[n] = 2 pi deviation times the running sum of the message. The magnitude of `deviation` times the message is below 1/2. |
| `fm_demodulate(signal, deviation)` | Recovers the message from the complex baseband signal. |
| `pm_modulate(message, index)` | Complex baseband exp(i index m[n]). The magnitude of `index` times the message is below pi. |
| `pm_demodulate(signal, index)` | Recovers the message from the complex baseband signal. |

### Digital modulation

| Function | Meaning |
| :--- | :--- |
| `constellation(scheme, m)` | The `m` points of a scheme. `ask` has bipolar amplitude levels on the real axis, with `m` = 2^k at most 256. `psk` has `m` = 2^k at most 64. `qam` is square, with `m` = 4, 16, 64, 256 or 1024. The labels are Gray codes, and the average symbol energy is 1. Point i carries the bits of i, most significant first. |
| `modulate(bits, scheme, m)` | Maps bits (0 or 1) to symbols. The number of bits is a multiple of log2 `m`. |
| `demodulate(symbols, scheme, m)` | Maps each symbol to the bits of the nearest point. |
| `bit_error_rate(scheme, m, ebn0_db)` | The exact bit error rate of this labelling in additive white Gaussian noise, with coherent nearest-point decisions, at Eb/N0 in decibels. |

### OFDM

| Function | Meaning |
| :--- | :--- |
| `ofdm_modulate(symbols, carriers, prefix)` | Each block of `carriers` symbols becomes its unitary inverse dft, preceded by a cyclic prefix of `prefix` samples. `prefix` is at most `carriers`, and at most 4096 carriers. The number of symbols is a multiple of `carriers`. |
| `ofdm_demodulate(signal, carriers, prefix, channel)` | Drops each prefix, transforms back and divides by the channel response. `channel` is the impulse response, of at most `prefix` + 1 taps. A carrier that the channel nulls is `undefined_value`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; wrong sizes; a parameter outside its range; a `bit_error_rate` Eb/N0 outside -30 to 40 dB; a bit that is not 0 or 1. |
| `not_implemented` | Beyond the size limits above (for example `energy_detector` above 65536 samples). |
| `not_converged` | A singular correlation, projection or predicted covariance matrix. |
| `undefined_value` | A carrier that the channel nulls (`ofdm_demodulate`); the phase of a zero sample. |
| `overflow` | A divergent filter, or a result outside the range of `double`. |

## Example

These values are checked in `tests/adaptive_tests.cpp`.

```cpp
using namespace nimblecas::adaptive;
const auto one = lms(std::vector<double>{1.0}, std::vector<double>{2.0}, 1, 0.25);
// one->weights is {0.5}, and one->error is {2.0}: one step by hand.
const auto b = energy_detector(1e-3, 10, 0.5);
// b->threshold is 29.58829844507442.
const auto ber = bit_error_rate(Scheme::psk, 2, 6.0);
// ber is 0.002388290780932806, the same as QPSK at 6 dB.
```

## See also

- [Documentation hub](../Index.md) · [`kalman`](kalman.md) · [`filters`](filters.md)
