# `nimblecas.adaptive` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/adaptive/` · Tests: `tests/adaptive_tests.cpp`, `tests/fuzz/adaptive_fuzz.cpp`

Adaptive and Wiener filters, a Kalman smoother, detection, and analog and digital modulation.
The Kalman filters themselves are in [`kalman`](kalman.md).

```cpp
import nimblecas.adaptive;
```

## Limits

- Numerical (`double`), real-valued adaptive filters.
- `rls` uses the inverse QR form. A forgetting factor below 1 with an input that stops exciting
  the filter lets the inverse matrix grow until it overflows.
- `am_demodulate` uses the envelope of the analytic signal: exact for periodic records whose
  message band lies below the carrier, approximate at the ends otherwise. FM and PM are complex
  baseband only.
- `bit_error_rate` assumes white Gaussian noise, perfect timing and phase, and the Gray labelling
  of `constellation`. PSK values are a Simpson quadrature of Pawula's integral with 8192 steps.
- The smoother takes a constant model and state dimension up to 16.

## API

| Function | Purpose |
| :--- | :--- |
| `lms`, `nlms`, `affine_projection`, `rls` | Adaptive FIR filters: output, error, weights. |
| `wiener_fir`, `wiener_gain` | Wiener filtering. |
| `kalman_smoother` | Rauch-Tung-Striebel smoothing. |
| `matched_filter`, `neyman_pearson`, `energy_detector` | Detection. |
| `am_modulate`, `fm_modulate`, `pm_modulate` and their demodulators | Analog modulation. |
| `constellation`, `modulate`, `demodulate`, `bit_error_rate` | ASK, PSK and square QAM. |
| `ofdm_modulate`, `ofdm_demodulate` | Cyclic-prefix OFDM with a one-tap equalizer. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty, NaN or infinite input; wrong sizes; a parameter outside its range. |
| `not_implemented` | Beyond the size limits. |
| `not_converged` | A singular correlation, projection or predicted covariance matrix. |
| `undefined_value` | A carrier the channel nulls; the phase of a zero sample. |
| `overflow` | A divergent filter, or a result outside the range of `double`. |

## Example

```cpp
using namespace nimblecas::adaptive;
const auto f = rls(x, d, 3, 0.99, 1e-8);                    // f->weights: the plant
const auto p = bit_error_rate(Scheme::psk, 8, 6.0);         // 0.020481966...
const auto e = energy_detector(1e-3, 10, 0.5);              // threshold 29.588...
```

## See also

- [Documentation hub](../Index.md) · [`kalman`](kalman.md) · [`filters`](filters.md)
