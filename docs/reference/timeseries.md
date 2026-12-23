# `nimblecas.timeseries` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/timeseries/timeseries.cppm` and `series.cpp`, `state.cpp`

Correlations, ARIMA and seasonal ARIMA by exact likelihood, GARCH, exponential smoothing, unit
root tests, vector autoregression, STL-like decomposition and structural models. Series are
equally spaced, oldest first.

```cpp
import nimblecas.timeseries;
```

Depends on [`statbase`](statbase.md) and [`optimize`](optimize.md).

## Limits

- IEEE double arithmetic.
- Every maximization (`fit_arima`, `fit_garch`, `fit_structural`, smoothing constants) finds a
  local optimum. An estimate on a boundary has no standard errors.
- ARIMA state dimension at most 40; the differencing is applied first, so the likelihood is that
  of the differenced series.
- Forecast variances take the parameters as known.
- ADF reports MacKinnon (2010) critical values and KPSS the asymptotic values of Kwiatkowski et
  al. (1992); no p-values. The values were checked by simulation to about 0.02.
- `stl_decompose` evaluates loess at every point, so it differs slightly from implementations
  that interpolate.

## API

| Name | Result |
| :--- | :--- |
| `sample_autocovariance`, `sample_acf`, `sample_pacf` | Sample correlations (divisor n). |
| `levinson_durbin`, `yule_walker_fit`, `ljung_box` | Autoregression from correlations; portmanteau test. |
| `arima_log_likelihood`, `fit_arima`, `arima_forecast` | (Seasonal) ARIMA. |
| `garch_filter`, `fit_garch`, `garch_forecast` | GARCH(p, q). |
| `exponential_smoothing`, `smoothing_forecast` | Simple, Holt, Holt-Winters. |
| `adf_test`, `kpss_test` | Unit root and stationarity tests. |
| `fit_var`, `var_forecast`, `granger_causality` | Vector autoregression. |
| `stl_decompose` | Trend, seasonal and remainder. |
| `structural_filter`, `fit_structural`, `structural_forecast` | Local level and local linear trend. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Too short a series, non-finite data, a bad order, a non-stationary AR part. |
| `undefined_value` | A constant series, an exact fit. |
| `not_converged` | A maximization that did not settle. |
| `overflow` | A finite input without a finite result. |

## Example

```cpp
const std::vector<double> x{1, 2, 3, 4};
const auto g = sample_autocovariance(x, 3).value();  // 1.25, 0.3125, -0.375, -0.5625
const auto r = sample_acf(x, 2).value();             // 1, 0.25, -0.3
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md)
- [`stochastic`](stochastic.md): exact rational autocovariances
- [Documentation hub](../Index.md)
