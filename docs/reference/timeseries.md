# `nimblecas.timeseries` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/timeseries/timeseries.cppm` and `series.cpp`, `state.cpp`

Time series: correlations, ARIMA and seasonal ARIMA by exact likelihood, GARCH, exponential
smoothing, unit root tests, vector autoregression, seasonal-trend decomposition and structural
models. A series is a list of values at equal time steps, oldest first.

```cpp
import nimblecas.timeseries;
```

Depends on [`statbase`](statbase.md) and [`optimize`](optimize.md). For exact rational autocovariances see
[`stochastic`](stochastic.md).

## Limits

- IEEE double arithmetic.
- Every maximization (`fit_arima`, `fit_garch`, `fit_structural`, and the smoothing constants) finds a
  local optimum. An estimate on the boundary has no standard errors.
- ARIMA state dimension is at most 40. Differencing is applied first, so the likelihood is that of the
  differenced series.
- Forecast variances take the parameters as known.
- `adf_test` takes at most 200 lagged differences.
- ADF reports MacKinnon (2010) critical values, and KPSS the asymptotic values of Kwiatkowski et al.
  (1992). Neither gives a p-value.
- `stl_decompose` evaluates the loess fit at every point, not by interpolation, so its values differ slightly from implementations that interpolate.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `LevinsonDurbin` | `coefficients` (of the highest order), `reflection` (the partial autocorrelations of orders 1 to p) and `error_variances` (orders 0 to p). |
| `PortmanteauTest` | `statistic`, `df` and `p_value`. |
| `ArimaOrder` | `p`, `d`, `q` (the ordinary orders), `seasonal_p`, `seasonal_d`, `seasonal_q`, `period` (at least 2 when a seasonal order is not zero), and `include_mean`. |
| `ArimaCoefficients` | `ar`, `ma`, `seasonal_ar`, `seasonal_ma`, the `mean` and the innovation `variance` (default 1). |
| `ArimaFit` | The `order` and `coefficients`; `standard_errors` (in the order ar, ma, seasonal_ar, seasonal_ma, mean; empty when the observed information is not positive definite); `log_likelihood`, `aic`, `bic`; and the `residuals`, one-step innovations scaled to the innovation variance. |
| `Forecast` | `mean` and `variance` for each step ahead. |
| `GarchCoefficients` | `mean`, `omega`, `alpha` (on the lagged squared errors) and `beta` (on the lagged variances). |
| `GarchFit` | `coefficients`, `log_likelihood`, and the conditional `variances`, one per observation. |
| `Seasonality` | `none`, `additive` or `multiplicative`. |
| `SmoothingSpec` | `trend`, `seasonality`, `period`, and the optional constants `alpha`, `beta` and `gamma` in [0, 1]. Constants left empty are chosen to minimize the sum of squared one-step errors. |
| `SmoothingFit` | The constants, the final `level`, `trend` and `seasonals` (the next `period` seasonal terms), `fitted` (one-step predictions), `first_fitted` (the index in the series of `fitted[0]`), `sum_squared_errors` and `seasonality`. |
| `Deterministic` | The deterministic terms of a unit root test: `none`, `constant` or `trend`. |
| `UnitRootTest` | `statistic`, the critical values `critical_1`, `critical_5` and `critical_10`, and `lags`. |
| `VarFit` | `lags`, `intercept`, `coefficients` (A_1 to A_p), `covariance` (divisor n - p - (k p + 1)), `residuals`, `log_likelihood` (conditional on the first p rows), `aic` and `bic`. |
| `VarForecast` | `mean` (one row per step) and `mean_square`, the error covariance for each step, with the parameters taken as known. |
| `GrangerTest` | `f`, `df1`, `df2` and `p_value`. |
| `Decomposition` | `trend`, `seasonal` and `remainder` (y - trend - seasonal). |
| `StlSpec` | `period`, `seasonal_window` (odd, at least 3; default 7), `trend_window` (odd; 0 means the usual 1.5 period / (1 - 1.5 / window)) and `robust_iterations`. |
| `StructuralModel` | `local_level` or `local_linear_trend`. |
| `StructuralVariances` | `observation`, `level` and `slope` (not used by the local level). |
| `StructuralFit` | `variances`, `log_likelihood` (of the observations after the diffuse ones, 1 or 2 of them), and the smoothed `level` and `slope` (empty for the local level). |

### Correlation

| Function | Result |
| :--- | :--- |
| `sample_autocovariance(x, max_lag)` | The autocovariances at lags 0 to `max_lag`, with divisor n. |
| `sample_acf(x, max_lag)` | The autocorrelations at lags 0 to `max_lag`. |
| `sample_pacf(x, max_lag)` | The partial autocorrelations by the Durbin-Levinson recursion. Element 0 is 1. |
| `levinson_durbin(autocovariance)` | The `LevinsonDurbin` for the Toeplitz Yule-Walker system of lags 0 to p. Refused (`domain_error`) when they are not positive definite. |
| `yule_walker_fit(x, p)` | The Yule-Walker AR(p) fit of x: x_t - mean = sum phi_i (x_(t-i) - mean) + e_t. |
| `ljung_box(x, lags, fitted)` | The Ljung-Box portmanteau test over lags 1 to `lags`, with `lags` - `fitted` degrees of freedom. |

### ARIMA

With w = (1 - B)^d (1 - B^s)^D y, the model is (1 - phi(B)) (1 - Phi(B^s)) (w - mean) = (1 + theta(B)) (1 + Theta(B^s)) e.

| Function | Result |
| :--- | :--- |
| `arima_log_likelihood(y, order, coefficients)` | The exact Gaussian log likelihood of the differenced series, by a Kalman filter started from the stationary distribution. Refused (`domain_error`) when the AR part is not stationary. |
| `fit_arima(y, order)` | The maximum likelihood `ArimaFit`, over stationary AR and invertible MA parts. It starts from zero and from a Yule-Walker start, and gives a local maximum. |
| `arima_forecast(y, order, coefficients, horizon)` | The `Forecast` of the next `horizon` values, with the parameters taken as known. |

### GARCH

| Function | Result |
| :--- | :--- |
| `garch_filter(y, coefficients)` | The conditional variances and the Gaussian log likelihood. The variances and squared errors before the sample are the sample mean of the squared errors. |
| `fit_garch(y, p, q, include_mean)` | The Gaussian quasi maximum likelihood GARCH(p, q) fit, with omega above 0, alpha and beta at least 0, and their sum below 1. `p` is the number of beta terms and `q` of alpha. A local maximum. |
| `garch_forecast(y, coefficients, horizon)` | The expected conditional variance for the next `horizon` steps. |

### Exponential smoothing

| Function | Result |
| :--- | :--- |
| `exponential_smoothing(y, spec)` | Simple, Holt (with a trend) and Holt-Winters (with seasons) smoothing. Without seasons the starting level is y0 and the starting trend y1 - y0, and predictions start at t = 1. With seasons, the starting level is the mean of the first season, the trend is the change in the season mean divided by the period, the seasonal terms are taken against that level, and predictions start at t = `period`. Two full seasons are needed. |
| `smoothing_forecast(fit, horizon)` | The forecasts of the next `horizon` values. |

### Unit roots

| Function | Result |
| :--- | :--- |
| `adf_test(y, lags, terms)` | The augmented Dickey-Fuller test: the t ratio of the lagged level, with `lags` lagged differences, and MacKinnon's (2010) finite-sample critical values. A statistic below a critical value rejects the unit root. `terms` defaults to `constant`. |
| `kpss_test(y, terms, lags)` | The KPSS stationarity test, with a Bartlett long-run variance over `lags` (default floor(4 (n/100)^(1/4))), and the asymptotic critical values of Kwiatkowski et al. (1992). A statistic above a critical value rejects stationarity. `terms` must be `constant` or `trend`. |

### Vector autoregression

| Function | Result |
| :--- | :--- |
| `fit_var(data, lags)` | The `VarFit` of a vector autoregression. `data` has one row per time and one column per variable. |
| `var_forecast(data, fit, horizon)` | The `VarForecast` for `horizon` steps ahead. |
| `granger_causality(data, lags, caused, causing)` | The F test of whether lags of the `causing` columns help predict the `caused` column, given lags of the other columns. Returns the `GrangerTest`. |

### Decomposition

| Function | Result |
| :--- | :--- |
| `stl_decompose(y, spec)` | Seasonal-trend decomposition by loess, after Cleveland et al. (1990): the `Decomposition` into trend, seasonal and remainder. |

### Structural models

| Function | Result |
| :--- | :--- |
| `structural_filter(y, model, variances)` | The filter and smoother with an exactly diffuse start, at the given variances. |
| `fit_structural(y, model)` | The `StructuralFit`, with the variances estimated from the data, and the smoothed states. |
| `structural_forecast(y, model, variances, horizon)` | The `Forecast` at the given variances. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A series that is too short; non-finite data; a bad order or option; a non-stationary AR part; autocovariances that are not positive definite; `kpss_test` with `terms` set to `none`. |
| `undefined_value` | A constant series; an exact fit; a quantity that does not exist for the data. |
| `not_converged` | A likelihood maximization that did not settle. |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `correlations` in `tests/timeseries_tests.cpp`.

```cpp
const std::vector<double> x{1, 2, 3, 4};
const auto g = sample_autocovariance(x, 3).value();  // {1.25, 0.3125, -0.375, -0.5625}
const auto r = sample_acf(x, 2).value();             // {1, 0.25, -0.3}
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md), [`optimize`](optimize.md)
- [`stochastic`](stochastic.md)
- [Documentation hub](../Index.md)
