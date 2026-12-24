# `nimblecas.survival` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/survival/survival.cppm` and `survival.cpp`

Survival analysis: the time until an event, such as a death or a failure, for subjects who may be
followed only for a while. The module has product-limit estimators, the log-rank test, Cox
proportional hazards and parametric fits. The data are right censored: a subject whose event was not
seen by the end of follow-up is censored at its last time.

```cpp
import nimblecas.survival;
```

Depends on [`statbase`](statbase.md) and [`special`](special.md).

## Conventions

- `times` are finite and not negative (positive for the parametric fits).
- `events[i]` is 1 for an observed event and 0 for right censoring at `times[i]`.

## Limits

- IEEE double arithmetic.
- Right censoring only.
- Intervals are pointwise: log-log for the survival function, and log for the cumulative hazard.
- `fit_cox` returns `undefined_value` when the likelihood is monotone, which means that a coefficient runs off to infinity.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `SurvivalStep` | One distinct event time: `time`, `at_risk` (the number at risk), `events` (the number of events), `estimate` (S(t) or H(t) from this time on), `variance` (Greenwood's, or the sum d / n^2 for the cumulative hazard), and the pointwise `lower` and `upper` limits. |
| `SurvivalCurve` | The `steps`, and the `median`: the first time at which S is at most 1/2, or nothing. |
| `LogRankResult` | `chi_square`, `df`, `p_value`, and for each group the `observed` and `expected` number of events. |
| `CoxTies` | How tied event times are treated: `breslow` or `efron`. |
| `CoxFit` | `coefficients`, `standard_errors`, Wald `p_values`, `log_likelihood`, `null_log_likelihood`, `likelihood_ratio` (chi-square with one degree of freedom per covariate), `iterations`, the `event_times`, and the cumulative `baseline_hazard` at zero covariates. |
| `ExponentialSurvivalFit` | `rate`, its `standard_error` and the `log_likelihood`. |
| `WeibullFit` | The `shape` and `scale` (with S(t) = exp(-(t / scale)^shape)), their standard errors `shape_error` and `scale_error`, and the `log_likelihood`. |

### Estimators

| Function | Result |
| :--- | :--- |
| `kaplan_meier(times, events, confidence)` | The product-limit estimate of the survival function, as a `SurvivalCurve` with a step at each distinct event time. `confidence` defaults to 0.95. |
| `nelson_aalen(times, events, confidence)` | The cumulative hazard, as a `SurvivalCurve`. Its `median` is left empty. |

### Tests and regression

| Function | Result |
| :--- | :--- |
| `log_rank(times, events, groups)` | The log-rank chi-square test. `groups[i]` is in 0 to k-1, every group must be present, and k is at least 2. |
| `fit_cox(times, events, covariates, ties)` | The Cox proportional hazards fit, by Newton-Raphson on the partial likelihood. `covariates` has one row per subject. `ties` defaults to `efron`. |
| `cox_log_likelihood(times, events, covariates, coefficients, ties)` | The partial log likelihood at the given coefficients. |

### Parametric fits

| Function | Result |
| :--- | :--- |
| `fit_exponential_survival(times, events)` | The maximum likelihood rate of an exponential model, with its standard error. |
| `fit_weibull(times, events)` | The maximum likelihood Weibull shape and scale, with their standard errors. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Lengths that differ; times that are negative, not finite or (for parametric fits) zero; indicators other than 0 and 1; a `groups` entry out of range; a bad option. |
| `undefined_value` | No events; a monotone Cox likelihood; a constant or collinear covariate; a degenerate parametric fit. |
| `not_converged` | Newton's iteration ran out. |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `kaplan_meier_and_nelson_aalen` in `tests/survival_tests.cpp`, which uses the test
data `kTimes` and `kEvents`. The fourth step of the curve is at time 4, with 16 at risk and 2 events.

```cpp
using Values = std::vector<double>;

const std::vector<int> kEvents {0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1};
const Values kTimes {6.0, 7.0, 3.0, 2.0, 12.0, 10.0, 1.0, 3.0, 24.0, 4.0, 4.0, 3.0, 1.0, 4.0, 1.0, 4.0, 2.0, 5.0, 1.0, 24.0, 5.0, 7.0, 1.0, 6.0, 1.0, 3.0, 1.0, 9.0, 12.0, 1.0};

const auto s = kaplan_meier(kTimes, kEvents).value();
const auto& k = s.steps[3];
// k.time is 4, k.at_risk is 16, k.events is 2, and k.estimate is 0.5409090909090909.
const auto none = kaplan_meier(std::vector<double>{1, 2}, std::vector<int>{0, 0});
// none is undefined_value: there are no events.
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md), [`special`](special.md)
- [Documentation hub](../Index.md)
