# `nimblecas.survival` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/survival/survival.cppm` and `survival.cpp`

Survival analysis of right censored data: product-limit estimators, the log-rank test, Cox
proportional hazards and parametric fits.

```cpp
import nimblecas.survival;
```

Depends on [`statbase`](statbase.md) and [`special`](special.md).

## Limits

- IEEE double arithmetic. Right censoring only; no left truncation, strata or time-varying
  covariates.
- Intervals are pointwise: log-log for the survival function, log for the cumulative hazard.
- `fit_cox` reports `undefined_value` when the likelihood is monotone (a coefficient runs off).

## API

| Name | Result |
| :--- | :--- |
| `kaplan_meier`, `nelson_aalen` | Step function with variance, interval and median. |
| `log_rank` | Chi-square test for k groups. |
| `fit_cox`, `cox_log_likelihood` | Breslow or Efron ties, standard errors, baseline hazard. |
| `fit_exponential_survival`, `fit_weibull` | Maximum likelihood with standard errors. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Unequal lengths, bad times or indicators, a bad option. |
| `undefined_value` | No events, a monotone likelihood, a constant or collinear covariate. |
| `not_converged` | Newton's iteration ran out. |
| `overflow` | A finite input without a finite result. |

## Example

```cpp
const std::vector<double> times{1, 2};
const auto r = kaplan_meier(times, std::vector<int>{0, 0});  // undefined_value: no events
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md)
- [Documentation hub](../Index.md)
