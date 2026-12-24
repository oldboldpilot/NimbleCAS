# `nimblecas.regression` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/regression/regression.cppm` and `glm.cpp`, `anova.cpp`, `robust.cpp`

Generalized linear models, analysis of variance, linear contrasts, multiple comparisons, and
robust, quantile and penalized regression.

```cpp
import nimblecas.regression;
```

Depends on [`statbase`](statbase.md). Exact rational least squares is in
[`statinfer`](statinfer.md).

## Conventions

- A design matrix is used as given. Add an intercept column with `with_intercept`. `elastic_net`
  is the exception: it fits its own intercept, which is not penalized.
- A model is fitted by maximum likelihood, by iteratively reweighted least squares for the GLMs.
- Several functions return a certificate: a duality gap (a bound on how far the answer is from the
  best possible) for `quantile_regression` and `elastic_net`.

## Limits

- IEEE double arithmetic.
- GLM standard errors come from the expected information (Fisher scoring). The dispersion of the
  gaussian and gamma families is the Pearson chi-square over the residual degrees of freedom. AIC and
  BIC count the coefficients only.
- Separation is tested for binomial, poisson and negative binomial models with a non-identity link,
  by a linear feasibility problem in floating point. Data separated by less than about 1e-8 of their
  scale are not told apart from separated data.
- `robust_regression` with the bisquare loss is not convex. It returns the local solution reached from the Huber fit.
- The studentized range distribution is integrated by quadrature, with about 1e-10 relative accuracy in the upper tail.
- Size limits:
  - at most 200 groups for the studentized range;
  - at most 50 groups for `tukey_hsd` and `dunnett`;
  - at most 500 cells (a times b) for the two-way layout;
  - at most 5000 points for `theil_sen`.
- `dunnett` returns `not_implemented` when a group is more than 625 times as large as the control.

## API

### Generalized linear models

| Name | Meaning |
| :--- | :--- |
| `GlmFamily` | The distribution of the response: `gaussian`, `binomial`, `poisson`, `gamma` or `negative_binomial`. |
| `GlmLink` | The link between the mean and the linear predictor: `identity`, `log`, `logit`, `probit`, `cloglog` or `inverse`. |
| `GlmSpec` | `family`, `link` (must be allowed for the family), `shape` (the known shape k of a negative binomial, with variance mu + mu^2 / k; default 1), `weights` (one per observation, or empty for ones; for a binomial the response is a proportion and the weight is the number of trials), `offset` (added to the linear predictor, or empty), and `max_iterations` (1 to 100000, default 200; anything else is `domain_error`). |
| `GlmFit` | `coefficients`, `standard_errors`, `covariance` (dispersion times (X'WX)^-1), `linear_predictor`, `fitted` (the means), `response_residuals` (y - mu), `pearson_residuals`, `deviance_residuals`, `leverage`, `deviance`, `null_deviance` (of the intercept-only model with the same offset), `pearson_chi_square`, `dispersion` (1 for binomial, poisson and negative binomial), `log_likelihood`, `aic`, `bic`, `df_residual` and `iterations`. |
| `fit_glm(x, y, spec)` | The maximum likelihood `GlmFit`, by iteratively reweighted least squares with step halving. The allowed links are gaussian: identity, log, inverse; binomial: logit, probit, cloglog; poisson and negative binomial: log, identity; gamma: inverse, log, identity. The gaussian and gamma families need more observations with positive weight than coefficients. |
| `glm_separated(x, y, family)` | True when the likelihood has no maximum, because a direction of the coefficients separates the zeros and ones of the response (Albert and Anderson, 1984). `x` must have full column rank. For a binomial, `y` is in [0, 1]. |
| `glm_predict(x, coefficients, link)` | The predicted means for new rows, with no offset. |

### Analysis of variance

| Name | Meaning |
| :--- | :--- |
| `AnovaRow` | A row of a table: `source`, `sum_squares`, `df`, `mean_square`, `f` and `p_value`. The `f` and `p_value` are zero on the residual row. |
| `AnovaTable` | The `rows`. |
| `SampleGroups` | A list of groups, each a list of values. |
| `anova_one_way(groups)` | The one-way table, with a row per source (the groups) and a residual row last. Needs at least two non-empty groups and more observations than groups, and a positive residual sum of squares. |
| `TwoWayObservation` | One observation: the level `a` of the first factor and `b` of the second (counted from 0), and the value `y`. |
| `SumsOfSquares` | `sequential` (type I: A, then B given A, then A:B given both) or `hierarchical` (type II: A given B, B given A, then A:B given both). |
| `anova_two_way(data, type)` | Two factors with interaction, for unbalanced data. Rows are "A", "B", "A:B" and "residual". Every cell must have an observation, and one factor must have more than one per cell. |
| `RepeatedMeasuresAnova` | The `table` ("condition", "subject" without a test, and "residual"), the Greenhouse-Geisser `epsilon_greenhouse_geisser` and Huynh-Feldt `epsilon_huynh_feldt` (capped at 1), and the p-values for each correction. Multiply both degrees of freedom by epsilon to apply a correction. |
| `anova_repeated_measures(data)` | One within-subject factor. `data` has one row per subject and one column per condition, with at least 2 of each. |

### Contrasts and multiple comparisons

| Name | Meaning |
| :--- | :--- |
| `ContrastResult` | `estimate`, `standard_error`, `t`, `df`, `p_value` (two-sided, unadjusted) and `p_value_scheffe` (allowing for every contrast of the groups). |
| `linear_contrast(groups, c)` | The contrast sum c_i mean_i in a one-way layout, with the pooled variance. The c_i must sum to zero and not all be zero. |
| `PAdjust` | An adjustment: `bonferroni`, `holm`, `hochberg`, `benjamini_hochberg` or `benjamini_yekutieli`. |
| `adjust_p_values(p, method)` | The adjusted p-values, in the order of the input, each in [0, 1]. |
| `studentized_range_cdf(q, k, df)` | The distribution function of the studentized range of `k` standard normals, divided by an independent sqrt(chi^2_df / df). `df` may be infinity. `k` is from 2 to 200, and `df` at least 1. |
| `studentized_range_sf(q, k, df)` | One minus `studentized_range_cdf`, computed in the upper tail. |
| `studentized_range_quantile(p, k, df)` | The value q with the given `p`, which is from 1e-8 to 1 - 1e-8. |
| `PairComparison` | `first`, `second` (the two groups), `difference` (mean of first minus mean of second), `standard_error`, `p_value`, and the simultaneous interval `lower` and `upper`. |
| `tukey_hsd(groups, confidence)` | Tukey's honestly significant differences for every pair i < j. It uses Tukey-Kramer when the group sizes differ, which is conservative. `confidence` defaults to 0.95. |
| `dunnett(groups, control, confidence)` | Dunnett's two-sided comparison of every other group with `groups[control]`. In each result `second` is the control. |

### Robust, quantile and penalized regression

| Name | Meaning |
| :--- | :--- |
| `RobustLoss` | `huber` or `bisquare`. |
| `RobustFit` | `coefficients`, `standard_errors` (asymptotic, as Huber 1981, section 7.6), `weights` (psi(u) / u of the scaled residuals), the `scale` (median absolute residual divided by 0.6745), and `iterations`. |
| `robust_regression(x, y, loss, tuning)` | An M-estimate by reweighted least squares, with the scale estimated again at each step. A `tuning` of 0 or less means the usual 95 % efficiency constant: 1.345 for `huber` and 4.685 for `bisquare`. A scale of zero, which happens when half the points or more lie exactly on the fit, is `undefined_value`. |
| `QuantileFit` | `coefficients`, `objective` (the sum of the check-function residuals), `duality_gap` (the objective minus the value of a feasible dual point, so no coefficients do better by more than this), and `iterations`. |
| `quantile_regression(x, y, tau)` | Linear quantile regression for 0 < `tau` < 1, solved by exchange between vertices. |
| `least_absolute_deviations(x, y)` | `quantile_regression` at tau = 1/2. The `objective` is then half the sum of the absolute residuals. |
| `TheilSenFit` | `slope` (the median of the slopes of all pairs with different x) and `intercept` (the median of y - slope x). |
| `theil_sen(x, y)` | The Theil-Sen line of the points. At most 5000 points, since all pairs are formed. |
| `ElasticNetFit` | `intercept`, `coefficients`, `objective`, `duality_gap`, and `sweeps` (passes of the coordinate descent). |
| `elastic_net(x, y, lambda, alpha, fit_intercept, tolerance)` | Minimizes (1/2n) ||y - b0 - X b||^2 + lambda (alpha ||b||_1 + (1 - alpha)/2 ||b||^2) by coordinate descent, until the duality gap is at most `tolerance` times ||y - mean(y)||^2 / 2n. `lambda` is above 0, and `alpha` is from 0 (exclusive) to 1, where 1 is the lasso. Columns are not standardized. |
| `elastic_net_lambda_max(x, y, alpha, fit_intercept)` | The smallest `lambda` at which every coefficient of the elastic net is zero. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Shapes that do not match; non-finite input; a rank-deficient design; a response outside the family's support; a link the family does not have; empty cells or groups; a contrast whose weights do not sum to zero or are all zero; a p-value outside the range of its function; more than the size limits above. |
| `undefined_value` | Separation; a perfect fit in a gaussian or gamma model; no residual variation in an analysis of variance; a zero robust scale. |
| `not_converged` | An iteration ran out, or a quantile solution failed its certificate. |
| `not_implemented` | `dunnett` with a control group too small for the quadrature (more than 625 times as large as the control). |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `anova_one_way_and_contrast` and `tukey_and_dunnett` in `tests/regression_tests.cpp`.
The groups are `{6, 8, 4, 5, 3, 4}`, `{8, 12, 9, 11, 6, 8}` and `{13, 9, 11, 8, 7, 12}`.

```cpp
const std::vector<std::vector<double>> groups{
    {6, 8, 4, 5, 3, 4}, {8, 12, 9, 11, 6, 8}, {13, 9, 11, 8, 7, 12}};
const auto table = anova_one_way(groups).value();
// table.rows[0].sum_squares is 84 and its f is 9.264705882352942; its p_value is 0.0023987773293929083.
const auto pairs = tukey_hsd(groups).value();
// pairs[0].difference is -4, and its p_value is about 0.014.
```

## See also

- [`statbase`](statbase.md)
- [`statinfer`](statinfer.md), [`hyptest`](hyptest.md)
- [Documentation hub](../Index.md)
