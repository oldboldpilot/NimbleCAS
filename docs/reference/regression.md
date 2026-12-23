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

## Limits

- IEEE double arithmetic.
- A design matrix is used as given; add the intercept column with `with_intercept`. `elastic_net`
  is the exception: it fits its own unpenalized intercept.
- GLM standard errors come from the expected information (Fisher scoring). The dispersion of the
  gaussian and gamma families is Pearson chi-square over residual degrees of freedom; AIC and BIC
  count the coefficients only. The gamma log likelihood uses that dispersion.
- With the log link, a gamma model with responses that span more than about 6 magnitudes is sometimes
  refused with `not_converged`.
- Separation is tested for binomial, poisson and negative binomial models with a non-identity link
  by a linear feasibility problem in floating point. Data separated by less than about 1e-8 of
  their scale are not distinguished from separated data.
- `robust_regression` with the bisquare loss returns the local solution reached from the Huber fit.
- The studentized range and Dunnett probabilities are integrated numerically. They are checked
  against SciPy to about 1e-9 relative (1e-5 near 1e-8), and for two groups against Student's
  distribution up to 1e18 degrees of freedom. `dunnett` returns `not_implemented` when a
  group is more than 625 times as large as the control.
- At most 200 groups for the studentized range, 50 for `tukey_hsd` and `dunnett`, 500 cells for
  the two-way layout, 5000 points for `theil_sen`.

## API

| Name | Result |
| :--- | :--- |
| `fit_glm(x, y, spec)` | Coefficients, covariance, fitted values, residuals, leverage, deviances, log likelihood, AIC, BIC. Families gaussian, binomial (logit, probit, cloglog), poisson, gamma, negative binomial with known shape; prior weights and offset. |
| `glm_separated(x, y, family)` | Whether the maximum likelihood estimate fails to exist. |
| `glm_predict(x, coefficients, link)` | Means for new rows. |
| `anova_one_way(groups)` | Sums of squares, F, p. |
| `anova_two_way(data, type)` | Two factors with interaction, type I (`sequential`) or type II (`hierarchical`) sums of squares, unbalanced data allowed. |
| `anova_repeated_measures(data)` | One within-subject factor, with Greenhouse-Geisser and Huynh-Feldt corrections. |
| `linear_contrast(groups, c)` | Estimate, standard error, t, unadjusted and Scheffé p. |
| `adjust_p_values(p, method)` | Bonferroni, Holm, Hochberg, Benjamini-Hochberg, Benjamini-Yekutieli. |
| `studentized_range_cdf`, `_sf`, `_quantile` | Distribution of the studentized range. |
| `tukey_hsd(groups, confidence)` | All pairs (Tukey-Kramer), adjusted p and simultaneous intervals. |
| `dunnett(groups, control, confidence)` | Every group against a control. |
| `robust_regression(x, y, loss, tuning)` | Huber or bisquare M-estimate with MAD scale. |
| `quantile_regression(x, y, tau)` | Exact vertex solution with a duality gap. |
| `least_absolute_deviations(x, y)` | The case `tau = 1/2`. |
| `theil_sen(x, y)` | Median of pairwise slopes. |
| `elastic_net(x, y, lambda, alpha, ...)` | Lasso and elastic net by coordinate descent with a duality gap. |
| `elastic_net_lambda_max` | Smallest penalty that zeroes every coefficient. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Shapes that do not match, non-finite input, rank-deficient design, response outside the family's support, a link the family does not have, empty cells or groups, weights of a contrast not summing to zero. |
| `undefined_value` | Separation; a perfect fit in a gaussian or gamma model; no residual variation in an analysis of variance; zero robust scale. |
| `not_converged` | An iteration ran out, or a quantile solution failed its certificate. |
| `not_implemented` | `dunnett` with a very small control group. |
| `overflow` | A finite input without a finite result. |

## Example

```cpp
const std::vector<std::vector<double>> groups{
    {6, 8, 4, 5, 3, 4}, {8, 12, 9, 11, 6, 8}, {13, 9, 11, 8, 7, 12}};
const auto table = anova_one_way(groups).value();
// table.rows[0]: sum_squares 84, f 9.2647..., p_value 0.0023988
const auto pairs = tukey_hsd(groups).value();
// pairs[0]: difference -4, p_value 0.014
```

## See also

- [`statbase`](statbase.md)
- [`statinfer`](statinfer.md), [`hyptest`](hyptest.md)
- [Documentation hub](../Index.md)
