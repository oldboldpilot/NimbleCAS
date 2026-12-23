# `nimblecas.nonparametric` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/nonparametric/nonparametric.cppm` and `ranks.cpp`, `fit.cpp`

Rank tests, goodness of fit, rank correlation, exact tests for tables, permutation and bootstrap
methods, kernel density estimates and the empirical distribution.

```cpp
import nimblecas.nonparametric;
```

Depends on [`statbase`](statbase.md), [`special`](special.md) and [`rng`](rng.md).

## Limits

- IEEE double arithmetic. An exact p-value is the null distribution summed in double.
- Exact p-values exist up to these sizes, else `not_implemented`: Mann-Whitney `|x| |y| <= 2500`
  and `|x| + |y| <= 600`; signed rank 500; Kruskal-Wallis and Friedman 2e6 assignments; one-sample
  Kolmogorov-Smirnov `n <= 10000`; two-sample `|x| |y| <= 4e6`; Spearman `n <= 10`; Kendall
  `n <= 500` without ties, 10 with; Fisher r x c 5e6 enumeration steps.
- The one-sample Kolmogorov-Smirnov p-value uses twice the one-sided tail when it is below 1e-6
  (relative error of the order of p^3), and when `n d > 150`.
- The two-sample exact distribution assumes continuous data; with ties it is conservative.
- Approximations, not exact: Anderson-Darling against a given distribution (Marsaglia and
  Marsaglia, absolute error about 2e-6 for `n >= 8`; agreement with simulation was checked to
  about 1e-3), Anderson-Darling normality (D'Agostino and Stephens, two or three digits),
  Shapiro-Wilk p-values (Royston).
- Random methods draw from `nimblecas.rng`: a seed gives the same result on every platform.

## API

| Name | Result |
| :--- | :--- |
| `mann_whitney`, `wilcoxon_signed_rank`, `sign_test` | Two-sample and one-sample location. |
| `kruskal_wallis`, `friedman` | Several groups; blocked design. |
| `runs_test` | Wald-Wolfowitz runs about a threshold. |
| `ks_one_sample`, `ks_two_sample` | Kolmogorov-Smirnov. |
| `anderson_darling`, `anderson_darling_normal`, `shapiro_wilk` | Goodness of fit and normality. |
| `spearman`, `kendall` | Rank correlation with p-values. |
| `fisher_exact`, `fisher_exact_table`, `mcnemar`, `cochran_q` | Tables and matched binary data. |
| `permutation_test`, `mean_difference` | Exact or Monte Carlo two-sample permutation test of any statistic. |
| `bootstrap_interval` | Percentile, basic and BCa intervals. |
| `kernel_bandwidth`, `kernel_density` | Gaussian kernel; Silverman, Scott or cross-validation. |
| `empirical_distribution` | Step function with Dvoretzky-Kiefer-Wolfowitz band. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Empty or too small sample, non-finite data, unequal lengths, a `cdf` that is not one. |
| `undefined_value` | All values tied or zero, a constant sample, a statistic of a resample that is not finite. |
| `not_implemented` | An exact p-value beyond the sizes above. |
| `overflow` | A finite input without a finite result. |

## Example

```cpp
const auto r = fisher_exact(8, 2, 1, 5).value();
// statistic (odds ratio) 20, p_value 0.034965...
const auto m = mann_whitney(std::vector<double>{1, 2, 2, 3, 5, 7},
                            std::vector<double>{2, 4, 4, 6, 8, 9, 10}).value();
// statistic 9, p_value 0.090909..., exact
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md)
- [`hyptest`](hyptest.md)
- [Documentation hub](../Index.md)
