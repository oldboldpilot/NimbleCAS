# `nimblecas.nonparametric` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/nonparametric/nonparametric.cppm` and `ranks.cpp`, `fit.cpp`

Nonparametric statistics: tests that use ranks or counts instead of a distribution, goodness of fit,
rank correlation, exact tests for tables, permutation and bootstrap methods, kernel density
estimates and the empirical distribution. A nonparametric test does not assume that the data follow
a named distribution.

```cpp
import nimblecas.nonparametric;
```

The module uses [`statbase`](statbase.md). The implementation also uses [`special`](special.md) and
[`rng`](rng.md).

## Conventions

- `Alternative`: `two_sided`, `less` or `greater`. `greater` means that the first sample (or the
  association) tends to be larger.
- `PValueMethod`: `automatic` uses the exact method where this module can compute it at a moderate
  cost, and the asymptotic one otherwise. `exact` and `asymptotic` force one.
- A `RankTest` has the `statistic`, the `p_value`, and `exact`, which says whether the p-value is exact.

## Limits

- IEEE double arithmetic. An exact p-value is a finite sum over the null distribution, evaluated in double.
- Exact p-values exist only up to these sizes, and `not_implemented` is returned beyond them:
  - Mann-Whitney: `|x| |y| <= 2500` and `|x| + |y| <= 600`;
  - Wilcoxon signed rank: 500 non-zero differences;
  - Kruskal-Wallis and Friedman: 2e6 assignments;
  - one-sample Kolmogorov-Smirnov: `n <= 10000`;
  - two-sample Kolmogorov-Smirnov: `|x| |y| <= 4e6`;
  - Spearman: `n <= 10`;
  - Kendall: `n <= 500` without ties, and `n <= 10` with ties;
  - Fisher r x c: 5e6 enumeration steps.
- The one-sample Kolmogorov-Smirnov p-value uses twice the one-sided tail when that is below 1e-6, and
  when `n d > 150`.
- The two-sample exact distribution assumes continuous data. With ties it is conservative.
- These are approximations, not exact: Anderson-Darling against a given distribution (Marsaglia and
  Marsaglia 2004; absolute error about 2e-6 for `n >= 8`); Anderson-Darling normality (D'Agostino
  and Stephens, two or three digits); Shapiro-Wilk p-values (Royston).
- `shapiro_wilk` takes 3 to 5000 values. `runs_test` takes at most 100000 values.
- Random methods draw from [`rng`](rng.md), so a seed gives the same result on every platform.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `Alternative` | `two_sided`, `less` or `greater`. |
| `PValueMethod` | `automatic`, `exact` or `asymptotic`. |
| `RankTest` | `statistic`, `p_value` and `exact`. |
| `Cdf` | A function from a value to its cumulative probability, in [0, 1]. |
| `Statistic` | A function from one sample to a number. |
| `TwoSampleStatistic` | A function from two samples to a number. |
| `CountTable` | A table of integer counts, as a vector of rows. |
| `PermutationResult` | `statistic`, `p_value`, `exact` (true when every relabelling was visited) and `permutations` (the number of relabellings used). |
| `BootstrapMethod` | `percentile`, `basic` or `bca` (bias-corrected and accelerated). |
| `BootstrapInterval` | `estimate`, `lower`, `upper`, `standard_error` (of the resampled statistics), and for `bca` also `bias_correction` (z0) and `acceleration`. |
| `BandwidthRule` | `silverman`, `scott` or `cross_validation`. |
| `EmpiricalDistribution` | `points` (the distinct values, increasing), `cdf` (P(X <= point)), the band `lower` and `upper`, and `half_width`. |

### Location

| Function | Meaning |
| :--- | :--- |
| `mann_whitney(x, y, alternative, method)` | The Mann-Whitney U of the first sample: the number of pairs with x greater than y, with ties counting half. Exact by the permutation distribution of the midranks, so ties are allowed. Asymptotic is a normal approximation with tie and continuity corrections. |
| `wilcoxon_signed_rank(x, alternative, method)` | The Wilcoxon signed rank test of the differences in `x`. Zero differences are dropped. The statistic is W+, the sum of the ranks of the positive differences. |
| `sign_test(x, alternative)` | The exact binomial sign test that the median of `x` is zero. The statistic is the number of positive values. Zeros are dropped. |
| `kruskal_wallis(groups, method)` | The Kruskal-Wallis H with the tie correction. Exact over all assignments of the ranks to groups, or chi-square with k - 1 degrees of freedom. Always one-sided. |
| `friedman(blocks, method)` | Friedman's test. `blocks` has one row per block and one column per treatment. Exact when (treatments!)^blocks is at most 2e6, else chi-square. |
| `runs_test(x, threshold, alternative, method)` | The Wald-Wolfowitz runs test on the signs of x minus `threshold`. Values equal to the threshold are dropped. The statistic is the number of runs; `less` means fewer runs (clustering). Both signs must occur. |

### Goodness of fit

| Function | Meaning |
| :--- | :--- |
| `ks_one_sample(x, cdf, method)` | The two-sided Kolmogorov-Smirnov D against a fully specified continuous distribution. Exact for `n <= 10000` (Marsaglia, Tsang and Wang, with Birnbaum-Tingey in the tail). |
| `ks_two_sample(x, y, method)` | The two-sample D. Exact by lattice paths for continuous data (see Limits). |
| `anderson_darling(x, cdf)` | The Anderson-Darling A^2 against a fully specified distribution. Data on the boundary of the support give an infinite statistic, which is `domain_error`. |
| `anderson_darling_normal(x)` | Normality with estimated mean and variance: A^2 adjusted by 1 + 0.75/n + 2.25/n^2. Needs `n >= 8`. |
| `shapiro_wilk(x)` | Shapiro-Wilk W by Royston's algorithm (AS R94), for 3 to 5000 values. The p-value is Royston's approximation, exact at n = 3. |

### Rank correlation

| Function | Meaning |
| :--- | :--- |
| `spearman(x, y, alternative, method)` | Spearman's rho, the Pearson correlation of the midranks. Exact over all pairings for `n <= 10`. Asymptotic is a Student t with n - 2 degrees of freedom, for `n >= 3`. |
| `kendall(x, y, alternative, method)` | Kendall's tau-b. Exact as described under Limits. Asymptotic is a normal approximation with the tie-corrected variance. |

### Tables and matched data

| Function | Meaning |
| :--- | :--- |
| `fisher_exact(a, b, c, d, alternative)` | Fisher's exact test of the table {{a, b}, {c, d}}. The statistic is the sample odds ratio a d / (b c), or the largest double when b c = 0 and a d > 0. The two-sided p-value sums the tables no more probable than the observed one. `greater` means an odds ratio above 1. The total is at most 1e7. |
| `fisher_exact_table(table)` | The Freeman-Halton extension to r x c tables. It enumerates the tables with the same margins. The statistic is the probability of the observed table. |
| `mcnemar(b, c, method, continuity_correction)` | McNemar's test from the two discordant counts. Exact is the binomial test, with statistic min(b, c). Asymptotic is (|b - c| - correction)^2 / (b + c). `automatic` is exact when b + c is at most 1000. |
| `cochran_q(outcomes)` | Cochran's Q for a table of 0s and 1s, with subjects as rows and treatments as columns. The p-value is chi-square. |

### Resampling

| Function | Meaning |
| :--- | :--- |
| `mean_difference(x, y)` | The mean of `x` minus the mean of `y`. A common `TwoSampleStatistic`. |
| `permutation_test(x, y, statistic, alternative, resamples, seed)` | Two-sample permutation test. All C(n, |x|) relabellings are used when there are at most `resamples` of them. Otherwise `resamples` random relabellings are used, and p = (1 + count) / (1 + resamples). A two-sided test counts |statistic| at least |observed|, so the statistic should be centred on zero. |
| `bootstrap_interval(x, statistic, seed, confidence, method, resamples)` | A bootstrap interval for `statistic`, with percentile, basic or BCa limits. Needs at least 2 observations and 100 resamples, at most 1e6. Quantiles interpolate linearly (Hyndman and Fan type 7). `bca` is `undefined_value` when every resample falls on one side of the estimate. |

### Density and distribution

| Function | Meaning |
| :--- | :--- |
| `kernel_bandwidth(x, rule)` | The bandwidth of a Gaussian kernel. `silverman` is 0.9 min(s, IQR / 1.34) n^(-1/5). `scott` is s n^(-1/5). `cross_validation` minimizes the least-squares cross-validation score over h from 0.05 to 3 times the Silverman width. It takes at most 5000 points, and is unreliable with heavily tied data. |
| `kernel_density(x, at, bandwidth)` | The Gaussian kernel density of the sample at each point of `at`. |
| `empirical_distribution(x, confidence)` | The empirical distribution function, with a Dvoretzky-Kiefer-Wolfowitz band that holds for all x at once. `half_width` is sqrt(log(2 / (1 - confidence)) / 2n). |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An empty or too small sample; non-finite data; unequal lengths; a `cdf` that does not return values in [0, 1]; a bad option; a data point on the boundary of the support for `anderson_darling`. |
| `undefined_value` | A statistic that is 0/0: all values tied, a constant sample, or no variation in the data; `bca` when every resample falls on one side of the estimate. |
| `not_implemented` | An exact p-value asked for beyond the sizes above. |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `fisher` in `tests/nonparametric_tests.cpp`.

```cpp
const auto r = fisher_exact(8, 2, 1, 5);
// r->statistic is 20 (the odds ratio), and r->p_value is 0.034965034965034975 (two-sided).
const auto less = fisher_exact(8, 2, 1, 5, Alternative::less);
// less->p_value is 0.9991258741258742.
```

## See also

- [`statbase`](statbase.md), [`regression`](regression.md), [`hyptest`](hyptest.md)
- [`rng`](rng.md), [`special`](special.md)
- [Documentation hub](../Index.md)
