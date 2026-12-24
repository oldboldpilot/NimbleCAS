# `nimblecas.robust_statistics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/robust_statistics/robust_statistics.cppm` and `robust_statistics.cpp`, `covariance.cpp`

Location, scale, skewness and covariance of samples with outliers. The estimates stay bounded when a share of the values is replaced by arbitrary ones; this share, the breakdown point, is stated for the functions below where it is known. Each function returns a finite result or a `MathError`.

```cpp
import nimblecas.robust_statistics;
```

The matrix type comes from [`dense_matrix`](dense_matrix.md). Which function for which question:

- the center of one sample: `hodges_lehmann`, or `trimmed_mean` when a standard error is needed;
- the spread: `qn_scale`, or `median_absolute_deviation` as the simplest;
- both together: `huber_location_scale`;
- the skewness: `medcouple`;
- two samples: `yuen_test` for a p-value, `hodges_lehmann_shift` for the size of the shift;
- several columns, and which rows are outliers: `minimum_covariance_determinant`.

## Conventions

- Trimming and Winsorizing: `proportion` is the share of values removed at each end. `winsorized` returns the sample with extremes clamped, in its original order.
- Huber's proposal 2: `tuning` is the cutoff for the psi function. The result `LocationScale` pairs `location` and `scale`.
- Scales MAD, S_n and Q_n are reported with factors 1.4826, 1.1926 and 2.2191, which make them equal to the standard deviation of a normal distribution for large samples. These are asymptotic factors without correction for small n.
- Medcouple: a shape measure in [−1, 1], where values near −1 indicate left skew, 0 indicates symmetry, and 1 indicates right skew.
- Covariance: the minimum covariance determinant fits the h rows with the smallest determinant of their covariance, then reweights using rows within the 97.5 % quantile of the initial distances.

## Limits

- IEEE double arithmetic.
- `trimmed_mean`, `winsorized` and `yuen_test` need at least 2 values that stay after trimming.
- `hodges_lehmann`, `hodges_lehmann_shift` and `qn_scale` accept at most 2^31 values in a sample.
- `medcouple` accepts at most 4000 values and stores its kernel for all pairs of a value above and a value below the median.
- `minimum_covariance_determinant` accepts at most 100000 rows and 50 columns, and at most 10000 starts. It tries all subsets when their number is at most 20000; otherwise it uses FAST-MCD (Rousseeuw and Van Driessen 1999) with random starts and concentration steps. The flag `exact` in the result says whether all subsets were tried.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `TrimmedMean` | `mean`, `standard_error`, `degrees_of_freedom` and `trimmed` (number of values left out at each end). |
| `LocationScale` | `location`, `scale`, and the number of `iterations` to convergence. |
| `YuenTest` | `statistic`, `degrees_of_freedom`, `p_value` (two-sided), and `difference` (of the trimmed means). |
| `RobustCovarianceOptions` | `subset` (h, the number of rows; 0 is the default of floor((n + p + 1) / 2)), `starts` (number of random starts; default 500), and `seed`. |
| `RobustCovariance` | `center`, `covariance` matrix, `distances` (of each row from the center), `subset` (the row indices in ascending order), `log_determinant`, and `exact` (whether all subsets were tried). |

### Location

| Function | Meaning |
| :--- | :--- |
| `trimmed_mean(x, proportion = 0.2)` | The mean of the values after removing the floor(proportion * n) smallest and as many largest. Breakdown point: the proportion. |
| `winsorized(x, proportion = 0.2)` | The sample with the removed values replaced by the nearest that stay, in original order. |
| `hodges_lehmann(x)` | The median of all pairwise averages (x_i + x_j) / 2 for i ≤ j, exact up to rounding one average. Breakdown point 0.29. |
| `hodges_lehmann_shift(x, y)` | The shift between two samples, the median of all differences x_i − y_j. |
| `huber_location_scale(x, tuning = 1.5)` | Huber's proposal 2: the location and scale with sum ψ((x − m) / s) = 0 and sum ψ((x − m) / s)^2 = (n − 1) E[ψ(Z)^2], where ψ cuts at ±tuning and Z is standard normal. |
| `yuen_test(x, y, proportion = 0.2)` | Yuen's (1974) comparison of two trimmed means with unequal variances. The result is a `YuenTest` with the two-sided p-value. `proportion = 0` is Welch's t test. |

### Scale and Shape

| Function | Meaning |
| :--- | :--- |
| `median_absolute_deviation(x)` | The median of \|x − median(x)\|, times 1.4826. Breakdown point: 1/2. |
| `sn_scale(x)` | S_n of Rousseeuw and Croux (1993): the low median over i of the high median over j of \|x_i − x_j\|, times 1.1926. Breakdown point: 1/2. |
| `qn_scale(x)` | Q_n of Rousseeuw and Croux (1993): the k-th smallest \|x_i − x_j\| for i < j, with k = h(h − 1) / 2 and h = floor(n / 2) + 1, times 2.2191. 82 % efficient for normal data. Breakdown point: 1/2. |
| `medcouple(x)` | The medcouple: the median of ((x_i − m) − (m − x_j)) / (x_i − x_j) over all x_j ≤ m ≤ x_i, m the median. Breakdown point: 1/4. |

### Covariance

| Function | Meaning |
| :--- | :--- |
| `minimum_covariance_determinant(data, options)` | The h rows of data with the smallest determinant of their covariance. Reweights by including rows within the 97.5 % quantile of the distances. Returns `RobustCovariance` with center, covariance, distances, the h row indices in ascending order, log-determinant, and `exact`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A sample smaller than the minimum; a value that is not finite; a bad option (e.g., proportion outside [0, 1/2) or tuning ≤ 0); for `minimum_covariance_determinant` fewer than p + 2 rows, or h below floor((n + p + 1) / 2) or above n. |
| `undefined_value` | No spread: a scale of zero when one is needed, or for `minimum_covariance_determinant`, h rows that lie on a hyperplane. |
| `not_converged` | The iteration of `huber_location_scale` did not end within 10000 steps. |
| `not_implemented` | Data above one of the sizes under Limits. |
| `overflow` | A finite input that does not yield a finite result. |

## Example

The data are those of `tests/robust_statistics_tests.cpp`, where the results are compared with SciPy, statsmodels and the definitions.

```cpp
const std::vector<double> x{5.1, 4.9, 6.2, 5.8, 5.5, 5.0, 30.0, 5.3, 4.7, 5.9, 5.6, -12.0};
const auto center = hodges_lehmann(x);            // 5.4
const auto mad = median_absolute_deviation(x);    // 0.6671709983275211
const auto qn = qn_scale(x);                      // 1.109572232992538
const auto both = huber_location_scale(x);        // location 5.4, scale 0.718919002451404
```

## See also

- [`statbase`](statbase.md): mean, variance, median and quantiles.
- [`nonparametric`](nonparametric.md): rank tests, goodness of fit, bootstrap.
- [`regression`](regression.md): `robust_regression`, `theil_sen` and `quantile_regression`.
- [`multivariate`](multivariate.md): methods that start from a covariance.
- [Documentation hub](../Index.md)
