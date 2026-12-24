# `nimblecas.multivariate` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/multivariate/multivariate.cppm` and `models.cpp`, `cluster.cpp`

Multivariate analysis of data with several variables per observation: principal components, factor
analysis, canonical correlation, discriminant analysis, tests on mean vectors, clustering, Gaussian
mixtures and scaling.

```cpp
import nimblecas.multivariate;
```

Depends on [`statbase`](statbase.md) and [`rng`](rng.md).

## Conventions

- A data matrix (`RealMatrix`) has one row per observation and one column per variable.
- `labels` are class or cluster numbers. For classification they run from 0 to k-1, and every class must be present.
- A function that takes a seed draws its random starts from [`rng`](rng.md). The same seed gives the same starts on every platform.

## Limits

- IEEE double arithmetic. Results carry rounding, which grows with the condition of the data.
- `factor_analysis`, `k_means` and `gaussian_mixture` find local optima. Their iterations are capped: `k_means` at 1000 Lloyd steps per start and 1000 restarts.
- The F distributions of Wilks, Pillai and Hotelling-Lawley are approximations. Roy's F is an upper bound, so its p-value is a lower bound.
- Size limits:
  - `hierarchical_clustering`: at most 2000 observations;
  - `dbscan` and `silhouette`: at most 20000 observations;
  - `classical_scaling`: at most 1000 objects.
- Signs of components, loadings and canonical weights are a convention of the eigen solver.
- `canonical_correlation` gives `undefined_value` when a canonical correlation is 1e-7 or less, since its paired direction is then undetermined.


## API

### Types

| Name | Meaning |
| :--- | :--- |
| `CovarianceSummary` | `means` (one per variable) and `covariance`, with divisor n - ddof. |
| `PrincipalComponents` | `means`, `scales` (ones unless standardized), `variances` (eigenvalues, decreasing), `explained` (share of the total variance), `components` (column j is direction j) and `scores` (the centred, and scaled, data on those directions). |
| `FactorModel` | `loadings` (variables by factors, for standardized variables), `uniquenesses` (1 minus communality), `discrepancy`, Bartlett's `chi_square`, `df`, `p_value` (with `df` of 0 the p-value is 1), and `iterations`. |
| `CanonicalCorrelation` | `correlations` (decreasing, min(p, q) of them), `x_weights` and `y_weights` (column j is the j-th variate, with variance 1), and for each j the `wilks_lambda` and `p_values` of Rao's F approximation to "correlations j, j+1, ... are all zero". |
| `DiscriminantKind` | `linear` or `quadratic`. |
| `DiscriminantModel` | `kind`, `priors`, `means` (one row per class), `precisions` (one for linear, one per class for quadratic), and `log_determinants` of the matching covariances. |
| `Classification` | `labels` (the most probable class) and `probabilities` (posterior, one row per observation). |
| `HotellingResult` | `t_square`, `f`, `df1`, `df2` and `p_value`. |
| `MultivariateTest` | `statistic`, `f`, `df1`, `df2` and `p_value`. |
| `ManovaResult` | `eigenvalues` (of E^-1 H, decreasing) and the four tests `wilks`, `pillai`, `hotelling_lawley` and `roy`. |
| `KMeansResult` | `labels`, `centers`, `inertia` (sum of squared distances to the own centre) and `iterations` (of the best start). |
| `Linkage` | `single`, `complete`, `average`, `weighted`, `centroid`, `median` or `ward`. |
| `ClusterMerge` | `first` and `second` (below n: an observation; n + i: the cluster made by merge i), `distance` and `size`. |
| `GaussianMixture` | `weights`, `means`, `covariances`, `responsibilities`, `log_likelihood`, `aic`, `bic` and `iterations`. |
| `Silhouette` | `values` (one per observation; 0 for a singleton cluster) and `mean`. |
| `Scaling` | `coordinates`, `eigenvalues` (all of them, decreasing; a negative one means the distances are not Euclidean) and `stress` (Kruskal's stress-1). |

### Principal components and factors

| Function | Result |
| :--- | :--- |
| `covariance_summary(data, ddof)` | The column means and the covariance matrix, with divisor n - `ddof` (default 1). |
| `principal_components(data, standardize)` | The eigen-decomposition of the covariance matrix, or of the correlation matrix when `standardize` is true. |
| `factor_analysis(data, factors, rotate)` | Maximum likelihood factor analysis of the correlation matrix. The degrees of freedom ((p - k)^2 - p - k) / 2 must not be negative. With `rotate` the loadings are varimax rotated. |
| `varimax(loadings)` | The varimax rotation of a loading matrix, with Kaiser normalization. |

### Canonical correlation and discriminants

| Function | Result |
| :--- | :--- |
| `canonical_correlation(x, y)` | The `CanonicalCorrelation` of two blocks of variables with the same rows. |
| `fit_discriminant(data, labels, kind, priors)` | The `DiscriminantModel`. `priors` defaults to the class shares. The linear model pools one covariance (divisor n - k). The quadratic model needs more observations than variables in every class, and uses divisor n_k - 1. |
| `classify_discriminant(model, data)` | The `Classification` of each row. |

### Tests on mean vectors

| Function | Result |
| :--- | :--- |
| `hotelling_one_sample(data, mean)` | Hotelling's T^2 test that the mean vector is `mean`. |
| `hotelling_two_sample(x, y)` | Hotelling's two-sample T^2 test for equal mean vectors. |
| `manova(groups)` | One-way multivariate analysis of variance. Each group is a data matrix with the same number of columns. |

### Clustering and scaling

| Function | Result |
| :--- | :--- |
| `k_means(data, k, seed, restarts)` | Lloyd's algorithm from k-means++ starts; the best of `restarts` (default 10) is returned. A local minimum. |
| `hierarchical_clustering(data, linkage)` | The agglomerative merges on Euclidean distances, by the Lance-Williams update. Distances follow the SciPy conventions; centroid and median merges need not increase. |
| `cut_dendrogram(merges, k)` | The labels 0 to k-1, after undoing the last k - 1 merges. Labels are numbered in order of first appearance. |
| `gaussian_mixture(data, k, seed, restarts)` | A full-covariance Gaussian mixture by EM, started from k-means; the best of `restarts` (default 3). A component whose covariance collapses ends that start. If every start collapses, the result is `undefined_value`. |
| `dbscan(data, eps, min_points)` | Density-based clustering. Labels are 0, 1, ... in order of discovery, and -1 for noise. A core point has at least `min_points` points within distance `eps`, itself included. |
| `silhouette(data, labels)` | The silhouette of each observation. Negative labels (noise) are left out of the result and the mean. At least two clusters are needed. |
| `classical_scaling(distances, dimensions)` | Classical (Torgerson) scaling of a symmetric distance matrix with zero diagonal. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Shapes that do not match; too few observations; non-finite data; a bad option; a singular covariance that must be inverted; `k` larger than the number of distinct rows; a factor count with negative degrees of freedom; fewer than `dimensions` positive eigenvalues in `classical_scaling`; a size limit above. |
| `undefined_value` | A constant variable where its scale is needed; a Heywood case (a uniqueness driven to zero) in `factor_analysis`; a canonical correlation of 1e-7 or less; a mixture in which every component collapses. |
| `not_converged` | An iteration ran out. |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `kmeans_mixture_dbscan_silhouette` in `tests/multivariate_tests.cpp`.

```cpp
import nimblecas.dense_matrix;

const auto x = RealMatrix::from_rows({{0}, {1}, {4}, {5}, {100}}).value();
const auto s = silhouette(x, std::vector<int>{0, 0, 1, 1, -1}).value();
// s.values[0] is 3.5 / 4.5 and s.values[1] is 2.5 / 3.5. The noise point is not in the mean.
```

## See also

- [`statbase`](statbase.md), [`nonparametric`](nonparametric.md), [`rng`](rng.md)
- [Documentation hub](../Index.md)
