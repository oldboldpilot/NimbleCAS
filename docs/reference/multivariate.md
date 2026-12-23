# `nimblecas.multivariate` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/multivariate/multivariate.cppm` and `models.cpp`, `cluster.cpp`

Principal components, factor analysis, canonical correlation, discriminant analysis, tests on
mean vectors, clustering, mixtures and scaling. A data matrix has one row per observation.

```cpp
import nimblecas.multivariate;
```

Depends on [`statbase`](statbase.md) and [`rng`](rng.md).

## Limits

- IEEE double arithmetic; results carry rounding, which grows with the condition of the data.
- `canonical_correlation` keeps 1 - r^2 for correlations close to 1, down to about 1e-26. A perfect
  correlation, or one below 1e-7, is `undefined_value`.
- `factor_analysis`, `k_means` and `gaussian_mixture` find local optima.
- The F distributions of Wilks, Pillai and Hotelling-Lawley are approximations; Roy's F is an
  upper bound.
- Size limits: hierarchical clustering 2000 observations, DBSCAN and silhouette 20000, classical
  scaling 1000.
- Signs of components, loadings and canonical weights are a convention of the eigen solver.
- A seed gives the same starts on every platform; the floating point results agree to rounding.

## API

| Name | Result |
| :--- | :--- |
| `covariance_summary`, `principal_components` | Means and covariance; components, scores, shares. |
| `factor_analysis`, `varimax` | Maximum likelihood factors with Bartlett's test; rotation. |
| `canonical_correlation` | Correlations, weights and Rao's tests. |
| `fit_discriminant`, `classify_discriminant` | Linear and quadratic discriminants. |
| `hotelling_one_sample`, `hotelling_two_sample`, `manova` | Tests on mean vectors. |
| `k_means`, `gaussian_mixture`, `dbscan`, `silhouette` | Partitions and their quality. |
| `hierarchical_clustering`, `cut_dendrogram` | Seven linkages; labels for k clusters. |
| `classical_scaling` | Coordinates from distances. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Shapes, too few observations, non-finite data, a singular covariance that must be inverted, too few positive eigenvalues. |
| `undefined_value` | A constant variable, a Heywood case, a zero canonical correlation, a collapsing mixture component. |
| `not_converged` | An iteration ran out. |
| `overflow` | A finite input without a finite result. |

## Example

```cpp
const auto x = RealMatrix::from_rows({{0}, {1}, {4}, {5}, {100}}).value();
const auto s = silhouette(x, std::vector<int>{0, 0, 1, 1, -1}).value();
// s.values: 3.5/4.5, 2.5/3.5, 2.5/3.5, 3.5/4.5; the noise point is left out
```

## See also

- [`statbase`](statbase.md), [`nonparametric`](nonparametric.md)
- [Documentation hub](../Index.md)
