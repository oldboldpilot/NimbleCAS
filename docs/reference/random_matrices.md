# `nimblecas.random_matrices` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/random_matrices/random_matrices.cppm` and `sampling.cpp`, `laws.cpp`, `determinants.cpp`

Samples of the classical random matrix ensembles, and the laws of their eigenvalues for large sizes: the density of all of them, the largest one, and the distances of neighbours.

```cpp
import nimblecas.random_matrices;
```

Which function for which question:

- a matrix of the Gaussian orthogonal or unitary ensemble: `gaussian_orthogonal_matrix`, `gaussian_unitary_matrix`;
- Haar-uniform matrices: `random_orthogonal_matrix`, `random_unitary_matrix`;
- Wishart matrices: `wishart_matrix`;
- eigenvalues alone, for any beta (the symplectic ensemble is beta = 4): `beta_hermite_eigenvalues`, `beta_laguerre_eigenvalues`;
- the density of all eigenvalues: `semicircle_law`, `marchenko_pastur_law` in the limit, `gaussian_unitary_density` for a finite size;
- the law of the largest eigenvalue: `tracy_widom_law`, `edge_variable`;
- a test whether the largest eigenvalue exceeds noise: `largest_eigenvalue_test`;
- spacing between adjacent eigenvalues: `level_spacing_law`, `wigner_surmise`, `mean_spacing_ratio`.

## Conventions

- **Beta.** Beta is 1 for real symmetric matrices, 2 for complex Hermitian, and 4 for quaternion self-dual. The eigenvalue density of the Gaussian ensembles is prod |x_i − x_j|^beta exp(−beta sum x_i^2 / 4). The spectrum fills [−2 sqrt(n), 2 sqrt(n)] for each beta.
- **Generator.** The samples take an [`Rng`](rng.md) by reference. Each call advances it; two equal generators produce equal matrices.
- **Distances.** The s of `level_spacing_law` and `wigner_surmise` is in units of the mean distance. `mean_spacing_ratio` does not depend on the unit.
- **Accuracy.** The Tracy-Widom laws and the level spacing are Fredholm determinants (Bornemann 2010), evaluated with 53 bits where these suffice and with up to 512 bits elsewhere. Small tail probabilities keep their digits; `survival` is not computed as 1 − `cdf` in the upper tail.

## Limits

- IEEE double arithmetic.
- The size n of a sample is at most 2000.
- Beta is in (0, 1e6] for `beta_hermite_eigenvalues`, `beta_laguerre_eigenvalues` and `wigner_surmise`.
- For `wishart_matrix` and `beta_laguerre_eigenvalues`, degrees must satisfy n − 1 < degrees ≤ 1e9, and the scale of `wishart_matrix` must be positive definite.
- For `marchenko_pastur_law` and `marchenko_pastur_quantile`, the ratio n / m must be positive.
- For `tracy_widom_law`, `tracy_widom_quantile`, `edge_variable` and `level_spacing_law`, beta must be 1, 2, or 4.
- For `level_spacing_law`, s is at most 10; for beta = 4, at most 5. Beyond, the gap probability is below 1e-23.
- For `gaussian_unitary_density`, n is at most 100000.
- For `largest_eigenvalue_test`, there must be at least 2 rows and 1 column.
- For `mean_spacing_ratio`, there must be at least 3 levels, and no three of them equal.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `SpectralLaw` | `density`, the probability density at a point; `cdf`, P(X ≤ x). |
| `EdgeLaw` | `cdf`, `survival` (1 − cdf, with its own digits), and `density` of the largest eigenvalue. |
| `LargestEigenvalueTest` | `statistic` (the scaled size of the largest eigenvalue), and `p_value`. |
| `SpacingLaw` | `gap`, the probability that an interval of length s has no eigenvalue; `cdf`, P(distance ≤ s); `density`. |

### Samples

| Function | Meaning |
| :--- | :--- |
| `gaussian_orthogonal_matrix(n, rng)` | Symmetric, with N(0, 2) on the diagonal and N(0, 1) off-diagonal. Beta = 1. |
| `gaussian_unitary_matrix(n, rng)` | Hermitian, with N(0, 1) on the diagonal and entries of variance 1 off-diagonal. Beta = 2. |
| `random_orthogonal_matrix(n, rng)` | Uniform (Haar measure) on the orthogonal group. |
| `random_unitary_matrix(n, rng)` | Uniform (Haar measure) on the unitary group. |
| `wishart_matrix(degrees, scale, rng)` | The law of Wishart: sum of x x^T over `degrees` independent vectors x ∼ N(0, scale). |
| `beta_hermite_eigenvalues(n, beta, rng)` | Eigenvalues of a Gaussian ensemble for any beta ∈ (0, 1e6], from tridiagonal Dumitriu-Edelman matrices. |
| `beta_laguerre_eigenvalues(n, degrees, beta, rng)` | Eigenvalues of a Wishart ensemble with identity scale for any beta. |

### Spectral Densities

| Function | Meaning |
| :--- | :--- |
| `semicircle_law(x, variance = 1.0)` | The semicircle law: the limit of x / sqrt(n) for Gaussian ensembles. Absolute error of the cdf below 1e-15. |
| `semicircle_quantile(p, variance = 1.0)` | The inverse of the semicircle cdf for 0 ≤ p ≤ 1. |
| `marchenko_pastur_law(x, ratio, variance = 1.0)` | The limiting spectrum of X^T X / m for m rows and n columns with ratio = n / m > 0. A ratio above 1 puts the probability 1 − 1 / ratio at 0; the density is that of the rest. Absolute error of the cdf below 1e-14. |
| `marchenko_pastur_quantile(p, ratio, variance = 1.0)` | The inverse of the Marchenko-Pastur cdf for 0 ≤ p ≤ 1. |
| `gaussian_unitary_density(n, x)` | The mean number of eigenvalues per unit length at x for a Gaussian unitary matrix of size n ≤ 100000. Its integral is n. |

### Largest Eigenvalue

| Function | Meaning |
| :--- | :--- |
| `tracy_widom_law(beta, s)` | The law of Tracy-Widom for beta ∈ {1, 2, 4}. Relative error below 1e-11 for each number above 1e-300. Means: β=1 −1.2065, β=2 −1.7711, β=4 −2.3069. Variances: β=1 1.6078, β=2 0.8132, β=4 0.5177. |
| `tracy_widom_quantile(beta, p)` | The inverse of the Tracy-Widom cdf for 0 < p < 1. |
| `edge_variable(beta, n, largest)` | The scaled largest eigenvalue s = n^(1/6) (largest − 2 sqrt(n)), or s × 2^(1/6) for beta = 4. Its distribution tends to Tracy-Widom. |
| `largest_eigenvalue_test(largest, rows, columns, variance = 1.0)` | Whether the largest eigenvalue of X^T X exceeds noise, where X is rows × columns with independent N(0, variance) entries. The p-value is accurate to about 0.01 from sizes of 10 on. |

### Level Spacing

| Function | Meaning |
| :--- | :--- |
| `level_spacing_law(beta, s)` | The gap probability, and the cdf and density of the distance of two neighbours, in the limit of large matrices. Relative error below 1e-13. |
| `wigner_surmise(beta, s)` | The density for matrices of size 2, scaled to mean 1. It lies within 0.02 of the asymptotic density. |
| `mean_spacing_ratio(levels)` | The mean over consecutive pairs (d_i, d_(i+1)) of min / max. About 0.5307 for beta = 1, 0.5996 for 2, 0.6744 for 4, and 2 ln 2 − 1 for independent levels. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A value that is not finite; beta outside its range; an empty matrix or sample; a parameter outside its range (e.g., degrees ≤ n − 1 or ratio ≤ 0). |
| `not_implemented` | A size or parameter limit exceeded. |
| `overflow` | A finite argument that does not yield a finite result. |
| `undefined_value` | Three equal levels in `mean_spacing_ratio`. |

## Example

```cpp
const auto law = tracy_widom_law(2, -2.0);  // EdgeLaw with cdf 0.41322414250512255, survival 0.58677585749487745, density 0.4413818018617784
const auto spacing = level_spacing_law(2, 1.0);  // SpacingLaw with gap 0.17021742137918523, cdf 0.53389856666765012, density 0.90290378958147141
const auto semicircle = semicircle_law(1.0);  // SpectralLaw with cdf 1/2 + sqrt(3) / (4 pi) + 1/6
```

## See also

- [`eigensolve`](eigensolve.md): eigenvalues of a given matrix.
- [`free_probability`](free_probability.md): exact moments of the semicircle and free Poisson laws.
- [`multivariate`](multivariate.md): covariance and correlation.
- [`distributions`](distributions.md): univariate probability laws.
- [`rng`](rng.md): random number generation.
- [Documentation hub](../Index.md)
