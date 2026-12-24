# `nimblecas.spatial_statistics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/spatial_statistics/spatial_statistics.cppm` and `kriging.cpp`, `autocorrelation.cpp`, `patterns.cpp`

Variograms and their models. Kriging, the linear prediction with the least variance for a spatial field. Spatial autocorrelation tests for point values. Statistics and tests for point patterns in a rectangular window.

```cpp
import nimblecas.spatial_statistics;
```

Which function for which question:

- empirical variogram from binned pairs: `empirical_variogram`
- fit a variogram model to bins: `fit_variogram`
- value of a model at a distance: `variogram_value`
- kriging prediction system: `Kriging::make`
- prediction at a point: `Kriging::at`
- leave-one-out cross-validation: `Kriging::left_out`
- spatial weights from a radius: `distance_weights`
- spatial weights from k nearest neighbours: `neighbour_weights`
- global autocorrelation (Moran): `moran_test`
- global autocorrelation (Geary): `geary_test`
- local autocorrelation (Local Moran): `local_moran`
- hot and cold spots (Getis-Ord G*): `hot_spots`
- uniform random points: `uniform_points`
- Poisson process: `poisson_points`
- test of clustering (Clark-Evans): `nearest_neighbour_test`
- test of clustering (chi-squared): `quadrat_test`
- Ripley's K function: `ripley_k`
- test of randomness against uniform: `randomness_test`

## Conventions

- **Points and places.** A point is a row of a matrix; each column is a coordinate. The number of a value is the row of its point. Distances are Euclidean.
- **Variogram.** The semivariance at distance h is gamma(h) = E(Z(x) − Z(x + h))^2 / 2. For a model, gamma(0) = 0 and gamma(h) = nugget + sill × shape(h / range) for h > 0. The nugget and sill are at least 0; the range is above 0.
- **Kriging trends.** Simple kriging holds the mean as known; ordinary kriging solves for an unknown constant mean; universal kriging solves for an unknown linear function of the coordinates. Simple kriging does not work with a linear variogram.
- **Spatial weights.** From each point, links go to others with weight w_ij ≥ 0. No link leads to itself, and no two links share the same ends. With `standardized` = true, weights from each point are divided by their sum.
- **Autocorrelation statistics.** The statistic, expected value, and variance are reported. The z-value is (statistic − expected) / sqrt(variance). The p-value is two-sided by the standard normal.
- **Ripley's K.** For radius r, K(r) is the mean number of further points within r of a point, divided by intensity. For random uniform points, K(r) = π r^2.
- **Edge corrections.** None: weight 1, biased near edges. Translation: ratio of the overlapping window area when a vector is translated. Isotropic: fraction of the circle around the first point (Ripley 1977).

## Limits

- Empirical variogram: at most 20,000 points.
- Kriging: at most 3,000 points.
- Spatial weights: at most 1e8 links.
- Point patterns: at most 20,000 points.
- Uniform or Poisson points: at most 1e7.
- Variogram fit: needs at least 3 bins.
- Spherical variogram: at most 3 dimensions.
- Ripley's K: radii strictly below the shorter window side for translation, strictly below half the window diagonal for isotropic.
- Randomness test: not_implemented when simulations × points^2 > 1e11.

## API

### Types and Enumerations

| Name | Meaning |
| :--- | :--- |
| `VariogramEstimator` | `matheron` (mean of squared differences over 2); `cressie_hawkins` (robust for outliers). |
| `VariogramKind` | `spherical` (at most 3 dimensions), `exponential`, `gaussian`, `matern` (smoothness 3/2), `linear` (unbounded). |
| `VariogramBin` | `distance` (mean of pair distances), `semivariance`, `pairs` (count). |
| `Variogram` | `kind`, `nugget`, `sill`, `range`. |
| `VariogramFit` | `model` (the fitted Variogram), `squares` (sum of weighted squared residuals). |
| `KrigingTrend` | `known` (mean given), `constant` (solve for mean), `linear` (solve for linear trend). |
| `KrigingPrediction` | `value`, `variance` (error variance of the true field with its nugget). |
| `SpatialLink` | `from` (index), `to` (index), `weight`. |
| `SpatialWeights` | `size` (number of points), `links` (vector of SpatialLink). |
| `AutocorrelationTest` | `statistic`, `expected` (for random order), `variance`, `z` (standardized), `p_value` (two-sided). |
| `HotSpot` | `z` (standardized local sum), `p_value` (two-sided). |
| `Window` | `left`, `bottom`, `right`, `top`. |
| `EdgeCorrection` | `none`, `translation`, `isotropic`. |
| `NearestNeighbourTest` | `ratio` (mean distance / random), `z`, `p_value` (two-sided). |
| `QuadratTest` | `statistic` (chi-squared), `degrees_of_freedom`, `p_value`, `dispersion` (statistic / dof), `counts` (row by row from bottom). |
| `RandomnessTest` | `deviation` (largest L-infinity distance from K(r) = π r^2), `p_value` (share of simulated patterns as extreme). |

### Variograms

| Function | Meaning |
| :--- | :--- |
| `empirical_variogram(points, values, edges, estimator)` | Binned semivariances: bin k pairs distances in (edges[k], edges[k+1]]; bins without pairs are omitted. `matheron` is the default. At most 20,000 points. Returns `Result<vector<VariogramBin>>`. |
| `variogram_value(model, distance)` | Value γ(distance) of the model. For h > 0, γ = nugget + sill × shape(h / range). Returns `Result<double>`. |
| `fit_variogram(bins, kind)` | Least-squares model of `kind` with weights pairs / distance^2. Range from 1/10 of smallest to 10× largest distance; for linear, the largest distance. Needs 3 bins. Returns `Result<VariogramFit>`. |

### Kriging

| Function or Member | Meaning |
| :--- | :--- |
| `Kriging::make(points, values, model, trend, mean)` | Kriging system with the given variogram and trend. `trend` defaults to `KrigingTrend::constant`; `mean` defaults to 0 and is used only for `KrigingTrend::known`. At most 3,000 points. Throws `undefined_value` if two points coincide, the variogram is 0 everywhere, the trend is not determined, or Gaussian without nugget gives a singular system. Returns `Result<Kriging>`. |
| `Kriging::at(place)` | Prediction at `place` (span of coordinates). Returns exact value and variance 0 for a data point. Returns `Result<KrigingPrediction>`. |
| `Kriging::left_out()` | Leave-one-out cross-validation: prediction for each point from all others. Same variogram and trend. Returns `const vector<KrigingPrediction>&`. |

### Spatial Autocorrelation

| Function | Meaning |
| :--- | :--- |
| `distance_weights(points, radius, standardized)` | Weight 1 for all pairs within `radius`. `standardized` defaults to true. At most 1e8 links. Returns `Result<SpatialWeights>`. |
| `neighbour_weights(points, k, standardized)` | k nearest points by distance, then by index. `standardized` defaults to true. At most 1e8 links. Returns `Result<SpatialWeights>`. |
| `moran_test(values, weights)` | Global Moran I: n / W × Σ w_ij d_i d_j / Σ d_i^2 with d_i deviations and W the sum of weights. Expected value −1 / (n − 1). Above it indicates clustering. Returns `Result<AutocorrelationTest>`. |
| `geary_test(values, weights)` | Global Geary c: (n − 1) / (2W) × Σ w_ij (x_i − x_j)^2 / Σ d_i^2. Expected value 1. Below it indicates clustering. Returns `Result<AutocorrelationTest>`. |
| `local_moran(values, weights)` | Local Moran I for each point: d_i × Σ_j w_ij d_j / (Σ d^2 / n). Without links, variance 0, z = 0, p-value 1. Returns `Result<vector<AutocorrelationTest>>`. |
| `hot_spots(values, weights, own)` | Getis-Ord G* for each point: z = Σ_j w_ij d_j / stddev, with the point's own weight `own` (defaults to 1). Positive among high values. Returns `Result<vector<HotSpot>>`. |

### Point Patterns

| Function | Meaning |
| :--- | :--- |
| `uniform_points(window, count, rng)` | `count` independent uniform points in `window`. At most 1e7. Returns `Result<RealMatrix>`. |
| `poisson_points(window, intensity, rng)` | Poisson process with `intensity` per unit area. Mean is intensity × area. At most 1e7. Returns `Result<RealMatrix>`. |
| `nearest_neighbour_test(points, window)` | Clark-Evans (1954) with Donnelly (1978) edge correction. Needs 7 points. Returns `Result<NearestNeighbourTest>`. |
| `quadrat_test(points, window, rows, columns)` | Chi-squared test of equal expected counts in rows × columns cells. 2 to 1e6 cells. Returns `Result<QuadratTest>`. |
| `ripley_k(points, window, radii, correction)` | Ripley's K for each radius. Needs 2 points. `correction` defaults to `EdgeCorrection::isotropic`. Radii must be strictly below the limit. Returns `Result<vector<double>>`. |
| `randomness_test(points, window, radii, simulations, seed)` | Deviation of this pattern from uniform (by Ripley's K). Against `simulations` uniform patterns. 19 to 9999 simulations. `seed` defaults to 1. Returns `Result<RandomnessTest>`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A value that is not finite; a wrong length; too few points; a parameter outside its range (e.g., negative nugget, invalid radius, dimension mismatch). |
| `undefined_value` | Equal values in an autocorrelation test; two kriging points at the same place; a kriging trend not determined by the points; Gaussian variogram without nugget at close points; a point outside the window for quadrat test. |
| `not_implemented` | A size above a stated limit. |
| `overflow` | A finite input that does not yield a finite result. |

## Example

This example uses 12 points in a 4 × 3.5 window. The x-coordinates are 0.4, 1.6, 2.7, 3.8, 0.2, 1.3, 2.4, 3.5, 0.9, 1.9, 2.9, 3.7; the y-coordinates are 0.3, 0.2, 0.9, 0.5, 1.5, 1.7, 2.1, 1.8, 2.8, 3.2, 3.4, 2.9. The values are 2.1, 2.4, 3.0, 3.9, 1.8, 2.6, 3.3, 4.1, 2.2, 3.1, 3.6, 4.8.

```cpp
// Fit a spherical variogram to empirical bins
const std::vector<double> edges{0.0, 1.3, 2.0, 3.0, 4.0};
const auto bins = empirical_variogram(points, values, edges, VariogramEstimator::matheron);
// bins contains 4 VariogramBin objects with semivariances and pair counts
const auto fit = fit_variogram(bins.value(), VariogramKind::gaussian);
// VariogramFit: model.nugget ≈ 0.062, model.sill ≈ 21.844, model.range ≈ 12.796

// Ordinary kriging with the spherical model
const Variogram model{.kind = VariogramKind::spherical, .nugget = 0.1, .sill = 1.5, .range = 3.0};
const auto kriging = Kriging::make(points, values, model, KrigingTrend::constant);
const auto pred = kriging.value().at({1.0, 1.0});
// KrigingPrediction: value ≈ 2.203, variance ≈ 0.676

// Spatial autocorrelation
const auto knn = neighbour_weights(points, 3);
const auto moran = moran_test(values, knn.value());
// AutocorrelationTest: statistic ≈ 0.579, z ≈ 3.642, p_value ≈ 0.000271

// Point pattern tests
const Window window{.left = 0.0, .bottom = 0.0, .right = 4.0, .top = 3.5};
const auto nearest = nearest_neighbour_test(points, window);
// NearestNeighbourTest: ratio ≈ 1.780, z ≈ 4.607
const auto k = ripley_k(points, window, {0.8, 1.2}, EdgeCorrection::isotropic);
// K(0.8) ≈ 0.0, K(1.2) ≈ 3.193
```

## See also

- [`spatial_index`](spatial_index.md): index structures for point queries.
- [`processes`](processes.md): Gaussian processes in time.
- [`multivariate`](multivariate.md): covariance, correlation, and distribution tests.
- [`nonparametric`](nonparametric.md): density estimation and smoothing.
- [`rng`](rng.md): random number generation.
- [Documentation hub](../Index.md)
