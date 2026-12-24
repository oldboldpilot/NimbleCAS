# Statistics and simulation

**Author:** Olumuyiwa Oluwasanmi

Descriptive statistics and regression on rational data are exact. Sampling methods are numerical,
and their random numbers come from a counter-based generator, so a run with a fixed seed is
reproducible.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Mean, variance, covariance, median, quantiles of exact data | `stats` | `mean`, `median`, `quantile`, `covariance_matrix` |
| Least squares regression, ridge, weighted least squares | `statinfer` | `ols`, `ridge`, `weighted_ols` |
| Chi-squared goodness of fit and independence | `hyptest` | `chi_squared_goodness_of_fit`, `chi_squared_independence` |
| Maximum likelihood estimates for standard models | `hyptest` | `bernoulli_mle`, `exponential_mle`, `geometric_mle` |
| Moments and generating functions of a distribution, symbolic | `probdist` | `mgf` |
| Reproducible random numbers | `rng` | `threefry_keys`, `uniform_double` |
| Monte Carlo integral | `montecarlo` | `integrate` |
| Markov chain Monte Carlo | `mcmc` | `metropolis_hastings`, `run_parallel_chains` |
| Particle filter, sequential Monte Carlo | `smc` | `bootstrap_particle_filter` |
| Simulated paths of a stochastic differential equation | `sde` | `euler_maruyama`, `milstein` |

## Examples

Exact mean. From `tests/stats_tests.cpp`, test `mean_basic`. The helper `ints` in that file builds
a vector of rationals from integers.

```cpp
import nimblecas.ratpoly.rational;

std::vector<Rational> data{Rational::from_int(1), Rational::from_int(2),
                           Rational::from_int(3), Rational::from_int(4)};
auto m = mean(std::span<const Rational>{data});
// m is 5/2, exactly.
```

Monte Carlo integral. From `tests/montecarlo_tests.cpp`, test `integrate_x_squared_on_unit_interval`.

```cpp
import nimblecas.integrate;

auto r = integrate([](double x) { return x * x; }, 0.0, 1.0, 200000, 20260703);
// The test checks that *r is within 0.02 of 1/3, the exact value of the integral.
```

## Limits

- `stats` is exact over the rationals.
- `statinfer` is exact over the rationals. It solves the normal equations.
- `hyptest` returns the test statistic and compares it with a critical value. It does not compute
  p-values.
- `montecarlo` results are estimates, not exact values. For a fixed seed the result does not depend
  on how the samples are partitioned (test `integrate_is_bit_reproducible_and_partition_independent`).
- `smc` gives statistical estimates. `effective_sample_size` is provided for the weights. The results
  are deterministic for a fixed seed.
- `sde` is numerical. Each path has its own seed.
- `mcmc` chains have seeds derived from the chain index, so parallel chains are reproducible.
