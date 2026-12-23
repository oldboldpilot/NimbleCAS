# `nimblecas.distributions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/distributions/distributions.cppm` (interface), `law.cppm` (internal partition),
`kernel.cpp`, `law.cpp`, `continuous.cpp`, `discrete.cpp`, `derived.cpp`, `fit.cpp`, `multivariate.cpp`

Probability distributions with numeric parameters. A `Distribution` answers for its density, both
tails, quantiles, moments, entropy and random variates. The two tails are computed separately, so
P(X > x) keeps its digits when it is 1e-300, and the logarithms keep them below that.

```cpp
import nimblecas.distributions;
```

Depends on [`core`](core.md), [`rng`](rng.md), [`special`](special.md) and
[`quadrature`](quadrature.md). For distributions with symbolic parameters see
[`probdist`](probdist.md).

## Members of `Distribution`

| Member | Result |
|---|---|
| `density`, `log_density` | the density, or the probability of a point of a discrete distribution |
| `cdf`, `survival`, `log_cdf`, `log_survival` | P(X <= x), P(X > x) and their logarithms |
| `quantile(p)` | the least x with P(X <= x) >= p |
| `survival_quantile(q)` | the least x with P(X > x) <= q; use it for a small upper tail |
| `median`, `mode`, `support` | |
| `hazard` | density / P(X > x), or P(X = x) / P(X >= x) for a discrete distribution |
| `mean`, `variance`, `standard_deviation`, `skewness`, `kurtosis`, `excess_kurtosis` | |
| `raw_moment(n)`, `central_moment(n)` | n up to 60 |
| `expectation(g)` | E[g(X)] for a function given as code |
| `entropy` | in nats |
| `sample(rng)`, `samples(count, seed)` | variates; the same seed gives the same values |
| `log_likelihood(data)` | |
| `to_string`, `parameters`, `is_discrete` | |

## Families

| Continuous | Parameters |
|---|---|
| `normal_distribution` | mean, standard deviation |
| `lognormal_distribution` | mean and deviation of the logarithm |
| `uniform_distribution`, `arcsine_distribution` | lower, upper |
| `exponential_distribution` | rate |
| `gamma_distribution`, `inverse_gamma_distribution`, `weibull_distribution` | shape, scale |
| `beta_distribution`, `kumaraswamy_distribution` | a, b |
| `chi_squared_distribution`, `chi_distribution`, `student_t_distribution` | degrees of freedom |
| `noncentral_chi_squared_distribution`, `noncentral_t_distribution` | degrees of freedom, noncentrality |
| `f_distribution` | two degrees of freedom |
| `gumbel_distribution`, `cauchy_distribution`, `laplace_distribution`, `logistic_distribution`, `levy_distribution` | location, scale |
| `frechet_distribution` | shape, scale, location |
| `generalized_extreme_value_distribution`, `generalized_pareto_distribution` | location, scale, shape |
| `pareto_distribution` | minimum, shape |
| `rayleigh_distribution`, `maxwell_distribution` | scale |
| `rice_distribution` | distance, scale |
| `triangular_distribution` | lower, peak, upper |
| `von_mises_distribution` | mean, concentration |
| `inverse_gaussian_distribution` | mean, shape |

| Discrete | Parameters |
|---|---|
| `bernoulli_distribution`, `geometric_distribution`, `logarithmic_distribution` | p |
| `binomial_distribution` | trials, p |
| `poisson_distribution` | mean |
| `negative_binomial_distribution` | successes, p; counts the failures |
| `hypergeometric_distribution` | items, marked, draws |
| `discrete_uniform_distribution` | lower, upper |
| `zeta_distribution` | s |
| `beta_binomial_distribution` | trials, a, b |
| `skellam_distribution` | two means |

| Made from others | Meaning |
|---|---|
| `truncated_distribution(x, lower, upper)` | x given that it is in the interval |
| `mixture_distribution(weights, components)` | a component chosen at random |
| `affine_distribution(x, a, b)` | a x + b; a may be negative |
| `order_statistic_distribution(x, k, n)` | the k-th smallest of n independent copies |
| `empirical_distribution(data)`, `finite_distribution(values, weights)` | finitely many points |

`fit_distribution(family, data)` gives the maximum likelihood member of a family in `FitFamily`:
normal, lognormal, uniform, exponential, laplace, gamma, beta, weibull, pareto, rayleigh,
inverse_gaussian, gumbel, bernoulli, poisson, geometric.

## Several variables

| Class | Members besides `make`, `mean`, `covariance`, `marginal`, `sample` |
|---|---|
| `MultivariateNormal` | `density`, `log_density`, `mahalanobis_squared`, `entropy`, `box_probability` (1 or 2 dimensions) |
| `DirichletDistribution` | `density`, `log_density`, `entropy`, `concentration` |
| `MultinomialDistribution` | `mass`, `log_mass`, `trials`, `probabilities` |

## Errors

| Error | When |
|---|---|
| `domain_error` | A parameter outside its range, a NaN argument, p outside [0, 1], the logarithm of a probability of 0, the quantile at 0 or 1 where the support has no end. |
| `undefined_value` | A moment that is infinite or does not exist, the density at a pole, a mode that is not unique. |
| `not_implemented` | A parameter outside the verified range, a moment of an order above 60, a mode that is not computed. |
| `overflow` | A result beyond the range of double. |
| `not_converged` | A series or a quadrature did not reach its accuracy. |

## Limits

- Shape parameters are accepted in [1e-3, 1e9]. The narrower ranges of some families, for example a
  noncentrality of at most 1e4, are given with each function in the interface.
- The logarithm of a probability has a relative error of about 1e-12. A probability e^-u then has a
  relative error of about 1e-12 max(1, u). The probability of one point of an order statistic of a
  discrete distribution is a difference, and is accurate to 1e-10 relative to 1 only.
- A p within a relative 1e-13 of a step of a discrete CDF counts as that step, because both are
  rounded: the quantile of `binomial(2, 0.5)` at 0.25 is 0, and just above it is 1.
- Near an end of the support that is not 0, x itself has too few digits to say how far away the end
  is. Shift the variable if that matters.
- `expectation` assumes a smooth g. Split the integral at a jump with `truncated_distribution`.
- The box probability of a corner against the correlation is accurate to 1e-9 at 1e-113.
- The shape of the generalized extreme value distribution is positive for a heavy upper tail. SciPy
  uses the opposite sign.

## Example

```cpp
const auto z = normal_distribution(0.0, 1.0);
z->survival_quantile(1e-300);                       // 37.047096299361201
const auto far = truncated_distribution(*z, 40.0, 41.0);
far->mean();                                        // 40.024968847207262
const auto die = discrete_uniform_distribution(1, 6);
order_statistic_distribution(*die, 2, 2)->mean();   // 161 / 36, the larger of two dice
```

## Tests

`tests/distributions_tests.cpp` compares with values computed by mpmath from the defining formulas:
densities and both tails at 287 points down to 1e-300 and below, moments, quantiles at the exact
steps of discrete distributions, fits and bivariate boxes. `tests/fuzz/distributions_fuzz.cpp` draws
families, parameters and derived distributions, and checks the laws that connect the members and the
families.
