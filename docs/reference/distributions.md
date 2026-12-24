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

| Member | Result and errors |
|---|---|
| `density`, `log_density` | `Result<double>`: the density, or the probability of a point of a discrete distribution. It is 0 outside the support, and `undefined_value` where it is infinite. `log_density` is `domain_error` where the density is 0. |
| `cdf`, `survival`, `log_cdf`, `log_survival` | `Result<double>`: P(X <= x), P(X > x) and their logarithms. x may be infinite. The logarithms are `domain_error` where the probability is 0. |
| `quantile(p)` | `Result<double>`: the least x with P(X <= x) >= p. At p = 0 and p = 1 it is the end of the support, or `domain_error` if that end is unbounded. |
| `survival_quantile(q)` | `Result<double>`: the least x with P(X > x) <= q; use it for a small upper tail. The same conventions as `quantile`. |
| `median` | `Result<double>`, with the same conventions as `quantile`. |
| `mode` | `Result<double>`: the point where the density is largest, or infinite. For a discrete distribution with two neighbouring such points, it is the lesser one. `undefined_value` if there is no single such point, and `not_implemented` for mixtures, most order statistics, the noncentral t distribution, and some truncated distributions that do not contain the mode of the original. |
| `support` | `DistributionSupport`: the smallest closed interval with probability 1. |
| `hazard` | `Result<double>`: density / P(X > x), or P(X = x) / P(X >= x) for a discrete distribution. `domain_error` where the denominator is 0. |
| `mean`, `variance`, `standard_deviation`, `skewness`, `kurtosis`, `excess_kurtosis` | `Result<double>`. A moment that is infinite or does not exist is `undefined_value`. The error is relative to the absolute moment of order n, about 0 or about the mean, so a moment that cancels to nearly 0 has few correct digits. `skewness` is `undefined_value` if the variance is 0. `kurtosis` is 3 for the normal distribution. `excess_kurtosis` is 0 for it, and it does not depend on the scale. |
| `raw_moment(n)`, `central_moment(n)` | `Result<double>`. n is at most `kMaxMomentOrder` (60); a higher order is `not_implemented`. |
| `expectation(g)` | `Result<double>`: E[g(X)] for a function given as code. `domain_error` if a value of g is not finite. Refused if either half of the probability scale does not converge, as for E[X] of a Cauchy variable. See Limits. |
| `entropy` | `Result<double>`, in nats: differential entropy, or Shannon entropy for a discrete distribution. Closed forms are used where the family has one. |
| `sample(rng)`, `samples(count, seed)` | Variates. `sample` advances the generator and gives `Result<double>`. `samples` gives `Result<std::vector<double>>` of `count` values. The same seed gives the same values. |
| `log_likelihood(data)` | `Result<double>`: the sum of `log_density` over the data. `domain_error` if a point has density 0 or there is no data. |
| `to_string`, `parameters`, `is_discrete` | `to_string` names the family with its parameters, for example gamma(2, 0.5). `parameters` gives them in the same order; it is empty for truncated, mixture, affine, order statistic, empirical and finite distributions. `is_discrete` is a bool. |

## Types

| Name | Meaning |
|---|---|
| `Distribution` | One distribution of one real variable. Values are cheap to copy and do not change. |
| `DistributionSupport` | `lower` and `upper`, the smallest closed interval with probability 1. An empty end is unbounded. |
| `RealFunction` | A function from a real number to a real number, used by `expectation`. |
| `kMaxMomentOrder` | 60: the highest order of a moment that `raw_moment` and `central_moment` compute. |
| `FitFamily` | The families that `fit_distribution` can fit (listed under Families). |
| `MultivariateNormal`, `DirichletDistribution`, `MultinomialDistribution` | Distributions of several variables (listed below). |

## Families

Each constructor returns `Result<Distribution>`. `domain_error` means a parameter that is not finite
or is outside its range: a location is any finite number, and a scale or rate is positive.
`not_implemented` means a shape outside [1e-3, 1e9], or a narrower range given under Limits.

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
| `truncated_distribution(x, lower, upper)` | x given that it is in the interval; the limits may be infinite. `domain_error` if lower > upper, or the interval has no probability that a double can hold the logarithm of. |
| `mixture_distribution(weights, components)` | a component chosen at random, with probability weights[i] / sum. `domain_error` for no components, sizes that differ, a weight that is negative or not finite, all weights 0, or both continuous and discrete parts. |
| `affine_distribution(x, a, b)` | a x + b; a may be negative. `domain_error` for a = 0. |
| `order_statistic_distribution(x, k, n)` | the k-th smallest of n independent copies, with 1 <= k <= n <= 1e9. `domain_error` if k or n is outside that. For a uniform variable it is a scaled beta distribution. `not_implemented` for an order statistic of a mixture of discrete distributions that are not on the integers. |
| `empirical_distribution(data)`, `finite_distribution(values, weights)` | finitely many points. Empirical: each observation has probability 1 / n; `domain_error` for no data or a value that is not finite. Finite: `values[i]` has probability `weights[i]` / sum; repeated values are added up. |

`fit_distribution(family, data)` gives the maximum likelihood member of a family in `FitFamily`:
normal, lognormal, uniform, exponential, laplace, gamma, beta, weibull, pareto, rayleigh,
inverse_gaussian, gumbel, bernoulli, poisson, geometric. It returns `Result<Distribution>`.
`domain_error` for no data, a value outside the support of every member, or data with no maximum
likelihood (all values equal, for a family with a scale and a shape or location). For laplace the
location is the lower median.

## Several variables

| Class | Members besides `make`, `mean`, `covariance`, `marginal`, `sample` |
|---|---|
| `MultivariateNormal` | `density`, `log_density`, `mahalanobis_squared`, `entropy`, `box_probability` (1 or 2 dimensions) |
| `DirichletDistribution` | `density`, `log_density`, `entropy`, `concentration` |
| `MultinomialDistribution` | `mass`, `log_mass`, `trials`, `probabilities` |

- `MultivariateNormal::make(mean, covariance)`: `domain_error` unless the covariance is square with the
  size of the mean, symmetric and numerically positive definite, and everything is finite.
  `density` and `log_density` take a point of that dimension; `domain_error` for another dimension or
  a point that is not finite. `mahalanobis_squared` is (x - mean)' covariance^-1 (x - mean).
  `entropy` returns a `double`. `marginal(i)` is `domain_error` if there is no coordinate i.
- `MultivariateNormal::box_probability(lower, upper)`: P(lower <= X <= upper) in 1 or 2 dimensions,
  with relative accuracy also far from the mean. Limits may be infinite. `not_implemented` for a
  higher dimension.
- `DirichletDistribution::make(concentration)` needs at least 2 concentrations, each in the range of a
  shape parameter. `density` is with respect to the first n - 1 coordinates. x must have n coordinates
  that add to 1 within 1e-12, or `domain_error`. The density is 0 for a negative coordinate, or on a
  face where it vanishes, and `undefined_value` where it is infinite. `log_density` is `domain_error`
  where the density is 0. `entropy` returns `Result<double>`.
- `MultinomialDistribution::make(trials, probabilities)`: trials in [0, 1e9], and at least one
  probability, each in [0, 1], that add to 1 within 1e-12. `mass(counts)` is P(counts): 0 unless the
  counts are not negative and add to the trials; `domain_error` for another size. `log_mass` is its
  logarithm. `sample` returns `Result<std::vector<std::int64_t>>`.

## Errors

| Error | When |
|---|---|
| `domain_error` | A parameter outside its range, a NaN argument, p outside [0, 1], the logarithm of a probability of 0, the quantile at 0 or 1 where the support has no end. |
| `undefined_value` | A moment that is infinite or does not exist, the density at a pole, a mode that is not unique. |
| `not_implemented` | A parameter outside the verified range, a moment of an order above 60, a mode that is not computed. |
| `overflow` | A result beyond the range of double. |
| `not_converged` | A series or a quadrature did not reach its accuracy. |

## Limits

- Shape parameters are accepted in [1e-3, 1e9], the range that was verified. The shape of the
  generalized extreme value and generalized Pareto distributions is in [-100, 100], and 0 is allowed.
- Other narrower ranges from the interface: a noncentrality in [0, 1e4] for the noncentral
  chi-squared; degrees in [0.5, 1e6] and a noncentrality of absolute value at most 100 for the
  noncentral t; a concentration in [0, 1e6] for von Mises; a ratio of shape to mean in [1e-3, 1e6] for
  the inverse Gaussian; distance / scale at most 100 for Rice; a minimum above 0 for Pareto.
- Counts are at most 1e9. Discrete families: p in (0, 1] for geometric, and p in (0, 1) for
  negative binomial, with `not_implemented` below 1e-9. Logarithmic p outside [1e-9, 1 - 1e-9] and zeta
  s outside [1.001, 1000] are `not_implemented`. Hypergeometric has at most 1e6 items, beta-binomial
  at most 1e5 trials, and Skellam means are in (0, 5000].
- The probability of one point of an order statistic of a discrete distribution is computed as a
  difference of two probabilities, so it is only as accurate as that difference.
- A p within a relative 1e-13 of a step of a discrete CDF counts as that step, because both are
  rounded: the quantile of `binomial(2, 0.5)` at 0.25 is 0, and just above it is 1.
- Near an end of the support that is not 0, x itself has too few digits to say how far away the end
  is. Shift the variable if that matters.
- `expectation` assumes a smooth g. Split the integral at a jump with `truncated_distribution`.
- `MultivariateNormal::box_probability` is accurate in one and two dimensions, including far from the mean. It is not available in higher dimensions.
- The shape of the generalized extreme value distribution is positive for a heavy upper tail. SciPy
  uses the opposite sign.

## Example

```cpp
constexpr double kInf = std::numeric_limits<double>::infinity();

auto close(TestContext& t, const Result<double>& r, double expected, double tolerance, std::string_view what) -> void {
    const double miss = r ? std::abs(*r - expected) : kInf;
    t.expect(miss <= tolerance * std::abs(expected) || (expected == 0.0 && miss <= tolerance),
             r ? std::format("{}: got {}, expected {}, relative error {:.2g}", what, *r, expected,
                             miss / std::abs(expected))
               : std::format("{}: refused with '{}', expected {}", what, to_string_view(r.error()), expected));
}

// From continuous_quantiles in tests/distributions_tests.cpp.
const auto normal = normal_distribution(0.0, 1.0);
// ...
close(t, normal->survival_quantile(1e-300), 37.047096299361201, 1e-15, "normal, upper 1e-300");
```

The test checks that the upper quantile of the standard normal at probability 1e-300 is
37.047096299361201, to a relative 1e-15.

## Tests

`tests/distributions_tests.cpp` compares densities and both tails with independent reference values,
down to 1e-300 and below, and checks moments, quantiles at the steps of discrete distributions,
fits and bivariate boxes. `tests/fuzz/distributions_fuzz.cpp` draws
families, parameters and derived distributions, and checks the laws that connect the members and the
families.
