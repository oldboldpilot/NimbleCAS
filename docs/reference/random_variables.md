# `nimblecas.random_variables` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/random_variables/random_variables.cppm` (interface), `numeric.cppm` (internal
partition), `exact.cpp`, `symbolic.cpp`, `events.cpp`, `combine.cpp`, `transforms.cpp`

Calculations with random variables: expected values, events, conditioning, joint laws, functions and
combinations of independent variables, characteristic functions and large deviations. Finite
variables with rational probabilities are exact. Everything else works on a
[`Distribution`](distributions.md), whose member `expectation` gives E[g(X)].

```cpp
import nimblecas.random_variables;  // also imports nimblecas.distributions
```

Depends on [`distributions`](distributions.md), [`bigrational`](bigrational.md),
[`symbolic`](symbolic.md), [`expand`](expand.md), [`simplify`](simplify.md) and
[`quadrature`](quadrature.md).

## Exact finite variables

| Name | Meaning |
|---|---|
| `ExactVariable::make(values, probabilities)`, `::uniform(values)` | a variable with rational values and probabilities |
| `expectation`, `mean`, `variance`, `raw_moment`, `central_moment`, `probability`, `cdf` | exact rational results |
| `given(event)` | the variable given an event |
| `image(g)` | the variable g(X) |
| `to_distribution()` | the same with doubles |
| `combine_independent(x, y, g)` | g(X, Y) for independent X and Y |
| `sum_of_copies(x, count)` | the sum of up to 10000 independent copies |
| `ExactJoint::make(xs, ys, table)`, `::independent(x, y)` | a table of joint probabilities |
| `marginal_x`, `marginal_y`, `y_given_x`, `x_given_y` | marginal and conditional variables |
| `covariance`, `squared_correlation`, `correlation`, `is_independent`, `mutual_information` | |
| `explained_variance_y`, `residual_variance_y` | Var(E[Y given X]) and E[Var(Y given X)] |

## Moments with symbolic parameters

`symbolic_moment(family, parameters, n)` gives E[X^n] for n up to 20 as an expression, for the
families of [`probdist`](probdist.md). `symbolic_expectation(polynomial, variable, family, parameters)`
gives the expected value of a polynomial whose coefficients may be symbols too.

## Numeric variables

| Name | Meaning |
|---|---|
| `event_probability(x, event)` | the probability of a union of closed intervals |
| `conditional_probability(x, event, condition)`, `conditional_expectation(x, g, condition)` | |
| `total_mean_and_variance(y, mean, variance)` | mean and variance of X from those of X given Y |
| `JointDensity` | a density of two variables on a rectangle: probabilities, expected values, marginal and conditional densities, correlation, mutual information |
| `image_density`, `image_cdf`, `image_quantile` | the law of a strictly monotone function of X, given as a `MonotoneMap` |
| `closed_combination(op, x, y)` | the family of X op Y, if it closes |
| `combination_cdf`, `combination_survival`, `combination_density` | the law of X op Y for any two independent variables |
| `characteristic_value(x, t)` | E[exp(i t X)] |
| `density_from_characteristic`, `cdf_from_characteristic`, `mass_from_characteristic` | inversion |
| `central_limit_cdf(x, count, s)` | the normal approximation of a sum, with the Berry-Esseen bound |
| `cumulant_generating(x, theta)` | log E[exp(theta X)] |
| `cramer_rate(x, a)`, `chernoff_mean_bound(x, count, a)` | large deviations of the mean |

`Combination` is `sum`, `difference`, `product`, `ratio`, `maximum` or `minimum`.

## Errors

| Error | When |
|---|---|
| `domain_error` | Probabilities that do not add to 1, a condition of probability 0, a bad interval, a NaN argument, a ratio by a variable that can be 0, a density value that is not finite. |
| `undefined_value` | A moment or a generating function that is infinite, a rate that is infinite. |
| `not_implemented` | A combination without a closed family, a density next to an atom or with two poles, a generating function of an unbounded family without a closed form here, a moment above order 20. |
| `overflow` | A result beyond the range of double. |
| `not_converged` | A quadrature did not reach its accuracy, or a characteristic function does not decay fast enough. |

## Limits

- The combination functions have an error of about 1e-10 relative to 1 for a probability, and to the
  largest value for a density. A far tail usually keeps relative accuracy, but that is not promised.
- `conditional_probability` and `conditional_expectation` work with logarithms where the probabilities
  underflow, so a condition such as `X >= 1000` on an exponential variable is no problem.
- `JointDensity` keeps relative accuracy for a density or a mean under an improbable condition. Its
  expected values have an error of about 1e-10 sqrt(E[g^2]).
- `JointDensity` integrates over a rectangle. It checks that the total is 1, so a narrow peak that it
  cannot see is refused: give a breakpoint near it.
- The product and the ratio of two discrete variables compare with z in doubles. That is exact for
  integers.
- The density of a product at 0 is not computed.
- The density or CDF of a variable whose characteristic function decays like a power, for example an
  exponential variable, is `not_converged`.
- `cramer_rate` covers bounded variables and the normal, exponential, gamma, chi-squared, noncentral
  chi-squared, inverse Gaussian, Laplace, logistic, Gumbel, Poisson, Skellam, geometric and negative
  binomial families.

## Example

```cpp
const auto unit = uniform_distribution(0.0, 1.0);
combination_density(Combination::product, *unit, *unit, 0.25);  // log 4
const auto coin = bernoulli_distribution(0.5);
cramer_rate(*coin, 1.0);                                        // log 2
```

## Tests

`tests/random_variables_tests.cpp` uses values worked out by hand and integrals computed by mpmath.
`tests/fuzz/random_variables_fuzz.cpp` checks the laws of total expectation and variance, Bayes'
theorem, closed families against quadrature, exact against numeric results, inversion, and that the
Chernoff and Berry-Esseen bounds hold.
