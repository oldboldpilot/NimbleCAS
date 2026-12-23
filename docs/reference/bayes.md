# `nimblecas.bayes` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bayes/bayes.cppm` and `bayes.cpp`

Conjugate Bayesian analysis. A conjugate prior has the same family as the posterior, so the
posterior is a closed form. The module gives posteriors, marginal likelihoods, predictive
distributions and equal tailed credible intervals for beta-binomial, gamma-Poisson,
gamma-exponential, normal and Dirichlet-multinomial models.

```cpp
import nimblecas.bayes;
```

Depends on [`core`](core.md) and [`special`](special.md).

## Conventions

- A gamma distribution is given by `shape` and `rate`. Its mean is shape / rate.
- `normal_mean_posterior` and `normal_mean_log_marginal` take the observation variance as known.
- `normal_inverse_gamma` is sigma^2 ~ inverse gamma(shape, scale), and mu given sigma^2 is N(mean, sigma^2 / kappa).
- A credible level is strictly between 0 and 1. The intervals are equal tailed.

## Limits

- IEEE double arithmetic. Each function returns a finite result or a `MathError`.
- Parameters: `a`, `b`, `shape`, `rate` (where positive), `kappa` and a Student `df` are at most 1e8. A variance is at most 1e200. A location or mean has absolute value at most 1e100. A Student `scale` is at most 1e100 for an interval.
- Counts are from 0 to 1e8 each. A data set has at most 1e7 values, each with absolute value at most 1e100.
- The beta credible interval finds each end from its own tail, so a level close to 1 keeps its digits.
- Larger parameters lose all digits in differences of log-gamma values, so the limits above are where the module stops.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `CredibleInterval` | `lower` and `upper`. |
| `BetaDistribution` | `a` and `b` (default 1 and 1). |
| `GammaDistribution` | `shape` and `rate` (default 1 and 1). |
| `NormalDistribution` | `mean` and `variance` (default 0 and 1). |
| `NormalInverseGamma` | `mean`, `kappa`, `shape` and `scale` (defaults 0, 1, 1, 1). |
| `StudentDistribution` | `df`, `location` and `scale` (defaults 1, 0, 1). |

### Posteriors

| Function | Result |
| :--- | :--- |
| `beta_binomial_posterior(prior, successes, trials)` | The beta posterior after `successes` of `trials` Bernoulli trials. Successes are from 0 to `trials`. |
| `gamma_poisson_posterior(prior, counts)` | The gamma posterior of a Poisson rate, from the non-negative counts. |
| `gamma_exponential_posterior(prior, data)` | The gamma posterior of the rate of exponential observations. The data are not negative. |
| `normal_mean_posterior(prior, variance, data)` | The normal posterior of the mean, with known observation `variance`. |
| `normal_inverse_gamma_posterior(prior, data)` | The normal inverse gamma posterior of the mean and variance. |
| `dirichlet_multinomial_posterior(prior, counts)` | The Dirichlet posterior, as the prior parameters plus the counts. |

### Marginal likelihoods

The values are natural logarithms.

| Function | Result |
| :--- | :--- |
| `beta_binomial_log_marginal(prior, successes, trials)` | The log marginal likelihood of the number of successes, with the binomial coefficient included. |
| `gamma_poisson_log_marginal(prior, counts)` | The log marginal likelihood of the counts. |
| `gamma_exponential_log_marginal(prior, data)` | The log marginal likelihood of the data. |
| `normal_mean_log_marginal(prior, variance, data)` | The log marginal likelihood of the data, with known variance. |
| `normal_inverse_gamma_log_marginal(prior, data)` | The log marginal likelihood of the data. |
| `dirichlet_multinomial_log_marginal(prior, counts)` | The log marginal likelihood of the counts, with the multinomial coefficient included. |

### Predictive and marginal distributions

| Function | Result |
| :--- | :--- |
| `beta_binomial_predictive(posterior, trials)` | The probabilities of 0 to `trials` successes in that many further trials. |
| `gamma_poisson_predictive(posterior, count)` | The probability of the next count, a negative binomial probability. |
| `gamma_exponential_predictive(posterior, x)` | The density of the next observation at `x` (x at least 0), a Lomax density. |
| `normal_mean_predictive(posterior, variance)` | The normal predictive distribution of the next observation, with known observation `variance`. |
| `normal_inverse_gamma_predictive(posterior)` | The Student predictive distribution of the next observation. |
| `normal_inverse_gamma_mean(posterior)` | The marginal posterior of the mean, as a Student distribution. |

### Credible intervals

Each returns the equal tailed interval at `level`.

| Function | Result |
| :--- | :--- |
| `beta_credible_interval(d, level)` | Interval for a beta distribution. |
| `gamma_credible_interval(d, level)` | Interval for a gamma distribution. |
| `normal_credible_interval(d, level)` | Interval for a normal distribution. |
| `student_credible_interval(d, level)` | Interval for a Student distribution. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A parameter that is not positive or is above its limit; a level not strictly between 0 and 1; negative counts or data where they are not allowed; a count above 1e8; data that are too many or too large. |
| `undefined_value` | A moment or density that does not exist for these parameters. |
| `overflow` | A finite input without a finite result. |

## Example

This is the test `beta_binomial` in `tests/bayes_tests.cpp`. A beta(2, 3) prior with 7 successes in 20 trials.

```cpp
const auto post = beta_binomial_posterior(BetaDistribution{2, 3}, 7, 20).value();
// post.a is 9 and post.b is 16.
const double log_marginal =
    beta_binomial_log_marginal(BetaDistribution{2, 3}, 7, 20).value();
// log_marginal is -2.5376572151735277.
```

## See also

- [`core`](core.md), [`special`](special.md), [`distributions`](distributions.md)
- [Documentation hub](../Index.md)
