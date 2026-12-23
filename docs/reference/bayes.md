# `nimblecas.bayes` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bayes/bayes.cppm`

Conjugate Bayesian analysis: posteriors, marginal likelihoods, predictive distributions and
equal tailed credible intervals for beta-binomial, gamma-Poisson, gamma-exponential, normal and
Dirichlet-multinomial models.

```cpp
import nimblecas.bayes;
```

Depends on [`core`](core.md) and [`special`](special.md).

## Limits

- IEEE double arithmetic. Each function returns a finite result or a `MathError`.
- Gamma distributions are parameterized by shape and rate.
- `normal_mean_posterior` and `normal_mean_log_marginal` take the observation variance as known.
- Only the conjugate pairs in the API table are provided.
- Credible intervals are equal tailed. Each end is found from its own tail, so that a level close to
  1 keeps its accuracy.
- Shape parameters and pseudo-counts are at most 1e8, else `domain_error`. The marginal likelihoods
  keep about 12 digits up to there.

## API

| Name | Result |
| :--- | :--- |
| `beta_binomial_posterior` | Beta posterior from successes and trials. |
| `gamma_poisson_posterior` | Gamma posterior from Poisson counts. |
| `gamma_exponential_posterior` | Gamma posterior from exponential observations. |
| `normal_mean_posterior` | Normal posterior for the mean, known variance. |
| `normal_inverse_gamma_posterior` | Normal inverse gamma posterior for mean and variance. |
| `dirichlet_multinomial_posterior` | Dirichlet posterior from category counts. |
| `beta_binomial_log_marginal` | Log marginal likelihood, binomial coefficient included. |
| `gamma_poisson_log_marginal` | Log marginal likelihood of the counts. |
| `gamma_exponential_log_marginal` | Log marginal likelihood of the data. |
| `normal_mean_log_marginal` | Log marginal likelihood, known variance. |
| `normal_inverse_gamma_log_marginal` | Log marginal likelihood of the data. |
| `dirichlet_multinomial_log_marginal` | Log marginal likelihood, multinomial coefficient included. |
| `beta_binomial_predictive` | Probabilities of 0 to `trials` successes in further trials. |
| `gamma_poisson_predictive` | Negative binomial probability of the next count. |
| `gamma_exponential_predictive` | Lomax density of the next observation at x >= 0. |
| `normal_mean_predictive` | Normal predictive distribution. |
| `normal_inverse_gamma_predictive` | Student predictive distribution. |
| `normal_inverse_gamma_mean` | Marginal posterior of the mean, as a Student distribution. |
| `beta_credible_interval` | Equal tailed interval at a given level. |
| `gamma_credible_interval` | Equal tailed interval at a given level. |
| `normal_credible_interval` | Equal tailed interval at a given level. |
| `student_credible_interval` | Equal tailed interval at a given level. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A parameter that is not positive, or bad counts or data. |
| `undefined_value` | A moment or density that does not exist for these parameters. |
| `overflow` | A finite input without a finite result. |

## Example

The posterior of a beta(2, 3) prior after 7 successes in 20 trials, as in `tests/bayes_tests.cpp`:

```cpp
const auto post = beta_binomial_posterior(BetaDistribution{2, 3}, 7, 20).value();
// post.a == 9, post.b == 16
const double log_marginal =
    beta_binomial_log_marginal(BetaDistribution{2, 3}, 7, 20).value();
// -2.5376572151735277
```

## See also

- [`core`](core.md), [`special`](special.md)
- [Documentation hub](../Index.md)
