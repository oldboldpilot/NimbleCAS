# `nimblecas.processes` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/processes/processes.cppm` (interface), `tools.cppm` (internal partition),
`counting.cpp`, `walks.cpp`, `diffusion.cpp`, `gaussian.cpp`, `queues.cpp`, `levy.cpp`

Stochastic processes whose laws are known in closed form or by a convergent series: exact
distributions at a time, first passage, extremes, equilibrium, and simulated paths. A path is drawn
from the exact law at the requested times, so it has no discretisation error.

Exact rational Markov chains are in [`stochastic`](stochastic.md), schemes for general stochastic
differential equations in [`sde`](sde.md), and symbolic Ito calculus in
[`stochastic_calculus`](stochastic_calculus.md).

```cpp
import nimblecas.processes;  // also imports nimblecas.distributions and nimblecas.rng
```

Depends on [`distributions`](distributions.md), [`random_variables`](random_variables.md),
[`quadrature`](quadrature.md), [`special`](special.md) and [`rng`](rng.md).

## Types

| Name | Meaning |
|---|---|
| `CovarianceFunction` | A function of two times giving the covariance. |
| `GaussianPrediction` | `mean` and `variance` of a Gaussian process at one time. |
| `QueueMeasures` | `utilisation`, `number`, `number_waiting`, `time`, `waiting_time` and `loss` in equilibrium. |
| `SumMoments` | `mean` and `variance` of a random sum. |
| `LevyProcess` | A process with stationary independent increments, given by its exponent. Built by the static members listed below. |

## Counting processes

| Name | Members and meaning |
|---|---|
| `PoissonProcess` | `count`, `arrival`, `count_given`, `thinned`, `merged`, `arrivals` |
| `InhomogeneousPoisson` | `mean_count`, `count`, `arrival_cdf`, `arrivals` by thinning |
| `CompoundPoisson` | `mean`, `variance`, `cdf`, `masses` by Panjer's recursion, `path` |
| `renewal_function(wait, t)`, `renewal_asymptote(wait, t)` | the expected number of renewals up to t, and its limit form |
| `BirthDeathChain` | `transient`, `stationary`, `mean_hitting_time`, `up_probability` on finitely many states |
| `BranchingProcess` | Galton-Watson: `offspring_mean`, `offspring_variance`, `extinction_probability`, `extinct_by`, `generation_masses`, `family_masses`, `path` |

## Random walks and stopping

| Name | Members and meaning |
|---|---|
| `SimpleWalk` | `position_mass`, `first_return_mass`, `return_probability`, `hitting_mass`, `hitting_cdf`, `hitting_probability`, `maximum_survival`, `ruin_probability`, `mean_duration`, `path` |
| `random_sum_moments(x, count)`, `wald_mean(x, mean_count)` | a sum with a random number of terms |
| `adjustment_coefficient(step)` | the r > 0 with E[exp(r X)] = 1, for the bound of Lundberg |

## Diffusions and Gaussian processes

| Name | Members and meaning |
|---|---|
| `BrownianMotion` | drift and volatility: `position`, `transition_density`, `covariance`, `passage_cdf`, `passage_density`, `passage_probability` (the probability that the level is reached), `mean_passage_time`, `maximum_cdf` (P(max over [0, t] <= m)), `minimum_cdf`, `maximum_and_position` (P(max >= m and X_t <= x), for x <= m and m >= 0), `exit_up_probability` (the probability of leaving (lower, upper) at the upper end; the interval contains 0), `mean_exit_time`, `path` |
| `BrownianBridge` | `position`, `covariance`, `maximum_survival`, `minimum_cdf`, `path` |
| `GeometricBrownian` | `position`, `mean`, `covariance`, `logarithm`, `passage_cdf`, `path` |
| `OrnsteinUhlenbeck` | `position`, `stationary`, `covariance`, `stationary_covariance`, `mean_passage_time`, `path` |
| `GaussianProcess` | `joint` law, `given` observations with noise, `at` a time, `covariance`, `path` |
| `squared_exponential_covariance`, `matern_covariance`, `rational_quadratic_covariance`, `periodic_covariance`, `fractional_brownian_covariance` | covariance functions |

## Queues

| Name | Meaning |
|---|---|
| `erlang_b(servers, load)`, `erlang_c(servers, load)` | the probability that all servers are busy |
| `little_number(arrival_rate, mean_time)` | Little's law |
| `MarkovQueue::make`, `::with_capacity` | M/M/c and M/M/c/K: `state_probability`, `measures`, `waiting_survival`, `time_survival` |
| `pollaczek_khinchine(arrival_rate, service)`, `waiting_transform` | M/G/1 |
| `simulate_waits(between_arrivals, service, count, rng)` | Lindley's recursion |

## Levy processes

`LevyProcess::brownian`, `compound_poisson`, `gamma`, `inverse_gaussian`, `cauchy`, `variance_gamma`
and `normal_inverse_gaussian` make a process, and `plus` adds an independent one. Members:
`exponent`, `characteristic`, `mean`, `variance`, `density` and `cdf` by inversion, `path`.

## Errors

| Error | When |
|---|---|
| `domain_error` | A NaN or infinite argument, a negative time, times that decrease, a parameter out of range, a covariance matrix that is not positive definite. |
| `undefined_value` | A mean that is infinite, an unstable queue, a step without an adjustment coefficient. |
| `overflow` | A result beyond the range of double. |
| `not_converged` | An inversion or an extrapolation did not reach its accuracy. |
| `not_implemented` | A size beyond the limits stated in the interface. |

## Limits

- `renewal_function` is exact up to rounding for exponential, gamma and chi-squared waits and for
  waits on the positive integers. Other waits reach a relative accuracy of about 1e-6.
- `BrownianMotion::exit_survival` has an absolute error of about 1e-13, so a tiny probability has no
  correct digits.
- `CompoundPoisson::cdf` needs jumps whose sums stay in a family.
- `LevyProcess::density` and `cdf` need a characteristic function that decays: a compound Poisson
  process alone is `not_converged`.
- `BirthDeathChain` has finitely many states. The number of states times the greatest rate times the
  time is at most 1e8.
- There is no law of the first passage time of an Ornstein-Uhlenbeck process, only its mean, and no
  distribution of the waiting time of M/G/1, only its transform.

## Example

```cpp
const auto x = BrownianMotion::make(0.0, 1.0);
x->mean_exit_time(-1.0, 2.0);                 // 2
const auto queue = MarkovQueue::make(2.0, 3.0, 1);
queue->measures()->number;                    // 2 customers on average
const auto family = BranchingProcess::make({0.25, 0.25, 0.5});
family->extinction_probability();             // 1/2
```

## Tests

`tests/processes_tests.cpp` compares results with reference values from the defining integrals,
matrix exponentials and enumerations, and compares simulated paths under fixed seeds with the exact
laws within 5 standard errors. `tests/fuzz/processes_fuzz.cpp` checks Chapman-Kolmogorov, balance
equations, harmonic functions, reflection, Wald's identities, Little's law and the relations between
the processes.
