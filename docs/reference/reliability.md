# `nimblecas.reliability` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/reliability/reliability.cppm` and `systems.cpp`, `repair.cpp`

Systems of independent components in block diagrams and fault trees, their probabilities and importance measures, repairable systems with failure trends, and demonstration tests for reliability.

```cpp
import nimblecas.reliability;
```

Which function for which question:

- the system works (block diagram) or fails (fault tree): `EventSystem::probability`, `EventSystem::happens`;
- which component matters most: `EventSystem::importance`;
- minimal path sets or cut sets: `EventSystem::minimal_sets`, `EventSystem::preventing_sets`;
- the number of events that occur: `success_count_law`;
- a run of k failures in a row: `run_probability`;
- availability with repair: `availability`;
- whether failure rate grows or shrinks: `laplace_trend_test`, `power_law_trend_test`;
- power-law growth of reliability: `fit_power_law_process`;
- mean events per system up to each age: `mean_cumulative_function`;
- how many units to test: `demonstration_units`;
- confidence limits on a proportion or rate: `proportion_limits`, `rate_limits`.

## Conventions

**Block diagram and fault tree.** The top event is a Boolean function of independent events 0 through n − 1, built from gates without negation. In a block diagram, event i is "component i works" and the top is "the system works." In a fault tree, events are failures of components and the top is the failure of the system. Gates form a directed acyclic graph: input i < n is an event, and input n + j is gate j, which must be defined before this gate uses it.

**Gate inputs.** Gate j has a least parameter. It outputs true when at least `least` of its inputs are true: 1 for OR, the total number of inputs for AND, and k for "k out of n". Each input may appear in only one gate.

**Watched failures.** For repairable systems, failures occur at ages t_1, t_2, ..., t_m in increasing order, all between 0 and an end age. When the watch ends exactly at the last failure (end = t_m), that failure's age is not random given the end, so it is omitted from sums that compute trends. The watch always leaves out the ending failure when summing.

**Importance.** Each measure reflects a different question about component i: Birnbaum is the derivative of the top probability with respect to p_i; criticality scales Birnbaum by the event probability; Fussell-Vesely is the fraction of the top probability that depends on i; achievement is the increase when i works; prevented is the reduction when i fails.

## Limits

- IEEE double arithmetic.
- 1 to 1000 events.
- Gates: at most 1e6 minimal sets.
- `success_count_law`: at most 10,000 events.
- `run_probability`: at most 10,000 events, 1 ≤ k ≤ 10,000.
- `fit_power_law_process`: at least 2 failures below the end, end ≤ 1e9.
- `mean_cumulative_function`: at most 1e7 (number of systems times number of distinct ages).
- `demonstration_units`: at most 1e6 failures.
- Rates (failure_rate, repair_rate): must be finite and positive.
- Probabilities: 0 ≤ p ≤ 1.
- Confidence: 0 < confidence < 1.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `SystemGate` | A gate with a `least` threshold and a list of `inputs` (event numbers or gate numbers). |
| `EventImportance` | Measures of component i: `birnbaum`, `criticality`, `fussell_vesely`, `achievement`, `prevented`. |
| `EventSystem` | A system of independent events and gates; construct with `from_gates` or `from_sets`. |
| `TrendTest` | `statistic` and `p_value` for a test of whether failure rate is constant. |
| `PowerLawFit` | Power-law process: `shape`, `scale`, `unbiased_shape`, `lower_shape`, `upper_shape`, `rate`. |
| `EventHistory` | One repairable system: a list of `events` (failure ages) and the age at which the watch `end`ed. |
| `MeanCumulativePoint` | At one age: `age`, number of systems `at_risk`, cumulative events `mean`, and `variance`. |
| `ConfidenceLimits` | `lower` and `upper` bounds at a given confidence level. |

### Systems and gates

| Function | Meaning |
| :--- | :--- |
| `EventSystem::from_gates(events, gates)` | Construct from a list of gates; the last gate is the top. |
| `EventSystem::from_sets(events, sets)` | Construct from path sets (block diagram) or cut sets (fault tree). |
| `EventSystem::events()` | The number of events. |
| `EventSystem::probability(p)` | The probability that the top happens, given event probabilities. By decision diagram, exact except for rounding. |
| `EventSystem::happens(events)` | Whether the top is true for a specific state of all events. |
| `EventSystem::importance(p)` | Importance measures for each event at the given probabilities. Undefined when the top has probability 0. |
| `EventSystem::minimal_sets()` | The minimal sets of events that make the top happen, sorted by size then lexicographically. At most 1e6. |
| `EventSystem::preventing_sets()` | The minimal sets that must fail to prevent the top. For a fault tree, the minimal path sets. |

### Counts and runs

| Function | Meaning |
| :--- | :--- |
| `success_count_law(p)` | The law of the number of independent events (the Poisson binomial): a vector where entry k is the probability that exactly k happen. |
| `run_probability(p, k)` | The probability that at least k events in a row happen, for a "consecutive k out of n" system where p are failure probabilities. |
| `availability(failure_rate, repair_rate, time)` | The probability that one component works at a time after it was new. At infinite time, the steady-state availability. |

### Trend tests

| Function | Meaning |
| :--- | :--- |
| `laplace_trend_test(failures, end)` | Test for constant failure rate: the sum of ages vs. its law under constant rate, normally distributed in the limit. Positive values suggest a growing rate. |
| `power_law_trend_test(failures, end)` | Test for constant rate using the power-law process model: 2 × sum ln(end / t_i), chi-squared with twice the number of failures. Small values suggest a growing rate. |
| `fit_power_law_process(failures, end, confidence)` | Fit failures at a power-law rate; return shape, scale, and confidence limits on shape. Undefined for fewer than 2 failures before the end. |

### Multiple systems

| Function | Meaning |
| :--- | :--- |
| `mean_cumulative_function(systems)` | The Nelson mean cumulative function: the mean number of events per system up to each age at which one happens, with variance (robust to within-system dependence). |

### Demonstration

| Function | Meaning |
| :--- | :--- |
| `demonstration_units(reliability, confidence, failures)` | The smallest sample size to demonstrate the given reliability at the confidence level, allowing at most `failures` (default 0) of the units to fail. |
| `proportion_limits(successes, trials, confidence)` | Confidence limits (Clopper-Pearson) on a proportion from `successes` out of `trials`. |
| `rate_limits(failures, total_time, confidence, at_failure)` | Confidence limits on a failure rate from `failures` and the total observation `time`. When `at_failure` is true, the test ended at the last failure (not at a planned time). |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A value that is not finite; a probability outside [0, 1]; a gate that uses itself; a parameter (least, k, rate, confidence) outside its range; an event index out of range; failures not sorted; end of watch ≤ 0. |
| `undefined_value` | The top probability is 0 when computing importance; fewer than 2 failures before the end when fitting power-law; a watch with no failures before the end. |
| `not_implemented` | A size or parameter limit exceeded; a diagram or set list exceeding the limits of `nimblecas.boolean_functions`. |
| `overflow` | A finite input that does not yield a finite result. |

## Example

```cpp
// A bridge of five components: left (0, 1), right (2, 3), middle (4).
// At probabilities p = {0.9, 0.8, 0.7, 0.95, 0.6}, the system works with probability 0.94366.
const auto sets = std::vector<std::vector<std::size_t>>{{0, 2}, {1, 3}, {0, 4, 3}, {1, 4, 2}, {0, 1, 2}};
const auto system = EventSystem::from_sets(5, sets).value();
const auto p = std::vector<double>{0.9, 0.8, 0.7, 0.95, 0.6};
const double reliability = system.probability(p).value();  // 0.94366

// Repairable system: 10 failures at ages {5, 40, 43, 175, 389, 712, 747, 795, 1299, 1478}, watched to age 1500.
const auto failures = std::vector<double>{5.0, 40.0, 43.0, 175.0, 389.0, 712.0, 747.0, 795.0, 1299.0, 1478.0};
const auto trend = power_law_trend_test(failures, 1500.0).value();
// statistic 37.228, p_value 0.0220, suggesting shape ≠ 1 (not constant rate).
const auto fit = fit_power_law_process(failures, 1500.0, 0.95).value();
// shape 0.5372, scale 20.639, rate 0.00358 (mean time to next failure 279 hours).

// Demonstration: 22 units with no failures prove reliability 0.9 at confidence 0.9.
const auto n = demonstration_units(0.9, 0.9).value();  // 22
```

## See also

- [`boolean_functions`](boolean_functions.md): minimal sets and hitting sets.
- [`survival`](survival.md): Kaplan-Meier curves and Weibull fits.
- [`processes`](processes.md): renewal and Poisson processes.
- [`graph_polynomials`](graph_polynomials.md): reliability polynomial of a graph.
- [Documentation hub](../Index.md)
