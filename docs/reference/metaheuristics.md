# nimblecas.metaheuristics

**Author:** Olumuyiwa Oluwasanmi

Randomized and local search for good solutions: simulated annealing, iterated local search, variable
neighbourhood search, GRASP, a genetic algorithm, differential evolution, particle swarm, CMA-ES,
and 2-opt, Or-opt and ant colonies for tours. Library: `nimblecas_metaheuristics`.

## What is promised

**No function here promises an optimum, or says how far its answer is from one.** For a proven
optimum use [`nimblecas.backtracking`](backtracking.md) or [`nimblecas.maxsat`](maxsat.md). What is
promised:

- the answer is a point the problem allows, and its cost is the one reported;
- it is never worse than the start, or than any point that was evaluated;
- a run is deterministic for its seed, and gives the same bits on every platform as far as the
  callables do.

All functions minimize. A cost of `+infinity` marks a point that is not allowed.

## API

| Name | Points | Method |
| :--- | :--- | :--- |
| `simulated_annealing` | integers | A random neighbour is accepted if no worse, or by chance. |
| `local_descent` | integers | Steepest descent; a local optimum unless the steps ran out. |
| `iterated_local_search` | integers | Disturb the best local optimum and descend again. |
| `variable_neighbourhood_search` | integers | The same with a list of ever larger disturbances. |
| `grasp` | integers | Random greedy constructions, each followed by descent. |
| `genetic_algorithm` | integers | Tournament selection, crossover, mutation, elite. |
| `uniform_crossover`, `order_crossover` | integers | Stock crossovers, for strings and for permutations. |
| `differential_evolution` | a box | Storn and Price, rand/1/bin. |
| `particle_swarm` | a box | Clerc and Kennedy's constriction values by default. |
| `cma_es` | a box | Hansen's covariance matrix adaptation, through the Cholesky factor. |
| `nearest_neighbour` | tours | Always on to the nearest city left. |
| `two_opt` | tours | Reversal of stretches. |
| `or_opt` | tours | Moves of stretches of up to three cities. |
| `ant_colony_tour` | tours | Trails with a floor and a ceiling (Stuetzle and Hoos). |

A point made of integers is a `CandidateState`, a vector of `int64` that the callables give its
meaning. Prices of tours are exact `int64` and need not be symmetric. `TourEstimate::local_optimum`
says whether every move of the kind was tried without gain.

## Limits

- `cma_es` takes at most 200 dimensions.
- The 3-opt move that exchanges two long stretches is not provided.
- The bits were compared on Windows and Linux, both x86-64; identity elsewhere rests on using
  nothing but exactly defined operations.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; a parameter out of range; a start that is not allowed or not in the box; an empty or unbounded box; a cost that is NaN or `-infinity`; a price table that is not square; a start that is not a tour. |
| `overflow` | Prices so large that a tour might not fit `int64`. |
| `not_implemented` | Beyond a limit above. |

## Example

From `tests/metaheuristics_tests.cpp`:

```cpp
const std::vector<RealInterval> box(4, {-5.0, 5.0});
const std::vector<double> start{-3.0, 4.0, 2.0, -1.0};
cma_es(rosenbrock, box, start)->cost;     // below 1e-12
ant_colony_tour(burma14())->cost;         // 3323, which backtracking proves to be the optimum
```

## See also

- [`nimblecas.backtracking`](backtracking.md), [`nimblecas.optimize`](optimize.md)
- [`nimblecas.rng`](rng.md) and [`nimblecas.portable_math`](portable_math.md)
- [Documentation hub](../Index.md)
