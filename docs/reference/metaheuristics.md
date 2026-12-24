# `nimblecas.metaheuristics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/metaheuristics/metaheuristics.cppm` and `.cpp` files in `src/metaheuristics`

Randomized and local search for good solutions to minimization problems: simulated annealing, local
descent, iterated local search, variable neighbourhood search, GRASP, a genetic algorithm,
differential evolution, particle swarm, CMA-ES, and the tour heuristics nearest neighbour, 2-opt,
Or-opt and ant colony optimization. The library is `nimblecas_metaheuristics`.

```cpp
import nimblecas.metaheuristics;
```

Depends on [`rng`](rng.md) and [`portable_math`](portable_math.md).

## What is promised

No function here promises an optimum, and none says how far its answer is from one. For a proven
optimum use [`backtracking`](backtracking.md) or [`maxsat`](maxsat.md). What is promised:

- The answer is a point the problem allows, and its cost is the cost reported.
- It is never worse than the start, or than any point that was evaluated.
- A run is deterministic for its seed. The random choices use [`rng`](rng.md) and [`portable_math`](portable_math.md), so a seed gives the same run on every platform, as far as the callables do.

All functions minimize. A cost of `+infinity` marks a point that is not allowed.

## Conventions

- A point made of integers is a `CandidateState`, a vector of `int64`. The callables give it its meaning.
- A real point is a vector of `double` inside a box of `RealInterval`s.
- A tour lists each city once. `cost[i][j]` is the price of going from city i to city j. Prices are exact `int64` and need not be symmetric.
- A cost function is called with a point, and returns a `double`. Callables must be pure, apart from the generator they are handed, and must not throw.

## Limits

- `cma_es` takes at most 200 dimensions.
- The tour heuristics take at most `max_moves` improving moves, which defaults to 100,000.
- No function gives a bound on the distance from the optimum.

## Types

| Name | Meaning |
| :--- | :--- |
| `CandidateState` | A vector of `int64`. |
| `CandidateCost` | A function from a candidate to its cost (a `double`). |
| `CandidateMove` | A function from a candidate and a generator to a new candidate (a random neighbour). |
| `CandidateNeighbours` | A function from a candidate to the list of its neighbours. |
| `CandidateCrossover` | A function from two parents and a generator to a child, or an error. |
| `CandidateResult` | `state`, `cost` and `evaluations` (the number of cost evaluations). |
| `AnnealingOptions` | `steps` (default 100,000), `hot` (the starting temperature, default 1), `cold` (the final one, default 1e-3; it falls geometrically) and `seed`. |
| `GeneticOptions` | `population` (60), `generations` (200), `tournament` (3: parents are the best of this many random members), `elite` (2: the best members pass on unchanged), `crossover_rate` (0.9), `mutation_rate` (0.2, for each child) and `seed`. |
| `RealCost` | A function from a real point to its cost. |
| `RealInterval` | `low` and `high`. |
| `RealResult` | `point` (inside the box), `cost` and `evaluations`. |
| `EvolutionOptions` | `population` (40, at least 4), `generations` (500), `weight` (0.7, in (0, 2]), `crossover` (0.9, the probability that a coordinate comes from the mutant) and `seed`. |
| `SwarmOptions` | `particles` (40), `rounds` (500), `inertia` (0.7298), `own` (1.49618, the pull towards the particle's best point), `social` (1.49618, the pull towards the best point of all) and `seed`. The last three are Clerc and Kennedy's constriction values. |
| `CovarianceOptions` | `step` (0.3: the first standard deviation, as a fraction of each side), `population` (0 means 4 + 3 ln n, as Hansen recommends), `generations` (500) and `seed`. |
| `TourEstimate` | `tour`, `cost` and `local_optimum` (true when no move of the kind tried improves the tour). |
| `AntOptions` | `ants` (20), `rounds` (100), `trail_power` (1), `nearness_power` (3: the exponent of 1 / (1 + cost above the cheapest)), `evaporation` (0.1, in (0, 1]) and `seed`. |

## API

### Integer points

| Function | Parameters and result |
| :--- | :--- |
| `simulated_annealing(cost, neighbour, start, options)` | A random neighbour is taken if it is no worse, and otherwise with probability exp(-increase / temperature). `cold` must be above 0 and at most `hot`. |
| `local_descent(cost, neighbours, start, max_steps)` | Steepest descent: moves to the best neighbour while that improves. The result is a local optimum if the steps did not run out. |
| `iterated_local_search(cost, neighbours, disturb, start, rounds, seed)` | Descends, disturbs the best local optimum, and descends again, for `rounds` rounds. |
| `variable_neighbourhood_search(cost, shakes, neighbours, start, rounds, seed)` | A random point of the k-th shaking neighbourhood of the best solution, then descent. After an improvement k starts again at the first shake. |
| `grasp(cost, construct, neighbours, rounds, seed)` | Random greedy constructions, each followed by descent. `construct` must return an allowed state. |
| `genetic_algorithm(cost, crossover, mutate, start, options)` | A genetic algorithm. The population starts from `start` and its mutations. `elite` must be below `population`. |
| `uniform_crossover(a, b, rng)` | Each position comes from one parent or the other. The parents must have the same length. |
| `order_crossover(a, b, rng)` | For permutations: a random stretch of `a`, with the rest in the order of `b`. Both must hold the same values, all different. |

### Real points

The three functions below start from `start` and from random points of the box.

| Function | Parameters and result |
| :--- | :--- |
| `differential_evolution(cost, box, start, options)` | Storn and Price's differential evolution, variant rand/1/bin. |
| `particle_swarm(cost, box, start, options)` | A particle swarm: each particle moves by its own best point and the best point of all. |
| `cma_es(cost, box, start, options)` | Hansen's covariance matrix adaptation evolution strategy, sampling through the Cholesky factor. Points outside the box are moved to its boundary, and ranked behind by their distance from it. It stops early once the steps are too small to matter. |

The box must be non-empty and bounded, and `start` must lie inside it.

### Tours

| Function | Parameters and result |
| :--- | :--- |
| `nearest_neighbour(cost, from)` | The tour that goes from `from` (default city 0) always to the nearest city not yet visited. |
| `two_opt(cost, start, max_moves)` | Reverses stretches of the tour while that improves it. |
| `or_opt(cost, start, max_moves)` | Moves stretches of up to three cities, in either direction, while that improves the tour. |
| `ant_colony_tour(cost, options)` | Ant colony optimization, with trail limits as in Stuetzle and Hoos. It starts from the nearest-neighbour tour from city 0. `local_optimum` is false, since nothing is claimed about the result. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; a parameter out of range; a start that is not allowed or lies outside the box; an empty or unbounded box; a cost that is NaN or `-infinity`; a price table that is not square; no cities; a start that is not a tour; `elite` not below `population`; crossover of parents with different lengths. |
| `overflow` | Prices so large that a tour might not fit `int64`. |
| `not_implemented` | Beyond a limit above. |

## Example

These values are from `tests/metaheuristics_tests.cpp`. The test box is four dimensions from -5 to 5,
and the start is {-3, 4, 2, -1}.

```cpp
using Longs = std::vector<std::int64_t>;
const std::vector<RealInterval> box(4, {-5.0, 5.0});

auto burma14() -> std::vector<Longs> {
    constexpr std::array<std::pair<double, double>, 14> kPlaces{
        {{16.47, 96.10}, {16.47, 94.44}, {20.09, 92.54}, {22.39, 93.37}, {25.23, 97.24}, {22.00, 96.05},
         {20.47, 97.02}, {17.20, 96.29}, {16.30, 97.38}, {14.05, 98.12}, {16.53, 97.38}, {21.52, 95.59},
         {19.41, 97.13}, {20.09, 94.55}}};
    const auto radians = [](double x) {  // TSPLIB's geographical coordinates, degrees.minutes
        const double degrees = std::trunc(x);
        return 3.141592 * (degrees + 5.0 * (x - degrees) / 3.0) / 180.0;
    };
    std::vector<Longs> cost;
    for (const auto& [x1, y1] : kPlaces) {
        cost.emplace_back();
        for (const auto& [x2, y2] : kPlaces) {
            const double q1 = std::cos(radians(y1) - radians(y2));
            const double q2 = std::cos(radians(x1) - radians(x2));
            const double q3 = std::cos(radians(x1) + radians(x2));
            cost.back().push_back(static_cast<std::int64_t>(
                6378.388 * std::acos(0.5 * ((1.0 + q1) * q2 - (1.0 - q1) * q3)) + 1.0));
        }
    }
    return cost;
}

auto rosenbrock(std::span<const double> x) -> double {
    double sum = 0.0;
    for (const auto [a, b] : x | std::views::adjacent<2>) {
        sum += 100.0 * (b - a * a) * (b - a * a) + (1.0 - a) * (1.0 - a);
    }
    return sum;
}
const std::vector<double> start{-3.0, 4.0, 2.0, -1.0};
cma_es(rosenbrock, box, start)->cost;        // below 1e-12
ant_colony_tour(burma14())->cost;            // 3323, the known optimum of the burma14 instance
```

## See also

- [`backtracking`](backtracking.md), [`maxsat`](maxsat.md), [`optimize`](optimize.md)
- [`rng`](rng.md), [`portable_math`](portable_math.md)
- [Documentation hub](../Index.md)
