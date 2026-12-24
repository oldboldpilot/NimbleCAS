# `nimblecas.backtracking` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/backtracking/backtracking.cppm` and `.cpp` files in `src/backtracking`

Exhaustive search that reports how far it got. The module has general backtracking with pruning,
branch and bound, limited discrepancy search, memoised search over states, and exact cover by dancing
links. It also has the classical problems built on them: n queens, sudoku, polyomino tilings, subset sum,
set cover, Hamiltonian paths and cycles, and the travelling salesman problem.

```cpp
import nimblecas.backtracking;  // also imports nimblecas.graph
```

Depends on [`graph`](graph.md). The library is `nimblecas_backtracking`.

## Why a search stopped

Every result says why its search stopped, with a `SearchStop`:

- `exhausted`: everything was searched. Only then is an empty result a proof of absence, and the best solution an optimum.
- `limit_reached`: as many solutions as were asked for have been found. There may be more.
- `budget_spent`: the node budget ran out. There may be more solutions, or better ones.

`SearchLimits` holds `solutions` (the number wanted; by default all), `nodes` (the node budget,
default 10,000,000) and `keep`. With `keep` false the solutions are counted but not stored.

## Limits

| Function | Limit |
| :--- | :--- |
| `exact_cover` | 2^26 items in all, over all options |
| `n_queens` | n at most 1000 |
| `sudoku` | at most 36 symbols |
| `polyomino_tilings` | coordinates up to 2^30; 2^26 covered cells over all placements |
| `hamiltonian_path`, `hamiltonian_cycle` | 4096 vertices |
| `travelling_salesman_held_karp` | 20 cities |
| `travelling_salesman_branch_and_bound` | 200 cities; prices of magnitude at most 2^40 |
| `memoised_search`, `memoised_path_count` | `state_budget` states (default 1,000,000) |

These are the sizes accepted, not sizes that finish. The problems are exponential, and a large
instance usually spends its budget.

## Types

| Name | Meaning |
| :--- | :--- |
| `SearchStop` | `exhausted`, `limit_reached` or `budget_spent`, as above. |
| `SearchLimits` | `solutions`, `nodes` and `keep` (see above). |
| `Enumeration<T>` | `solutions` (a list of `T`), `count`, `stop` and `nodes`. |
| `PartialSolution` | A list of `int64` choices made so far. |
| `BacktrackProblem` | `choices` (what may be appended, in the order to try), `accepts` (whether a partial solution is a solution; its extensions are searched too), and `promising` (optional; false only when neither it nor any extension is a solution). |
| `DiscrepancyResult` | `solution`, `discrepancies` (of the solution, or the last number tried), `stop` and `nodes`. |
| `BranchProblem` | `choices`, `accepts`, `cost` (of an accepted solution) and `bound` (at most the cost of every solution that extends it). |
| `BranchLimits` | `nodes` and `below` (optional: only solutions cheaper than this are of interest). |
| `Optimum` | `solution`, `cost`, `lower_bound` (no solution costs less; equal to the cost when exhausted; nothing when the search found nothing), `stop` and `nodes`. |
| `SearchState` | A list of `int64` values that identifies a state. |
| `StateStep` | `next` (the next state), `label` and `cost`. |
| `StateProblem` | `final_cost` (the value of a final state, or nothing if the state is not final) and `steps` (the steps from a state). |
| `StatePlan` | `cost` and `labels` (of the steps from the start to a final state). |
| `ExactCoverProblem` | `primary` (items 0 to primary - 1 are covered exactly once), `secondary` (the items after them, covered at most once) and `options` (the items of each option, all different). |
| `LatticeCell` | `row` and `column`. |
| `PieceUse` | `exactly_once`, `at_most_once` or `any_number`. |
| `TilingPiece` | `cells` (need not be connected), `use`, and whether `rotations` (quarter turns) and `reflections` are allowed. |
| `PiecePlacement` | `piece` (its index) and `cells` (in ascending order). |
| `HamiltonianResult` | `order` (every vertex once; empty if none was found), `stop` and `nodes`. |
| `TourCertificate` | `potential` (one per city) and `bound`. It holds a lower bound on every tour that anyone can check, without a search. The scale is 1024. |
| `TourResult` | `tour` (starts at city 0; the return to 0 is implied), `cost`, `lower_bound`, `stop`, `nodes`, and `certificate` (from 3 cities on, for branch and bound). |

## API

### General search

| Function | Parameters and result |
| :--- | :--- |
| `backtrack(problem, limits)` | Depth-first search of the choices, in lexicographic order. Returns the first solution, all of them, or their number, as `limits` says. |
| `limited_discrepancy_search(problem, max_discrepancies, node_budget)` | Tries first the branch of the first choices, then the branches that depart from them once, twice, and so on, up to `max_discrepancies`. For choices ordered by a good heuristic. |
| `branch_and_bound_depth_first(problem, limits)` | A solution of least cost, found depth first. Little memory, and an early solution. |
| `branch_and_bound_best_first(problem, limits)` | The same, expanding the partial solution of least bound first. It keeps all the nodes in memory. |
| `memoised_search(problem, start, state_budget)` | The least total cost from `start` to a final state, with each state solved once. The result is nothing when no final state can be reached. Costs may be negative. |
| `memoised_path_count(problem, start, state_budget)` | The number of ways to reach a final state, counting the steps taken. |

### Covers and tilings

| Function | Parameters and result |
| :--- | :--- |
| `exact_cover(problem, limits)` | Knuth's dancing links, branching on the item with the fewest options. Each solution lists its options in ascending order. An option with no primary item is never chosen. |
| `n_queens(n, limits)` | Placements of `n` queens with none attacking another. A solution gives the column of the queen in each row. |
| `sudoku(cells, box_rows, box_columns, limits)` | Completions of a grid with boxes of `box_rows` by `box_columns` cells, using symbols 1 to that many. The cells are given row by row, with 0 for an empty one. Ordinary sudoku uses 3 by 3 boxes. Contradictory clues have no solution. |
| `polyomino_tilings(region, pieces, limits)` | Every way to cover each cell of `region` exactly once with the pieces, in the piece's allowed uses and orientations. Symmetries of the region are not removed, and pieces of equal shape count as different. |

### Subsets and covers

| Function | Parameters and result |
| :--- | :--- |
| `subset_sum(values, target, limits)` | The subsets (as ascending index lists) of `values` whose sum is `target`. Values may be negative or repeated. |
| `minimum_set_cover(universe, sets, costs, node_budget)` | The cheapest choice of sets whose union is 0 to universe - 1. The solution lists the chosen sets in ascending order. |

### Graph tours

| Function | Parameters and result |
| :--- | :--- |
| `hamiltonian_path(graph, from, to, node_budget)` | A path through every vertex along the edges. Either end may be fixed. |
| `hamiltonian_cycle(graph, node_budget)` | A cycle through every vertex, returning to vertex 0. A single vertex counts as a cycle; two vertices need two edges. |
| `travelling_salesman_held_karp(cost)` | The cheapest closed tour, by Held and Karp's dynamic program in time 2^n n^2. `cost[i][j]` is the price of going from i to j. It may be negative and need not be symmetric. The diagonal is not read. |
| `travelling_salesman_branch_and_bound(cost, node_budget)` | The same by branch and bound, with spanning-tree bounds under potentials. When the budget is spent the tour is the best one found, and `lower_bound` still holds. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; an item, vertex or element out of range; an item twice in one option; a malformed grid; an empty piece or a repeated cell; a coordinate beyond 2^30; a negative set cost, or costs that do not match the sets; an empty graph or city list; a price table that is not square; an end that is not a vertex; steps between states that form a cycle. |
| `overflow` | A sum that does not fit `int64`. |
| `not_converged` | The state budget of a memoised search was spent. |
| `not_implemented` | Beyond a limit in the table above. |

The bounds and pruning tests are the caller's. A `bound` above the cost of a solution, or a `promising`
that rejects one, loses that solution, and the search cannot notice.

## Example

These values are from `tests/backtracking_tests.cpp`.

```cpp
import nimblecas.graph;

const auto queens = n_queens(8, {.keep = false}).value();   // queens.count is 92
const auto found = subset_sum(std::vector<std::int64_t>{3, 34, 4, 12, 5, 2}, 9).value();
// found.solutions is {{0, 2, 5}, {2, 4}}: 3 + 4 + 2 and 4 + 5.

const Graph petersen = petersen_graph().value();
const auto cycle = hamiltonian_cycle(petersen).value();
// cycle.order is empty and cycle.stop is exhausted: the search proved there is no cycle.
```

## See also

- [`graph`](graph.md), [`search`](search.md), [`csp`](csp.md), [`sat`](sat.md)
- [Documentation hub](../Index.md)
