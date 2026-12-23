# nimblecas.backtracking

**Author:** Olumuyiwa Oluwasanmi

Exhaustive search that says how far it got: general backtracking with pruning, branch and bound,
limited discrepancy search, memoised search over states, exact cover by dancing links, and the
classical problems they solve. Library: `nimblecas_backtracking`.

## Why a search stopped

Every result carries a `SearchStop`. `exhausted` means that everything was searched, and only then
is an empty result an absence and the best solution an optimum. `limit_reached` means as many
solutions as were asked for. `budget_spent` means that the node budget ran out: there may be more
solutions, or better ones.

`SearchLimits` holds the number of solutions wanted, the node budget, and `keep`, which is false to
count without storing. The first solution, all of them and their number are the same call with
different limits.

## API

| Name | Result |
| :--- | :--- |
| `backtrack` | The solutions of a tree of choices, in lexicographic order. |
| `limited_discrepancy_search` | A solution that departs least often from the first choices. |
| `branch_and_bound_depth_first`, `branch_and_bound_best_first` | A solution of least cost, with a lower bound that holds even when the budget is spent. |
| `memoised_search` | The cheapest way from a state to a final one, each state solved once. |
| `memoised_path_count` | The number of ways. |
| `exact_cover` | Covers of the primary items exactly once and the secondary items at most once. |
| `n_queens` | Placements of n queens. |
| `sudoku` | Completions of a grid with boxes of any shape. |
| `polyomino_tilings` | Tilings of any region by pieces used once, at most once or any number of times. |
| `subset_sum` | The subsets with a given sum. |
| `minimum_set_cover` | The cheapest sets that cover a universe. |
| `hamiltonian_path`, `hamiltonian_cycle` | A path or cycle through every vertex of a `Graph`. |
| `travelling_salesman_held_karp` | The cheapest tour, by dynamic programming. |
| `travelling_salesman_branch_and_bound` | The same by branch and bound, with a certified lower bound. |

The bounds and the pruning test are the caller's: a `bound` above the cost of a solution, or a
`promising` that rejects one, loses that solution, and the search cannot notice.

`TourCertificate` holds one potential for each city. With them a lower bound on every tour can be
checked by one least spanning tree, without repeating the search; the header states how.

## Limits

| Function | Limit |
| :--- | :--- |
| `exact_cover` | 2^26 items over all options |
| `n_queens` | n = 1000 |
| `sudoku` | 36 symbols |
| `polyomino_tilings` | coordinates up to 2^30, 2^26 covered cells over all placements |
| `hamiltonian_path`, `hamiltonian_cycle` | 4096 vertices |
| `travelling_salesman_held_karp` | 20 cities |
| `travelling_salesman_branch_and_bound` | 200 cities, prices up to 2^40 in magnitude |

These are the sizes accepted, not the sizes that finish: the problems are exponential, and a large
instance usually spends its budget.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; an item, vertex or element out of range; an item twice in an option; a malformed grid; an empty piece; a negative set cost; a price table that is not square; steps between states that form a cycle. |
| `overflow` | A sum that does not fit `int64`. |
| `not_converged` | The state budget of a memoised search was spent. |
| `not_implemented` | Beyond a limit above. |

## Example

From `tests/backtracking_tests.cpp`:

```cpp
n_queens(8, {.keep = false})->count;                        // 92
subset_sum(std::vector<std::int64_t>{3, 34, 4, 12, 5, 2}, 9)->solutions;  // {0, 2, 5}, {2, 4}
const auto none = hamiltonian_cycle(petersen_graph().value()).value();
none.order.empty() && none.stop == SearchStop::exhausted;   // true: proved, not given up
```

## See also

- [`nimblecas.search`](search.md) for shortest paths in implicit graphs
- [`nimblecas.graph`](graph.md), [`nimblecas.csp`](csp.md) and [`nimblecas.sat`](sat.md)
- [Documentation hub](../Index.md)
