# Graphs and optimization

**Author:** Olumuyiwa Oluwasanmi

Use `graph` when the whole graph is given as a value. Use `search` when the graph is implicit,
given by a successor function. Linear programs have an exact simplex method and a numerical
interior point method. Logic problems use `sat`, `maxsat` and `csp`.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Connected components, cut structure, Euler walks | `graph` | `connected_components`, `cut_structure`, `euler_walk` |
| Shortest paths with negative weights, all pairs | `graph` | `bellman_ford`, `floyd_warshall` |
| Maximum flow, minimum cost flow | `graph` | `max_flow`, `min_cost_flow` |
| Maximum matching, bipartite matching | `graph` | `maximum_matching`, `bipartite_matching` |
| Minimum spanning forest | `graph` | `minimum_spanning_forest` |
| Colouring, cliques, chromatic polynomial | `graph` | `optimal_colouring`, `maximum_clique`, `chromatic_polynomial` |
| Isomorphism of two graphs | `graph` | `find_isomorphism` |
| Shortest path search on an implicit graph | `search` | `dijkstra`, `a_star`, `ida_star` |
| Satisfiability of a Boolean formula | `sat` | `solve` |
| Weighted partial MaxSAT | `maxsat` | `maxsat_core_guided`, `maxsat_branch_and_bound`, `maxsat_local_search` |
| Constraint satisfaction | `csp` | `backtracking_search` |
| Linear program, exact | `lp` | `maximize` |
| Linear program, numerical, interior point | `ipm` | `solve_ipm` |
| Unconstrained minimization, numerical | `optimize` | `bfgs`, `conjugate_gradient`, `gradient_descent` |

## Examples

Linear program, exact. From `tests/lp_tests.cpp`, test `vertex_optimum`.

```cpp
import nimblecas.ratpoly.rational;
import nimblecas.lp;

const std::vector<std::vector<Rational>> A{{Rational::from_int(1), Rational::from_int(1)},
                                           {Rational::from_int(1), Rational::from_int(3)}};
const std::vector<Rational> b{Rational::from_int(4), Rational::from_int(6)};
const std::vector<Rational> c{Rational::from_int(3), Rational::from_int(2)};
auto sol = maximize(A, b, c).value();
// Maximize 3x + 2y subject to x + y <= 4, x + 3y <= 6, x, y >= 0.
// The status is optimal, the value is 12, and the solution is x = 4, y = 0.
```

Maximum flow. From `tests/graph_tests.cpp`, test `flows` (the network of CLRS figure 26.1). The
test's helper `directed(n, edges)` is `Graph::make(n, edges, Directedness::directed).value()`.

```cpp
import nimblecas.graph;

const Graph g = Graph::make(6,
    {{0, 1, 16}, {0, 2, 13}, {1, 3, 12}, {2, 1, 4}, {2, 4, 14},
     {3, 2, 9}, {3, 5, 20}, {4, 3, 7}, {4, 5, 4}},
    Directedness::directed).value();
const auto f = max_flow(g, 0, 5).value();
// f.value is 23. The test also checks the minimum cut, which has edges of capacity 12, 7 and 4.
```

## Limits

- `graph`: `Graph::make` accepts at most 2^20 vertices and 2^20 edges. `floyd_warshall`,
  `optimal_colouring` and `maximum_clique` are limited to 1024 vertices. `maximum_matching` is
  limited to 4096 vertices. `spanning_tree_count` is limited to 128 vertices. `find_isomorphism` is
  limited to 64 vertices.
- `graph` weights and capacities are exact `int64` values. A result that does not fit is
  `overflow`. A graph of the wrong kind for a function is `domain_error`.
- `sat`: the complete solvers are exponential in the worst case.
- `maxsat`: a search that runs out of budget returns bounds. It never returns an optimum that it has
  not proved.
- `lp`: `maximize` solves max c.x subject to A x <= b and x >= 0, with b >= 0. The result is exact.
- `ipm` is numerical. It is certified to a tolerance of the duality gap, not exact.
- `optimize` is numerical and works in double precision. Its results are approximations, and the
  reference page gives the stopping rules.
- `search` walks implicit graphs given by successor functions. `graph` takes the whole graph as a
  value. Use the one that matches how the graph is given.
