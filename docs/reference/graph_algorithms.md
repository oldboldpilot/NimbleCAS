# nimblecas.graph_algorithms

**Author:** Olumuyiwa Oluwasanmi

Further algorithms on the `Graph` of [`nimblecas.graph`](graph.md): ranked and longest routes,
schedules, cycles, cuts, reachability, and directed and Steiner trees. Library:
`nimblecas_graph_algorithms`.

Single-source and all-pairs shortest paths, spanning forests, flows, matchings, colouring and a
maximum clique are in [`nimblecas.graph`](graph.md); Dijkstra's algorithm and A* are in
[`nimblecas.search`](search.md), which `shortest_route` calls.

## API

### Routes and cycles

| Name | Result |
| :--- | :--- |
| `shortest_route` | A shortest route between two vertices, by Dijkstra's algorithm or A*. |
| `johnson_all_pairs` | All distances, for sparse graphs with weights of either sign. |
| `k_shortest_routes` | The shortest routes without a repeated vertex, in order (Yen). |
| `longest_route_in_dag` | A longest route in an acyclic directed graph. |
| `critical_path` | Earliest and latest starts of the activities of a project, and a critical path. |
| `minimum_mean_cycle` | A cycle of least mean weight. |
| `diameter` | The greatest distance in edges, and two vertices so far apart. |
| `shortest_cycle` | A shortest cycle; its length is the girth. |

### Cuts, reachability and trees

| Name | Result |
| :--- | :--- |
| `global_minimum_cut` | The lightest edges that disconnect a graph (Stoer and Wagner). |
| `gomory_hu_tree` | A tree that holds a minimum cut for every pair of vertices. |
| `immediate_dominators` | The dominator tree of a flow graph. |
| `transitive_closure`, `transitive_reduction` | What each vertex reaches; the fewest edges that keep it. |
| `minimum_arborescence` | The lightest tree directed away from a root (Chu, Liu, Edmonds). |
| `steiner_tree` | The lightest tree that joins given vertices (Dreyfus and Wagner). |
| `approximate_steiner_tree` | One of at most twice that weight, for any number of vertices. |

Weights are exact `int64`. What does not exist (a route between separate components, a tree that
spans them) is `nullopt` or empty, not an error.

## Limits

| Function | Limit |
| :--- | :--- |
| `johnson_all_pairs`, `steiner_tree` | 4096 vertices |
| `steiner_tree` | 12 different terminals |
| `global_minimum_cut` | 2048 vertices |
| `transitive_closure`, `transitive_reduction` | 8192 vertices |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A graph of the wrong directedness; a vertex that does not exist; a negative weight where the interface forbids it; a cycle where an acyclic graph is needed; no terminals. |
| `overflow` | The magnitudes of all weights together exceed `kMaxTotalWeight` = 2^61. |
| `not_implemented` | Beyond a limit above. |

## Example

From `tests/graph_algorithms_tests.cpp`:

```cpp
// Durations 3 2 4 1 2; 0 before 1 and 2, both before 3; 4 alone.
const Graph g = graph(5, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, kDirected);
critical_path(g, Longs{3, 2, 4, 1, 2})->path;    // {0, 2, 3}, of length 8
shortest_cycle(petersen_graph().value())->size();  // 5
```

## See also

- [`nimblecas.backtracking`](backtracking.md) for Hamiltonian paths and the travelling salesman
- [Documentation hub](../Index.md)
