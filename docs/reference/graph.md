# nimblecas.graph

**Author:** Olumuyiwa Oluwasanmi

Exact algorithms on explicit finite graphs. [`nimblecas.search`](search.md) walks implicit graphs
given by successor functions; this module takes the whole graph as a value, which is what
components, cuts, flows, matchings, colourings and counts need. Library: `nimblecas_graph`.

`spanning_tree_count` is in the small interface `nimblecas.graph.spanning_trees`, so that only its users depend on
[`nimblecas.bigint`](bigint.md).

## The graph

`Graph::make(vertex_count, edges, directedness)` checks every endpoint. Vertices are
`0 .. vertex_count - 1` and an `EdgeId` is a position in `edges()`. Self-loops and parallel edges
are allowed. An `Edge` has a `from`, a `to` and an `int64` `weight` (default 1), read as a length
or as a capacity. Generators: `complete_graph`, `cycle_graph`, `path_graph`, `petersen_graph`,
`grid_graph`.

A function returns the true value or a `MathError`. Sums are accumulated in 128 bits, so only a
final answer that does not fit `int64` is an overflow.

## API

| Name | Result | Graphs |
| :--- | :--- | :--- |
| `connected_components` | Labels, ignoring directions. | any |
| `strongly_connected_components` | Labels in topological order of the condensation. | directed |
| `topological_order` | The lexicographically smallest order, or the edges of a cycle. | directed |
| `cut_structure` | Bridges and articulation points. | undirected |
| `bipartition` | Two sides, or the edges of an odd cycle. | undirected |
| `euler_walk` | A circuit, else a path, else `nullopt`. | any |
| `minimum_spanning_forest` | Edges and total weight. | undirected |
| `bellman_ford` | Distances and predecessors from one vertex, or a negative cycle. | any |
| `floyd_warshall` | All distances, or a negative cycle. | any |
| `max_flow` | Value, flow on each edge, the minimum cut and its source side. | any |
| `min_cost_flow` | The cheapest largest flow up to an optional limit; costs are a separate span. | directed |
| `bipartite_matching` | A maximum matching and a vertex cover of the same size (Koenig). | undirected, bipartite |
| `maximum_matching` | A maximum matching (blossom) and a Tutte-Berge barrier. | undirected |
| `assignment` | The cheapest choice of a different column for each row of a cost table. | (a table) |
| `optimal_colouring` | A proper colouring and a lower bound; `chromatic_number()` when they meet. | undirected |
| `maximum_clique` | A clique and an upper bound; `clique_number()` when they meet. | undirected |
| `spanning_tree_count` | A `BigInt`, by Kirchhoff's theorem. | undirected |
| `chromatic_polynomial` | Coefficients, constant term first, by deletion-contraction. | undirected |
| `find_isomorphism` | A vertex mapping, or `nullopt`. Weights are ignored. | any, both alike |

A negative undirected edge can be walked there and back, so for `bellman_ford` and
`floyd_warshall` it is a negative cycle.

## Result types and graph accessors

| Name | Fields and members |
| :--- | :--- |
| `Graph::edge_count()`, `Graph::is_directed()` | The number of edges; whether the graph is directed. |
| `Components` | `label` (the component of each vertex, numbered 0 to count - 1) and `count`. |
| `TopologicalOrder` | `order` (the lexicographically smallest topological order) and `cycle` (the edges of a directed cycle). Exactly one is non-empty, unless the graph has no vertices. |
| `CutStructure` | `bridges` and `articulation_points`, both ascending. |
| `Bipartition` | `side` (0 or 1 for each vertex; empty if the graph is not bipartite) and `odd_cycle` (empty if it is bipartite). |
| `EulerWalk` | `edges` (each edge once) and `vertices` (one more than the edges; empty if there are no edges). |
| `SpanningForest` | `edges` (ascending) and `weight`. |
| `ShortestPaths` | `distance` (`nullopt` for an unreachable vertex), `predecessor` (the last edge of a shortest path) and `negative_cycle` (non-empty when there is no shortest path). |
| `AllPairsPaths` | `distance[from][to]`, and `negative_cycle`; `distance` is empty when there is a negative cycle. |
| `MaxFlow` | `value`, `flow` (per edge; negative against the edge direction), `source_side` (1 for the vertices on the source side of a minimum cut) and `cut` (the edges leaving that side). |
| `CostFlow` | `value`, `cost` and `flow` (per edge). |
| `BipartiteMatching` | `edges` (a maximum matching) and `cover` (a vertex cover of the same size, ascending). |
| `Matching` | `edges` (a maximum matching) and `barrier` (the Tutte-Berge witness: the size is (n + |barrier| - odd components of G - barrier) / 2). |
| `Assignment` | `column` (the column given to each row, all different) and `total`. |
| `Colouring` | `colour` (a proper colouring with `colours` colours), `colours`, and `lower_bound` (no proper colouring uses fewer). `chromatic_number()` returns the number when the two meet, else `nullopt`. |
| `Clique` | `vertices` (pairwise adjacent, ascending) and `upper_bound`. `clique_number()` returns the size when it meets the bound, else `nullopt`. |

## Limits

| Function | Limit |
| :--- | :--- |
| `Graph::make` | 2^20 vertices and 2^20 edges |
| `floyd_warshall`, `assignment` (columns), `optimal_colouring`, `maximum_clique` | 1024 |
| `maximum_matching` | 4096 vertices; each unmatched vertex costs a search of up to `O(n^2)` |
| `spanning_tree_count` | 128 vertices. The determinant is over `BigRational`: a complete graph on 128 vertices took about 30 s in a debug build |
| `find_isomorphism` | 64 vertices |
| `chromatic_polynomial` | 10 vertices |
| `min_cost_flow` | a work budget of about 2^26 for the augmenting-path searches |

`optimal_colouring`, `maximum_clique` and `find_isomorphism` take a node budget
(`kDefaultNodeBudget`). When it is spent the first two report bounds, and
`chromatic_number()` or `clique_number()` is `nullopt` (unknown) unless the bounds meet;
`find_isomorphism` returns `not_converged`.

Planarity testing is not provided.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An endpoint or vertex out of range; a graph of the wrong directedness; a self-loop to be coloured; a non-bipartite graph to `bipartite_matching`; a negative capacity; source equal to sink; a ragged cost table or one with more rows than columns. |
| `overflow` | The exact answer does not fit `int64`. |
| `not_implemented` | Beyond a size limit, or a negative-cost cycle in `min_cost_flow`. |
| `not_converged` | A work budget was spent. |

## Example

From `tests/graph_tests.cpp`:

```cpp
import nimblecas.graph.spanning_trees;

const Graph p = petersen_graph().value();
optimal_colouring(p)->chromatic_number();   // 3
spanning_tree_count(p)->to_string();        // "2000"
maximum_matching(p)->edges.size();          // 5
```

## See also

- [`nimblecas.search`](search.md)
- [Documentation hub](../Index.md)
