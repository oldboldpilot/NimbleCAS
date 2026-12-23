# nimblecas.graph_algorithms

**Author:** Olumuyiwa Oluwasanmi

Further algorithms on the `Graph` of [`nimblecas.graph`](graph.md): ranked and longest routes,
schedules, cycles, cuts, reachability, directed and Steiner trees,
centrality and communities, planarity and other structure, vertex sets, walks, generators,
random models, and routes that are kept up to date. Library:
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

### Networks

| Name | Result |
| :--- | :--- |
| `vertex_degrees` | Edges out of and into each vertex. |
| `closeness_centrality`, `betweenness_centrality` | How near a vertex is to the others; how many shortest routes pass it (Brandes). By hops or by weights. |
| `eigenvector_centrality`, `katz_centrality` | Scores that a vertex gets from those that point to it. |
| `page_rank`, `hubs_and_authorities` | The random surfer of Brin and Page; Kleinberg's HITS. |
| `core_numbers` | The k-core that each vertex is in. |
| `triangle_counts`, `clustering` | Triangles at each vertex, and the clustering coefficients. |
| `modularity` | Newman's quality of a partition. |
| `louvain_communities`, `label_propagation` | Partitions by two heuristics; no best partition is promised. |

These scores are `double`. The iterations stop when a step changes no more than
`PowerOptions::tolerance` in all, which is not a bound on the error when they converge slowly.

Elsewhere weights are exact `int64`. What does not exist (a route between separate components, a tree that
spans them) is `nullopt` or empty, not an error.

### Structure

| Name | Result |
| :--- | :--- |
| `planarity` | A drawing without crossings, as the order of the edges around each vertex, or a subdivision of K5 or K3,3. |
| `chordality` | A perfect elimination order, or a cycle without a chord. |
| `maximal_cliques` | All maximal cliques (Bron and Kerbosch). |
| `maximum_independent_set`, `minimum_vertex_cover` | The most vertices without an edge between them; the fewest that touch every edge. |
| `minimum_dominating_set`, `minimum_feedback_vertex_set` | The fewest vertices next to all others; the fewest that every cycle passes. |
| `maximum_weight_matching` | A heaviest matching, or the heaviest of the largest. |
| `chinese_postman` | A shortest closed walk over every edge. |

The four vertex sets are exponential searches under a node budget. `VertexSubset::bound` is proved
in any case, and `is_optimal()` says whether it meets the size of the set.

### Making graphs

| Name | Result |
| :--- | :--- |
| `complement_graph`, `line_graph`, `graph_product` | Graphs from graphs; the product is cartesian, tensor, strong or lexicographic. |
| `hypercube_graph`, `kneser_graph`, `circulant_graph` | Families. |
| `tree_from_pruefer_code`, `pruefer_code` | Labelled trees and their codes, one to one. |
| `erdos_renyi_graph`, `barabasi_albert_graph`, `watts_strogatz_graph`, `configuration_model`, `random_regular_graph` | Random models, the same for a seed on every platform. |

### Routes that change, and grids

| Name | Result |
| :--- | :--- |
| `RoutePlanner` | D* Lite: a shortest route that is repaired as weights change and the start moves. |
| `jump_point_search` | A shortest route on a grid with steps in eight directions. |

## Limits

| Function | Limit |
| :--- | :--- |
| `johnson_all_pairs`, `steiner_tree` | 4096 vertices |
| `steiner_tree` | 12 different terminals |
| `global_minimum_cut` | 2048 vertices |
| `transitive_closure`, `transitive_reduction` | 8192 vertices |
| `maximum_independent_set`, `minimum_vertex_cover` | 1024 vertices |
| `minimum_dominating_set` | 4096 vertices |
| `maximum_weight_matching` | 20 vertices in a component |
| `complement_graph` | 4096 vertices |
| `hypercube_graph` | dimension 16 |
| `kneser_graph` | 4096 subsets |
| `erdos_renyi_graph` | 8192 vertices |
| `jump_point_search` | 2^24 cells |
| `chinese_postman` | 20 vertices of odd degree, if undirected |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A graph of the wrong directedness; a vertex that does not exist; a negative weight where the interface forbids it; a cycle where an acyclic graph is needed; no terminals; a parameter out of range; scores of a graph without edges. |
| `overflow` | The magnitudes of all weights together exceed `kMaxTotalWeight` = 2^61. |
| `not_converged` | An iteration ran out of rounds, as Katz centrality does for too large an `alpha`; more maximal cliques than the limit. |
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
