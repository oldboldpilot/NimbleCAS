# `nimblecas.graph_algorithms` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/graph_algorithms/graph_algorithms.cppm` and the `.cpp` files in `src/graph_algorithms`

Further algorithms on the `Graph` of [`graph`](graph.md): ranked and longest routes, schedules,
cycles, cuts, reachability, directed and Steiner trees, centrality and communities, planarity and
other structure, vertex sets, walks, generators, random models, and routes that are kept up to date.
The library is `nimblecas_graph_algorithms`.

```cpp
import nimblecas.graph_algorithms;
```

Depends on [`graph`](graph.md), [`search`](search.md) (Dijkstra's algorithm and A*, which
`shortest_route` calls) and [`rng`](rng.md). Single-source and all-pairs shortest paths, spanning
forests, flows, matchings, colouring and a maximum clique are in [`graph`](graph.md).

## Conventions

- Weights are exact `int64`. A route that does not exist is reported as nothing or as an empty list, not as an error.
- Scores (centrality, PageRank, HITS) are `double`. Their iterations stop when a step changes no more than `PowerOptions::tolerance`, which does not bound the error when they converge slowly.
- Unless a function says otherwise, it needs an undirected graph or a directed one as stated.
- `kMaxTotalWeight` is 2^61. If the magnitudes of all weights together exceed it, the result is `overflow`, so no sum inside can overflow.
- Results are deterministic. Random models take a seed and give the same graph for that seed on every platform.

## Limits

| Function | Limit |
| :--- | :--- |
| `johnson_all_pairs`, `minimum_dominating_set` | 4096 vertices |
| `steiner_tree` | 4096 vertices and 12 different terminals |
| `global_minimum_cut` | 2048 vertices |
| `transitive_closure`, `transitive_reduction` | 8192 vertices (closure) |
| `maximum_independent_set`, `minimum_vertex_cover` | 1024 vertices |
| `maximum_weight_matching` | 20 vertices in a component |
| `complement_graph` | 4096 vertices |
| `hypercube_graph` | dimension at most 16 |
| `kneser_graph` | 4096 subsets |
| `erdos_renyi_graph` | 8192 vertices |
| `jump_point_search` | 2^24 cells |
| `chinese_postman` | 20 vertices of odd degree, for an undirected graph |

## Types

| Name | Meaning |
| :--- | :--- |
| `GraphRoute` | `vertices` (one more than the edges), `edges` and `length`. |
| `CriticalPath` | `earliest` and `latest` (the start times of each activity), `length` (of the project) and `path` (a chain of activities with no slack). |
| `MeanCycle` | `edges` (consecutive) and `weight`. The mean is weight divided by the number of edges. |
| `Diameter` | `hops` (in edges), and `from` and `to`, the first pair that far apart. |
| `GlobalCut` | `weight`, `side` (1 for the vertices on one side; neither side is empty) and `edges` (between the sides, ascending). |
| `VertexDegrees` | `out` and `in`. For an undirected graph both are the degree. A loop counts twice. |
| `RouteLength` | `hops` (count the edges) or `weights` (sum the weights). |
| `PowerOptions` | `tolerance` (1e-12) and `iterations` (100000). |
| `HubScores` | `hub` (each vector sums to 1) and `authority`. |
| `Clustering` | `local` (per vertex), `average`, and `global` (transitivity). |
| `Planarity` | `planar`; `rotation` (for a planar graph, the edges around each vertex in clockwise order); and `kuratowski` (otherwise, the edges of a subdivision of K5 or K3,3, ascending). |
| `Chordality` | `elimination` (a perfect elimination order; empty when the graph is not chordal) and `hole` (otherwise, a cycle of at least four vertices with no chord). |
| `VertexSubset` | `vertices` (ascending), `bound` (a proved bound on the optimum) and `is_optimal()`, which is true when the size meets the bound. |
| `WeightedMatching` | `edges` (ascending) and `weight`. |
| `GraphProduct` | `cartesian`, `tensor`, `strong` or `lexicographic`. |
| `RoutePlanner` | A D* Lite planner; see its members below. |
| `GridCell` | `row` and `column`. |
| `GridRoute` | `cells` (each next to the one before, both ends included) and `length` (10 for a straight step, 14 for a diagonal one). |

## API

### Routes and cycles

| Function | Takes and returns |
| :--- | :--- |
| `shortest_route(g, from, to, heuristic)` | A shortest `GraphRoute` from `from` to `to`, by Dijkstra's algorithm, or by A* with `heuristic` (a lower bound on the distance from a vertex to `to`, which must not exceed it). Nothing if there is no route. |
| `johnson_all_pairs(g)` | `AllPairsPaths` for all pairs of vertices. Weights may be negative. An undirected negative edge is a negative cycle. |
| `k_shortest_routes(g, from, to, count)` | Up to `count` shortest routes with no repeated vertex, shortest first (Yen). Routes over different parallel edges are different. |
| `longest_route_in_dag(g)` | A longest route in an acyclic directed graph, of at least one vertex. Weights may be negative. |
| `critical_path(precedence, duration)` | The `CriticalPath` of a project. Each vertex is an activity with the given duration. An edge says that its start must wait for the other activity to finish, and its weight is not read. |
| `minimum_mean_cycle(g)` | A cycle of least mean weight in a directed graph, or nothing if the graph is acyclic. |
| `diameter(g)` | The greatest distance in edges between two vertices, or nothing if some vertex does not reach another. |
| `shortest_cycle(g)` | The edges of a shortest cycle, in order. Its number is the girth. Empty when there is no cycle. |

### Cuts, reachability and trees

| Function | Takes and returns |
| :--- | :--- |
| `global_minimum_cut(g)` | The lightest `GlobalCut` that disconnects an undirected graph (Stoer and Wagner). |
| `gomory_hu_tree(g)` | An undirected tree on the same vertices. The lightest edge on the path between two vertices is their maximum flow in `g`, and removing that tree edge gives a minimum cut. |
| `immediate_dominators(g, root)` | For each vertex the root reaches, its immediate dominator (the root for the root itself), and nothing for a vertex out of reach. Directed only. |
| `transitive_closure(g)` | A matrix; entry [u][v] is 1 when there is a route from u to v, including the empty route. |
| `transitive_reduction(g)` | The fewest edges of an acyclic directed graph with the same closure, in ascending order. |
| `minimum_arborescence(g, root)` | The lightest set of edges with exactly one route from the root to every vertex (Chu, Liu and Edmonds), or nothing if the root does not reach them all. Directed only; weights may be negative. |
| `steiner_tree(g, terminals)` | The lightest tree containing the terminals, with the terminals as its leaves, or nothing if they are not connected (Dreyfus and Wagner). Undirected. |
| `approximate_steiner_tree(g, terminals)` | A tree of at most twice the least weight, or 2 - 2/k times it for k terminals (Kou, Markowsky and Berman). It has no limits on terminals. |

### Networks

| Function | Takes and returns |
| :--- | :--- |
| `vertex_degrees(g)` | The `VertexDegrees` of each vertex. |
| `closeness_centrality(g, by)` | For each vertex, k / (sum of the distances from the k others that reach it) times k / (n - 1) (Wasserman and Faust), or 0 if none reaches it. `by` gives hops or weights. |
| `betweenness_centrality(g, by)` | For each vertex, the sum over the ordered (or, for undirected graphs, unordered) pairs of other vertices of the share of their shortest routes that pass through it (Brandes). |
| `eigenvector_centrality(g, options)` | The non-negative eigenvector of the largest eigenvalue, from the edges into each vertex, with sum 1. |
| `katz_centrality(g, alpha, beta, options)` | The solution of x = alpha A^T x + beta, not scaled. Converges only when alpha is below 1 over the largest eigenvalue. |
| `page_rank(g, damping, options)` | The share of time a random walk spends at each vertex, when it follows an edge with probability `damping` (default 0.85) and otherwise goes to any vertex, or does so at a dead end. |
| `hubs_and_authorities(g, options)` | Kleinberg's HITS: the `HubScores`. |
| `core_numbers(g)` | For each vertex, the largest k such that it lies in a subgraph of least degree k. |
| `triangle_counts(g)` | The number of triangles at each vertex. Each triangle is counted at all three of its vertices. |
| `clustering(g)` | The `Clustering`: local coefficients, their average, and the global coefficient. |
| `modularity(g, community)` | Newman's modularity of the partition in which `community[v]` names the part of vertex v. Weights are used. |
| `louvain_communities(g, seed)` | A partition into communities of high modularity (Blondel et al.). A heuristic: the best partition is not promised, only that joining two of the communities found gains nothing. |
| `label_propagation(g, seed, rounds)` | Raghavan's label propagation, a heuristic. In the result no label is more frequent around a vertex than its own. |

### Structure

These are for undirected graphs unless a function says otherwise.

| Function | Takes and returns |
| :--- | :--- |
| `planarity(g)` | The `Planarity`: a drawing without crossings, or a subdivision of K5 or K3,3 (de Fraysseix and Rosenstiehl, in the form of Brandes). |
| `chordality(g)` | The `Chordality`: a perfect elimination order, or a hole. |
| `maximal_cliques(g, limit)` | All maximal cliques, each sorted, in ascending order of the vertices (Bron and Kerbosch with pivoting). Loops are ignored. |
| `maximum_independent_set(g, node_budget)` | A `VertexSubset`: the most vertices with no edge between them. A vertex with a loop is never among them. |
| `minimum_vertex_cover(g, node_budget)` | A `VertexSubset`: the fewest vertices that touch every edge. |
| `minimum_dominating_set(g, node_budget)` | A `VertexSubset`: the fewest vertices such that every other vertex has one of them as a neighbour. In a directed graph, an edge from one of them. |
| `minimum_feedback_vertex_set(g, node_budget)` | A `VertexSubset`: the fewest vertices whose removal leaves no cycle, directed or undirected. |
| `maximum_weight_matching(g, largest)` | A `WeightedMatching` of greatest weight. When `largest` is true, a matching of greatest size is preferred among the heaviest. Loops never match. Exact, by dynamic programming over vertex sets. |
| `chinese_postman(g)` | A shortest closed walk that uses every edge at least once (Kwan, Edmonds and Johnson), as a `GraphRoute`. A directed edge is used in its direction. |

The four vertex-set functions are exponential searches under a node budget. `VertexSubset::bound` is
proved in every case, and `is_optimal()` says whether the set meets it.

### Making graphs

| Function | Takes and returns |
| :--- | :--- |
| `complement_graph(g)` | The pairs of different vertices that are not joined in `g`. Loops and parallel edges are ignored. |
| `line_graph(g)` | The vertices are the edges of `g`, joined when they share an end. For a directed `g`, an edge joins to those that start where it ends. |
| `graph_product(g, h, kind)` | The product of two graphs: vertex (u, x) has id u * \|H\| + x. Loops and parallel edges are ignored. The two graphs must both be directed or both undirected. |
| `hypercube_graph(dimension)` | The numbers below 2^dimension, joined when they differ in one bit. |
| `kneser_graph(n, k)` | The k-subsets of n things, in the order of their bit masks, joined when disjoint. `1 <= k <= n`. |
| `circulant_graph(n, offsets)` | Vertex v is joined to v + d mod n for each offset d. |
| `tree_from_pruefer_code(code)` | The labelled tree on `code.size() + 2` vertices with that Pruefer code. |
| `pruefer_code(g)` | The Pruefer code of an undirected tree of at least two vertices. |
| `erdos_renyi_graph(n, p, seed)` | Each pair of vertices is joined with probability `p`. |
| `barabasi_albert_graph(n, m, seed)` | Starts from a star of m + 1 vertices. Each new vertex joins m different older ones, chosen in proportion to their degree. `1 <= m < n`. |
| `watts_strogatz_graph(n, k, p, seed)` | A ring in which each vertex is joined to its k nearest neighbours, with the far end of each edge moved to a random vertex with probability `p`. The graph stays simple. `k` is even and below `n`. |
| `configuration_model(degrees, seed)` | A random pairing of edge ends that gives each vertex its degree. Loops and parallel edges can occur. The degree sum must be even. |
| `random_regular_graph(n, d, seed)` | A simple graph in which every vertex has degree `d`. It starts from a circulant graph and makes 20 random exchanges per edge, which is close to uniform but not exactly so. `d < n` and `n d` is even. |

### Routes that change, and grids

`RoutePlanner` is a D* Lite planner (Koenig and Likhachev). It keeps a shortest route to a fixed goal
while weights change and the start moves, and repairs only what a change affects.

| Member | Takes and returns |
| :--- | :--- |
| `RoutePlanner::make(g, from, to, bound)` | A planner for a route from `from` to `to`. `bound` is an optional lower bound on the distance between two vertices. It must satisfy the triangle inequality and stay valid under all later changes. |
| `route()` | The current `GraphRoute`, or nothing if there is no way. |
| `set_weight(edge, weight)` | Changes an edge's weight. Nothing closes the edge. |
| `move_to(from)` | Moves the start to `from`. |
| `expansions()` | The number of vertices expanded so far, to compare with planning afresh. |

| Function | Takes and returns |
| :--- | :--- |
| `jump_point_search(blocked, from, to)` | A shortest `GridRoute` over the cells that are 0 in `blocked`, with steps in eight directions. Diagonal steps are also allowed between two blocked corners. Nothing if there is no route (Harabor and Grastien). |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A graph of the wrong directedness; a vertex that does not exist; a negative weight where it is not allowed; a cycle where an acyclic graph is needed; no terminals; a parameter out of range; scores of a graph with no edges of positive weight; rows of different length or a blocked or outside end in `jump_point_search`; an offset that is a multiple of `n`; an odd degree sum; a code entry that is not a vertex. |
| `overflow` | The magnitudes of all weights together exceed `kMaxTotalWeight`. |
| `not_converged` | An iteration ran out of rounds, as Katz centrality does for an `alpha` that is too large; more maximal cliques than `limit`. |
| `not_implemented` | Beyond a limit above. |

## Example

These values are from the test `schedules` and the test `cycles` in `tests/graph_algorithms_tests.cpp`.

```cpp
import nimblecas.graph;

auto graph(std::size_t n, std::vector<Edge> edges, Directedness d = Directedness::undirected) -> Graph {
    return Graph::make(n, std::move(edges), d).value_or(Graph{});
}

constexpr auto kDirected = Directedness::directed;
using Longs = std::vector<std::int64_t>;

// Durations 3 2 4 1 2; vertex 0 comes before 1 and 2, and both come before 3; vertex 4 stands alone.
const Graph g = graph(5, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, kDirected);
critical_path(g, Longs{3, 2, 4, 1, 2})->path;      // {0, 2, 3}, of length 8
shortest_cycle(petersen_graph().value())->size();  // 5, the girth of Petersen's graph
```

## See also

- [`graph`](graph.md), [`search`](search.md), [`rng`](rng.md)
- [`backtracking`](backtracking.md)
- [Documentation hub](../Index.md)
