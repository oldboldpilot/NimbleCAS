# nimblecas.graph_covers

Edge covers, route covers, clique covers, feedback edges, and greatest cuts for graphs. The functions are in `nimblecas::graph_covers`. Covers by
vertices are in `minimum_vertex_cover`, sets of vertices that break all cycles in `minimum_feedback_vertex_set` of
`nimblecas.graph_algorithms`, covers of sets in `minimum_set_cover` of `nimblecas.backtracking`.

### Edge covers

| Name | Purpose |
| :--- | :--- |
| `minimum_edge_cover` | The fewest edges that touch every vertex, ascending; nullopt if a vertex has none. |

### Route covers

| Name | Purpose |
| :--- | :--- |
| `RouteCover` | `routes` (by their first vertices; each step is an edge) and `apart`: if routes may share vertices, as many vertices as routes of which none reaches another, which proves that fewer are not enough (Dilworth); empty otherwise. |
| `minimum_route_cover` | The fewest routes that together visit every vertex of a directed graph without cycles. |

### Clique covers

| Name | Purpose |
| :--- | :--- |
| `minimum_clique_cover` | The fewest cliques that have every vertex: a colouring of the graph of the missing edges, in which `colour[v]` is the clique of v. |

### Feedback edges

| Name | Purpose |
| :--- | :--- |
| `EdgeChoice` | `edges` (ascending) and `weight`. |
| `minimum_feedback_edges` | The lightest edges without which no cycle is left, directed or undirected. Loops are among them. |

### Cuts

| Name | Purpose |
| :--- | :--- |
| `maximum_cut` | The sides of the vertices for which the edges between the sides weigh the most, with weights of either sign. The first vertex of each component is on side 0, and the other side may be empty. |

## Signatures

The declarations from `src/graph_covers/graph_covers.cppm`, in the namespace `nimblecas::graph_covers`. The types RouteCover and EdgeChoice are in the tables above.

```cpp declaration
auto minimum_edge_cover(const Graph& g) -> Result<std::optional<std::vector<EdgeId>>>;
auto minimum_route_cover(const Graph& g, SharedParts shared = SharedParts::nothing) -> Result<RouteCover>;
auto minimum_clique_cover(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Colouring>;
auto minimum_feedback_edges(const Graph& g) -> Result<EdgeChoice>;
auto maximum_cut(const Graph& g) -> Result<GlobalCut>;
```

## Limits

- `minimum_edge_cover` has the limits of `maximum_matching`, `minimum_clique_cover` those of `optimal_colouring`. `minimum_route_cover` takes at most 2048 vertices.
- `minimum_feedback_edges` of a directed graph takes at most 18 vertices that reach each other, `maximum_cut` components of at most 24 vertices.
- `minimum_clique_cover` gives two bounds, which are equal unless the budget was spent.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `minimum_edge_cover`, `minimum_clique_cover`, `maximum_cut`: a directed graph. |
| `domain_error` | `minimum_route_cover`: an undirected graph, or one with a cycle. `minimum_feedback_edges`: a negative weight. |
| `overflow` | `minimum_feedback_edges`, `maximum_cut`: the magnitudes of all weights together exceed `kMaxTotalWeight` of `nimblecas.graph_algorithms`. |
| `not_implemented` | More than the limits above. |

## Example

The line is from the test `feedback and cuts` in `tests/graph_covers_tests.cpp`. It checks that the Petersen graph, a complete graph of seven vertices, and a grid of four by six have greatest cuts of 12, 12, and 38 respectively.

```cpp
import nimblecas.graph_algorithms;
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

t.expect(maximum_cut(built(petersen_graph())).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{12} && maximum_cut(built(complete_graph(7))).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{12} && maximum_cut(built(grid_graph(4, 6))).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{38}, "cuts");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
