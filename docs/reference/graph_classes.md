# nimblecas.graph_classes

Classes of graphs: comparability, permutation, interval, split, threshold and perfect graphs. The functions are in `nimblecas::graph_classes`. Each test gives a
model from which the graph can be made again, or says that there is none. Graphs are undirected; loops and parallel
edges do not count.

### Comparability graphs

| Name | Purpose |
| :--- | :--- |
| `transitive_orientation` | A direction for each edge such that u -> v and v -> w only happen with u -> w (Gallai; the method of Golumbic): the graph shows which elements of a partial order are comparable. One edge for each pair that is joined, ascending. nullopt if there is none. |

### Permutation graphs

| Name | Purpose |
| :--- | :--- |
| `PermutationModel` | Vertex v has the `place[v]`; `named_graphs::permutation_graph(order)` is the graph with these places as names: two vertices are joined if their places and the entries there are in opposite orders. |
| `permutation_model` | A permutation model; nullopt unless the graph and its complement both have a transitive orientation (Pnueli, Lempel and Even). |

### Interval graphs

| Name | Purpose |
| :--- | :--- |
| `interval_model` | A closed interval for each vertex such that two of them meet exactly if the vertices are joined; the ends are places in a row of the maximal cliques. nullopt unless the graph is chordal and its complement has a transitive orientation (Gilmore and Hoffman). |

### Split graphs

| Name | Purpose |
| :--- | :--- |
| `SplitModel` | A `clique` and a set `independent` of vertices without edges between them that together have every vertex. The clique is a greatest one. Both ascend. |
| `split_model` | A split model; nullopt if there is none. |

### Threshold graphs

| Name | Purpose |
| :--- | :--- |
| `ThresholdModel` | The vertices one after the other, each joined to all before it or to none: `named_graphs::threshold_graph(joined)` with vertex `order[i]` in place i. The first one counts as not joined. |
| `threshold_model` | A threshold model; nullopt if there is none. |

### Perfect graphs

| Name | Purpose |
| :--- | :--- |
| `odd_hole` | Five or more vertices, an odd number, that are a cycle with no other edges between them, in its order; nullopt if there are none. |
| `Perfection` | `perfect` (whether in every induced subgraph as many colours as the greatest clique has vertices are enough), `hole` (an odd hole if not perfect), `in_complement` (whether the hole is in the complement). |
| `perfection` | Whether the graph is perfect: exactly if neither it nor its complement has an odd hole (Chudnovsky, Robertson, Seymour and Thomas). |

## Signatures

The declarations from `src/graph_classes/graph_classes.cppm`, in the namespace `nimblecas::graph_classes`. The types are in the tables above.

```cpp declaration
auto transitive_orientation(const Graph& g) -> Result<std::optional<Graph>>;
auto permutation_model(const Graph& g) -> Result<std::optional<PermutationModel>>;
auto interval_model(const Graph& g) -> Result<std::optional<std::vector<std::pair<std::int64_t, std::int64_t>>>>;
auto split_model(const Graph& g) -> Result<std::optional<SplitModel>>;
auto threshold_model(const Graph& g) -> Result<std::optional<ThresholdModel>>;
auto odd_hole(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<std::optional<std::vector<Vertex>>>;
auto perfection(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Perfection>;
```

## Limits

- At most 512 vertices.
- The search for odd holes can take exponential time: `node_budget` counts the paths that are looked at. The other tests take polynomial time.
- Chordal graphs are in `chordality`, planar ones in `planarity` of `nimblecas.graph_algorithms`, bipartite ones in `bipartition` of `nimblecas.graph`, cographs in `induced_path_of_four` of `nimblecas.graph_widths`, outerplanar ones in `nimblecas.planar_graphs`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The graph is directed. |
| `not_implemented` | More than 512 vertices. |
| `not_converged` | `odd_hole`, `perfection`: more than `node_budget` paths have been looked at. |

## Example

The line is from the test `perfect` in `tests/graph_classes_tests.cpp`. It checks that the Petersen graph has an odd hole, the complete graph of 8 vertices does not, and the search with a budget of 10 returns not_converged on a 5-by-5 grid graph.

```cpp
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

    t.expect(exists(odd_hole(built(petersen_graph()))) == true && exists(odd_hole(built(complete_graph(8)))) == false && exists(odd_hole(built(grid_graph(5, 5)), 10)) == std::unexpected(MathError::not_converged), "holes");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [named_graphs.md](named_graphs.md)
- [graph_widths.md](graph_widths.md)
- [planar_graphs.md](planar_graphs.md)
- [Documentation hub](../Index.md)
