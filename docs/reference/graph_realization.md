# nimblecas.graph_realization

Graphs with given degrees, codes of labelled trees, and colours for edges. The functions are in
`nimblecas::graph_realization`. Graphs are undirected; a directed graph is a `domain_error`.

### Degrees

| Name | Purpose |
| :--- | :--- |
| `is_degree_sequence` | Whether a graph without loops or parallel edges has these degrees. |
| `graph_with_degrees` | Such a graph, by Havel and Hakimi. Edges ascend. |
| `bipartite_with_degrees` | A bipartite graph with these two lists of degrees (Gale and Ryser). |

### Labelled trees

| Name | Purpose |
| :--- | :--- |
| `tree_code` | The Pruefer code of a tree. |
| `tree_from_code` | The tree with `code.size() + 2` vertices that has this code. Edges ascend. |
| `count_trees_with_degrees` | How many labelled trees have these degrees; 0 if there is none. |

### Colours for edges

| Name | Purpose |
| :--- | :--- |
| `EdgeColouring` | `colours` (one for each edge), `count`, and `is_optimal` (it is proved that fewer colours are not enough). |
| `edge_colouring` | A colouring with the greatest degree D, or D + 1 colours (Koenig, Vizing). |
| `fewest_edge_colours` | The same, then a search for one colour fewer, within a step budget. |

## Signatures

The declarations from `src/graph_realization/graph_realization.cppm`, in the namespace `nimblecas::graph_realization`. The types are in the tables above.

```cpp declaration
auto is_degree_sequence(std::span<const std::size_t> degrees) -> Result<bool>;
auto graph_with_degrees(std::span<const std::size_t> degrees) -> Result<Graph>;
auto bipartite_with_degrees(std::span<const std::size_t> first, std::span<const std::size_t> second) -> Result<Graph>;
auto tree_code(const Graph& tree) -> Result<std::vector<Vertex>>;
auto tree_from_code(std::span<const Vertex> code) -> Result<Graph>;
auto count_trees_with_degrees(std::span<const std::size_t> degrees) -> Result<BigInt>;
auto edge_colouring(const Graph& g) -> Result<EdgeColouring>;
auto fewest_edge_colours(const Graph& g, std::uint64_t steps = 100000) -> Result<EdgeColouring>;
```

## Limits

- Degree lists have at most 4096 entries.
- `tree_from_code` makes at most 2^20 vertices.
- `edge_colouring` needs (D + 2) times the vertex count to be at most 2^24.
- `fewest_edge_colours` takes at most 2^32 steps. The search runs only for at most 1000 edges; above that, `is_optimal` is the one `edge_colouring` gives.
- `count_trees_with_degrees` gives 0 when no tree has the degrees.

## Errors

| Error | When |
| :--- | :--- |
| `overflow` | `is_degree_sequence`, `graph_with_degrees`: more than 4096 entries. |
| `domain_error` | `graph_with_degrees`: the degrees are not those of a graph. |
| `not_implemented` | `graph_with_degrees`: the graph would have more than 2^20 edges. |
| `overflow` | `bipartite_with_degrees`: a list or both lists together above 4096 entries. |
| `domain_error` | `bipartite_with_degrees`: no bipartite graph has these degrees. |
| `not_implemented` | `bipartite_with_degrees`: the graph would have more than 2^20 edges. |
| `domain_error` | `tree_code`: directed, no vertices, not n - 1 edges, a loop, or a circuit. |
| `domain_error` | `tree_from_code`: an entry is not below `code.size() + 2`. |
| `overflow` | `tree_from_code`: `code.size() + 2` above 2^20. |
| `overflow` | `count_trees_with_degrees`: above 4096 entries. |
| `domain_error` | `edge_colouring`: a loop, a directed graph, or parallel edges if not bipartite. |
| `overflow` | `edge_colouring`: (D + 2) times the vertex count above 2^24. |
| `overflow` | `fewest_edge_colours`: `steps` above 2^32. |
| (as above) | `fewest_edge_colours`: the errors of `edge_colouring`. |

## Example

The line below is from `colours for edges` in `tests/graph_realization_tests.cpp`. It checks that the Petersen graph needs 4 colours for its edges, and that 4 is optimal.

```cpp
import nimblecas.graph;

                  t.expect(fewest_edge_colours(petersen_graph().value())->count == 4 && fewest_edge_colours(petersen_graph().value())->is_optimal, "Petersen");
```

## See also

- [graph.md](graph.md)
- [matroids.md](matroids.md)
- [posets.md](posets.md)
- [extremal_combinatorics.md](extremal_combinatorics.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
