# nimblecas.graph_widths

Tree and path decompositions, bounds for the clique width. The functions are in
`nimblecas::graph_widths`. Undirected graphs only; a directed graph is a `domain_error`. Loops and parallel edges do not count.

### Decompositions

| Name | Purpose |
| :--- | :--- |
| `TreeDecomposition` | Bags of vertices at the nodes of a tree. Every vertex is in a bag, both ends of every edge are in one together, and the bags of a vertex are connected. Bags ascend. `width()` is one less than the size of the largest bag. |
| `is_tree_decomposition` | Whether this is a tree decomposition of the graph; false for links that are no tree or lead to a bag that does not exist. |
| `decomposition_of` | The decomposition from removing the vertices one by one, after joining the remaining neighbours of each: the bags are a vertex and these neighbours. |

### Widths

| Name | Purpose |
| :--- | :--- |
| `WidthBounds` | Two bounds for a width, the order and the decomposition that give the upper one, and `exact()`: the width if the bounds are equal. |
| `treewidth` | The least width of a tree decomposition: 0 without edges, 1 for a forest, n - 1 for a complete graph. |
| `pathwidth` | The same for decompositions whose tree is a path. `order` puts the vertices in a row such that behind each place at most `upper` vertices still have a neighbour in front. |
| `CliqueWidthBounds` | Lower and upper bounds for the clique width. |
| `clique_width_bounds` | Bounds for the fewest labels with which the graph can be built by new vertices, disjoint unions, joining all of one label to all of another, and renaming labels. |
| `induced_path_of_four` | Four vertices that are a path with all edges between them, in its order; nullopt for a cograph. |

## Signatures

The declarations from `src/graph_widths/graph_widths.cppm`, in the namespace `nimblecas::graph_widths`.

```cpp declaration
struct TreeDecomposition {
    std::vector<std::vector<Vertex>> bags;
    std::vector<std::pair<std::size_t, std::size_t>> links;
    [[nodiscard]] auto width() const -> std::size_t;
    [[nodiscard]] auto operator==(const TreeDecomposition&) const -> bool = default;
};

[[nodiscard]] auto is_tree_decomposition(const Graph& g, const TreeDecomposition& d) -> Result<bool>;

[[nodiscard]] auto decomposition_of(const Graph& g, std::span<const Vertex> elimination) -> Result<TreeDecomposition>;

struct WidthBounds {
    std::size_t lower{};
    std::size_t upper{};
    std::vector<Vertex> order;
    TreeDecomposition decomposition;
    [[nodiscard]] auto exact() const -> std::optional<std::size_t>;
    [[nodiscard]] auto operator==(const WidthBounds&) const -> bool = default;
};

[[nodiscard]] auto treewidth(const Graph& g, std::uint64_t set_budget = 200'000) -> Result<WidthBounds>;

[[nodiscard]] auto pathwidth(const Graph& g, std::uint64_t set_budget = 200'000) -> Result<WidthBounds>;

struct CliqueWidthBounds {
    std::size_t lower{};
    std::size_t upper{};
    [[nodiscard]] auto exact() const -> std::optional<std::size_t>;
    [[nodiscard]] auto operator==(const CliqueWidthBounds&) const -> bool = default;
};

[[nodiscard]] auto clique_width_bounds(const Graph& g, std::uint64_t set_budget = 50'000) -> Result<CliqueWidthBounds>;

[[nodiscard]] auto induced_path_of_four(const Graph& g) -> Result<std::optional<std::array<Vertex, 4>>>;
```

## Limits

- At most 2048 vertices.
- The search for a better width is exponential. It is made for the components with at most 64 vertices left when all are removed that surely can go first. When the budget is spent, which is no error, the two bounds stay apart; both are true.
- The clique width is only bounded. It is 1 without edges and 2 for other cographs, and there the bounds meet. For the rest the lower one is 3, or (treewidth + 1) / (3 (t - 1)) if K_(t,t) is no subgraph, for t = 2 or 3 (Gurski and Wanke); the upper one is the least of 3 * 2^(treewidth - 1) (Corneil and Rotics) and of what some orders of the vertices need.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The graph is directed. `decomposition_of`: the order does not have every vertex once. |
| `not_implemented` | More than 2048 vertices. |

## Example

The lines are from the test `decompositions` in `tests/graph_widths_tests.cpp`. They remove the vertices of a square in order.

```cpp
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

    const Graph square = built(cycle_graph(4));
    t.expect(decomposition_of(square, std::vector<Vertex>{0, 1, 2, 3}) == TreeDecomposition{.bags = {{0, 1, 3}, {1, 2, 3}, {2, 3}, {3}}, .links = {{0, 1}, {1, 2}, {2, 3}}}, "a square");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
