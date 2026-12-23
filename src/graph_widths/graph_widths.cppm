// NimbleCAS widths of graphs: tree and path decompositions, bounds for the clique width.
// @author Olumuyiwa Oluwasanmi
//
// Undirected graphs (domain_error for others); loops and parallel edges do not count. Each width comes as two
// true bounds with a decomposition for the upper one. They meet unless the budget was spent, which is no error:
// the search for a better one is exponential. It is made for the components with at most 64 vertices left when
// all are removed that surely can go first. not_implemented above 2048 vertices.

export module nimblecas.graph_widths;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas::graph_widths {

// Bags of vertices at the nodes of a tree. Every vertex is in a bag, both ends of every edge are in one together,
// and the bags of a vertex are connected. Bags ascend.
struct TreeDecomposition {
    std::vector<std::vector<Vertex>> bags;
    std::vector<std::pair<std::size_t, std::size_t>> links;  // between the bags

    // One less than the size of the largest bag; 0 for no vertices.
    [[nodiscard]] auto width() const -> std::size_t;
    [[nodiscard]] auto operator==(const TreeDecomposition&) const -> bool = default;
};
// Whether this is one of the graph. It says false for links that are no tree or to a bag that does not exist.
[[nodiscard]] auto is_tree_decomposition(const Graph& g, const TreeDecomposition& d) -> Result<bool>;

// Removing the vertices one by one, after joining the remaining neighbours of each: the bags are a vertex and these
// neighbours. domain_error unless every vertex is in the order once.
[[nodiscard]] auto decomposition_of(const Graph& g, std::span<const Vertex> elimination) -> Result<TreeDecomposition>;

// The width of a graph lies between the two bounds.
struct WidthBounds {
    std::size_t lower{};
    std::size_t upper{};             // that of the decomposition
    std::vector<Vertex> order;       // the order that gives it
    TreeDecomposition decomposition;

    [[nodiscard]] auto exact() const -> std::optional<std::size_t>;  // nullopt: the bounds differ
    [[nodiscard]] auto operator==(const WidthBounds&) const -> bool = default;
};
// The least width of a tree decomposition. 0 without edges, 1 for a forest, n - 1 for a complete graph. The budget counts
// sets of removed vertices, for each component and each width that is tried.
[[nodiscard]] auto treewidth(const Graph& g, std::uint64_t set_budget = 200'000) -> Result<WidthBounds>;
// The same for decompositions whose tree is a path. `order` puts the vertices in a row such that behind each place
// at most `upper` vertices still have a neighbour in front.
[[nodiscard]] auto pathwidth(const Graph& g, std::uint64_t set_budget = 200'000) -> Result<WidthBounds>;

// The clique width: the fewest labels with which the graph can be built by new vertices, disjoint unions, joining all of one
// label to all of another, and renaming labels. Bounds only. It is 1 without edges and 2 for other cographs, and there
// they meet. For the rest the lower one is 3, or (treewidth + 1) / (3 (t - 1)) if K_(t,t) is no subgraph, for t = 2 or 3
// (Gurski and Wanke); the upper one is the least of 3 * 2^(treewidth - 1) (Corneil and Rotics) and of what some orders
// of the vertices need: a label for the new vertex and one for each kind of older ones that the rest can tell apart.
struct CliqueWidthBounds {
    std::size_t lower{};
    std::size_t upper{};

    [[nodiscard]] auto exact() const -> std::optional<std::size_t>;  // nullopt: the bounds differ
    [[nodiscard]] auto operator==(const CliqueWidthBounds&) const -> bool = default;
};
[[nodiscard]] auto clique_width_bounds(const Graph& g, std::uint64_t set_budget = 50'000) -> Result<CliqueWidthBounds>;

// Four vertices that are a path with all edges between them, in its order; nullopt for a cograph, the graphs without one.
[[nodiscard]] auto induced_path_of_four(const Graph& g) -> Result<std::optional<std::array<Vertex, 4>>>;

}  // namespace nimblecas::graph_widths
