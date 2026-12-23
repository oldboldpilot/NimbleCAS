// NimbleCAS graphs with given degrees, codes of labelled trees, colours for edges.
// @author Olumuyiwa Oluwasanmi
//
// All graphs here are undirected. A directed graph where one is given is a domain_error.

export module nimblecas.graph_realization;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;

export namespace nimblecas::graph_realization {

// ---- Degrees: at most 4096 vertices (overflow) -------------------------------------------------

// Whether a graph without loops and parallel edges has these degrees (Erdos and Gallai).
[[nodiscard]] auto is_degree_sequence(std::span<const std::size_t> degrees) -> Result<bool>;
// Such a graph: the vertex with the most to do is joined with those that have the most to do after
// it (Havel and Hakimi). domain_error if there is none. Edges ascend.
[[nodiscard]] auto graph_with_degrees(std::span<const std::size_t> degrees) -> Result<Graph>;
// A bipartite one: the vertices of the second list follow those of the first. domain_error if there
// is none (Gale and Ryser).
[[nodiscard]] auto bipartite_with_degrees(std::span<const std::size_t> first, std::span<const std::size_t> second) -> Result<Graph>;

// ---- Labelled trees ----------------------------------------------------------------------------

// The code of Pruefer: the least leaf goes, its neighbour is written down, until two vertices are
// left. domain_error for a graph that is not a tree. A tree with one or two vertices has the code {}.
[[nodiscard]] auto tree_code(const Graph& tree) -> Result<std::vector<Vertex>>;
// The tree with code.size() + 2 vertices. domain_error for an entry that is not a vertex; overflow above
// 2^20 vertices. Edges ascend.
[[nodiscard]] auto tree_from_code(std::span<const Vertex> code) -> Result<Graph>;
// How many labelled trees have these degrees; 0 if there is none. overflow above 4096 vertices.
[[nodiscard]] auto count_trees_with_degrees(std::span<const std::size_t> degrees) -> Result<BigInt>;

// ---- Colours for edges -------------------------------------------------------------------------

// Edges with a vertex in common have different colours 0, 1, ...; colours[i] is that of edge i.
struct EdgeColouring {
    std::vector<std::size_t> colours;
    std::size_t count = 0;    // of colours
    bool is_optimal = false;  // it is proved that fewer are not enough
    [[nodiscard]] auto operator==(const EdgeColouring&) const -> bool = default;
};
// With the greatest degree D: a bipartite graph gets D colours (Koenig), parallel edges allowed; any
// other D or D + 1 (Vizing, by the method of Misra and Gries). is_optimal is set if D were enough or
// there are too many edges for D. domain_error for loops, or for parallel edges if not bipartite;
// overflow if (D + 2) * vertices is above 2^24.
[[nodiscard]] auto edge_colouring(const Graph& g) -> Result<EdgeColouring>;
// The same, and then a search for D colours if that is not settled. is_optimal is false if the steps, one for
// each colour that is tried, were used up. Above 1000 edges no search is made, and is_optimal is the one edge_colouring
// gives. Graph::make refuses more than 2^20 edges (not_implemented). overflow also above 2^32 steps.
[[nodiscard]] auto fewest_edge_colours(const Graph& g, std::uint64_t steps = 100000) -> Result<EdgeColouring>;

}  // namespace nimblecas::graph_realization
