// NimbleCAS connectivity of graphs: disjoint routes, separators, blocks, ears, strong orientations.
// @author Olumuyiwa Oluwasanmi
//
// Every number comes with what proves it: as many disjoint routes as a separator has members (Menger). Bridges and cut
// vertices are in cut_structure of nimblecas.graph, weighted cuts in global_minimum_cut and gomory_hu_tree of
// nimblecas.graph_algorithms. Weights are not read here; loops separate nothing.
//
// Errors: domain_error for a graph of the wrong directedness or a vertex that does not exist; not_implemented above a
// limit that is given.

export module nimblecas.graph_connectivity;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;

export namespace nimblecas::graph_connectivity {

struct GraphPath {
    std::vector<Vertex> vertices;  // one more than the edges
    std::vector<EdgeId> edges;

    [[nodiscard]] auto operator==(const GraphPath&) const -> bool = default;
};

// ---- Between two vertices ------------------------------------------------------------------------------------

enum class SharedParts : std::uint8_t { vertices, nothing };  // what disjoint routes may have in common besides their ends

struct DisjointRoutes {
    std::vector<GraphPath> routes;  // each without a vertex twice
    // Without these no route is left. They are as many as the routes together. Vertices only if the routes must not share
    // any, and then edges only from the first to the second vertex.
    std::vector<Vertex> vertex_cut;
    std::vector<EdgeId> edge_cut;

    [[nodiscard]] auto operator==(const DisjointRoutes&) const -> bool = default;
};
// As many routes as possible of which no two have an edge, or a vertex other than the ends, in common. domain_error for
// from == to. not_implemented above 2^18 vertices or edges.
[[nodiscard]] auto disjoint_routes(const Graph& g, Vertex from, Vertex to, SharedParts shared = SharedParts::vertices) -> Result<DisjointRoutes>;

// ---- Of the whole graph -----------------------------------------------------------------------------------------

struct VertexConnectivity {
    std::size_t value{};
    // As many vertices without which some vertex does not reach some other; nullopt if there are no such ones,
    // because every vertex has an edge to every other: then the value is n - 1.
    std::optional<std::vector<Vertex>> separator;

    [[nodiscard]] auto operator==(const VertexConnectivity&) const -> bool = default;
};
// Directed or undirected. domain_error without vertices; not_implemented above 512.
[[nodiscard]] auto vertex_connectivity(const Graph& g) -> Result<VertexConnectivity>;
// The fewest edges without which some vertex does not reach some other: the number is `weight`. In a directed graph they lead
// from the vertices marked 1 to the others. domain_error for fewer than two vertices; not_implemented above 2048.
[[nodiscard]] auto edge_connectivity(const Graph& g) -> Result<GlobalCut>;
// Two vertices are together if no k - 1 edges separate them. Undirected. domain_error for k = 0; not_implemented above
// 2048 vertices.
[[nodiscard]] auto edge_connected_components(const Graph& g, std::size_t k) -> Result<Components>;

// ---- Blocks: undirected graphs -----------------------------------------------------------------------------------

// The parts that no single vertex separates.
struct GraphBlock {
    std::vector<Vertex> vertices;  // ascending
    std::vector<EdgeId> edges;     // ascending; none for a vertex without edges

    [[nodiscard]] auto operator==(const GraphBlock&) const -> bool = default;
};
struct BlockForest {
    std::vector<GraphBlock> blocks;     // by their vertices, then their edges
    std::vector<Vertex> cut_vertices;   // those in more than one block, ascending
    // The places of a block and of a cut vertex in it: a tree for each component.
    std::vector<std::pair<std::size_t, std::size_t>> links;

    [[nodiscard]] auto operator==(const BlockForest&) const -> bool = default;
};
// A loop is counted to the first block with its vertex.
[[nodiscard]] auto block_forest(const Graph& g) -> Result<BlockForest>;

// A cycle and then paths or cycles that have only their ends, at least one, in common with those before (Whitney; found by the
// method of Schmidt). All edges are used once.
struct EarDecomposition {
    std::vector<GraphPath> ears;
    bool open{};  // only the first is closed: no vertex separates the graph either

    [[nodiscard]] auto operator==(const EarDecomposition&) const -> bool = default;
};
// nullopt if the graph is not connected or has a bridge; without ears for a single vertex.
[[nodiscard]] auto ear_decomposition(const Graph& g) -> Result<std::optional<EarDecomposition>>;
// The same graph with a direction for each edge such that every vertex reaches every other; nullopt if there is none, that is
// in the same cases (Robbins).
[[nodiscard]] auto strong_orientation(const Graph& g) -> Result<std::optional<Graph>>;

}  // namespace nimblecas::graph_connectivity
