// NimbleCAS hypergraphs: edges with any number of vertices.
// @author Olumuyiwa Oluwasanmi
//
// Searches are those of other modules: transversals of nimblecas.boolean_functions and nimblecas.backtracking,
// packings of nimblecas.graph_algorithms, symmetry of nimblecas.graph_symmetry. For copies of one hypergraph in another,
// give the incidence graphs to nimblecas.subgraphs, with one colour for the vertices and one for the edges.
//
// Errors: domain_error for a vertex that does not exist; not_implemented above the limits of Hypergraph or
// where a smaller limit is given; not_converged when a budget is spent. Results are deterministic.

export module nimblecas.hypergraphs;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.graph_algorithms;

export namespace nimblecas::hypergraphs {

using VertexList = std::vector<Vertex>;

// A list of sets of vertices. The empty set may be an edge, and a set may be there more than once.
class Hypergraph {
public:
    static constexpr std::size_t kMaxVertices = std::size_t{1} << 16;
    static constexpr std::size_t kMaxIncidences = std::size_t{1} << 19;  // the edges and their sizes added up

    Hypergraph() = default;
    // The vertices of each edge are sorted. domain_error for a vertex twice in an edge.
    [[nodiscard]] static auto make(std::size_t vertex_count, std::vector<VertexList> edges) -> Result<Hypergraph>;
    // Each edge of a graph is a set of two vertices, a loop of one.
    [[nodiscard]] static auto of_graph(const Graph& g) -> Result<Hypergraph>;

    [[nodiscard]] auto vertex_count() const noexcept -> std::size_t;
    [[nodiscard]] auto edge_count() const noexcept -> std::size_t;
    [[nodiscard]] auto edges() const noexcept -> std::span<const VertexList>;
    [[nodiscard]] auto to_string() const -> std::string;  // "n=3 {{0, 1}, {2}}"

    [[nodiscard]] auto operator==(const Hypergraph&) const -> bool = default;

private:
    std::size_t vertices_{};
    std::vector<VertexList> edges_;
};

// All k-subsets of n vertices, in lexicographic order. domain_error for k > n.
[[nodiscard]] auto complete_hypergraph(std::size_t n, std::size_t k) -> Result<Hypergraph>;

// ---- Views -----------------------------------------------------------------------------------------------

[[nodiscard]] auto hypergraph_degrees(const Hypergraph& h) -> std::vector<std::size_t>;  // edges at each vertex
// The size of every edge if they all have one, nullopt otherwise or without edges.
[[nodiscard]] auto uniform_size(const Hypergraph& h) -> std::optional<std::size_t>;
[[nodiscard]] auto is_linear(const Hypergraph& h) -> bool;  // no two edges have two common vertices
// The vertices are the edges, and an edge has all those that contain one vertex.
[[nodiscard]] auto dual_hypergraph(const Hypergraph& h) -> Result<Hypergraph>;
// The bipartite graph of the vertices and, after them, the edges.
[[nodiscard]] auto incidence_graph(const Hypergraph& h) -> Result<Graph>;
// Two vertices are joined if they are in an edge together.
[[nodiscard]] auto section_graph(const Hypergraph& h) -> Result<Graph>;
// The edges, joined if they have a common vertex; the weight is the number of these.
[[nodiscard]] auto edge_intersection_graph(const Hypergraph& h) -> Result<Graph>;
// What the edges have in the set, whose vertices become 0, 1, ... in the order given; empty ones are left out.
// domain_error for a vertex twice.
[[nodiscard]] auto trace_on(const Hypergraph& h, std::span<const Vertex> set) -> Result<Hypergraph>;
// The edges that contain no other edge, each set once, in lexicographic order. The errors of minimal_transversals.
[[nodiscard]] auto minimal_edges(const Hypergraph& h) -> Result<Hypergraph>;
// Connected by common edges; numbered by the smallest vertex.
[[nodiscard]] auto hypergraph_components(const Hypergraph& h) -> Result<Components>;

// ---- Transversals, packings and colours -----------------------------------------------------------------------

// All sets of vertices that meet every edge and have no smaller such set inside, in lexicographic order; they are the
// edges of the result. None if the empty set is an edge, and only the empty set if there are no edges. overflow above
// 1000 vertices, for diagrams that are too large (boolean::Family), or for more than 2^17 sets.
[[nodiscard]] auto minimal_transversals(const Hypergraph& h) -> Result<Hypergraph>;
// The fewest vertices that meet every edge. domain_error if the empty set is an edge.
[[nodiscard]] auto minimum_transversal(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<VertexSubset>;
// The most edges of which no two have a common vertex; all empty ones are among them. Here `vertices` are places of
// edges. not_implemented above 1024 edges.
[[nodiscard]] auto maximum_packing(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<VertexSubset>;
// Colours 0, ..., k-1 such that every edge has two vertices with different ones; nullopt if there are none, surely for an
// edge with fewer than two vertices. With k = 2 it is the question for Property B. not_implemented above 1024 vertices.
[[nodiscard]] auto hypergraph_colouring(const Hypergraph& h, std::size_t k, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<std::optional<std::vector<std::size_t>>>;

// ---- Cycles --------------------------------------------------------------------------------------------------

// Each kind implies the next one (Fagin).
//   berge: the incidence graph has no cycle.
//   gamma: nothing is left when vertices of at most one edge, edges with at most one vertex, and all but one of equal
//     edges or of vertices with the same edges are removed again and again.
//   beta: every part of the edges is alpha-acyclic.
//   alpha: there is a join tree: links between edges, without a cycle, such that for each vertex the edges that have it
//     are connected by links among them. It is given then.
struct Acyclicity {
    bool berge{};
    bool gamma{};
    bool beta{};
    bool alpha{};
    std::vector<std::pair<std::size_t, std::size_t>> join_tree;

    [[nodiscard]] auto operator==(const Acyclicity&) const -> bool = default;
};
// not_implemented above 512 vertices or edges.
[[nodiscard]] auto acyclicity(const Hypergraph& h) -> Result<Acyclicity>;

// ---- Symmetry: with the errors of graph_symmetry::canonical_form for the incidence graph ------------------------

// Two hypergraphs are isomorphic exactly if these are equal: other names for the vertices, edges in lexicographic order.
[[nodiscard]] auto canonical_hypergraph(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Hypergraph>;
// The number of permutations of the vertices that keep the edges and how often each is there.
[[nodiscard]] auto hypergraph_symmetry_order(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<BigInt>;

}  // namespace nimblecas::hypergraphs
