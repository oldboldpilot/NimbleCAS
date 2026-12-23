// NimbleCAS further algorithms on explicit finite graphs.
// @author Olumuyiwa Oluwasanmi
//
// These build on nimblecas.graph, which has the graph type, Bellman-Ford, Floyd-Warshall, flows,
// matchings, colouring and cliques, and on nimblecas.search, which has Dijkstra's algorithm and
// A*. Where an answer can be checked it comes with what is needed to check it.
//
// Errors, unless a function says more: domain_error for a graph of the wrong directedness, a
// vertex that does not exist, or arguments without an answer; overflow if the magnitudes of all
// weights together exceed kMaxTotalWeight, so that no sum inside can overflow; not_implemented
// beyond a stated size. Results are deterministic.

export module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas {

inline constexpr std::int64_t kMaxTotalWeight = std::int64_t{1} << 61;

// --- Routes --------------------------------------------------------------------------
struct GraphRoute {
    std::vector<Vertex> vertices;  // one more than the edges
    std::vector<EdgeId> edges;
    std::int64_t length{};

    [[nodiscard]] auto operator==(const GraphRoute&) const -> bool = default;
};

// A shortest route by nimblecas.search: Dijkstra's algorithm or, with a heuristic, A*. nullopt
// if there is none. domain_error for a negative weight met on the way. The heuristic must not
// exceed the distance left to `to`.
[[nodiscard]] auto shortest_route(const Graph& g, Vertex from, Vertex to,
                                  const std::function<std::int64_t(Vertex)>& heuristic = {})
    -> Result<std::optional<GraphRoute>>;

// Johnson's algorithm: the distances of floyd_warshall, faster on sparse graphs. Weights of
// either sign; an undirected negative edge is a negative cycle. not_implemented above 4096
// vertices.
[[nodiscard]] auto johnson_all_pairs(const Graph& g) -> Result<AllPairsPaths>;

// Up to `count` shortest routes that visit no vertex twice (Yen), shortest first. Routes over different parallel edges are different. domain_error for a negative weight.
[[nodiscard]] auto k_shortest_routes(const Graph& g, Vertex from, Vertex to, std::size_t count)
    -> Result<std::vector<GraphRoute>>;

// A longest route in a directed acyclic graph, at least a single vertex. Weights of either sign.
// domain_error for a cycle or a graph without vertices.
[[nodiscard]] auto longest_route_in_dag(const Graph& g) -> Result<GraphRoute>;

struct CriticalPath {
    std::vector<std::int64_t> earliest;  // when each activity can start
    std::vector<std::int64_t> latest;    // when it must start for the project to end on time
    std::int64_t length{};               // of the project
    std::vector<Vertex> path;            // a chain of activities without slack, of that length

    [[nodiscard]] auto operator==(const CriticalPath&) const -> bool = default;
};

// Activities are the vertices, each with a duration; an edge says that its start must be
// finished first (its weight is not read). domain_error for a cycle, a negative duration, or a
// wrong number of them; overflow if the durations do not add up to at most kMaxTotalWeight.
[[nodiscard]] auto critical_path(const Graph& precedence, std::span<const std::int64_t> duration)
    -> Result<CriticalPath>;

struct MeanCycle {
    std::vector<EdgeId> edges;  // consecutive
    std::int64_t weight{};      // the mean is weight / edges.size()

    [[nodiscard]] auto operator==(const MeanCycle&) const -> bool = default;
};

// A cycle of least mean weight in a directed graph, nullopt if it is acyclic. overflow if
// 2 n times the largest magnitude exceeds kMaxTotalWeight.
[[nodiscard]] auto minimum_mean_cycle(const Graph& g) -> Result<std::optional<MeanCycle>>;

struct Diameter {
    std::size_t hops{};
    Vertex from{};  // the first pair of vertices so far apart
    Vertex to{};

    [[nodiscard]] auto operator==(const Diameter&) const -> bool = default;
};

// The greatest distance in edges between two vertices, nullopt if some vertex does not reach
// some other. domain_error without vertices.
[[nodiscard]] auto diameter(const Graph& g) -> Result<std::optional<Diameter>>;

// The edges of a shortest cycle, in order; their number is the girth. Empty if there is no cycle.
// A loop is a cycle of one edge, two undirected parallel edges one of two.
[[nodiscard]] auto shortest_cycle(const Graph& g) -> Result<std::vector<EdgeId>>;

// --- Cuts, reachability and trees ---------------------------------------------------------
struct GlobalCut {
    std::int64_t weight{};
    std::vector<std::uint8_t> side;  // 1 for the vertices on one side; neither side is empty
    std::vector<EdgeId> edges;       // between the sides, ascending

    [[nodiscard]] auto operator==(const GlobalCut&) const -> bool = default;
};

// The lightest edges whose removal disconnects an undirected graph (Stoer and Wagner).
// domain_error for a negative weight or fewer than two vertices; not_implemented above 2048.
[[nodiscard]] auto global_minimum_cut(const Graph& g) -> Result<GlobalCut>;

// A tree on the same vertices for an undirected graph with capacities (Gusfield): the least
// weight on the way from u to v in the tree is the maximum flow between them in g, and removing
// that tree edge leaves the two sides of a minimum cut. Weight 0 joins separate components.
// domain_error for a negative weight. One maximum flow for each vertex but the first.
[[nodiscard]] auto gomory_hu_tree(const Graph& g) -> Result<Graph>;

// For each vertex that the root reaches, the last vertex other than itself on every route from
// the root to it; the root for the root itself; nullopt for a vertex out of reach. Directed only.
[[nodiscard]] auto immediate_dominators(const Graph& g, Vertex root)
    -> Result<std::vector<std::optional<Vertex>>>;

// closure[u][v] is 1 if there is a route from u to v, the empty route included. not_implemented
// above 8192 vertices.
[[nodiscard]] auto transitive_closure(const Graph& g)
    -> Result<std::vector<std::vector<std::uint8_t>>>;

// The fewest edges of a directed acyclic graph with the same closure, ascending. They are
// unique but for parallel edges, of which the first is taken. domain_error for a cycle.
[[nodiscard]] auto transitive_reduction(const Graph& g) -> Result<std::vector<EdgeId>>;

// The lightest set of edges with exactly one route from the root to every vertex (Chu, Liu and
// Edmonds); nullopt if the root does not reach them all. Directed only; weights of either sign.
[[nodiscard]] auto minimum_arborescence(const Graph& g, Vertex root)
    -> Result<std::optional<SpanningForest>>;

// The lightest tree that contains the terminals (Dreyfus and Wagner), all leaves among them; nullopt if they are not
// connected. Undirected only. domain_error for a negative weight or no terminals;
// not_implemented above 12 different terminals or 4096 vertices.
[[nodiscard]] auto steiner_tree(const Graph& g, std::span<const Vertex> terminals)
    -> Result<std::optional<SpanningForest>>;

// A tree of at most twice the least weight, or 2 - 2/k times for k terminals (Kou, Markowsky and
// Berman). The same arguments, without the limits.
[[nodiscard]] auto approximate_steiner_tree(const Graph& g, std::span<const Vertex> terminals)
    -> Result<std::optional<SpanningForest>>;

}  // namespace nimblecas

// Shared by the implementation units; not exported.
namespace nimblecas::graph_algorithms_detail {

struct Link {
    Vertex to;
    EdgeId edge;
};
using Links = std::vector<std::vector<Link>>;

enum class Way : std::uint8_t { forward, backward, both };

// The edges at each vertex, in order of their ids. Undirected edges are listed at both ends
// whatever `way` says; a loop once.
[[nodiscard]] auto links(const Graph& g, Way way = Way::forward) -> Links;

// Distinct neighbours, ascending, without the vertex itself.
[[nodiscard]] auto neighbours(const Graph& g, Way way = Way::forward)
    -> std::vector<std::vector<Vertex>>;

[[nodiscard]] auto require(bool condition, MathError error = MathError::domain_error) -> Result<void>;
[[nodiscard]] auto require_total(const Graph& g) -> Result<void>;
[[nodiscard]] auto require_not_negative(const Graph& g) -> Result<void>;  // and the total
[[nodiscard]] auto require_undirected(const Graph& g) -> Result<void>;
[[nodiscard]] auto require_directed(const Graph& g) -> Result<void>;

// Distances from `from` over weights that are not negative, and the last edge of a shortest
// route. A vertex or edge that is barred is not used.
struct Reached {
    std::vector<std::optional<std::int64_t>> distance;
    std::vector<std::optional<Link>> before;  // `to` is the vertex before
};
[[nodiscard]] auto spread(const Links& onward, std::span<const std::int64_t> weight, Vertex from,
                          std::span<const std::uint8_t> barred_vertex = {},
                          std::span<const std::uint8_t> barred_edge = {}) -> Reached;

// Distances in edges.
[[nodiscard]] auto hops_from(const Links& onward, Vertex from)
    -> std::vector<std::optional<std::size_t>>;

[[nodiscard]] auto weights_of(const Graph& g) -> std::vector<std::int64_t>;

}  // namespace nimblecas::graph_algorithms_detail
