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

// --- Networks -----------------------------------------------------------------------------
// Results here are double, except the counts. Weights must not be negative and count as that
// many edges. An iteration stops when a step changes little; it can still be farther than that from
// the limit if it converges slowly, as when the two largest eigenvalues are close.
struct VertexDegrees {
    std::vector<std::size_t> out;  // of an undirected graph, both are the degree
    std::vector<std::size_t> in;   // and a loop counts twice

    [[nodiscard]] auto operator==(const VertexDegrees&) const -> bool = default;
};
[[nodiscard]] auto vertex_degrees(const Graph& g) -> VertexDegrees;

// Whether a route is as long as its number of edges or as its weight. domain_error for a weight
// that is not positive in the second case.
enum class RouteLength : std::uint8_t { hops, weights };

// Of each vertex: k / (sum of the distances from the k others that reach it) * k / (n - 1)
// (Wasserman and Faust), 0 if none does.
[[nodiscard]] auto closeness_centrality(const Graph& g, RouteLength by = RouteLength::hops)
    -> Result<std::vector<double>>;

// The sum over all pairs of other vertices, ordered if the graph is directed, of the share of
// their shortest routes that pass through the vertex (Brandes). Parallel edges give different
// routes. The numbers of routes are held in double, exact up to 2^53.
[[nodiscard]] auto betweenness_centrality(const Graph& g, RouteLength by = RouteLength::hops)
    -> Result<std::vector<double>>;

struct PowerOptions {
    double tolerance{1e-12};  // stop when the changes of a step add up to no more
    std::uint64_t iterations{100'000};
};

// The non-negative eigenvector of the largest eigenvalue, from edges into each vertex, with sum 1.
// domain_error without an edge of positive weight; not_converged when the iterations run out,
// as for an acyclic directed graph. If the largest eigenvalue is not simple, one of its vectors.
[[nodiscard]] auto eigenvector_centrality(const Graph& g, const PowerOptions& options = {})
    -> Result<std::vector<double>>;

// The solution of x = alpha A^T x + beta, not scaled. not_converged unless alpha is below 1 / the
// largest eigenvalue.
[[nodiscard]] auto katz_centrality(const Graph& g, double alpha, double beta = 1.0,
                                   const PowerOptions& options = {}) -> Result<std::vector<double>>;

// The share of time that a random walk spends at each vertex if it goes on along an edge with
// probability `damping`, and otherwise, or at a dead end, to any vertex.
[[nodiscard]] auto page_rank(const Graph& g, double damping = 0.85, const PowerOptions& options = {})
    -> Result<std::vector<double>>;

struct HubScores {
    std::vector<double> hub;        // each with sum 1
    std::vector<double> authority;  // the sum of the hub scores that point here, scaled
};
// Kleinberg's HITS. domain_error without an edge of positive weight.
[[nodiscard]] auto hubs_and_authorities(const Graph& g, const PowerOptions& options = {})
    -> Result<HubScores>;

// The following are for undirected graphs. Loops and parallel edges do not count.

// The largest k such that the vertex is in a subgraph of least degree k.
[[nodiscard]] auto core_numbers(const Graph& g) -> Result<std::vector<std::size_t>>;
// The number of triangles at each vertex; each triangle is counted at all three.
[[nodiscard]] auto triangle_counts(const Graph& g) -> Result<std::vector<std::uint64_t>>;

struct Clustering {
    std::vector<double> local;  // the share of the pairs of neighbours that are joined, or 0
    double average{};
    double global{};  // three times the triangles over the paths of length 2 (transitivity)
};
[[nodiscard]] auto clustering(const Graph& g) -> Result<Clustering>;

// Newman's modularity of a partition, with weights; `community` names the part of each vertex.
// domain_error if all weights are 0.
[[nodiscard]] auto modularity(const Graph& g, std::span<const std::size_t> community) -> Result<double>;

// Communities of high modularity (Blondel et al.). A heuristic: the best partition is not
// promised, only that joining two of the communities found gains nothing.
[[nodiscard]] auto louvain_communities(const Graph& g, std::uint64_t seed = 1) -> Result<Components>;

// Raghavan's label propagation, a heuristic: in the result, no label is more frequent around a
// vertex than its own. not_converged when the rounds run out.
[[nodiscard]] auto label_propagation(const Graph& g, std::uint64_t seed = 1, std::uint64_t rounds = 1000)
    -> Result<Components>;

// --- Structure ----------------------------------------------------------------------------
// Undirected graphs only, unless a function says otherwise.

struct Planarity {
    bool planar{};
    // If planar, the edges around each vertex in the clockwise order of a drawing without
    // crossings; a loop appears twice. With V vertices, E edges, C components and I isolated
    // vertices, following these orders gives F = 2 C - V + E - I faces, each counted in its own
    // component.
    std::vector<std::vector<EdgeId>> rotation;
    // If not, the edges of a subdivision of K5 or K3,3, ascending.
    std::vector<EdgeId> kuratowski;

    [[nodiscard]] auto operator==(const Planarity&) const -> bool = default;
};
// The left-right test of de Fraysseix and Rosenstiehl, in the form of Brandes. The subdivision is
// found by leaving out edges one at a time, which takes quadratic time.
[[nodiscard]] auto planarity(const Graph& g) -> Result<Planarity>;

struct Chordality {
    // Each vertex is joined to all those later neighbours that are also joined to each other, so
    // that eliminating in this order adds no edge. Empty if the graph is not chordal.
    std::vector<Vertex> elimination;
    std::vector<Vertex> hole;  // otherwise, a cycle of four or more vertices without a chord

    [[nodiscard]] auto operator==(const Chordality&) const -> bool = default;
};
[[nodiscard]] auto chordality(const Graph& g) -> Result<Chordality>;

// Every maximal clique, ascending inside and among each other (Bron and Kerbosch with pivoting).
// Loops are ignored. not_converged if there are more than `limit`.
[[nodiscard]] auto maximal_cliques(const Graph& g, std::size_t limit = 1'000'000)
    -> Result<std::vector<std::vector<Vertex>>>;

// A set of vertices, ascending, with a proved bound: the optimum lies between `bound` and the
// size found, and equals it unless the node budget was spent.
struct VertexSubset {
    std::vector<Vertex> vertices;
    std::size_t bound{};

    [[nodiscard]] auto is_optimal() const -> bool { return vertices.size() == bound; }
    [[nodiscard]] auto operator==(const VertexSubset&) const -> bool = default;
};
// The most vertices without an edge between them. A vertex with a loop is never one of them.
// not_implemented above 1024 vertices.
[[nodiscard]] auto maximum_independent_set(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<VertexSubset>;
// The fewest vertices that touch every edge.
[[nodiscard]] auto minimum_vertex_cover(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<VertexSubset>;
// The fewest vertices such that every other vertex has one of them for a neighbour; in a directed
// graph, an edge from one of them. not_implemented above 4096 vertices.
[[nodiscard]] auto minimum_dominating_set(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<VertexSubset>;
// The fewest vertices whose removal leaves no cycle, directed or undirected.
[[nodiscard]] auto minimum_feedback_vertex_set(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<VertexSubset>;

struct WeightedMatching {
    std::vector<EdgeId> edges;  // ascending
    std::int64_t weight{};

    [[nodiscard]] auto operator==(const WeightedMatching&) const -> bool = default;
};
// A matching of greatest weight; of those of greatest size first if `largest`. Any graph; loops
// never match. Exact by dynamic programming over vertex sets: not_implemented if a component has
// more than 20 vertices.
[[nodiscard]] auto maximum_weight_matching(const Graph& g, bool largest = false) -> Result<WeightedMatching>;

// A shortest closed walk that uses every edge at least once (Kwan, Edmonds and Johnson); each edge
// in the direction of a directed graph. domain_error for a negative weight, edges that are not
// connected, or a directed graph that is not strongly connected; not_implemented above 20
// vertices of odd degree in an undirected graph; overflow if the length exceeds int64.
[[nodiscard]] auto chinese_postman(const Graph& g) -> Result<GraphRoute>;

// --- Making graphs ----------------------------------------------------------------------------
// Every weight is 1. not_implemented if the result would exceed the limits of Graph.

// The pairs of different vertices that are not joined; loops and parallel edges are ignored.
// not_implemented above 4096 vertices.
[[nodiscard]] auto complement_graph(const Graph& g) -> Result<Graph>;
// The vertices are the edges of g, joined if they share an end; if g is directed, from each edge
// to those that start where it ends.
[[nodiscard]] auto line_graph(const Graph& g) -> Result<Graph>;

// (u, x) has id u * |H| + x. With "joined or equal" in both factors but not equal in both:
// cartesian: equal in one factor; tensor: equal in neither; strong: either of these;
// lexicographic: joined in the first factor, or equal there and joined in the second.
enum class GraphProduct : std::uint8_t { cartesian, tensor, strong, lexicographic };
// Loops and parallel edges are ignored. domain_error if one graph is directed and one is not.
[[nodiscard]] auto graph_product(const Graph& g, const Graph& h, GraphProduct kind) -> Result<Graph>;

// Numbers below 2^dimension, joined if they differ in one bit. dimension <= 16.
[[nodiscard]] auto hypercube_graph(std::size_t dimension) -> Result<Graph>;
// The k-subsets of n things, in the order of their bit masks, joined if they are disjoint.
// domain_error unless 1 <= k <= n; not_implemented above 4096 subsets.
[[nodiscard]] auto kneser_graph(std::size_t n, std::size_t k) -> Result<Graph>;
// v is joined to v + d mod n for each offset d. domain_error for an offset that is a multiple of n.
[[nodiscard]] auto circulant_graph(std::size_t n, std::span<const std::size_t> offsets) -> Result<Graph>;

// The tree on code.size() + 2 vertices with that Pruefer code: every labelled tree has exactly
// one. domain_error for an entry that is not a vertex. The tree_from_code of nimblecas.graph_realization.
[[nodiscard]] auto tree_from_pruefer_code(std::span<const Vertex> code) -> Result<Graph>;
// domain_error unless g is an undirected tree of at least two vertices. The tree_code of
// nimblecas.graph_realization, which also accepts a single vertex.
[[nodiscard]] auto pruefer_code(const Graph& g) -> Result<std::vector<Vertex>>;

// Random graphs, the same for a seed on every platform.

// Each pair is joined with probability p. not_implemented above 8192 vertices.
[[nodiscard]] auto erdos_renyi_graph(std::size_t n, double p, std::uint64_t seed) -> Result<Graph>;
// Starts from a star of m + 1 vertices; each new vertex is joined to m different old ones, chosen
// in proportion to their degree. domain_error unless 1 <= m < n.
[[nodiscard]] auto barabasi_albert_graph(std::size_t n, std::size_t m, std::uint64_t seed)
    -> Result<Graph>;
// A ring in which each vertex is joined to its k nearest, with the far end of each edge moved to a
// random vertex with probability p. Stays simple. domain_error unless k is even and k < n.
[[nodiscard]] auto watts_strogatz_graph(std::size_t n, std::size_t k, double p, std::uint64_t seed)
    -> Result<Graph>;
// A uniform pairing of the edge ends that gives each vertex its degree; loops, which count
// twice, and parallel edges happen. domain_error for an odd sum.
[[nodiscard]] auto configuration_model(std::span<const std::size_t> degrees, std::uint64_t seed)
    -> Result<Graph>;
// A simple graph with every degree d: a circulant graph after 20 random exchanges for each edge,
// which is close to uniform but not exactly so. domain_error unless d < n and n d is even.
[[nodiscard]] auto random_regular_graph(std::size_t n, std::size_t d, std::uint64_t seed)
    -> Result<Graph>;

// --- Routes that change, and grids -----------------------------------------------------------------
// D* Lite (Koenig and Likhachev): keeps a shortest route to a fixed goal while the weights change
// and the start moves on, repairing only what a change affects.
class RoutePlanner {
public:
    // A lower bound for the distance between two vertices that satisfies the triangle inequality
    // and stays valid under all later changes; none is as good as 0.
    using Bound = std::function<std::int64_t(Vertex, Vertex)>;

    // domain_error for a vertex that does not exist or a weight that is not positive.
    [[nodiscard]] static auto make(const Graph& g, Vertex from, Vertex to, Bound bound = {})
        -> Result<RoutePlanner>;

    // nullopt if there is no way.
    [[nodiscard]] auto route() -> std::optional<GraphRoute>;
    // The errors of make, or without a weight, closes the edge.
    [[nodiscard]] auto set_weight(EdgeId edge, std::optional<std::int64_t> weight) -> Result<void>;
    [[nodiscard]] auto move_to(Vertex from) -> Result<void>;
    // How many vertices have been expanded so far, to compare with planning afresh.
    [[nodiscard]] auto expansions() const noexcept -> std::uint64_t { return expansions_; }

private:
    using Key = std::pair<std::int64_t, std::int64_t>;
    RoutePlanner() = default;
    [[nodiscard]] auto key(Vertex v) const -> Key;
    [[nodiscard]] auto bound(Vertex a, Vertex b) const -> std::int64_t;
    [[nodiscard]] auto step(EdgeId edge, Vertex next) const -> std::int64_t;
    auto look_ahead(Vertex v) -> void;
    auto requeue(Vertex v) -> void;
    auto settle() -> void;

    std::vector<std::vector<std::pair<Vertex, EdgeId>>> onward_;
    std::vector<std::vector<std::pair<Vertex, EdgeId>>> inward_;
    std::vector<std::optional<std::int64_t>> weight_;
    std::vector<std::vector<Vertex>> tails_;  // where each edge can be entered
    std::int64_t total_{};
    Vertex from_{};
    Vertex to_{};
    Bound bound_;
    std::int64_t offset_{};  // what the bound may have lost as the start moved
    std::vector<std::int64_t> cost_;   // the distance to the goal, as last settled
    std::vector<std::int64_t> ahead_;  // the same as the neighbours say
    std::vector<std::optional<Key>> queued_;
    std::set<std::pair<Key, Vertex>> open_;
    std::uint64_t expansions_{};
};

struct GridCell {
    std::int64_t row{};
    std::int64_t column{};

    [[nodiscard]] auto operator<=>(const GridCell&) const = default;
};
struct GridRoute {
    std::vector<GridCell> cells;  // each next to the one before, both ends included
    std::int64_t length{};        // 10 for a straight step and 14 for a diagonal one

    [[nodiscard]] auto operator==(const GridRoute&) const -> bool = default;
};
// A shortest route over the cells that are 0, with steps in eight directions, diagonal ones also
// between blocked corners, by jump point search (Harabor and Grastien). nullopt if there is none.
// domain_error for rows of different length or an end that is blocked or outside; not_implemented
// above 2^24 cells.
[[nodiscard]] auto jump_point_search(std::span<const std::vector<std::uint8_t>> blocked, GridCell from,
                                     GridCell to) -> Result<std::optional<GridRoute>>;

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
