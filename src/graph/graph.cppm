// NimbleCAS exact algorithms on explicit finite graphs.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.search walks implicit graphs given by successor functions. This module takes the
// whole graph as a value, which is what the global questions need: components, cuts, flows,
// matchings, colourings and counts. Weights are exact std::int64_t. A function returns the true
// value or a MathError: domain_error for arguments that have no answer (including a graph of the
// wrong directedness), overflow when the answer does not fit in int64, not_implemented beyond a
// stated size limit, not_converged when a work budget is spent. Results are deterministic.
//
// Algorithms are iterative. The one recursion, in chromatic_polynomial, is at most 66 deep.

export module nimblecas.graph;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

using Vertex = std::size_t;  // 0 .. vertex_count() - 1
using EdgeId = std::size_t;  // position in Graph::edges()

struct Edge {
    Vertex from{};
    Vertex to{};
    std::int64_t weight{1};  // a length or a capacity, as the function says

    [[nodiscard]] auto operator==(const Edge&) const -> bool = default;
};

enum class Directedness : std::uint8_t { undirected, directed };

// A finite multigraph: self-loops and parallel edges are allowed and keep their own ids.
class Graph {
public:
    static constexpr std::size_t kMaxVertices = std::size_t{1} << 20;
    static constexpr std::size_t kMaxEdges = std::size_t{1} << 20;

    Graph() = default;  // no vertices, undirected

    // domain_error if an endpoint is not below vertex_count; not_implemented beyond the limits.
    [[nodiscard]] static auto make(std::size_t vertex_count, std::vector<Edge> edges,
                                   Directedness directedness = Directedness::undirected)
        -> Result<Graph>;

    [[nodiscard]] auto vertex_count() const noexcept -> std::size_t { return vertices_; }
    [[nodiscard]] auto edge_count() const noexcept -> std::size_t { return edges_.size(); }
    [[nodiscard]] auto edges() const noexcept -> std::span<const Edge> { return edges_; }
    [[nodiscard]] auto is_directed() const noexcept -> bool {
        return directedness_ == Directedness::directed;
    }
    // "directed n=3 {0-1:5, 1-2:1}", for reports.
    [[nodiscard]] auto to_string() const -> std::string;

    [[nodiscard]] auto operator==(const Graph&) const -> bool = default;

private:
    std::size_t vertices_{};
    std::vector<Edge> edges_;
    Directedness directedness_{Directedness::undirected};
};

// --- Generators: undirected, every weight 1 ----------------------------------
[[nodiscard]] auto complete_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto cycle_graph(std::size_t n) -> Result<Graph>;  // domain_error if n < 3
[[nodiscard]] auto path_graph(std::size_t n) -> Result<Graph>;
// Outer 5-cycle 0..4, spokes i -- i+5, inner pentagram on 5..9.
[[nodiscard]] auto petersen_graph() -> Result<Graph>;
// Vertex (r, c) has id r * cols + c.
[[nodiscard]] auto grid_graph(std::size_t rows, std::size_t cols) -> Result<Graph>;

// --- Connectivity and structure ----------------------------------------------
struct Components {
    std::vector<std::size_t> label;  // the component of each vertex, 0 .. count - 1
    std::size_t count{};

    [[nodiscard]] auto operator==(const Components&) const -> bool = default;
};

// Connectivity ignoring edge directions. Components are numbered by their smallest vertex.
[[nodiscard]] auto connected_components(const Graph& g) -> Result<Components>;
// Directed only. Numbered in a topological order of the condensation: an edge u -> v implies
// label[u] <= label[v].
[[nodiscard]] auto strongly_connected_components(const Graph& g) -> Result<Components>;

// Exactly one of the two is non-empty, unless the graph has no vertices.
struct TopologicalOrder {
    std::vector<Vertex> order;  // the lexicographically smallest topological order
    std::vector<EdgeId> cycle;  // consecutive edges of a directed cycle

    [[nodiscard]] auto operator==(const TopologicalOrder&) const -> bool = default;
};

// Directed only.
[[nodiscard]] auto topological_order(const Graph& g) -> Result<TopologicalOrder>;

struct CutStructure {
    std::vector<EdgeId> bridges;              // ascending
    std::vector<Vertex> articulation_points;  // ascending

    [[nodiscard]] auto operator==(const CutStructure&) const -> bool = default;
};

// Undirected only. Edges and vertices whose removal increases the number of components.
[[nodiscard]] auto cut_structure(const Graph& g) -> Result<CutStructure>;

struct Bipartition {
    std::vector<std::uint8_t> side;  // 0 or 1 for each vertex; empty if not bipartite
    std::vector<EdgeId> odd_cycle;   // consecutive edges of an odd cycle; empty if bipartite

    [[nodiscard]] auto operator==(const Bipartition&) const -> bool = default;
};

// Undirected only. The smallest vertex of each component is on side 0.
[[nodiscard]] auto bipartition(const Graph& g) -> Result<Bipartition>;

struct EulerWalk {
    std::vector<EdgeId> edges;     // every edge exactly once
    std::vector<Vertex> vertices;  // edges.size() + 1 vertices; empty if there are no edges

    [[nodiscard]] auto operator==(const EulerWalk&) const -> bool = default;
};

// An Euler circuit if one exists, otherwise an Euler path, otherwise nullopt. Isolated vertices
// are ignored.
[[nodiscard]] auto euler_walk(const Graph& g) -> Result<std::optional<EulerWalk>>;

// --- Trees and paths ---------------------------------------------------------
struct SpanningForest {
    std::vector<EdgeId> edges;  // ascending
    std::int64_t weight{};

    [[nodiscard]] auto operator==(const SpanningForest&) const -> bool = default;
};

// Undirected only. A spanning forest of least total weight; overflow if that total does not fit.
[[nodiscard]] auto minimum_spanning_forest(const Graph& g) -> Result<SpanningForest>;

struct ShortestPaths {
    std::vector<std::optional<std::int64_t>> distance;  // nullopt: not reachable
    std::vector<std::optional<EdgeId>> predecessor;     // last edge of a shortest path
    std::vector<EdgeId> negative_cycle;  // non-empty: no shortest paths, the others are empty

    [[nodiscard]] auto operator==(const ShortestPaths&) const -> bool = default;
};

// Single-source shortest paths with weights of either sign. An undirected edge can be walked
// both ways, so a reachable negative one is itself a negative cycle {e, e}. domain_error if
// source is not a vertex.
[[nodiscard]] auto bellman_ford(const Graph& g, Vertex source) -> Result<ShortestPaths>;

struct AllPairsPaths {
    std::vector<std::vector<std::optional<std::int64_t>>> distance;  // distance[from][to]
    std::vector<EdgeId> negative_cycle;  // non-empty: distance is empty

    [[nodiscard]] auto operator==(const AllPairsPaths&) const -> bool = default;
};

// Floyd-Warshall. not_implemented above 1024 vertices; overflow if any distance does not fit.
[[nodiscard]] auto floyd_warshall(const Graph& g) -> Result<AllPairsPaths>;

// --- Flows -------------------------------------------------------------------
struct MaxFlow {
    std::int64_t value{};
    std::vector<std::int64_t> flow;         // per edge; negative: against from -> to
    std::vector<std::uint8_t> source_side;  // 1 for the vertices on the source side of the cut
    std::vector<EdgeId> cut;                // edges leaving that side; capacities sum to value

    [[nodiscard]] auto operator==(const MaxFlow&) const -> bool = default;
};

// Weights are capacities (domain_error if negative). An undirected edge carries flow either way.
// domain_error unless source and sink are two different vertices.
[[nodiscard]] auto max_flow(const Graph& g, Vertex source, Vertex sink) -> Result<MaxFlow>;

struct CostFlow {
    std::int64_t value{};
    std::int64_t cost{};
    std::vector<std::int64_t> flow;  // per edge

    [[nodiscard]] auto operator==(const CostFlow&) const -> bool = default;
};

// Directed only. Weights are capacities and cost[e] is the price of one unit on edge e. Sends
// min(limit, maximum flow) units, or the maximum flow without a limit, at the least total cost.
// domain_error for a negative capacity or limit, or cost.size() != edge_count(); not_implemented
// if edges of positive capacity form a cycle of negative cost; not_converged if the augmenting
// paths exceed the work budget.
[[nodiscard]] auto min_cost_flow(const Graph& g, std::span<const std::int64_t> cost,
                                 Vertex source, Vertex sink,
                                 std::optional<std::int64_t> limit = std::nullopt)
    -> Result<CostFlow>;

// --- Matchings ---------------------------------------------------------------
struct BipartiteMatching {
    std::vector<EdgeId> edges;  // a maximum matching
    std::vector<Vertex> cover;  // a vertex cover of the same size (Koenig), ascending

    [[nodiscard]] auto operator==(const BipartiteMatching&) const -> bool = default;
};

// Undirected only; domain_error if the graph is not bipartite.
[[nodiscard]] auto bipartite_matching(const Graph& g) -> Result<BipartiteMatching>;

struct Matching {
    std::vector<EdgeId> edges;  // a maximum matching
    // Tutte-Berge witness: the size is (n + |barrier| - odd components of G - barrier) / 2.
    std::vector<Vertex> barrier;

    [[nodiscard]] auto operator==(const Matching&) const -> bool = default;
};

// Undirected only (Edmonds' blossom algorithm). Self-loops never match. not_implemented above
// 4096 vertices.
[[nodiscard]] auto maximum_matching(const Graph& g) -> Result<Matching>;

struct Assignment {
    std::vector<std::size_t> column;  // the column given to each row, all different
    std::int64_t total{};

    [[nodiscard]] auto operator==(const Assignment&) const -> bool = default;
};

// Least total cost[r][column[r]] (Hungarian algorithm). domain_error if the rows differ in length
// or outnumber the columns; not_implemented above 1024 columns; overflow if the total does not fit.
[[nodiscard]] auto assignment(std::span<const std::vector<std::int64_t>> cost)
    -> Result<Assignment>;

// --- Exact search ------------------------------------------------------------
inline constexpr std::uint64_t kDefaultNodeBudget = 2'000'000;

struct Colouring {
    std::vector<std::size_t> colour;  // a proper colouring with `colours` colours
    std::size_t colours{};
    std::size_t lower_bound{};  // no proper colouring uses fewer than this

    // nullopt: unknown, the node budget was spent with lower_bound < colours.
    [[nodiscard]] auto chromatic_number() const -> std::optional<std::size_t> {
        return lower_bound == colours ? std::optional{colours} : std::nullopt;
    }
    [[nodiscard]] auto operator==(const Colouring&) const -> bool = default;
};

// Undirected only; domain_error for a self-loop; not_implemented above 1024 vertices. The budget
// counts the colour choices of the branch and bound.
[[nodiscard]] auto optimal_colouring(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<Colouring>;

struct Clique {
    std::vector<Vertex> vertices;  // pairwise adjacent, ascending
    std::size_t upper_bound{};     // no clique is larger than this

    // nullopt: unknown, the node budget was spent with vertices.size() < upper_bound.
    [[nodiscard]] auto clique_number() const -> std::optional<std::size_t> {
        return vertices.size() == upper_bound ? std::optional{upper_bound} : std::nullopt;
    }
    [[nodiscard]] auto operator==(const Clique&) const -> bool = default;
};

// Undirected only; self-loops are ignored; not_implemented above 1024 vertices.
[[nodiscard]] auto maximum_clique(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<Clique>;

// --- Counting and isomorphism ------------------------------------------------
// Kirchhoff's theorem, exact. Undirected only; parallel edges give different trees; weights are
// ignored. domain_error without vertices; not_implemented above 128 vertices.
[[nodiscard]] auto spanning_tree_count(const Graph& g) -> Result<BigInt>;

// Coefficients of the chromatic polynomial, constant term first, n + 1 of them (all zero for a
// graph with a self-loop). Undirected only; not_implemented above 10 vertices.
[[nodiscard]] auto chromatic_polynomial(const Graph& g) -> Result<std::vector<std::int64_t>>;

// A bijection m with as many edges u -> v in g as m[u] -> m[v] in h, or nullopt if there is none.
// Weights are ignored; graphs of different directedness are a domain_error. not_implemented above
// 64 vertices; not_converged when the node budget is spent.
[[nodiscard]] auto find_isomorphism(const Graph& g, const Graph& h,
                                    std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<std::optional<std::vector<Vertex>>>;

}  // namespace nimblecas

// Shared by the implementation units; not exported.
namespace nimblecas::graph_detail {

// A signed 128-bit integer: it holds any sum of up to 2^40 int64 values, so only a final value
// can overflow. Not __int128, because clang 23 on Windows miscompiles std::optional of it.
struct Wide {
    std::int64_t high{};
    std::uint64_t low{};

    constexpr Wide() = default;
    constexpr Wide(std::int64_t v) : high(v < 0 ? -1 : 0), low(static_cast<std::uint64_t>(v)) {}
    [[nodiscard]] static constexpr auto from_unsigned(std::uint64_t v) -> Wide {
        Wide w;
        w.low = v;
        return w;
    }

    [[nodiscard]] constexpr auto operator<=>(const Wide&) const = default;

    // Two's complement, carried between the halves; wrapping is out of reach of the callers.
    [[nodiscard]] friend constexpr auto operator+(Wide a, Wide b) -> Wide {
        Wide sum;
        sum.low = a.low + b.low;
        sum.high = static_cast<std::int64_t>(static_cast<std::uint64_t>(a.high) +
                                             static_cast<std::uint64_t>(b.high) +
                                             (sum.low < a.low ? 1U : 0U));
        return sum;
    }
    [[nodiscard]] friend constexpr auto operator-(Wide a, Wide b) -> Wide {
        Wide difference;
        difference.low = a.low - b.low;
        difference.high = static_cast<std::int64_t>(static_cast<std::uint64_t>(a.high) -
                                                    static_cast<std::uint64_t>(b.high) -
                                                    (a.low < b.low ? 1U : 0U));
        return difference;
    }
    [[nodiscard]] constexpr auto operator-() const -> Wide { return Wide{} - *this; }
    constexpr auto operator+=(Wide o) -> Wide& { return *this = *this + o; }
    constexpr auto operator-=(Wide o) -> Wide& { return *this = *this - o; }
};

struct Arc {
    Vertex to;
    EdgeId edge;
};
using Adjacency = std::vector<std::vector<Arc>>;

// Outgoing arcs of each vertex, in edge order. An undirected edge (or any edge when
// `both_ways`) is listed at both ends; a self-loop once.
[[nodiscard]] auto adjacency(const Graph& g, bool both_ways = false) -> Adjacency;
[[nodiscard]] auto other_end(const Edge& e, Vertex v) -> Vertex;
[[nodiscard]] auto narrow(Wide v) -> Result<std::int64_t>;

struct WeightedArc {
    Vertex from;
    Vertex to;
    Wide length;
    EdgeId edge;
};

struct Relaxation {
    std::vector<std::optional<Wide>> distance;
    std::vector<std::optional<std::size_t>> predecessor;  // index into the arcs
    std::vector<std::size_t> negative_cycle;              // indices into the arcs, in walk order
};

// Queue-based Bellman-Ford from every vertex whose initial distance is set.
[[nodiscard]] auto relax(std::span<const WeightedArc> arcs,
                         std::vector<std::optional<Wide>> initial) -> Relaxation;

}  // namespace nimblecas::graph_detail
