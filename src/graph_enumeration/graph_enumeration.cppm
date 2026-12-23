// NimbleCAS lists of parts of a graph: routes, cycles, spanning trees; and how many circuits and trees there are.
// @author Olumuyiwa Oluwasanmi
//
// Lists can be exponentially long: each function takes a limit and says whether there is more. The k shortest routes are in
// k_shortest_routes of nimblecas.graph_algorithms, the number of spanning trees in spanning_tree_count of nimblecas.graph.
// Loops and parallel edges count, each edge by itself.
//
// Errors: domain_error for a graph of the wrong directedness or a vertex that does not exist; not_implemented above a
// limit that is given.

export module nimblecas.graph_enumeration;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.graph_connectivity;

export namespace nimblecas::graph_enumeration {

using graph_connectivity::GraphPath;

inline constexpr std::size_t kDefaultListed = 100'000;

template <class T>
struct Listing {
    std::vector<T> items;
    bool all{true};  // whether there are no more

    [[nodiscard]] auto operator==(const Listing&) const -> bool = default;
};

// The routes between two vertices that visit no vertex twice, in lexicographic order of their edges. From a vertex to itself
// there is the one without edges. The time between two of them is at most quadratic in the size of the graph.
[[nodiscard]] auto simple_routes(const Graph& g, Vertex from, Vertex to, std::size_t limit = kDefaultListed) -> Result<Listing<GraphPath>>;
// The cycles that visit no vertex twice, each once: from its smallest vertex, and in an undirected graph in the direction in
// which the first edge has a smaller number than the last one. By this vertex, then in lexicographic order of the edges. A
// loop is a cycle, and so are two parallel edges.
[[nodiscard]] auto simple_cycles(const Graph& g, std::size_t limit = kDefaultListed) -> Result<Listing<GraphPath>>;
// The spanning forests with a tree for each component, the lightest first, equal weights in lexicographic order of the
// ascending edges: with limit 2, the best and the second best. Undirected. overflow if the magnitudes of all weights
// together exceed kMaxTotalWeight of nimblecas.graph_algorithms; not_implemented above 4096 edges.
[[nodiscard]] auto ranked_spanning_forests(const Graph& g, std::size_t limit) -> Result<Listing<SpanningForest>>;

// |E| - n + components cycles of the least total weight, such that every cycle is a sum of some of them modulo 2 (de Pina), by
// ascending weight. Undirected, with weights that are not negative (domain_error). not_implemented above 256 vertices or 1024 edges;
// overflow as above.
struct WeightedCycle {
    GraphPath cycle;
    std::int64_t weight{};

    [[nodiscard]] auto operator==(const WeightedCycle&) const -> bool = default;
};
[[nodiscard]] auto minimum_cycle_basis(const Graph& g) -> Result<std::vector<WeightedCycle>>;

// How many trees lead from the root to every vertex, by one route each (Tutte). Directed; not_implemented above 128 vertices.
[[nodiscard]] auto arborescence_count(const Graph& g, Vertex root) -> Result<BigInt>;
// How many closed walks use every edge once, not counting where they begin (de Bruijn, van Aardenne-Ehrenfest, Smith and
// Tutte). 0 if there are none; 1 for a graph without edges. The same errors. For an undirected graph no such formula is known.
[[nodiscard]] auto euler_circuit_count(const Graph& g) -> Result<BigInt>;

}  // namespace nimblecas::graph_enumeration
