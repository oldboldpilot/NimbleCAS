// NimbleCAS covers of graphs by edges, routes and cliques; feedback edges; greatest cuts.
// @author Olumuyiwa Oluwasanmi
//
// Covers by vertices are in minimum_vertex_cover, sets of vertices that break all cycles in minimum_feedback_vertex_set
// of nimblecas.graph_algorithms, covers of sets in minimum_set_cover of nimblecas.backtracking.
//
// Errors: domain_error for a graph of the wrong directedness; not_implemented above a limit that is given; overflow if the
// magnitudes of all weights together exceed kMaxTotalWeight of nimblecas.graph_algorithms, where weights are read.

export module nimblecas.graph_covers;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_connectivity;

export namespace nimblecas::graph_covers {

using graph_connectivity::SharedParts;

// The fewest edges that touch every vertex, ascending; nullopt if a vertex has none. Undirected. The limits of
// maximum_matching.
[[nodiscard]] auto minimum_edge_cover(const Graph& g) -> Result<std::optional<std::vector<EdgeId>>>;

struct RouteCover {
    std::vector<std::vector<Vertex>> routes;  // by their first vertices; each step is an edge
    // If routes may share vertices: as many vertices as routes of which none reaches another, which proves that fewer
    // are not enough (Dilworth). Empty otherwise.
    std::vector<Vertex> apart;

    [[nodiscard]] auto operator==(const RouteCover&) const -> bool = default;
};
// The fewest routes that together visit every vertex of a directed graph without cycles (domain_error for others). not_implemented
// above 2048 vertices.
[[nodiscard]] auto minimum_route_cover(const Graph& g, SharedParts shared = SharedParts::nothing) -> Result<RouteCover>;

// The fewest cliques that have every vertex: a colouring of the graph of the missing edges, in which colour[v] is the clique of v.
// Undirected; loops do not matter. The limits and the budget of optimal_colouring.
[[nodiscard]] auto minimum_clique_cover(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Colouring>;

struct EdgeChoice {
    std::vector<EdgeId> edges;  // ascending
    std::int64_t weight{};

    [[nodiscard]] auto operator==(const EdgeChoice&) const -> bool = default;
};
// The lightest edges without which no cycle is left. Loops are among them. domain_error for a negative weight. In a directed
// graph not_implemented if more than 18 vertices reach each other.
[[nodiscard]] auto minimum_feedback_edges(const Graph& g) -> Result<EdgeChoice>;

// The sides of the vertices for which the edges between the sides weigh the most. Undirected, weights of either sign;
// the first vertex of each component is on side 0, and the other side may be empty. not_implemented for a component of more
// than 24 vertices.
[[nodiscard]] auto maximum_cut(const Graph& g) -> Result<GlobalCut>;

}  // namespace nimblecas::graph_covers
