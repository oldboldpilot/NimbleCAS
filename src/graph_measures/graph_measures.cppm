// NimbleCAS measures of networks: distances, further centralities, mixing, similarity of vertices, cohesive groups.
// @author Olumuyiwa Oluwasanmi
//
// Degree, closeness, betweenness, eigenvector, Katz, PageRank and HITS scores, core numbers, clustering, modularity, Louvain's
// communities and label propagation are in nimblecas.graph_algorithms. Results of type double are rounded; whole numbers are
// exact.
//
// Errors: domain_error for a graph of the wrong directedness, or for weights that are not positive where a function reads
// them as lengths (RouteLength::weights); not_implemented above 4096 vertices or a smaller limit that is given; overflow if the
// magnitudes of all weights together exceed kMaxTotalWeight, where weights are read.

export module nimblecas.graph_measures;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.graph_algorithms;

export namespace nimblecas::graph_measures {

// ---- Distances ----------------------------------------------------------------------------------------------------

struct DistanceSummary {
    // From each vertex the greatest distance to another one; nullopt if it does not reach all.
    std::vector<std::optional<std::int64_t>> eccentricity;
    std::vector<std::optional<std::int64_t>> status;  // the sum of these distances, in the same way
    // The least and the greatest eccentricity, and the vertices that have them; nullopt and none if there is no
    // vertex, or for the second one if some vertex does not reach all.
    std::optional<std::int64_t> radius;
    std::optional<std::int64_t> diameter;
    std::vector<Vertex> centre;
    std::vector<Vertex> periphery;
    BigInt total;             // over all ordered pairs with a route; half of it is the Wiener index of an undirected graph
    std::uint64_t pairs{};    // the number of these pairs
    double mean{};            // total / pairs, or 0

    [[nodiscard]] auto operator==(const DistanceSummary&) const -> bool = default;
};
[[nodiscard]] auto distance_summary(const Graph& g, RouteLength by = RouteLength::hops) -> Result<DistanceSummary>;

// The sum of 1 / distance to all others, over n - 1; those out of reach count 0.
[[nodiscard]] auto harmonic_centrality(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
// The mean of diameter + 1 - distance over all others (Valente and Foreman). domain_error if some vertex does not reach some
// other.
[[nodiscard]] auto radiality_centrality(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
// The mean of 1 / distance over all pairs of vertices; and the mean over the vertices of this number for the graph of their
// neighbours (Latora and Marchiori). 0 for no pairs.
struct Efficiency {
    double global{};
    double local{};
};
[[nodiscard]] auto efficiency(const Graph& g, RouteLength by = RouteLength::hops) -> Result<Efficiency>;

// ---- Edges --------------------------------------------------------------------------------------------------------

// The sum over all pairs of vertices, ordered if the graph is directed, of the share of their shortest routes that use the edge
// (Girvan and Newman). Parallel edges give different routes; loops have 0. overflow also if the
// number of routes does not fit a double.
[[nodiscard]] auto edge_betweenness(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
// The share of its steps in which the walk of page_rank goes along the edge. The arguments and errors of page_rank.
[[nodiscard]] auto link_rank(const Graph& g, double damping = 0.85, const PowerOptions& options = {}) -> Result<std::vector<double>>;

// ---- Mixing -------------------------------------------------------------------------------------------------------------

// The correlation between a number at one end of an edge and that at the other, over all edges, an undirected one in both
// directions; nullopt if the numbers at either end are all equal. In [-1, 1]. domain_error for a number that is not finite, or not one
// for each vertex.
[[nodiscard]] auto assortativity(const Graph& g, std::span<const double> values) -> Result<std::optional<double>>;
// The same for the degrees: of a directed graph the number of edges that leave the first end and arrive at the second (Newman).
[[nodiscard]] auto degree_assortativity(const Graph& g) -> Result<std::optional<double>>;
// The share of the edges that have one the other way too; loops do not count. Directed. nullopt without other edges.
[[nodiscard]] auto reciprocity(const Graph& g) -> Result<std::optional<double>>;
// The mean degree of the neighbours along the edges of each vertex, 0 without any; for a directed graph the edges that leave
// both.
[[nodiscard]] auto mean_neighbour_degrees(const Graph& g) -> std::vector<double>;
// The mean of these numbers over the vertices of each degree.
[[nodiscard]] auto degree_connectivity(const Graph& g) -> std::map<std::size_t, double>;

// ---- Similarity -----------------------------------------------------------------------------------------------------------

// For the sets A and B of the neighbours of two vertices (those reached by an edge, itself for a loop), n vertices in all:
//   common_neighbours |A & B|, jaccard |A & B| / |A | B|, dice 2 |A & B| / (|A| + |B|), cosine |A & B| / sqrt(|A| |B|),
//   correlation (n |A & B| - |A| |B|) / sqrt(|A| (n - |A|) |B| (n - |B|)), and adamic_adar, the sum of 1 / log(degree) over the
//   members of A & B with more than one neighbour. 0 for a quotient 0 / 0.
enum class NeighbourSimilarity : std::uint8_t { common_neighbours, jaccard, dice, cosine, correlation, adamic_adar };
// Entry [u][v] for all pairs.
[[nodiscard]] auto vertex_similarity(const Graph& g, NeighbourSimilarity kind = NeighbourSimilarity::jaccard) -> Result<std::vector<std::vector<double>>>;

// ---- Groups: undirected graphs --------------------------------------------------------------------------------------------

struct Communities {
    Components parts;
    double modularity{};
};
// Edges of the greatest betweenness are taken away one by one; of the parts that come about, the division with the greatest
// modularity (Girvan and Newman). Weights count for the modularity only and must not be negative; domain_error without positive ones.
// not_implemented above 1024 edges.
[[nodiscard]] auto divisive_communities(const Graph& g) -> Result<Communities>;
// Communities that may overlap: cliques of k vertices, together if they can be reached by exchanging one vertex at a time (Palla et
// al.). Ascending lists in lexicographic order. domain_error for k < 2; not_converged above 5000 maximal cliques.
[[nodiscard]] auto percolation_communities(const Graph& g, std::size_t k) -> Result<std::vector<std::vector<Vertex>>>;

//   distance_clique: any two have a distance of at most k in the graph.
//   clan: such a set, of the greatest kind, in which the distance over its own members is at most k too.
//   club: the distance over its own members is at most k.
//   plex: each member is joined to all but at most k of the members, itself among these k.
enum class CohesiveGroup : std::uint8_t { distance_clique, clan, club, plex };
// The sets of this kind that no other one contains, as ascending lists in lexicographic order. domain_error for k = 0.
// not_converged for more than `limit`; clubs and plexes not_implemented above 20 vertices.
[[nodiscard]] auto cohesive_groups(const Graph& g, std::size_t k, CohesiveGroup kind, std::size_t limit = 100'000) -> Result<std::vector<std::vector<Vertex>>>;
// The sets of at least two vertices, but not of all, of which every part has more edges to its outside than the whole set has (Luccio and
// Sami). Weights must not be negative and count as that many edges. The same order. not_implemented above 64 vertices.
[[nodiscard]] auto closed_groups(const Graph& g) -> Result<std::vector<std::vector<Vertex>>>;

}  // namespace nimblecas::graph_measures
