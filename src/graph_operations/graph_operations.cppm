// NimbleCAS graphs made from graphs: parts, unions, contractions, products, matrices.
// @author Olumuyiwa Oluwasanmi
//
// complement_graph, line_graph and graph_product (Cartesian, tensor, strong, lexicographic) are in
// nimblecas.graph_algorithms. Here "simple" means that loops and parallel edges of the arguments do
// not count and that the result has none; a simple directed graph may have edges both ways.
//
// Errors: domain_error for a vertex or an edge that does not exist or is named twice, or for one
// directed and one undirected argument; not_implemented if the result would exceed the limits of
// Graph. Edges come in the order of the edges they come from, and new ones ascend.

export module nimblecas.graph_operations;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas::graph_operations {

// ---- Parts: loops, parallel edges, directions and weights stay ---------------------------------

struct GraphPart {
    Graph graph;
    std::vector<Vertex> vertices;  // what each vertex was in the whole graph
    std::vector<EdgeId> edges;     // and each edge

    [[nodiscard]] auto operator==(const GraphPart&) const -> bool = default;
};

// The vertices, in the order given, with all edges between them.
[[nodiscard]] auto induced_subgraph(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart>;
// The edges, in the order given, with their ends.
[[nodiscard]] auto edge_subgraph(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart>;
[[nodiscard]] auto without_vertices(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart>;
// All vertices stay.
[[nodiscard]] auto without_edges(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart>;
// The vertices that can be reached from the centre over at most `radius` edges, ascending, with all edges
// between them; along the directions of a directed graph.
[[nodiscard]] auto neighbourhood_graph(const Graph& g, Vertex centre, std::size_t radius = 1) -> Result<GraphPart>;
// More vertices and edges after those that are there.
[[nodiscard]] auto extended_graph(const Graph& g, std::size_t vertices, std::span<const Edge> edges) -> Result<Graph>;

// ---- The same graph in another form ------------------------------------------------------------

// Vertex v becomes name[v]. domain_error unless the names are 0, ..., n-1 in some order.
[[nodiscard]] auto renamed_graph(const Graph& g, std::span<const Vertex> name) -> Result<Graph>;
// Every edge turned around; an undirected graph stays as it is.
[[nodiscard]] auto reversed_graph(const Graph& g) -> Result<Graph>;
[[nodiscard]] auto undirected_graph(const Graph& g) -> Result<Graph>;  // forget the directions
// An undirected edge becomes two, one after the other, a loop only one. A directed graph stays as it is.
[[nodiscard]] auto directed_graph(const Graph& g) -> Result<Graph>;
// Each edge from the end that is earlier in the order to the later one: no cycle. The order must have every
// vertex once. domain_error for a loop or a directed graph.
[[nodiscard]] auto oriented_graph(const Graph& g, std::span<const Vertex> order) -> Result<Graph>;

// The weight of an edge that stands for several parallel ones.
enum class MergedWeight : std::uint8_t { first, sum, least, greatest };
// The simple graph. overflow if a sum does not fit.
[[nodiscard]] auto simple_graph(const Graph& g, MergedWeight weight = MergedWeight::first) -> Result<Graph>;

// ---- Sets of edges: simple graphs on the same names 0, 1, ... ----------------------------------
// The weight of an edge is that of the first edge between its ends in the first graph that has one.

[[nodiscard]] auto graph_union(const Graph& g, const Graph& h) -> Result<Graph>;         // the larger number of vertices
[[nodiscard]] auto graph_intersection(const Graph& g, const Graph& h) -> Result<Graph>;  // the smaller one
[[nodiscard]] auto graph_difference(const Graph& g, const Graph& h) -> Result<Graph>;    // that of g
[[nodiscard]] auto graph_symmetric_difference(const Graph& g, const Graph& h) -> Result<Graph>;

// ---- Side by side: the vertices of each graph follow those of the ones before ------------------

// Everything stays, loops and parallel edges too. Undirected and empty for no graphs.
[[nodiscard]] auto disjoint_union(std::span<const Graph> graphs) -> Result<Graph>;
// The disjoint union with an edge of weight 1 between every vertex of g and every one of h; both ways if
// directed.
[[nodiscard]] auto graph_join(const Graph& g, const Graph& h) -> Result<Graph>;
// One copy of h for each vertex of g, joined to all of the copy: vertex x of the copy for v is
// n + v m + x. Edges to a copy have weight 1, and go to it if directed.
[[nodiscard]] auto corona_product(const Graph& g, const Graph& h) -> Result<Graph>;
// One copy of h for each vertex of g, with the vertices `root` joined as in g: vertex x of copy v is v m + x.
[[nodiscard]] auto rooted_product(const Graph& g, const Graph& h, Vertex root) -> Result<Graph>;

// Products of simple graphs besides those of GraphProduct; (u, x) has the number u m + x.
// disjunctive: joined in at least one factor. modular: different in both factors, and joined in both or
// in neither; a clique in it is an isomorphism between induced subgraphs.
enum class FurtherProduct : std::uint8_t { disjunctive, modular };
[[nodiscard]] auto further_product(const Graph& g, const Graph& h, FurtherProduct kind) -> Result<Graph>;

// ---- Putting together and taking apart ---------------------------------------------------------

struct Contraction {
    Graph graph;
    std::vector<Vertex> image;  // the new vertex of each old one
    std::vector<EdgeId> edges;  // what each edge was

    [[nodiscard]] auto operator==(const Contraction&) const -> bool = default;
};
// Every part becomes one vertex; part[v] names that of v by any numbers, and the vertices are numbered by
// the least members of the parts. Edges between different parts stay, parallel ones too; edges inside a part
// become loops if `loops`. domain_error for a wrong number of parts.
[[nodiscard]] auto quotient_graph(const Graph& g, std::span<const std::size_t> part, bool loops = false) -> Result<Contraction>;
// The edges are contracted and disappear; others stay, those between vertices that have come together as
// loops, as the rule T(g) = T(g - e) + T(g / e) needs it.
[[nodiscard]] auto contracted_graph(const Graph& g, std::span<const EdgeId> edges) -> Result<Contraction>;
// Edge e becomes a path with times[e] new vertices, numbered after the old ones. Each piece has the
// weight and the direction of the edge. domain_error for a wrong number of entries.
[[nodiscard]] auto subdivided_graph(const Graph& g, std::span<const std::size_t> times) -> Result<Graph>;
[[nodiscard]] auto subdivided_graph(const Graph& g, std::size_t times = 1) -> Result<Graph>;

// ---- Simple graphs from simple graphs, with weights 1 ------------------------------------------

// Joined if the distance is at most k edges, or from 1 to k along the directions. domain_error for k = 0.
[[nodiscard]] auto graph_power(const Graph& g, std::size_t k) -> Result<Graph>;
// Undirected, with vertices, `levels` layers of n shadows and one more vertex: the shadow of v in layer 1
// is joined to the neighbours of v, in layer i to the shadows of these in layer i - 1, and the last layer
// to the additional vertex. With one layer, the chromatic number grows by 1 and no triangle appears.
// domain_error for no layers or a directed graph.
[[nodiscard]] auto mycielskian(const Graph& g, std::size_t levels = 1) -> Result<Graph>;
// The vertices are those of g and then its edges, joined if they touch. For simple undirected graphs:
// domain_error for others.
[[nodiscard]] auto total_graph(const Graph& g) -> Result<Graph>;
// The maximal cliques, in the order of maximal_cliques, joined if they have a common vertex. domain_error for
// a directed graph; not_converged above 4096 cliques.
[[nodiscard]] auto clique_graph(const Graph& g) -> Result<Graph>;
// Vertices u != v are joined if the relation says so for (u, v) or, undirected, for u < v. not_implemented
// above 4096 vertices; domain_error without a relation. The relation must not throw.
[[nodiscard]] auto relation_graph(std::size_t n, const std::function<bool(Vertex, Vertex)>& related,
                                  Directedness directedness = Directedness::undirected) -> Result<Graph>;
// The sets joined if they have a common element.
[[nodiscard]] auto intersection_graph(std::span<const std::vector<std::size_t>> sets) -> Result<Graph>;
// Edges and missing edges exchanged between the vertices given and the others (Seidel). Undirected;
// not_implemented above 4096 vertices, as for the next one.
[[nodiscard]] auto switched_graph(const Graph& g, std::span<const Vertex> vertices) -> Result<Graph>;
// Edges and missing edges exchanged between the neighbours of v. Undirected.
[[nodiscard]] auto locally_complemented_graph(const Graph& g, Vertex v) -> Result<Graph>;

// ---- Matrices: at most 4096 vertices, and 2^24 entries of an incidence matrix (not_implemented) ----

using IntegerRows = std::vector<std::vector<std::int64_t>>;
enum class EdgeValue : std::uint8_t { count, weight };  // every edge counts 1, or its weight

// Entry (u, v) is the sum over the edges from u to v; a loop counts once. overflow if a sum does not fit.
[[nodiscard]] auto adjacency_matrix(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<IntegerRows>;
// Degrees minus the adjacency matrix (Kirchhoff), or plus it if `signless`; without loops. In a directed
// graph the degree is that of the edges that leave.
[[nodiscard]] auto laplacian_matrix(const Graph& g, EdgeValue value = EdgeValue::count, bool signless = false) -> Result<IntegerRows>;
// A row for each vertex and a column for each edge: 1 at both ends, 2 for a loop; directed -1 where the edge
// begins and 1 where it ends, 0 for a loop.
[[nodiscard]] auto incidence_matrix(const Graph& g) -> Result<IntegerRows>;
// An edge with that weight for each entry other than 0, by rows. domain_error unless the matrix is square,
// and symmetric for an undirected graph.
[[nodiscard]] auto graph_from_adjacency(std::span<const std::vector<std::int64_t>> rows, Directedness directedness = Directedness::undirected) -> Result<Graph>;

}  // namespace nimblecas::graph_operations
