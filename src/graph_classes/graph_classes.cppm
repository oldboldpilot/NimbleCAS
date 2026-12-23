// NimbleCAS classes of graphs: comparability, permutation, interval, split, threshold and perfect graphs.
// @author Olumuyiwa Oluwasanmi
//
// Each test gives a model from which the graph can be made again, or says that there is none. Chordal graphs are in
// chordality of nimblecas.graph_algorithms, bipartite ones in bipartition of nimblecas.graph, planar ones in planarity,
// cographs in induced_path_of_four of nimblecas.graph_widths, outerplanar ones in nimblecas.planar_graphs.
//
// Undirected graphs (domain_error for others); loops and parallel edges do not count. not_implemented above 512 vertices.

export module nimblecas.graph_classes;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas::graph_classes {

// A direction for each edge such that u -> v and v -> w only happen with u -> w (Gallai; the method of Golumbic): the graph
// shows which elements of a partial order are comparable. One edge for each pair that is joined, ascending. nullopt if there is none.
[[nodiscard]] auto transitive_orientation(const Graph& g) -> Result<std::optional<Graph>>;

// Vertex v has the place[v]; named_graphs::permutation_graph(order) is the graph with these places as names: two vertices are joined
// if their places and the entries there are in opposite orders.
struct PermutationModel {
    std::vector<std::size_t> place;
    std::vector<std::size_t> order;

    [[nodiscard]] auto operator==(const PermutationModel&) const -> bool = default;
};
// nullopt if there is none, that is unless the graph and its complement both have a transitive orientation (Pnueli, Lempel and Even).
[[nodiscard]] auto permutation_model(const Graph& g) -> Result<std::optional<PermutationModel>>;

// A closed interval for each vertex such that two of them meet exactly if the vertices are joined; the ends are places in a row
// of the maximal cliques. nullopt if there is none, that is unless the graph is chordal and its complement has a transitive
// orientation (Gilmore and Hoffman).
[[nodiscard]] auto interval_model(const Graph& g) -> Result<std::optional<std::vector<std::pair<std::int64_t, std::int64_t>>>>;

// A clique and a set of vertices without edges between them that together have every vertex. The clique is a greatest one. Both
// ascend.
struct SplitModel {
    std::vector<Vertex> clique;
    std::vector<Vertex> independent;

    [[nodiscard]] auto operator==(const SplitModel&) const -> bool = default;
};
// nullopt if there is none (Hammer and Simeone).
[[nodiscard]] auto split_model(const Graph& g) -> Result<std::optional<SplitModel>>;

// The vertices one after the other, each joined to all before it or to none: named_graphs::threshold_graph(joined) with vertex
// order[i] in place i. The first one counts as not joined.
struct ThresholdModel {
    std::vector<Vertex> order;
    std::vector<bool> joined;

    [[nodiscard]] auto operator==(const ThresholdModel&) const -> bool = default;
};
// nullopt if there is none (Chvatal and Hammer).
[[nodiscard]] auto threshold_model(const Graph& g) -> Result<std::optional<ThresholdModel>>;

// Five or more vertices, an odd number, that are a cycle with no other edges between them, in its order; nullopt if there are
// none. not_converged when more than `node_budget` paths have been looked at.
[[nodiscard]] auto odd_hole(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<std::optional<std::vector<Vertex>>>;
// Whether in every induced subgraph as many colours are enough as the greatest clique has vertices: exactly if neither the graph nor its
// complement has an odd hole (Chudnovsky, Robertson, Seymour and Thomas).
struct Perfection {
    bool perfect{};
    std::vector<Vertex> hole;    // if not, an odd hole
    bool in_complement{};        // of the complement

    [[nodiscard]] auto operator==(const Perfection&) const -> bool = default;
};
[[nodiscard]] auto perfection(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Perfection>;

}  // namespace nimblecas::graph_classes
