// NimbleCAS symmetry of graphs: canonical forms, isomorphisms, automorphism groups, transitivity.
// @author Olumuyiwa Oluwasanmi
//
// Every kind of Graph is accepted: undirected or directed, with loops and parallel edges. Vertices can
// have colours and edges weights that must be kept. The method is that of McKay: colours are refined until
// vertices of one colour have the same numbers of neighbours of every colour, then a vertex gets a
// colour of its own and all goes on; automorphisms found on the way cut the search. Every automorphism is
// checked on the edges before it is used. Exact, but there are graphs on which the search is long.
//
// Errors: domain_error for a number of colours other than that of the vertices; not_implemented above 4096
// vertices; not_converged when the budget is spent.

export module nimblecas.graph_symmetry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.permutation_group;

export namespace nimblecas::graph_symmetry {

struct SymmetryOptions {
    bool weights{false};               // whether the weights must be kept
    std::vector<std::size_t> colours;  // one for each vertex; none: all the same
    // Nodes of the search. It also ends when nodes times vertices and edges exceed 2^36.
    std::uint64_t node_budget{kDefaultNodeBudget};
};

// Two graphs are isomorphic, with the colours and the weights if they count, exactly if `graph` and
// `colours` are equal.
struct CanonicalForm {
    Graph graph;                       // renamed, edges ascending; without weights they are all 1
    std::vector<std::size_t> colours;  // of its vertices, empty if none were given
    std::vector<Vertex> name;          // the new name of each vertex

    [[nodiscard]] auto operator==(const CanonicalForm&) const -> bool = default;
};
[[nodiscard]] auto canonical_form(const Graph& g, const SymmetryOptions& options = {}) -> Result<CanonicalForm>;

// The image in h of each vertex of g, or nullopt if they are not isomorphic. The colours of h are in
// `colours_of_h`. domain_error for one directed and one undirected graph, or colours for only one.
[[nodiscard]] auto isomorphism(const Graph& g, const Graph& h, const SymmetryOptions& options = {},
                               std::span<const std::size_t> colours_of_h = {}) -> Result<std::optional<std::vector<Vertex>>>;

struct Symmetries {
    std::vector<std::vector<Vertex>> generators;  // the image of each vertex
    BigInt order;                                 // of the group
    std::vector<Vertex> orbit;                    // the least vertex that each one can be taken to

    [[nodiscard]] auto operator==(const Symmetries&) const -> bool = default;
};
// All permutations of the vertices that keep the number of edges, or their weights, from each vertex to each.
// Permutations of parallel edges alone are not counted.
[[nodiscard]] auto automorphisms(const Graph& g, const SymmetryOptions& options = {}) -> Result<Symmetries>;
// The same as a group, for questions about its structure. overflow above permgroup::kMaxGroupPoints vertices.
[[nodiscard]] auto automorphism_group(const Graph& g, const SymmetryOptions& options = {}) -> Result<permgroup::Group>;

// For each edge the least edge that it can be taken to, in either direction if undirected.
[[nodiscard]] auto edge_orbits(const Graph& g, const SymmetryOptions& options = {}) -> Result<std::vector<EdgeId>>;

// What the group can do. True if there is nothing to move.
struct Transitivity {
    bool vertices{};  // every vertex can be taken to every other
    bool edges{};     // every edge to every other
    bool arcs{};      // every edge with a direction to every other, and turned around if undirected
    bool distances{};  // any two vertices to any two others at the same distance

    [[nodiscard]] auto operator==(const Transitivity&) const -> bool = default;
};
// not_implemented also above 512 vertices.
[[nodiscard]] auto transitivity(const Graph& g, const SymmetryOptions& options = {}) -> Result<Transitivity>;

// The elements of the group in the order of elements(), with an edge from g to g s for each s of `steps`;
// undirected if the set of steps has all their inverses, then with one edge for each pair. The weight tells
// which step it is, from 1 on, for a directed graph, and is 1 for an undirected one. domain_error for a step that is not
// in the group, is the identity or comes twice; the errors of elements().
[[nodiscard]] auto cayley_graph(const permgroup::Group& group, std::span<const permgroup::Permutation> steps) -> Result<Graph>;

}  // namespace nimblecas::graph_symmetry
