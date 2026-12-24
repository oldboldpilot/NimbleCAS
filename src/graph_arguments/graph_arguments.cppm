// Graphs as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.graph_arguments;

import std;
import nimblecas.library;
import nimblecas.graph;

export namespace nimblecas {

// The text that Graph::to_string gives; a square list of rows, the matrix of the weights with 0 for no edge, directed unless it is
// symmetric; or a record {edges: [[from, to], [from, to, weight], ...], vertices: n, directed: true}, where vertices is one more than the
// largest number used unless it is given.
template <>
struct Conversion<Graph> {
    static constexpr std::string_view name = "a graph: a record of edges, vertices and directed, or a matrix of weights";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Graph>;
    [[nodiscard]] static auto to(const Graph& x) -> Value;
};

}  // namespace nimblecas
