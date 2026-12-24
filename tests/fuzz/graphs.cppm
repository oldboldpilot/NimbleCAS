// Fuzz domains for graphs, shared by the fuzz tests of the graph modules (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_graphs;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.graph;

export namespace nimblecas::fuzz {

enum class GraphShape : std::uint8_t { undirected, directed, either };

struct GraphSpace {
    std::size_t most_vertices{8};
    std::size_t most_edges{16};
    GraphShape shape{GraphShape::undirected};
    Domain<std::int64_t> weights = integers(1, 1);
    std::size_t fewest_vertices{1};
    bool simple{false};  // no loops, no parallel edges, no pair of opposite ones
};

[[nodiscard]] auto direction_of(const Graph& g) -> Directedness;
// Fewer edges, fewer vertices, weights of 1.
[[nodiscard]] auto simpler_graphs(const Graph& g) -> std::vector<Graph>;
[[nodiscard]] auto graphs(GraphSpace space) -> Domain<Graph>;
// Simple planar graphs with 3 to `most_vertices` vertices: new vertices are put into the faces of a
// triangle and some of the edges taken away again.
[[nodiscard]] auto planar_graphs_of(std::size_t most_vertices) -> Domain<Graph>;

[[nodiscard]] auto permutation_of(std::size_t n, std::uint64_t seed) -> std::vector<std::size_t>;
// The same graph with other names for the vertices and another order of the edges, the ends of
// undirected edges swapped at random.
[[nodiscard]] auto shuffled(const Graph& g, std::span<const Vertex> name, std::uint64_t seed) -> Graph;

[[nodiscard]] auto verdict(bool condition, std::string_view what) -> Verdict;

// For graphs that a law builds: an absent one becomes the empty graph, which fails the law.
[[nodiscard]] auto built(const Result<Graph>& g) -> Graph;

// The verdict of a law on the values of these results; a result that holds an error is a failure.
template <class F, class... Ts>
[[nodiscard]] auto checked(F law, const Result<Ts>&... results) -> Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).value_or(Verdict{"an error where a value was due"});
}

}  // namespace nimblecas::fuzz
