// NimbleCAS patterns in graphs: subgraph isomorphism, homomorphisms, cores and minors.
// @author Olumuyiwa Oluwasanmi
//
// Every kind of Graph is accepted: undirected or directed, with loops and parallel edges, and with
// weights and colours of the vertices if they are asked for. The search keeps for each vertex of the
// pattern the set of vertices that it can still go to, and removes at once what no longer fits
// (Ullmann). It goes on with a vertex that has few places left and often had none before.
//
// Errors: domain_error for one directed and one undirected graph, or a number of colours other than that
// of the vertices; not_implemented above 512 vertices of the pattern or 4096 of the target, or if the
// tables of what fits would need more than 2^31 bits; not_converged when the budget is spent.

export module nimblecas.subgraphs;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;

export namespace nimblecas::subgraphs {

// What a map from the vertices of the pattern to those of the target has to keep.
//   monomorphic: different vertices go to different ones, and between two of them there are at least as
//     many edges as in the pattern (with weights: at least these ones).
//   induced: the same with exactly as many.
//   homomorphic: each edge goes to an edge; vertices may go to one place, and an edge to a loop if they do.
//     Parallel edges of one weight count as one.
enum class EmbeddingKind : std::uint8_t { monomorphic, induced, homomorphic };

struct EmbeddingOptions {
    EmbeddingKind kind{EmbeddingKind::monomorphic};
    bool weights{false};                       // whether the weights of the edges must be equal
    std::vector<std::size_t> pattern_colours;  // a vertex goes to one of its colour; both lists or none
    std::vector<std::size_t> target_colours;
    std::uint64_t node_budget{kDefaultNodeBudget};  // vertices of the pattern put somewhere
};

// The image of each vertex of the pattern, or nullopt if there is no such map.
[[nodiscard]] auto find_embedding(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {})
    -> Result<std::optional<std::vector<Vertex>>>;

// The maps in lexicographic order, at most `limit` of them; `all` tells whether there are no more.
struct Embeddings {
    std::vector<std::vector<Vertex>> maps;
    bool all{true};

    [[nodiscard]] auto operator==(const Embeddings&) const -> bool = default;
};
[[nodiscard]] auto embeddings(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {},
                              std::size_t limit = 100'000) -> Result<Embeddings>;
// How many maps there are.
[[nodiscard]] auto embedding_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {}) -> Result<BigInt>;
// How many different subgraphs of the target are a copy of the pattern: the maps divided by the
// automorphisms of the pattern. domain_error for homomorphic; parallel edges that are left over are not
// told apart. An automorphism keeps weights and colours if the options do.
[[nodiscard]] auto copy_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {}) -> Result<BigInt>;

// The least part of a graph to which all of it can be mapped by a homomorphism, and that map. Every
// graph has one, up to isomorphism. `vertices` ascend; image[v] is one of them, and itself if v is.
// Loops and parallel edges are allowed; without weights and colours.
struct GraphCore {
    std::vector<Vertex> vertices;
    std::vector<Vertex> image;

    [[nodiscard]] auto operator==(const GraphCore&) const -> bool = default;
};
[[nodiscard]] auto graph_core(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<GraphCore>;

// Whether the pattern is a minor: `parts[i]` is a connected set of vertices for vertex i of the pattern, all
// disjoint, with an edge between the sets of each two vertices that are joined. nullopt if there is none.
// Loops, parallel edges and weights do not count. The search contracts edges and keeps one of all graphs that are
// isomorphic; it is meant for small patterns, and the budget counts these graphs. Undirected graphs only
// (domain_error); not_implemented for a pattern of more than 16 vertices.
[[nodiscard]] auto find_minor(const Graph& pattern, const Graph& target, std::uint64_t graph_budget = 20'000)
    -> Result<std::optional<std::vector<std::vector<Vertex>>>>;

}  // namespace nimblecas::subgraphs
