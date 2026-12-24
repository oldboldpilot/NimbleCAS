# nimblecas.subgraphs

Subgraph isomorphism, homomorphisms, cores and minors. The functions are in
`nimblecas::subgraphs`. Undirected and directed graphs with loops and parallel edges
are supported, with optional weights and colours of the vertices.

### Embedding kinds

| Name | Purpose |
| :--- | :--- |
| `monomorphic` | Different vertices go to different ones, with at least as many edges between them as in the pattern. With weights, edges of the same weights must be among them. |
| `induced` | Same as monomorphic, but with exactly as many edges. |
| `homomorphic` | Each edge goes to an edge. Vertices may go to one place, and an edge to a loop if they do. Parallel edges of one weight count as one. |

### Embedding options

| Name | Purpose |
| :--- | :--- |
| `kind` | The kind of embedding: monomorphic (default), induced, or homomorphic. |
| `weights` | Whether edge weights must be equal. |
| `pattern_colours` | List of colours for pattern vertices; a vertex goes to one of its colour. If given, `target_colours` must also be given. |
| `target_colours` | List of colours for target vertices. If given, `pattern_colours` must also be given. |
| `node_budget` | Maximum vertices of the pattern to place. Default is `kDefaultNodeBudget`. |

### Embeddings

| Name | Purpose |
| :--- | :--- |
| `maps` | The embeddings in lexicographic order, up to the limit. |
| `all` | Whether there are no more embeddings beyond what is in `maps`. |

### Graph cores

| Name | Purpose |
| :--- | :--- |
| `vertices` | The vertices of the core, in ascending order. |
| `image` | For each vertex of the input graph, which vertex of the core it maps to. |

### Main functions

| Name | Purpose |
| :--- | :--- |
| `find_embedding` | The image of each vertex of the pattern, or empty if there is no such map. |
| `embeddings` | All maps in lexicographic order, at most a given limit of them. `all` tells whether there are no more. |
| `embedding_count` | How many maps there are. |
| `copy_count` | How many different subgraphs of the target are a copy of the pattern: the maps divided by the automorphisms of the pattern. For homomorphic, `domain_error`. Parallel edges that are left over are not told apart. An automorphism keeps weights and colours if the options do. |
| `graph_core` | The least part of a graph to which all of it can be mapped by a homomorphism, up to isomorphism, and that map. Every graph has one. `vertices` ascend; `image[v]` is one of them, and itself if v is. Loops and parallel edges are allowed; without weights and colours. |
| `find_minor` | Whether the pattern is a minor: `parts[i]` is a connected set of vertices for vertex i of the pattern, all disjoint, with an edge between the sets of each two vertices that are joined. Loops, parallel edges and weights do not count. The search contracts edges and keeps one of all graphs that are isomorphic. It is meant for small patterns, and the budget counts these graphs. |

## Signatures

The declarations from `src/subgraphs/subgraphs.cppm`, in the namespace `nimblecas::subgraphs`. The types are in the tables above.

```cpp declaration
enum class EmbeddingKind : std::uint8_t { monomorphic, induced, homomorphic };

struct EmbeddingOptions {
    EmbeddingKind kind{EmbeddingKind::monomorphic};
    bool weights{false};
    std::vector<std::size_t> pattern_colours;
    std::vector<std::size_t> target_colours;
    std::uint64_t node_budget{kDefaultNodeBudget};
};

struct Embeddings {
    std::vector<std::vector<Vertex>> maps;
    bool all{true};
    [[nodiscard]] auto operator==(const Embeddings&) const -> bool = default;
};

struct GraphCore {
    std::vector<Vertex> vertices;
    std::vector<Vertex> image;
    [[nodiscard]] auto operator==(const GraphCore&) const -> bool = default;
};

[[nodiscard]] auto find_embedding(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {})
    -> Result<std::optional<std::vector<Vertex>>>;

[[nodiscard]] auto embeddings(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {},
                              std::size_t limit = 100'000) -> Result<Embeddings>;

[[nodiscard]] auto embedding_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {}) -> Result<BigInt>;

[[nodiscard]] auto copy_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options = {}) -> Result<BigInt>;

[[nodiscard]] auto graph_core(const Graph& g, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<GraphCore>;

[[nodiscard]] auto find_minor(const Graph& pattern, const Graph& target, std::uint64_t graph_budget = 20'000)
    -> Result<std::optional<std::vector<std::vector<Vertex>>>>;
```

## Limits

- The pattern has at most 512 vertices and the target at most 4096. For `find_minor` the pattern has at most 16.
- The tables of what fits have at most 2^31 bits.
- The search is exact, but its time can grow exponentially: `node_budget` counts the vertices of the pattern put somewhere, `graph_budget` of `find_minor` the graphs that are looked at. `find_minor` is meant for small patterns.
- `find_minor` ignores loops, parallel edges and weights; `graph_core` ignores weights.
- `copy_count` does not tell apart parallel edges that are left over.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | One graph is directed and the other undirected; for `find_minor`, any directed graph. |
| `domain_error` | A number of colours other than that of the vertices, or colours for only one of the graphs. |
| `domain_error` | `copy_count`: the kind is homomorphic. |
| `not_implemented` | A graph or the tables are larger than the limits above. |
| `not_converged` | The budget is spent. |

## Example

The lines are from the test `copies` in `tests/subgraphs_tests.cpp`. They count the cycles of each length in Petersen's graph: 12 of length 5, none of length 7.

```cpp
import nimblecas.graph;
import nimblecas.bigint;

const Graph petersen = built(petersen_graph());

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

    for (const auto& [length, count] : {std::pair{5, 12}, {6, 10}, {7, 0}, {8, 15}, {9, 20}, {10, 0}}) {
        t.expect(copy_count(built(cycle_graph(static_cast<std::size_t>(length))), petersen) == number(count), std::format("cycles of length {}", length));
    }
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [named_graphs.md](named_graphs.md)
- [graph_symmetry.md](graph_symmetry.md)
- [Documentation hub](../Index.md)
