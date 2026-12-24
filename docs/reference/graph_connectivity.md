# nimblecas.graph_connectivity

Disjoint routes, separators, blocks, ears and strong orientations. The functions are in `nimblecas::graph_connectivity`. Every number comes with what
proves it: as many disjoint routes as a separator has members (Menger). Bridges and cut vertices are in
`cut_structure` of `nimblecas.graph`. Loops separate nothing.

### Between two vertices

| Name | Purpose |
| :--- | :--- |
| `GraphPath` | A path with vertices (one more than edges) and edge IDs. |
| `SharedParts` | What disjoint routes may have in common besides their ends: `vertices` or `nothing`. |
| `DisjointRoutes` | `routes`, each without a vertex twice, and `vertex_cut` and `edge_cut`, without which no route is left: they are as many as the routes together. Vertices only if the routes must not share any, and then edges only from the first to the second vertex. |
| `disjoint_routes` | As many routes as possible of which no two have an edge, or a vertex other than the ends, in common. |

### Of the whole graph

| Name | Purpose |
| :--- | :--- |
| `VertexConnectivity` | `value`, and `separator`: as many vertices without which some vertex does not reach some other; nullopt if every vertex has an edge to every other, and then the value is n - 1. |
| `vertex_connectivity` | This number for a directed or undirected graph. |
| `edge_connectivity` | The fewest edges without which some vertex does not reach some other: the number is `weight`. In a directed graph they lead from vertices marked 1 to the others. |
| `edge_connected_components` | Two vertices are together if no k - 1 edges separate them. |

### Blocks: undirected graphs

| Name | Purpose |
| :--- | :--- |
| `GraphBlock` | A part that no single vertex separates, with vertices (ascending) and edges (ascending). |
| `BlockForest` | Blocks by their vertices then edges, cut vertices in more than one block, and links in a tree for each component. |
| `block_forest` | The parts that no single vertex separates. A loop is counted to the first block with its vertex. |
| `EarDecomposition` | `ears`, and `open`: only the first is closed, so that no vertex separates the graph either. |
| `ear_decomposition` | A cycle then paths or cycles that have only their ends, at least one, in common with those before (Whitney; the method of Schmidt). All edges are used once. nullopt if the graph is not connected or has a bridge; without ears for a single vertex. |
| `strong_orientation` | The same graph with a direction for each edge such that every vertex reaches every other; nullopt in the same cases (Robbins). |

## Signatures

The declarations from `src/graph_connectivity/graph_connectivity.cppm`, in the namespace `nimblecas::graph_connectivity`. The types are in the tables above.

```cpp declaration
struct GraphPath {
    std::vector<Vertex> vertices;
    std::vector<EdgeId> edges;
};

enum class SharedParts : std::uint8_t { vertices, nothing };

struct DisjointRoutes {
    std::vector<GraphPath> routes;
    std::vector<Vertex> vertex_cut;
    std::vector<EdgeId> edge_cut;
};

auto disjoint_routes(const Graph& g, Vertex from, Vertex to, SharedParts shared = SharedParts::vertices) -> Result<DisjointRoutes>;

struct VertexConnectivity {
    std::size_t value{};
    std::optional<std::vector<Vertex>> separator;
};

auto vertex_connectivity(const Graph& g) -> Result<VertexConnectivity>;
auto edge_connectivity(const Graph& g) -> Result<GlobalCut>;
auto edge_connected_components(const Graph& g, std::size_t k) -> Result<Components>;

struct GraphBlock {
    std::vector<Vertex> vertices;
    std::vector<EdgeId> edges;
};

struct BlockForest {
    std::vector<GraphBlock> blocks;
    std::vector<Vertex> cut_vertices;
    std::vector<std::pair<std::size_t, std::size_t>> links;
};

auto block_forest(const Graph& g) -> Result<BlockForest>;

struct EarDecomposition {
    std::vector<GraphPath> ears;
    bool open{};
};

auto ear_decomposition(const Graph& g) -> Result<std::optional<EarDecomposition>>;
auto strong_orientation(const Graph& g) -> Result<std::optional<Graph>>;
```

## Limits

- `disjoint_routes` takes at most 2^18 vertices and 2^18 edges, `vertex_connectivity` at most 512 vertices, `edge_connectivity` and `edge_connected_components` at most 2048.
- Weights are not read. For weighted cuts there are `global_minimum_cut` and `gomory_hu_tree` in `nimblecas.graph_algorithms`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A vertex that does not exist. `disjoint_routes`: also the same vertex twice. |
| `domain_error` | `edge_connected_components`, `block_forest`, `ear_decomposition`, `strong_orientation`: a directed graph. |
| `domain_error` | `vertex_connectivity`: no vertices. `edge_connectivity`: fewer than two. `edge_connected_components`: k = 0. |
| `not_implemented` | More than the limits above. |

## Example

The lines are from the test `connectivity` in `tests/graph_connectivity_tests.cpp`. They check that k vertices, and k edges, are needed to separate the Harary graph H(k, 11).

```cpp
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.named_graphs;

auto value_of(const Result<VertexConnectivity>& c) -> Result<std::size_t> { return c.transform([](const VertexConnectivity& v) { return v.value; }); }
auto weight_of(const Result<GlobalCut>& c) -> Result<std::int64_t> { return c.transform([](const GlobalCut& v) { return v.weight; }); }

const Graph h = built(named_graphs::harary_graph(k, 11));
t.expect(value_of(vertex_connectivity(h)) == k && weight_of(edge_connectivity(h)) == static_cast<std::int64_t>(k), std::format("H({}, 11)", k));
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
