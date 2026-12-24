# nimblecas.graph_operations

Graphs made from graphs: parts, unions, contractions, products, matrices. The functions are in
`nimblecas::graph_operations`. Simple means that loops and parallel edges of the arguments do
not count and that the result has none; a simple directed graph may have edges both ways.
Errors are `domain_error` for a vertex or an edge that does not exist or is named twice, or for one
directed and one undirected argument; `not_implemented` if the result would exceed the limits of
Graph. Edges come in the order of the edges they come from, and new ones ascend.

### Parts

| Name | Purpose |
| :--- | :--- |
| `induced_subgraph` | The vertices, in the order given, with all edges between them. |
| `edge_subgraph` | The edges, in the order given, with their ends. |
| `without_vertices` | The same graph with certain vertices removed. |
| `without_edges` | All vertices stay; certain edges are removed. |
| `neighbourhood_graph` | The vertices reachable from a centre over at most a given number of edges, with all edges between them. |
| `extended_graph` | The same graph with more vertices and edges added. |

### Forms

| Name | Purpose |
| :--- | :--- |
| `renamed_graph` | Vertex v becomes a new name. |
| `reversed_graph` | Every edge turned around; an undirected graph stays as it is. |
| `undirected_graph` | Forget the directions. |
| `directed_graph` | An undirected edge becomes two, one after the other; a loop only one. |
| `oriented_graph` | Each edge from the earlier vertex to the later one according to an order. |
| `simple_graph` | The simple graph, with parallel edges merged by a rule. |

### Sets of edges

| Name | Purpose |
| :--- | :--- |
| `graph_union` | Edges from either graph, with the larger number of vertices. |
| `graph_intersection` | Edges in both graphs, with the smaller number of vertices. |
| `graph_difference` | Edges in the first graph but not the second, with the vertex count of the first. |
| `graph_symmetric_difference` | Edges in exactly one of the two graphs. |

### Side by side

| Name | Purpose |
| :--- | :--- |
| `disjoint_union` | The vertices of each graph follow those of the ones before; loops and parallel edges stay. |
| `graph_join` | The disjoint union with an edge of weight 1 between every vertex of one graph and every vertex of the other. |
| `corona_product` | One copy of the second graph for each vertex of the first, which is joined to all of its copy. |
| `rooted_product` | One copy of the second graph for each vertex of the first; the vertices `root` of the copies are joined as in the first graph. |
| `further_product` | Products of simple graphs: disjunctive or modular. |

### Putting together and taking apart

| Name | Purpose |
| :--- | :--- |
| `quotient_graph` | Every part becomes one vertex; vertices are numbered by the least members of the parts. |
| `contracted_graph` | The given edges are contracted and disappear; others stay, as loops if their ends have come together. |
| `subdivided_graph` | Each edge becomes a path with new vertices, each piece with the weight and direction of the original edge. |

### Simple graphs from simple graphs

| Name | Purpose |
| :--- | :--- |
| `graph_power` | Vertices joined if the distance is at most k edges, or from 1 to k along the directions. |
| `mycielskian` | Undirected, with original vertices, layers of shadows and one more vertex. |
| `total_graph` | The vertices are those of the original graph and then its edges, joined if they touch. |
| `clique_graph` | The maximal cliques, joined if they have a common vertex. |
| `relation_graph` | Vertices u and v are joined if a given function says so. |
| `intersection_graph` | The sets joined if they have a common element. |
| `switched_graph` | Edges and missing edges exchanged between given vertices and the others. |
| `locally_complemented_graph` | Edges and missing edges exchanged between the neighbours of a vertex. |

### Matrices

| Name | Purpose |
| :--- | :--- |
| `adjacency_matrix` | Entry (u, v) is the sum over the edges from u to v. |
| `laplacian_matrix` | Degrees minus the adjacency matrix, or plus it if signless. |
| `incidence_matrix` | A row for each vertex and a column for each edge. |
| `graph_from_adjacency` | A graph reconstructed from an adjacency matrix. |

### Types

| Name | Purpose |
| :--- | :--- |
| `GraphPart` | A graph, the original vertex of each new vertex, and the original edge of each new edge. |
| `MergedWeight` | How to combine weights when removing parallel edges: first, sum, least, or greatest. |
| `Contraction` | A graph, the new vertex of each old vertex, and what each new edge was before. |
| `FurtherProduct` | The kind of product: disjunctive or modular. |
| `EdgeValue` | How to count edges in a matrix: count is 1 for each edge, weight is its weight. |
| `IntegerRows` | A vector of vectors of int64_t. |

## Signatures

The declarations from `src/graph_operations/graph_operations.cppm`, in the namespace `nimblecas::graph_operations`. The types are listed above.

```cpp declaration
struct GraphPart {
    Graph graph;
    std::vector<Vertex> vertices;
    std::vector<EdgeId> edges;
};

enum class MergedWeight : std::uint8_t { first, sum, least, greatest };
enum class FurtherProduct : std::uint8_t { disjunctive, modular };
enum class EdgeValue : std::uint8_t { count, weight };

using IntegerRows = std::vector<std::vector<std::int64_t>>;

struct Contraction {
    Graph graph;
    std::vector<Vertex> image;
    std::vector<EdgeId> edges;
};

auto induced_subgraph(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart>;
auto edge_subgraph(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart>;
auto without_vertices(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart>;
auto without_edges(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart>;
auto neighbourhood_graph(const Graph& g, Vertex centre, std::size_t radius = 1) -> Result<GraphPart>;
auto extended_graph(const Graph& g, std::size_t vertices, std::span<const Edge> edges) -> Result<Graph>;

auto renamed_graph(const Graph& g, std::span<const Vertex> name) -> Result<Graph>;
auto reversed_graph(const Graph& g) -> Result<Graph>;
auto undirected_graph(const Graph& g) -> Result<Graph>;
auto directed_graph(const Graph& g) -> Result<Graph>;
auto oriented_graph(const Graph& g, std::span<const Vertex> order) -> Result<Graph>;
auto simple_graph(const Graph& g, MergedWeight weight = MergedWeight::first) -> Result<Graph>;

auto graph_union(const Graph& g, const Graph& h) -> Result<Graph>;
auto graph_intersection(const Graph& g, const Graph& h) -> Result<Graph>;
auto graph_difference(const Graph& g, const Graph& h) -> Result<Graph>;
auto graph_symmetric_difference(const Graph& g, const Graph& h) -> Result<Graph>;

auto disjoint_union(std::span<const Graph> graphs) -> Result<Graph>;
auto graph_join(const Graph& g, const Graph& h) -> Result<Graph>;
auto corona_product(const Graph& g, const Graph& h) -> Result<Graph>;
auto rooted_product(const Graph& g, const Graph& h, Vertex root) -> Result<Graph>;
auto further_product(const Graph& g, const Graph& h, FurtherProduct kind) -> Result<Graph>;

auto quotient_graph(const Graph& g, std::span<const std::size_t> part, bool loops = false) -> Result<Contraction>;
auto contracted_graph(const Graph& g, std::span<const EdgeId> edges) -> Result<Contraction>;
auto subdivided_graph(const Graph& g, std::span<const std::size_t> times) -> Result<Graph>;
auto subdivided_graph(const Graph& g, std::size_t times = 1) -> Result<Graph>;

auto graph_power(const Graph& g, std::size_t k) -> Result<Graph>;
auto mycielskian(const Graph& g, std::size_t levels = 1) -> Result<Graph>;
auto total_graph(const Graph& g) -> Result<Graph>;
auto clique_graph(const Graph& g) -> Result<Graph>;
auto relation_graph(std::size_t n, const std::function<bool(Vertex, Vertex)>& related, Directedness directedness = Directedness::undirected) -> Result<Graph>;
auto intersection_graph(std::span<const std::vector<std::size_t>> sets) -> Result<Graph>;
auto switched_graph(const Graph& g, std::span<const Vertex> vertices) -> Result<Graph>;
auto locally_complemented_graph(const Graph& g, Vertex v) -> Result<Graph>;

auto adjacency_matrix(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<IntegerRows>;
auto laplacian_matrix(const Graph& g, EdgeValue value = EdgeValue::count, bool signless = false) -> Result<IntegerRows>;
auto incidence_matrix(const Graph& g) -> Result<IntegerRows>;
auto graph_from_adjacency(std::span<const std::vector<std::int64_t>> rows, Directedness directedness = Directedness::undirected) -> Result<Graph>;
```

## Limits

- A result has at most 2^20 vertices and 2^20 edges, the limits of `Graph`.
- Functions that look at all pairs take or make at most 4096 vertices: `further_product`, `relation_graph`, `switched_graph`, `locally_complemented_graph`, and the matrices. `incidence_matrix` has at most 2^24 entries.
- `clique_graph` takes at most 4096 maximal cliques.
- The set operations, `graph_power`, `mycielskian`, `further_product`, `clique_graph`, `switched_graph` and `locally_complemented_graph` read their arguments as simple graphs: loops and parallel edges do not count.
- `mycielskian` raises the chromatic number by 1 for one layer. With more layers it may stay.
- The function given to `relation_graph` must not throw.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A vertex or an edge that does not exist or is named twice, or one directed and one undirected argument. |
| `domain_error` | `renamed_graph`, `oriented_graph`: the list is not every vertex once. `oriented_graph`: also a loop or a directed graph. |
| `domain_error` | `quotient_graph`, `subdivided_graph`: a list of the wrong length. |
| `domain_error` | `graph_power`: k = 0. `mycielskian`: no layers. |
| `domain_error` | `mycielskian`, `clique_graph`, `switched_graph`, `locally_complemented_graph`, `total_graph`: a directed graph. `total_graph`: also loops or parallel edges. |
| `domain_error` | `relation_graph`: no function. |
| `domain_error` | `graph_from_adjacency`: the matrix is not square, or not symmetric for an undirected graph. |
| `overflow` | `simple_graph` with `MergedWeight::sum`, `adjacency_matrix`, `laplacian_matrix`: a sum does not fit in 64 bits. |
| `not_implemented` | The result would exceed the limits above. |
| `not_converged` | `clique_graph`: more than 4096 maximal cliques. |

## Example

The line is from the test `derived` in `tests/graph_operations_tests.cpp`. It checks that the complement of the line graph of K5 is the Petersen graph.

```cpp
import nimblecas.graph;
import nimblecas.graph_algorithms;

t.expect(alike(line_graph(k5).and_then(complement_graph).value(), petersen_graph().value()), "Petersen");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [graph_realization.md](graph_realization.md)
- [Documentation hub](../Index.md)
