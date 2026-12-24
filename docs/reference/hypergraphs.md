# nimblecas.hypergraphs

Edges with any number of vertices. The functions are in `nimblecas::hypergraphs`. A hypergraph is a list of sets of vertices; the empty set may be an edge, and a set may be there more than once.

### Construction

| Name | Purpose |
| :--- | :--- |
| `Hypergraph` | A list of sets of vertices, with static methods `make` and `of_graph`. |
| `make` | A hypergraph from a vertex count and edges. The vertices of each edge are sorted. |
| `of_graph` | A hypergraph where each edge of a graph is a set of two vertices, a loop of one. |
| `complete_hypergraph` | All k-subsets of n vertices, in lexicographic order. |

### Views

| Name | Purpose |
| :--- | :--- |
| `hypergraph_degrees` | Edges at each vertex. |
| `uniform_size` | The size of every edge if they all have one, nullopt otherwise or without edges. |
| `is_linear` | No two edges have two common vertices. |
| `dual_hypergraph` | The vertices are the edges, and an edge has all those that contain one vertex. |
| `incidence_graph` | The bipartite graph of the vertices and, after them, the edges. |
| `section_graph` | Two vertices are joined if they are in an edge together. |
| `edge_intersection_graph` | The edges, joined if they have a common vertex; the weight is the number of these. |
| `trace_on` | What the edges have in the set, whose vertices become 0, 1, ... in the order given; empty ones are left out. |
| `minimal_edges` | The edges that contain no other edge, each set once, in lexicographic order. |
| `hypergraph_components` | Connected by common edges; numbered by the smallest vertex. |

### Transversals, packings and colours

| Name | Purpose |
| :--- | :--- |
| `minimal_transversals` | All sets of vertices that meet every edge and have no smaller such set inside, in lexicographic order; they are the edges of the result. None if the empty set is an edge, and only the empty set if there are no edges. |
| `minimum_transversal` | The fewest vertices that meet every edge. |
| `maximum_packing` | The most edges of which no two have a common vertex. In the result `vertices` are places of edges. |
| `hypergraph_colouring` | Colours 0, ..., k-1 such that every edge has two vertices with different ones; nullopt if there are none. With k = 2 it is the question for Property B. |

### Cycles

| Name | Purpose |
| :--- | :--- |
| `Acyclicity` | Each kind implies the next one (Fagin). `berge`: the incidence graph has no cycle. `gamma`: nothing is left when vertices of at most one edge, edges with at most one vertex, and all but one of equal edges or of vertices with the same edges are removed again and again. `beta`: every part of the edges is alpha-acyclic. `alpha`: there is a `join_tree`, links between edges without a cycle such that for each vertex the edges that have it are connected by links among them. |
| `acyclicity` | Each kind of acyclicity, with a join tree if alpha. |

### Symmetry

| Name | Purpose |
| :--- | :--- |
| `canonical_hypergraph` | Other names for the vertices and the edges in lexicographic order: two hypergraphs are isomorphic exactly if these are equal. |
| `hypergraph_symmetry_order` | The number of permutations of the vertices that keep the edges and how often each is there. |

## Signatures

The declarations from `src/hypergraphs/hypergraphs.cppm`, in the namespace `nimblecas::hypergraphs`. The types are in the tables above.

```cpp declaration
static auto Hypergraph::make(std::size_t vertex_count, std::vector<VertexList> edges) -> Result<Hypergraph>;
static auto Hypergraph::of_graph(const Graph& g) -> Result<Hypergraph>;
auto Hypergraph::vertex_count() const noexcept -> std::size_t;
auto Hypergraph::edge_count() const noexcept -> std::size_t;
auto Hypergraph::edges() const noexcept -> std::span<const VertexList>;
auto Hypergraph::to_string() const -> std::string;

auto complete_hypergraph(std::size_t n, std::size_t k) -> Result<Hypergraph>;

auto hypergraph_degrees(const Hypergraph& h) -> std::vector<std::size_t>;
auto uniform_size(const Hypergraph& h) -> std::optional<std::size_t>;
auto is_linear(const Hypergraph& h) -> bool;
auto dual_hypergraph(const Hypergraph& h) -> Result<Hypergraph>;
auto incidence_graph(const Hypergraph& h) -> Result<Graph>;
auto section_graph(const Hypergraph& h) -> Result<Graph>;
auto edge_intersection_graph(const Hypergraph& h) -> Result<Graph>;
auto trace_on(const Hypergraph& h, std::span<const Vertex> set) -> Result<Hypergraph>;
auto minimal_edges(const Hypergraph& h) -> Result<Hypergraph>;
auto hypergraph_components(const Hypergraph& h) -> Result<Components>;

auto minimal_transversals(const Hypergraph& h) -> Result<Hypergraph>;
auto minimum_transversal(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<VertexSubset>;
auto maximum_packing(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<VertexSubset>;
auto hypergraph_colouring(const Hypergraph& h, std::size_t k, std::uint64_t node_budget = kDefaultNodeBudget)
    -> Result<std::optional<std::vector<std::size_t>>>;

struct Acyclicity {
    bool berge{};
    bool gamma{};
    bool beta{};
    bool alpha{};
    std::vector<std::pair<std::size_t, std::size_t>> join_tree;
};
auto acyclicity(const Hypergraph& h) -> Result<Acyclicity>;

auto canonical_hypergraph(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<Hypergraph>;
auto hypergraph_symmetry_order(const Hypergraph& h, std::uint64_t node_budget = kDefaultNodeBudget) -> Result<BigInt>;
```

## Limits

- A hypergraph has at most 2^16 vertices, and its edges and their sizes add up to at most 2^19.
- `minimal_transversals` and `minimal_edges` take at most 1000 vertices and give at most 2^17 sets.
- `maximum_packing` takes at most 1024 edges, `hypergraph_colouring` at most 1024 vertices, `acyclicity` at most 512 vertices and 512 edges.
- `minimum_transversal` and `maximum_packing` give a proved bound; it is equal to the size found unless the budget was spent.
- For copies of one hypergraph in another, give the incidence graphs to `nimblecas.subgraphs`, with one colour for the vertices and one for the edges.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `make`, `trace_on`: a vertex that does not exist or is there twice. |
| `domain_error` | `complete_hypergraph`: k > n. `minimum_transversal`: the empty set is an edge. |
| `not_implemented` | More than the limits above, but for the next row. |
| `overflow` | `minimal_transversals`, `minimal_edges`: more than 1000 vertices or 2^17 sets, or diagrams that are too large. |
| `not_converged` | The budget was spent before there was an answer. `canonical_hypergraph`, `hypergraph_symmetry_order`: the errors of `graph_symmetry::canonical_form` for the incidence graph. |

## Example

The lines are from the test `views` in `tests/hypergraphs_tests.cpp`. It checks the string representation of a hypergraph.

```cpp
auto built(const Result<Hypergraph>& h) -> Hypergraph { return h.value_or(Hypergraph{}); }

using Lists = std::vector<VertexList>;

auto hyper(std::size_t n, Lists edges) -> Hypergraph { return built(Hypergraph::make(n, std::move(edges))); }

const Hypergraph h = hyper(5, {{2, 0}, {1, 2, 3}, {}, {0, 2}});
t.expect(h.to_string() == "n=5 {{0, 2}, {1, 2, 3}, {}, {0, 2}}" && Hypergraph{}.to_string() == "n=0 {}", "as text");
```

## See also

- [boolean_functions.md](boolean_functions.md)
- [backtracking.md](backtracking.md)
- [graph_symmetry.md](graph_symmetry.md)
- [subgraphs.md](subgraphs.md)
- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
