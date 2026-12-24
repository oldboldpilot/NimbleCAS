# nimblecas.graph_symmetry

Canonical forms, isomorphisms, automorphism groups, and transitivity. The functions are in `nimblecas::graph_symmetry`. Every kind of graph is accepted: undirected or directed, with loops and parallel edges. Vertices can have colours and edges weights that must be kept. The method is that of McKay: colours are refined until vertices of one colour have the same numbers of neighbours of every colour, then a vertex gets a colour of its own and the search continues. Automorphisms found on the way cut the search. Every automorphism is checked on the edges before it is used. Exact, but there are graphs on which the search is long.

### Canonical forms

| Name | Purpose |
| :--- | :--- |
| `CanonicalForm` | A renamed graph with colours, and the mapping of vertices. |
| `SymmetryOptions` | `weights`: whether they must be kept; `colours`: one for each vertex, or none; `node_budget`: of the search. |
| `canonical_form` | A canonical form of a graph, to tell isomorphism. |

### Isomorphism

| Name | Purpose |
| :--- | :--- |
| `isomorphism` | The image in another graph of each vertex of the given one, or nothing if they are not isomorphic. |

### Automorphisms

| Name | Purpose |
| :--- | :--- |
| `Symmetries` | Generators of the automorphism group, its order, and the orbit of each vertex. |
| `automorphisms` | All permutations of the vertices that keep edges and their weights. Permutations of parallel edges alone are not counted. |
| `automorphism_group` | The automorphism group as a group object. |
| `edge_orbits` | For each edge the least edge that it can be taken to. |

### Transitivity

| Name | Purpose |
| :--- | :--- |
| `Transitivity` | Whether the group acts transitively on vertices, edges, arcs, or distance pairs. |
| `transitivity` | Whether the automorphism group acts transitively on vertices, edges, arcs, or distance pairs. |

### Cayley graphs

| Name | Purpose |
| :--- | :--- |
| `cayley_graph` | The graph whose vertices are the elements of a group and whose edges are the steps. |

## Signatures

The declarations from `src/graph_symmetry/graph_symmetry.cppm`, in the namespace `nimblecas::graph_symmetry`. The types are in the tables above.

```cpp declaration
struct SymmetryOptions {
    bool weights{false};
    std::vector<std::size_t> colours;
    std::uint64_t node_budget{kDefaultNodeBudget};
};

struct CanonicalForm {
    Graph graph;
    std::vector<std::size_t> colours;
    std::vector<Vertex> name;

    [[nodiscard]] auto operator==(const CanonicalForm&) const -> bool = default;
};
[[nodiscard]] auto canonical_form(const Graph& g, const SymmetryOptions& options = {}) -> Result<CanonicalForm>;

[[nodiscard]] auto isomorphism(const Graph& g, const Graph& h, const SymmetryOptions& options = {},
                               std::span<const std::size_t> colours_of_h = {}) -> Result<std::optional<std::vector<Vertex>>>;

struct Symmetries {
    std::vector<std::vector<Vertex>> generators;
    BigInt order;
    std::vector<Vertex> orbit;

    [[nodiscard]] auto operator==(const Symmetries&) const -> bool = default;
};
[[nodiscard]] auto automorphisms(const Graph& g, const SymmetryOptions& options = {}) -> Result<Symmetries>;
[[nodiscard]] auto automorphism_group(const Graph& g, const SymmetryOptions& options = {}) -> Result<permgroup::Group>;

[[nodiscard]] auto edge_orbits(const Graph& g, const SymmetryOptions& options = {}) -> Result<std::vector<EdgeId>>;

struct Transitivity {
    bool vertices{};
    bool edges{};
    bool arcs{};
    bool distances{};

    [[nodiscard]] auto operator==(const Transitivity&) const -> bool = default;
};
[[nodiscard]] auto transitivity(const Graph& g, const SymmetryOptions& options = {}) -> Result<Transitivity>;

[[nodiscard]] auto cayley_graph(const permgroup::Group& group, std::span<const permgroup::Permutation> steps) -> Result<Graph>;
```

## Limits

- Above 4096 vertices: not_implemented.
- For `automorphism_group`, overflow above permgroup::kMaxGroupPoints vertices.
- For `transitivity`, not_implemented also above 512 vertices.
- `SymmetryOptions.node_budget` limits the nodes of the search. The search ends when nodes times vertices and edges exceed 2^36.
- Two graphs are isomorphic, with the colours and the weights if they count, exactly if their `graph` and `colours` fields are equal.
- `CanonicalForm.graph` has edges ascending and weights all 1 when weights are not kept.
- `Symmetries.generators` are the images of each vertex under group generators; `orbit` is the least vertex each one can be taken to.
- `edge_orbits` returns the least edge each edge can be taken to, in either direction if the graph is undirected.
- `Transitivity.arcs` is true if every edge with a direction can be taken to every other, and turned around if the graph is undirected.
- `Transitivity.distances` is true if any two vertices can be taken to any two others at the same distance.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `canonical_form`, `isomorphism`, `automorphisms`, `transitivity`: a number of colours other than that of the vertices. |
| `domain_error` | `isomorphism`: one graph is directed and one is undirected, or only one has colours. |
| `domain_error` | `cayley_graph`: a step is not in the group, is the identity, or comes twice. |
| `not_converged` | `canonical_form`, `isomorphism`, `automorphisms`, `edge_orbits`, `transitivity`: the node budget is spent. |
| `not_implemented` | `canonical_form`, `isomorphism`, `automorphisms`, `edge_orbits`, `transitivity`: above 4096 vertices. |
| `not_implemented` | `transitivity`: above 512 vertices. |
| `overflow` | `automorphism_group`: above permgroup::kMaxGroupPoints vertices. |

## Example

The line below is from `groups` in `tests/graph_symmetry_tests.cpp`. It checks that the Petersen graph, a hypercube of degree 6, and the Kneser graph K(7, 3) have automorphism group orders 120, 46080, and 5040 respectively.

```cpp
import nimblecas.graph;
import nimblecas.graph_algorithms;

t.expect(order(petersen_graph().value()) == "120" && order(hypercube_graph(6).value()) == "46080" && order(kneser_graph(7, 3).value()) == "5040", "Petersen, a cube, Kneser");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [permutation_group.md](permutation_group.md)
- [Documentation hub](../Index.md)
