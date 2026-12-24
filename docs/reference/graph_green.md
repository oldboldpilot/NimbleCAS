# nimblecas.graph_green

Green functions of graphs, exactly: the pseudo-inverse of the Laplacian, resolvents, Dirichlet problems, harmonic measure and networks. The functions are in `nimblecas::green`.

## Convention

L is the Laplacian of nimblecas.graph_operations, degrees minus adjacency, (L u)(x) = the sum over the edges x y of u(x) - u(y), each times its weight if weights are asked for. Like -Delta it has no negative eigenvalue, and L G = delta. An edge is a resistor with the conductance 1 or its weight; u is a potential and L u the current that enters from outside. Books on random walks divide by the degree: their Green function is G(x, y) times the degree of y. Loops do not count.

### Pseudo-inverse and resolvents

| Name | Purpose |
| :--- | :--- |
| `laplacian_pseudo_inverse` | The matrix P with L P L = L, P L P = P, symmetric, whose rows have the sum 0 on each component. The resistance between x and y is P(x, x) + P(y, y) - 2 P(x, y). |
| `graph_resolvent` | (L + shift)^-1. |

### Dirichlet problems

| Name | Purpose |
| :--- | :--- |
| `DirichletGreen` | Structure with the Green function, harmonic measure and response matrix for a subset of vertices held at specified values. |
| `DirichletGreen::interior` | Vertices where L G = delta, in increasing order. |
| `DirichletGreen::boundary` | Vertices with value 0, or a given one, in increasing order. |
| `DirichletGreen::green` | [interior][interior]: L G = delta inside and G = 0 on the boundary. A random walk from x that ends at the boundary is degree(y) G(x, y) times at y in the mean. |
| `DirichletGreen::measure` | [interior][boundary]: the harmonic function that is 1 at one vertex of the boundary and 0 at the others, the probability that a random walk from an interior vertex ends at that boundary vertex. |
| `DirichletGreen::response` | [boundary][boundary]: the current that enters for the potential 1 at one vertex and 0 at the others, the map from Dirichlet to Neumann. Rows have the sum 0. |
| `graph_dirichlet_green` | Compute the Green function, harmonic measure and response for given boundary vertices. |

### Solutions

| Name | Purpose |
| :--- | :--- |
| `solve_graph_dirichlet` | u with L u = load at the interior vertices and specified values on the boundary. |
| `solve_graph_poisson` | u with L u = load everywhere and the sum 0 on each component. |

## Signatures

The declarations from `src/graph_green/graph_green.cppm`, in the namespace `nimblecas::green`.

```cpp
auto laplacian_pseudo_inverse(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<ExactRows>;

auto graph_resolvent(const Graph& g, const BigRational& shift, EdgeValue value = EdgeValue::count) -> Result<ExactRows>;

struct DirichletGreen {
    std::vector<Vertex> interior;
    std::vector<Vertex> boundary;
    ExactRows green;
    ExactRows measure;
    ExactRows response;
};
auto graph_dirichlet_green(const Graph& g, std::vector<Vertex> boundary, EdgeValue value = EdgeValue::count) -> Result<DirichletGreen>;

auto solve_graph_dirichlet(const Graph& g, const std::vector<std::pair<Vertex, BigRational>>& boundary, const std::vector<BigRational>& load, EdgeValue value = EdgeValue::count)
    -> Result<std::vector<BigRational>>;
auto solve_graph_poisson(const Graph& g, const std::vector<BigRational>& load, EdgeValue value = EdgeValue::count) -> Result<std::vector<BigRational>>;
```

## Limits

- An undirected graph with at least one vertex and, where weights are asked for, positive weights.
- not_implemented above 128 vertices.
- Loops do not count.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A directed graph, no vertices, a vertex that does not exist, sizes that do not agree, a weight that is not positive. For `graph_resolvent`: -shift is an eigenvalue, as 0 always is. For `graph_dirichlet_green`: an empty boundary, a vertex named twice, or a component without a vertex of the boundary. For `solve_graph_poisson`: the load of a component does not add up to 0. |
| `not_implemented` | More than 128 vertices. |

## Example

The check "a path" of the test `pseudo-inverses` in `tests/graph_green_tests.cpp`:

```cpp
t.expect(path_graph(3).and_then([](const Graph& g) { return laplacian_pseudo_inverse(g); }) == rows({{5, -1, -4}, {-1, 2, -1}, {-4, -1, 5}}, 9), "a path");
```

## See also

- [graph_operations.md](graph_operations.md)
- [graph_spectra.md](graph_spectra.md)
- [walk_potentials.md](walk_potentials.md)
- [Documentation hub](../Index.md)
