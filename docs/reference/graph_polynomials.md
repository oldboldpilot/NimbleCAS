# nimblecas.graph_polynomials

Exact Tutte, chromatic, flow, reliability, matching and independence polynomials. The edges are taken one after
the other, and only what happens at the vertices with edges still to come is kept: the number of these vertices,
the width, decides about the work, not the size of the graph. The functions are in
`nimblecas::graph_polynomials`. Graphs are undirected; a directed graph is a `domain_error`.

### Types

| Name | Purpose |
| :--- | :--- |
| `Coefficients` | Coefficients of a polynomial in one variable |
| `PlaneCoefficients` | Coefficients of a polynomial in two variables, stored as [i][j] for x^i y^j |

### Constants

| Name | Purpose |
| :--- | :--- |
| `kDefaultStates` | Default state budget (1,000,000) |

### Component and Tutte polynomials

| Name | Purpose |
| :--- | :--- |
| `component_polynomial` | Entry `[i][j]` is the number of sets of j edges that leave i components: the coefficient of q^i v^j in the partition function of the Potts model |
| `tutte_polynomial` | The Tutte polynomial T(x, y), in the form of `matroids::tutte_polynomial`. T(1, 1) is the number of spanning forests with the fewest components, T(2, 1) that of all forests, T(1, 2) that of the sets of edges that keep the components, T(2, 0) that of the orientations without a cycle, T(0, 2) that of those in which every edge is in one |
| `value_at` | The value of a polynomial in one or two variables |

### Chromatic and flow polynomials

| Name | Purpose |
| :--- | :--- |
| `chromatic_polynomial` | P(q) is the number of colourings of the vertices with q colours such that the ends of each edge differ |
| `flow_polynomial` | F(q) is the number of flows without 0 and with values in a group of q elements, whatever the directions and the group |

### Reliability polynomial

| Name | Purpose |
| :--- | :--- |
| `reliability_polynomial` | The probability that all vertices are connected if each edge is there with probability p |

### Matching and independence polynomials

| Name | Purpose |
| :--- | :--- |
| `matching_counts` | How many sets of k edges without a common vertex there are, for k = 0 to n / 2 |
| `matching_polynomial` | The sum of (-1)^k m_k x^(n - 2k) for these numbers m_k; for a forest it is the characteristic polynomial |
| `independence_polynomial` | How many sets of k vertices without an edge between them there are, for k = 0 to n |

### Evaluation

| Name | Purpose |
| :--- | :--- |
| `value_at` | The value of a polynomial in one or two variables at given arguments |

## Signatures

The declarations from `src/graph_polynomials/graph_polynomials.cppm`, in the namespace `nimblecas::graph_polynomials`.

```cpp declaration
auto component_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<PlaneCoefficients>;
auto tutte_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<PlaneCoefficients>;
auto value_at(const PlaneCoefficients& p, const BigInt& x, const BigInt& y) -> BigInt;
auto value_at(const Coefficients& p, const BigInt& x) -> BigInt;
auto chromatic_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
auto flow_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
auto reliability_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
auto matching_counts(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
auto matching_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
auto independence_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
```

## Limits

- Undirected graphs only; loops and parallel edges count, weights do not.
- At most 4096 vertices or edges.
- Coefficients are listed from the constant term on.
- Chromatic polynomial returns n + 1 coefficients, all 0 for a graph with a loop.
- Flow polynomial returns E - n + components + 1 coefficients for E edges, all 0 for a graph with a bridge.
- Reliability polynomial returns E + 1 coefficients. 1 for a single vertex.
- Matching counts: for k = 0 to n / 2; loops are in none.
- Independence polynomial: for k = 0 to n; a vertex with a loop is in none.
- A graph with a large width needs many states: `not_converged` if more than `state_budget` are met.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Directed graph (any function). |
| `domain_error` | No vertices, for `reliability_polynomial`. |
| `not_converged` | More than `state_budget` states reached (any polynomial function). |
| `not_implemented` | Above 4096 vertices or edges (any polynomial function). |

## Example

The line below is from `tutte` in `tests/graph_polynomials_tests.cpp`. It checks that the Tutte polynomial of the complete graph K4 has the expected coefficients.

```cpp
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

const Graph k4 = built(complete_graph(4));

    t.expect(gp::tutte_polynomial(k4) == gp::PlaneCoefficients{list({0, 2, 3, 1}), list({2, 4, 0, 0}), list({3, 0, 0, 0}), list({1, 0, 0, 0})}, "K4");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [matroids.md](matroids.md)
- [Documentation hub](../Index.md)
