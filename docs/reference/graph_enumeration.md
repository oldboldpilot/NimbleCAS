# nimblecas.graph_enumeration

Routes, cycles, spanning trees, and counts. The functions are in `nimblecas::graph_enumeration`. Lists can be exponentially long. Each function takes a limit and says whether there is more. The k shortest routes are in `k_shortest_routes` of `nimblecas.graph_algorithms`, the number of spanning trees in `spanning_tree_count` of `nimblecas.graph`. Loops and parallel edges count, each edge by itself.

### Lists with a limit

| Name | Purpose |
| :--- | :--- |
| `Listing<T>` | Items of type T and whether there are no more (all). |
| `simple_routes` | Routes between two vertices that visit no vertex twice, in lexicographic order of their edges. From a vertex to itself there is the one without edges. The time between two is at most quadratic in the size of the graph. |
| `simple_cycles` | Cycles that visit no vertex twice, each once: from their smallest vertex, and in an undirected graph in the direction in which the first edge has a smaller number than the last one. By this vertex, then in lexicographic order of the edges. A loop is a cycle, and so are two parallel edges. |
| `ranked_spanning_forests` | Spanning forests with a tree for each component, the lightest first; equal weights in lexicographic order of the ascending edges: with limit 2, the best and the second best. |

### Minimum cycle basis

| Name | Purpose |
| :--- | :--- |
| `WeightedCycle` | A cycle (vertices and edges) with a total weight. |
| `minimum_cycle_basis` | The \|E\| - n + components cycles of the least total weight, such that every cycle is a sum of some of them modulo 2 (de Pina), by ascending weight. |

### Counts

| Name | Purpose |
| :--- | :--- |
| `arborescence_count` | How many trees lead from the root to every vertex, by one route each (Tutte). |
| `euler_circuit_count` | How many closed walks use every edge once, not counting where they begin (de Bruijn, van Aardenne-Ehrenfest, Smith and Tutte). 0 if there are none; 1 for a graph without edges. |

## Signatures

The declarations from `src/graph_enumeration/graph_enumeration.cppm`, in the namespace `nimblecas::graph_enumeration`. The types are in the tables above.

```cpp
import nimblecas.graph;
import nimblecas.bigint;

inline constexpr std::size_t kDefaultListed = 100'000;

template <class T>
struct Listing {
    std::vector<T> items;
    bool all{true};
};

auto simple_routes(const Graph& g, Vertex from, Vertex to, std::size_t limit = kDefaultListed) -> Result<Listing<GraphPath>>;
auto simple_cycles(const Graph& g, std::size_t limit = kDefaultListed) -> Result<Listing<GraphPath>>;
auto ranked_spanning_forests(const Graph& g, std::size_t limit) -> Result<Listing<SpanningForest>>;

struct WeightedCycle {
    GraphPath cycle;
    std::int64_t weight{};
};

auto minimum_cycle_basis(const Graph& g) -> Result<std::vector<WeightedCycle>>;

auto arborescence_count(const Graph& g, Vertex root) -> Result<BigInt>;
auto euler_circuit_count(const Graph& g) -> Result<BigInt>;
```

## Limits

- Lists can be exponentially long. Each function that gives one takes a limit; `all` says whether there are no more.
- `ranked_spanning_forests` takes at most 4096 edges, `minimum_cycle_basis` at most 256 vertices and 1024 edges, `arborescence_count` and `euler_circuit_count` at most 128 vertices.
- `euler_circuit_count` is for directed graphs: for an undirected graph no such formula is known.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A vertex that does not exist. |
| `domain_error` | `ranked_spanning_forests`, `minimum_cycle_basis`: a directed graph. `arborescence_count`, `euler_circuit_count`: an undirected one. |
| `domain_error` | `minimum_cycle_basis`: a negative weight. |
| `overflow` | `ranked_spanning_forests`, `minimum_cycle_basis`: the magnitudes of all weights together exceed `kMaxTotalWeight` of `nimblecas.graph_algorithms`. |
| `not_implemented` | More than the limits above. |

## Example

The lines are from the test `counts` in `tests/graph_enumeration_tests.cpp`. They check that the de Bruijn graph with words of length k over two letters has 2^(2^k - k - 1) Euler circuits.

```cpp
import nimblecas.named_graphs;

const auto number = [](std::int64_t v) { return BigInt::from_i64(v); };

for (const auto& [k, power] : {std::pair{1, 0}, {2, 1}, {3, 4}, {4, 11}}) {
    t.expect(named_graphs::de_bruijn_graph(2, static_cast<std::size_t>(k)).and_then(euler_circuit_count) == number(std::int64_t{1} << power), std::format("words of length {}", k));
}
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
