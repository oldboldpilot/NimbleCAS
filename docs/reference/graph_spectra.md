# nimblecas.graph_spectra

Eigenvalues, characteristic polynomials, resistances, and regularity of graphs. The functions are in
`nimblecas::graph_spectra`. Loops and parallel edges count, weights if they are asked for. Numbers of
type double come from Jacobi rotations and are good to about 1e-12 times the largest eigenvalue;
what is decided from them says how. The rest is exact.

### Spectra and characteristic polynomials

| Name | Purpose |
| :--- | :--- |
| `GraphMatrix` | The matrix: adjacency, Laplacian, signless Laplacian, or normalized Laplacian. |
| `GraphSpectrum` | Eigenvalues in descending order and orthogonal unit eigenvectors. |
| `graph_spectrum` | Eigenvalues and eigenvectors of a graph matrix. |
| `graph_characteristic_polynomial` | Coefficients of det(x - M), from the constant term on. |
| `are_cospectral` | Whether two graphs have equal characteristic polynomials for a matrix. |

### Fiedler cuts

| Name | Purpose |
| :--- | :--- |
| `FiedlerCut` | The second smallest eigenvalue of the Laplacian, its eigenvector, and vertices where it is negative. |
| `fiedler_cut` | A cut that is often good, from the Fiedler vector of the Laplacian. |

### Spectral numbers and bounds

| Name | Purpose |
| :--- | :--- |
| `SpectralNumbers` | Radius (greatest absolute eigenvalue), energy (sum of absolute eigenvalues), and Estrada index. |
| `spectral_numbers` | These numbers from the adjacency matrix eigenvalues. |
| `SpectralBounds` | A lower bound on chromatic number and an upper bound on independence number. |
| `spectral_bounds` | Hoffman's bounds: fewest colours needed and most independent vertices. |

### Electric networks

| Name | Purpose |
| :--- | :--- |
| `Resistances` | Effective resistance between each pair of vertices. |
| `effective_resistances` | The resistance between each two vertices, treating edges as resistors. |
| `kirchhoff_index` | Sum of effective resistances over all pairs of vertices. |

### Regularity

| Name | Purpose |
| :--- | :--- |
| `StrongRegularity` | Degree, common neighbours of joined vertices, and common neighbours of non-joined vertices. |
| `strong_regularity` | Whether the graph is strongly regular, and the parameters if it is. |
| `IntersectionArray` | Intersection numbers: neighbours onward in distance and back. |
| `intersection_array` | Whether the graph is distance-regular, and the parameters if it is. |

## Signatures

The declarations from `src/graph_spectra/graph_spectra.cppm`, in the namespace `nimblecas::graph_spectra`. The types are in the tables above.

```cpp declaration
enum class GraphMatrix : std::uint8_t { adjacency, laplacian, signless_laplacian, normalized_laplacian };

struct GraphSpectrum {
    std::vector<double> values;
    std::vector<std::vector<double>> vectors;
};

auto graph_spectrum(const Graph& g, GraphMatrix matrix = GraphMatrix::adjacency, EdgeValue value = EdgeValue::count) -> Result<GraphSpectrum>;
auto graph_characteristic_polynomial(const Graph& g, GraphMatrix matrix = GraphMatrix::adjacency, EdgeValue value = EdgeValue::count) -> Result<std::vector<BigInt>>;
auto are_cospectral(const Graph& g, const Graph& h, GraphMatrix matrix = GraphMatrix::adjacency) -> Result<bool>;

struct FiedlerCut {
    double connectivity{};
    std::vector<double> vector;
    std::vector<std::uint8_t> side;
};
auto fiedler_cut(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<FiedlerCut>;

struct SpectralNumbers {
    double radius{};
    double energy{};
    double estrada{};
};
auto spectral_numbers(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<SpectralNumbers>;

struct SpectralBounds {
    std::size_t fewest_colours{};
    std::optional<std::size_t> most_independent;
};
auto spectral_bounds(const Graph& g) -> Result<SpectralBounds>;

using Resistances = std::vector<std::vector<std::optional<BigRational>>>;
auto effective_resistances(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<Resistances>;
auto kirchhoff_index(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<BigRational>;

struct StrongRegularity {
    std::size_t degree{};
    std::size_t joined{};
    std::size_t apart{};
};
auto strong_regularity(const Graph& g) -> Result<std::optional<StrongRegularity>>;

struct IntersectionArray {
    std::vector<std::size_t> onward;
    std::vector<std::size_t> back;
};
auto intersection_array(const Graph& g) -> Result<std::optional<IntersectionArray>>;
```

## Limits

- At most 512 vertices for results of type `double` (`graph_spectrum`, `fiedler_cut`, `spectral_numbers`, `spectral_bounds`).
- At most 64 vertices for exact results (`graph_characteristic_polynomial`, `are_cospectral`, `effective_resistances`, `kirchhoff_index`), and 2048 for `strong_regularity` and `intersection_array`.
- Results of type `double` are good to about 1e-12 times the largest eigenvalue. `spectral_bounds` rounds them to whole numbers and allows for an error of 1e-9.
- `fiedler_cut` gives a cut that is often good, not the best one.
- Equal spectra do not mean isomorphic graphs.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The graph is directed. `graph_characteristic_polynomial` and `are_cospectral` take directed graphs too, with the adjacency matrix or the Laplacian. |
| `domain_error` | `graph_characteristic_polynomial`, `are_cospectral`: the normalized Laplacian. `graph_spectrum`: the normalized Laplacian for a degree below 0. |
| `domain_error` | `fiedler_cut`: fewer than two vertices, or a negative weight if weights count. |
| `domain_error` | `spectral_bounds`: no edges, or loops or parallel edges. `strong_regularity`, `intersection_array`: loops or parallel edges. |
| `domain_error` | `effective_resistances`: a weight that is not positive, if weights count. `kirchhoff_index`: also a graph that is not connected. |
| `overflow` | `spectral_numbers`: e to the power of an eigenvalue does not fit a `double`. All: a sum of weights does not fit in 64 bits. |
| `not_implemented` | More vertices than the limits above. |

## Example

The lines are from the test `spectra` in `tests/graph_spectra_tests.cpp`. They check the eigenvalues of Petersen's graph for three matrices:

```cpp
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto has_values(const Result<GraphSpectrum>& s, const std::vector<double>& expected) -> bool {
    return s.transform([&](const GraphSpectrum& found) { return std::ranges::equal(found.values, expected, [](double a, double b) { return std::abs(a - b) < 1e-12; }); }).value_or(false);
}

    const Graph petersen = built(petersen_graph());
    t.expect(has_values(graph_spectrum(petersen), {3, 1, 1, 1, 1, 1, -2, -2, -2, -2}), "Petersen");
    t.expect(has_values(graph_spectrum(petersen, GraphMatrix::laplacian), {5, 5, 5, 5, 2, 2, 2, 2, 2, 0}) && has_values(graph_spectrum(petersen, GraphMatrix::signless_laplacian), {6, 4, 4, 4, 4, 4, 1, 1, 1, 1}), "its Laplacians");
```

## See also

- [graph.md](graph.md)
- [graph_operations.md](graph_operations.md)
- [graph_algorithms.md](graph_algorithms.md)
- [bigeigen.md](bigeigen.md)
- [roots.md](roots.md)
- [Documentation hub](../Index.md)
