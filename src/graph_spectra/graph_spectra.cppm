// NimbleCAS spectra of graphs: eigenvalues, exact characteristic polynomials, resistances, regularity.
// @author Olumuyiwa Oluwasanmi
//
// The matrices are those of nimblecas.graph_operations. Loops and parallel edges count, weights if they are
// asked for. Numbers of type double come from Jacobi rotations and are good to about 1e-12 times the largest
// eigenvalue; what is decided from them says how. The rest is exact.
//
// Errors: domain_error for a directed graph, unless a function says more, or no vertices where a value needs
// some; not_implemented above 512 vertices (double) or 64 (exact).

export module nimblecas.graph_spectra;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_operations;

export namespace nimblecas::graph_spectra {

using graph_operations::EdgeValue;

//   adjacency: a loop counts once. laplacian: degrees minus adjacency; signless_laplacian: plus it; both without loops.
//   normalized_laplacian: 1 on the diagonal and -a_uv / sqrt(d_u d_v), 0 in the row of a vertex without
//     edges; domain_error for a degree below 0.
enum class GraphMatrix : std::uint8_t { adjacency, laplacian, signless_laplacian, normalized_laplacian };

struct GraphSpectrum {
    std::vector<double> values;                // descending
    std::vector<std::vector<double>> vectors;  // [i] is a unit vector for values[i]; they are orthogonal
};
[[nodiscard]] auto graph_spectrum(const Graph& g, GraphMatrix matrix = GraphMatrix::adjacency, EdgeValue value = EdgeValue::count) -> Result<GraphSpectrum>;

// det(x - M), from the constant term on, for all but the normalized Laplacian (domain_error). Also for the
// adjacency matrix and the Laplacian of a directed graph.
[[nodiscard]] auto graph_characteristic_polynomial(const Graph& g, GraphMatrix matrix = GraphMatrix::adjacency, EdgeValue value = EdgeValue::count)
    -> Result<std::vector<BigInt>>;
// Whether these polynomials are equal.
[[nodiscard]] auto are_cospectral(const Graph& g, const Graph& h, GraphMatrix matrix = GraphMatrix::adjacency) -> Result<bool>;

// The second smallest eigenvalue of the Laplacian, a vector for it, and the vertices where it is negative: a
// cut that is often good, not the best one. 0 if the graph is not connected. At least two vertices, no
// negative weights (domain_error).
struct FiedlerCut {
    double connectivity{};
    std::vector<double> vector;
    std::vector<std::uint8_t> side;
};
[[nodiscard]] auto fiedler_cut(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<FiedlerCut>;

// Numbers from the eigenvalues l of the adjacency matrix.
struct SpectralNumbers {
    double radius{};    // the greatest |l|
    double energy{};    // the sum of |l|
    double estrada{};   // the sum of e^l
};
// overflow if e^l does not fit a double.
[[nodiscard]] auto spectral_numbers(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<SpectralNumbers>;

// For a simple graph with an edge (domain_error): a colouring needs at least 1 - l_1 / l_n colours, rounded up (Hoffman), and
// if the graph is regular, an independent set has at most n (-l_n) / (l_1 - l_n) vertices, rounded down (the ratio
// bound). The rounding allows for an error of 1e-9.
struct SpectralBounds {
    std::size_t fewest_colours{};
    std::optional<std::size_t> most_independent;  // nullopt if the graph is not regular

    [[nodiscard]] auto operator==(const SpectralBounds&) const -> bool = default;
};
[[nodiscard]] auto spectral_bounds(const Graph& g) -> Result<SpectralBounds>;

// ---- Electric networks: exact --------------------------------------------------------------------------

// Every edge is a resistor with the resistance 1, or with the conductance `weight`; [u][v] is the resistance
// between u and v, nullopt for different components. domain_error for a weight that is not positive.
using Resistances = std::vector<std::vector<std::optional<BigRational>>>;
[[nodiscard]] auto effective_resistances(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<Resistances>;
// Their sum over all pairs of vertices (the Kirchhoff index); domain_error if the graph is not connected.
[[nodiscard]] auto kirchhoff_index(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<BigRational>;

// ---- Regularity: exact, for simple graphs (domain_error), up to 2048 vertices ---------------------------

struct StrongRegularity {
    std::size_t degree{};
    std::size_t joined{};  // common neighbours of two vertices that are joined
    std::size_t apart{};   // and of two that are not

    [[nodiscard]] auto operator==(const StrongRegularity&) const -> bool = default;
};
// nullopt if it is not strongly regular; complete graphs and graphs without edges are not.
[[nodiscard]] auto strong_regularity(const Graph& g) -> Result<std::optional<StrongRegularity>>;

// For two vertices at distance i, `onward[i]` neighbours of the second one are at distance i + 1 from the first and
// `back[i]` at distance i - 1, whatever the pair. The lists have d + 1 entries for the diameter d.
struct IntersectionArray {
    std::vector<std::size_t> onward;
    std::vector<std::size_t> back;

    [[nodiscard]] auto operator==(const IntersectionArray&) const -> bool = default;
};
// nullopt if the graph is not distance-regular, or not connected.
[[nodiscard]] auto intersection_array(const Graph& g) -> Result<std::optional<IntersectionArray>>;

}  // namespace nimblecas::graph_spectra
