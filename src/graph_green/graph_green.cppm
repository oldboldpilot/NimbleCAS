// NimbleCAS Green functions of graphs, exactly: the pseudo-inverse of the Laplacian, resolvents, Dirichlet problems, harmonic measure and networks.
// @author Olumuyiwa Oluwasanmi
//
// L is the Laplacian of nimblecas.graph_operations, degrees minus adjacency, (L u)(x) = the sum over the edges x y of u(x) - u(y), each times its weight if weights
// are asked for: like -Delta it has no negative eigenvalue, and L G = delta. An edge is a resistor with the conductance 1 or its weight; u is a potential and L u the
// current that enters from outside. Books on random walks divide by the degree: their Green function is G(x, y) times the degree of y. Loops do not count.
//
// Sources: Doyle and Snell, Random Walks and Electric Networks; Chung and Yau, J. Combin. Theory A 91 (2000) 191; Biggs, Bull. London Math. Soc. 29 (1997) 641.
//
// Errors: domain_error for a directed graph, no vertices, a vertex that does not exist, sizes that do not agree, a weight that is not positive, and as stated;
// not_implemented above 128 vertices. nimblecas.graph_spectra has the effective resistances.

export module nimblecas.graph_green;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_operations;

export namespace nimblecas::green {

using graph_operations::EdgeValue;
using ExactRows = std::vector<std::vector<BigRational>>;

// The matrix P with L P L = L, P L P = P, symmetric, whose rows have the sum 0: L P = 1 - 1 / size on each component. The resistance between x and y is
// P(x, x) + P(y, y) - 2 P(x, y).
[[nodiscard]] auto laplacian_pseudo_inverse(const Graph& g, EdgeValue value = EdgeValue::count) -> Result<ExactRows>;
// (L + shift)^-1; domain_error when -shift is an eigenvalue, as 0 always is.
[[nodiscard]] auto graph_resolvent(const Graph& g, const BigRational& shift, EdgeValue value = EdgeValue::count) -> Result<ExactRows>;

// The vertices of `boundary` have the value 0, or a given one; the others are the interior.
struct DirichletGreen {
    std::vector<Vertex> interior;  // increasing
    std::vector<Vertex> boundary;  // increasing
    // [interior][interior]: L G = delta inside and G = 0 on the boundary. A random walk from x that ends at the boundary is degree(y) G(x, y) times at y in the mean.
    ExactRows green;
    // [interior][boundary]: the harmonic function that is 1 at one vertex of the boundary and 0 at the others, the probability that the walk from x ends there.
    ExactRows measure;
    // [boundary][boundary]: the current that enters for the potential 1 at one vertex and 0 at the others, the map from Dirichlet to Neumann. Rows have the sum 0.
    ExactRows response;
};
// domain_error for an empty boundary, a vertex named twice, and a component without a vertex of the boundary.
[[nodiscard]] auto graph_dirichlet_green(const Graph& g, std::vector<Vertex> boundary, EdgeValue value = EdgeValue::count) -> Result<DirichletGreen>;

// u with L u = load at the interior vertices and the given values on the boundary. `load` has one entry for each vertex; those of the boundary are not used.
[[nodiscard]] auto solve_graph_dirichlet(const Graph& g, const std::vector<std::pair<Vertex, BigRational>>& boundary, const std::vector<BigRational>& load, EdgeValue value = EdgeValue::count)
    -> Result<std::vector<BigRational>>;
// u with L u = load everywhere and the sum 0 on each component; domain_error when the load of a component does not add up to 0.
[[nodiscard]] auto solve_graph_poisson(const Graph& g, const std::vector<BigRational>& load, EdgeValue value = EdgeValue::count) -> Result<std::vector<BigRational>>;

}  // namespace nimblecas::green
