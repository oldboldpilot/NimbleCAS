// NimbleCAS polynomials of graphs: Tutte, chromatic, flow, reliability, matching and independence.
// @author Olumuyiwa Oluwasanmi
//
// Exact, for graphs of any size that can be drawn as a narrow band: the edges are taken one after the
// other, and only what happens at the vertices with edges still to come is kept (the method of Sekine, Imai
// and Tani). The number of vertices there, the width, decides about the work, not the size of the graph.
//
// Undirected graphs (domain_error for others); loops and parallel edges count, weights do not. Coefficients
// are listed from the constant term on. not_converged if more than `state_budget` states are met;
// not_implemented above 4096 vertices or edges.

export module nimblecas.graph_polynomials;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;

export namespace nimblecas::graph_polynomials {

inline constexpr std::uint64_t kDefaultStates = 1'000'000;

using Coefficients = std::vector<BigInt>;               // of a polynomial in one variable
using PlaneCoefficients = std::vector<Coefficients>;    // [i][j]: of x^i y^j

// The sum over all sets A of edges of q^k(A) v^|A|, where k(A) is the number of components with the
// edges A (Fortuin and Kasteleyn): entry [i][j] is the number of sets of j edges that leave i components.
// The partition function of the Potts model for q states.
[[nodiscard]] auto component_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<PlaneCoefficients>;

// T(x, y), in the form of matroids::tutte_polynomial. T(1, 1) is the number of spanning forests with the fewest
// components, T(2, 1) that of all forests, T(1, 2) that of the sets of edges that keep the components,
// T(2, 0) that of the orientations without a cycle and T(0, 2) that of those in which every edge is in one.
[[nodiscard]] auto tutte_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<PlaneCoefficients>;
// The value of a polynomial in two variables.
[[nodiscard]] auto value_at(const PlaneCoefficients& p, const BigInt& x, const BigInt& y) -> BigInt;
[[nodiscard]] auto value_at(const Coefficients& p, const BigInt& x) -> BigInt;

// P(q) is the number of colourings of the vertices with q colours such that the ends of each edge differ;
// n + 1 coefficients, all 0 for a graph with a loop.
[[nodiscard]] auto chromatic_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
// F(q) is the number of flows without 0 and with values in a group of q elements, whatever the directions
// and the group; |E| - n + components + 1 coefficients, all 0 for a graph with a bridge.
[[nodiscard]] auto flow_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
// The probability that all vertices are connected if each edge is there with probability p; |E| + 1
// coefficients. 1 for a single vertex; domain_error for no vertices.
[[nodiscard]] auto reliability_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;

// How many sets of k edges without a common vertex there are, for k = 0, ..., n / 2; loops are in none.
[[nodiscard]] auto matching_counts(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
// The sum of (-1)^k m_k x^(n - 2k) for these numbers m_k. For a forest it is the characteristic polynomial.
[[nodiscard]] auto matching_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;
// How many sets of k vertices without an edge between them there are, for k = 0, ..., n; a vertex with a loop is in none.
[[nodiscard]] auto independence_polynomial(const Graph& g, std::uint64_t state_budget = kDefaultStates) -> Result<Coefficients>;

}  // namespace nimblecas::graph_polynomials
