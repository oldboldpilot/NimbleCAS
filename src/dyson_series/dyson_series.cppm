// NimbleCAS equations of Dyson and of Lippmann and Schwinger for matrices, and their series.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = 1, and Green functions of the physicists, G(E) = (E - H)^-1, G0(E) = (E - H0)^-1 for H = H0 + V. Then
//   G = G0 + G0 V G = G0 + G0 T G0,   T = V + V G0 T,   the sum over n of V (G0 V)^n (Born) and of G0 (V G0)^n (Dyson).
// V may be any self-energy at the energy of G0. An infinite system enters by its G0 between the sites where V is not 0, as
// that of nimblecas.point_interactions does. Sources: Economou, Green's Functions in Quantum Physics (3rd ed.), chapter 4; Taylor, Scattering Theory, chapters 8 and 9.
//
// Matrices are square and of the same size, 1 to 512. Errors: domain_error for others, for entries that are not finite, and for a singular matrix (E at a level);
// overflow for a value beyond double.

export module nimblecas.dyson_series;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas::green {

// (E - H)^-1; H need not be Hermitian.
[[nodiscard]] auto resolvent_matrix(const DenseMatrix& h, std::complex<double> energy) -> Result<DenseMatrix>;
// (1 - G0 S)^-1 G0.
[[nodiscard]] auto dyson_green(const DenseMatrix& g0, const DenseMatrix& self_energy) -> Result<DenseMatrix>;
// V (1 - G0 V)^-1.
[[nodiscard]] auto transition_matrix(const DenseMatrix& g0, const DenseMatrix& v) -> Result<DenseMatrix>;

// The terms of the orders 0 to `order` <= 1000, not summed: V (G0 V)^n, and G0 (V G0)^n.
[[nodiscard]] auto born_terms(const DenseMatrix& g0, const DenseMatrix& v, int order) -> Result<std::vector<DenseMatrix>>;
[[nodiscard]] auto dyson_terms(const DenseMatrix& g0, const DenseMatrix& self_energy, int order) -> Result<std::vector<DenseMatrix>>;
// The largest modulus of an eigenvalue of G0 V. Both series converge for it below 1, and only then for every state (Weinberg).
[[nodiscard]] auto born_radius(const DenseMatrix& g0, const DenseMatrix& v) -> Result<double>;

// The terms of exp(-i (H0 + V) t) of the orders 0 to `order` in V: n = 0 is exp(-i H0 t), and n = 1 the integral over s from 0 to t of exp(-i H0 (t - s)) (-i V) exp(-i H0 s).
// This series converges for every t. By one exponential of a block matrix (Van Loan): (order + 1) times the size at most 512.
[[nodiscard]] auto time_ordered_terms(const DenseMatrix& h0, const DenseMatrix& v, double t, int order) -> Result<std::vector<DenseMatrix>>;

}  // namespace nimblecas::green
