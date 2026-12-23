// NimbleCAS spectral methods: spectral-Galerkin, pseudospectral collocation,
// Fourier spectral, and their spectral-element / discontinuous-Galerkin analogues.
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected railway error handling (no exceptions),
// [[nodiscard]] on every observer.
//
// SCOPE. This module is about SPECTRAL discretisations — global (or per-element)
// expansions in orthogonal bases with the associated differentiation and boundary-value
// solvers. It is deliberately distinct from:
//   * nimblecas.pde     — exact linear evolution PDEs by a power series in time
//                         (Cauchy-Kovalevskaya); no boundary conditions, not spectral.
//   * nimblecas.pdenum  — low-order FDM/FEM/FVM stencils.
// Nothing here duplicates those: the constructs below are Galerkin / collocation /
// Fourier / spectral-element / DG discretisations.
//
// ===========================================================================
//  HONESTY BOUNDARY (documented and true — see each function).
// ===========================================================================
//  EXACT over Q (rational arithmetic, no rounding) for POLYNOMIAL data on rational
//  meshes, because every inner product used is an exact rational integral over [-1, 1]
//  and every orthogonal polynomial has exact rational coefficients:
//    * legendre_coefficients / legendre_from_coefficients        (forward / inverse)
//    * chebyshev_coefficients / chebyshev_from_coefficients       (forward / inverse)
//    * legendre_differentiate_coefficients / chebyshev_differentiate_coefficients
//    * galerkin_poisson         (-u'' = f, u(±1)=0, Legendre-Galerkin, exact system)
//    * spectral_element_legendre / spectral_element_reconstruct   (piecewise, C^0)
//    * dg_advection_rhs / dg_advection_step (the SEMI-DISCRETE spatial operator and a
//      single explicit Euler update are exact rationals; see NUMERICAL note below)
//
//  NUMERICAL (double precision; irrational nodes and/or complex exponentials) — any
//  spectral-accuracy / convergence claim about these is a numerical property, NOT
//  exactness:
//    * chebyshev_gauss_lobatto_nodes / chebyshev_differentiation_matrix /
//      chebyshev_collocation_poisson   (nodes x_j = cos(pi j / N) are irrational)
//    * fourier_grid / fourier_differentiation_matrix / fourier_spectral_derivative /
//      fourier_periodic_solve          (complex exponentials, a compact O(N^2) DFT)
//
//  DG caveat: the spatial operator dg_advection_rhs and a single dg_advection_step are
//  EXACT over Q. Marching many steps to a final time is time-STEPPING — forward Euler is
//  a first-order NUMERICAL approximation of the continuous evolution even though each
//  individual rational step is computed exactly. We do not claim the time-marched result
//  is the exact PDE solution.

export module nimblecas.spectral;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.orthopoly;
import nimblecas.matrix;

export namespace nimblecas {

// ===========================================================================
//  Small exact utility.
// ===========================================================================

// ===========================================================================
//  EXACT spectral-Galerkin over Q.
// ===========================================================================

// Forward Legendre transform of a polynomial f: the exact coefficients c_k with
// f = sum_{k=0}^{deg f} c_k P_k(x), c_k = <f, P_k> / <P_k, P_k>, and the inner product
// <g, h> = integral_{-1}^{1} g h dx. Returns c_0..c_{deg f} (higher coefficients are
// exactly zero for polynomial data). The zero polynomial yields an empty vector. EXACT.
[[nodiscard]] auto legendre_coefficients(const RationalPoly& f) -> Result<std::vector<Rational>>;

// Inverse Legendre transform: reconstruct sum_k coeffs[k] P_k(x) exactly. EXACT.
[[nodiscard]] auto legendre_from_coefficients(std::span<const Rational> coeffs)
    -> Result<RationalPoly>;

// Forward Chebyshev-T transform of a polynomial f: the exact coefficients c_k with
// f = sum_k c_k T_k(x), c_k = <f, T_k>_w / <T_k, T_k>_w under the Chebyshev weight
// w(x) = 1/sqrt(1 - x^2). The shared factor pi cancels between numerator and denominator,
// so every c_k is an exact rational. Empty for the zero polynomial. EXACT.
[[nodiscard]] auto chebyshev_coefficients(const RationalPoly& f) -> Result<std::vector<Rational>>;

// Inverse Chebyshev-T transform: reconstruct sum_k coeffs[k] T_k(x) exactly. EXACT.
[[nodiscard]] auto chebyshev_from_coefficients(std::span<const Rational> coeffs)
    -> Result<RationalPoly>;

// Spectral differentiation in Legendre coefficient space. Given a = {a_k} with
// f = sum a_k P_k, returns b = {b_k} with f' = sum b_k P_k, via the exact recurrence
// b_k = (2k+1) sum_{p>k, p+k odd} a_p. Result is trimmed of trailing zeros. EXACT.
[[nodiscard]] auto legendre_differentiate_coefficients(std::span<const Rational> coeffs)
    -> Result<std::vector<Rational>>;

// Spectral differentiation in Chebyshev-T coefficient space. Given a = {a_k} with
// f = sum a_k T_k, returns b = {b_k} with f' = sum b_k T_k, via the exact recurrence
// b_k = (2 / c_k) sum_{p>k, p+k odd} p a_p, with c_0 = 2 and c_k = 1 for k >= 1.
// Result is trimmed of trailing zeros. EXACT.
[[nodiscard]] auto chebyshev_differentiate_coefficients(std::span<const Rational> coeffs)
    -> Result<std::vector<Rational>>;

// Legendre spectral-Galerkin solution of the boundary value problem
//     -u''(x) = f(x) on (-1, 1),   u(-1) = u(1) = 0,
// with f a polynomial. Uses the homogeneous-Dirichlet modal basis phi_k = P_k - P_{k+2}
// (each vanishes at x = ±1), assembles the exact rational stiffness matrix
// S_{jk} = integral phi_j' phi_k' dx and load F_j = integral f phi_j dx, and solves
// S u = F exactly over Q. For polynomial f the exact solution lies in the chosen span, so
// the returned RationalPoly is the exact solution. f == 0 returns the zero polynomial.
// EXACT.
[[nodiscard]] auto galerkin_poisson(const RationalPoly& f) -> Result<RationalPoly>;

// ===========================================================================
//  NUMERICAL Chebyshev collocation / pseudospectral (double precision).
// ===========================================================================

// The n+1 Chebyshev-Gauss-Lobatto nodes x_j = cos(pi j / n), j = 0..n (x_0 = 1 down to
// x_n = -1). These are IRRATIONAL, hence double. Requires n >= 1 (domain_error otherwise).
[[nodiscard]] auto chebyshev_gauss_lobatto_nodes(std::size_t n) -> Result<std::vector<double>>;

// The (n+1) x (n+1) Chebyshev collocation differentiation matrix D at the Gauss-Lobatto
// nodes: (D v)_i approximates u'(x_i) when v_j = u(x_j). Off-diagonal entries use the
// classical formula; the diagonal is set by the negative-sum trick D_ii = -sum_{k!=i} D_ik.
// NUMERICAL (double). Requires n >= 1.
[[nodiscard]] auto chebyshev_differentiation_matrix(std::size_t n)
    -> Result<std::vector<std::vector<double>>>;

// Apply a dense row-major matrix a (each inner vector is a row) to a vector v.
// Fails with domain_error on a ragged matrix or a column/length mismatch. NUMERICAL.
[[nodiscard]] auto apply_dense_matrix(const std::vector<std::vector<double>>& a,
                                      std::span<const double> v) -> Result<std::vector<double>>;

// Pseudospectral solve of -u'' = f on (-1, 1), u(±1) = 0, by imposing the ODE at the
// interior Chebyshev-Gauss-Lobatto collocation nodes and the homogeneous Dirichlet
// conditions at the two boundary nodes, then solving the dense double system. Returns u at
// all n+1 nodes (boundary entries are exactly 0). Requires n >= 2. NUMERICAL (double);
// its spectral accuracy is a numerical property.
[[nodiscard]] auto chebyshev_collocation_poisson(const std::function<double(double)>& f,
                                                 std::size_t n) -> Result<std::vector<double>>;

// ===========================================================================
//  NUMERICAL Fourier spectral (double / complex exponentials).
// ===========================================================================

// The n equispaced periodic grid points x_j = 2*pi*j/n on [0, 2*pi), j = 0..n-1.
// Requires n >= 1. NUMERICAL (double).
[[nodiscard]] auto fourier_grid(std::size_t n) -> Result<std::vector<double>>;

// The n x n Fourier differentiation matrix on the equispaced periodic grid (EVEN n):
// D_jk = 0.5 * (-1)^(j-k) * cot(pi (j-k) / n) for j != k, and D_jj = 0. Requires n even
// and n >= 2 (odd n has a different closed form and is rejected with domain_error).
// not_implemented above n = 8192. NUMERICAL (double).
// Other orders and odd n: fourier_derivative_matrix of nimblecas.collocation.
[[nodiscard]] auto fourier_differentiation_matrix(std::size_t n)
    -> Result<std::vector<std::vector<double>>>;

// Spectral derivative of a periodic sampled function via a direct discrete Fourier
// transform: transform, multiply mode k by i*k' (k' the signed wavenumber, Nyquist zeroed
// for this odd-order derivative), invert, take the real part. This is a COMPACT O(N^2) DFT;
// a fast O(N log N) FFT would compute the same result asymptotically faster — we implement
// the honest O(N^2) form for clarity. Requires n >= 2. NUMERICAL (double / complex).
[[nodiscard]] auto fourier_spectral_derivative(std::span<const double> samples)
    -> Result<std::vector<double>>;

// Periodic boundary-value solve of the Helmholtz-type problem u - u'' = f on [0, 2*pi)
// with periodic boundary conditions, done in Fourier space: hat_u_k = hat_f_k / (1 + k'^2).
// This operator is always invertible (no compatibility condition). Returns u sampled on the
// same grid as f. Requires n >= 2. NUMERICAL (double / complex, O(N^2) DFT).
[[nodiscard]] auto fourier_periodic_solve(std::span<const double> f_samples)
    -> Result<std::vector<double>>;

// ===========================================================================
//  ANALOGUES — spectral element (C^0) and discontinuous Galerkin.
// ===========================================================================

// 1-D SPECTRAL ELEMENT representation of a polynomial f on a rational mesh. The mesh is a
// strictly increasing sequence of rational break points z_0 < z_1 < ... < z_M (M+1 nodes,
// M elements). For each element [z_e, z_{e+1}] the restriction of f is affinely mapped to
// the reference interval [-1, 1] and expanded in the Legendre basis (exact forward
// transform), yielding that element's reference coefficients. Because all elements carry
// the SAME underlying polynomial f, the piecewise representation is automatically C^0
// (adjacent reconstructions agree at shared nodes). EXACT over Q. Requires >= 2 mesh nodes,
// strictly increasing (domain_error otherwise).
[[nodiscard]] auto spectral_element_legendre(const RationalPoly& f, std::span<const Rational> mesh)
    -> Result<std::vector<std::vector<Rational>>>;

// Reconstruct, for each element, the physical-space RationalPoly from its reference
// Legendre coefficients produced by spectral_element_legendre (inverse of the affine map).
// EXACT over Q. Requires elem_coeffs.size() + 1 == mesh.size() and a valid increasing mesh.
[[nodiscard]] auto spectral_element_reconstruct(
    const std::vector<std::vector<Rational>>& elem_coeffs, std::span<const Rational> mesh)
    -> Result<std::vector<RationalPoly>>;

// 1-D DISCONTINUOUS GALERKIN semi-discrete spatial operator for the linear advection /
// conservation law u_t + a u_x = 0 (a > 0), using a per-element modal Legendre basis on the
// reference interval and the UPWIND numerical flux. `state[e]` holds element e's reference
// Legendre coefficients (all elements share the same polynomial degree p-1). `mesh` is the
// M+1 rational break points, `a` the (rational) advection speed, `inflow` the prescribed
// solution value at the left inflow boundary. Returns d(state)/dt element by element:
//     dU^e_n/dt = [ a sum_m U^e_m S_{nm} - (Fhat_R P_n(1) - Fhat_L P_n(-1)) ] * (2n+1) / h_e,
// S_{nm} = integral_{-1}^{1} P_m P_n' dξ, Fhat the upwind interface fluxes, h_e the element
// length. EXACT over Q for rational data on a rational mesh. Requires >= 1 element, a
// matching mesh, and a uniform, non-empty coefficient count; assumes a > 0 (upwinding from
// the left). NUMERICAL note applies only to time marching, not to this operator.
[[nodiscard]] auto dg_advection_rhs(const std::vector<std::vector<Rational>>& state,
                                    std::span<const Rational> mesh, const Rational& a,
                                    const Rational& inflow)
    -> Result<std::vector<std::vector<Rational>>>;

// One explicit (forward) Euler DG step: state + dt * dg_advection_rhs(state, ...). Each step
// is an EXACT rational update, but repeated marching is a first-order NUMERICAL time
// integration of the continuous evolution (see the module honesty note). EXACT per step.
[[nodiscard]] auto dg_advection_step(const std::vector<std::vector<Rational>>& state,
                                     std::span<const Rational> mesh, const Rational& a,
                                     const Rational& inflow, const Rational& dt)
    -> Result<std::vector<std::vector<Rational>>>;

}  // namespace nimblecas
