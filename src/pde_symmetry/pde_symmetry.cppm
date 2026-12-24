// Lie point symmetries, conservation laws and Noether's theorem for one partial differential equation.
// @author Olumuyiwa Oluwasanmi
//
// Equations are those of nimblecas.pde_analysis: F = 0 in the symbols x, t, .., u, u_x, u_xt, ... A symmetry is
// a vector field X = sum xi_i d/dx_i + phi d/du whose coefficients depend on the variables and u. Condition: its
// prolongation annihilates F wherever F = 0 (Olver, Applications of Lie Groups to Differential Equations).
//
// The searches are exact linear algebra over the rationals. They find everything in the stated finite-dimensional
// space of polynomials and nothing outside it: an equation may have further symmetries or laws. In them F is a
// polynomial with rational coefficients in the variables, u and its derivatives, without other symbols.
//
// Errors:
//   domain_error     a malformed equation, or arguments outside the range that is stated
//   not_implemented  an equation outside the stated class
//   overflow         a coefficient that does not fit the 64-bit fractions of an expression

export module nimblecas.pde_symmetry;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.tensor_algebra.zero;
import nimblecas.pde_analysis;

export namespace nimblecas {

// --- Symmetries ---------------------------------------------------------------

struct PointSymmetry {
    std::vector<Expr> variables;       // xi_i, one for each variable
    Expr unknown = Expr::integer(0);  // phi
};

// phi^J = D_J(phi - sum xi_i u_i) + sum xi_i u_(J,i): the coefficient of d/du_J in the prolongation of X.
[[nodiscard]] auto prolongation_coefficient(const Pde& pde, const PointSymmetry& field, const DerivativeOrders& orders) -> Result<Expr>;
// The prolongation of X applied to F.
[[nodiscard]] auto apply_prolongation(const Pde& pde, const PointSymmetry& field) -> Result<Expr>;
// Does the prolonged field annihilate F where F = 0? F is any expression that is linear in one of its derivatives
// with a coefficient free of it; that coefficient is taken as nonzero. yes and no are proofs, as for prove_zero.
[[nodiscard]] auto is_lie_symmetry(const Pde& pde, const PointSymmetry& field) -> Result<Proof>;

// The linear equations for the coefficients of a symmetry. The coefficients are named xi1, xi2, .. and phi, and
// their derivatives in the variables and u are written as for a Pde: phi_xu. The unknown is one letter, F is
// polynomial, and one of its derivatives occurs linearly with a rational coefficient; other symbols are allowed as
// constants, except names that start with xi or phi. Each expression has to vanish.
[[nodiscard]] auto determining_equations(const Pde& pde) -> Result<std::vector<Expr>>;

// A basis of the symmetries with xi_i and phi polynomials of total degree <= degree in the variables and u.
// degree <= 4. For a linear equation it contains the solutions phi(x, t) of that degree.
[[nodiscard]] auto lie_point_symmetries(const Pde& pde, std::size_t degree) -> Result<std::vector<PointSymmetry>>;

// [X, Y] = X(Y) - Y(X), coefficient by coefficient.
[[nodiscard]] auto lie_bracket(const Pde& pde, const PointSymmetry& x, const PointSymmetry& y) -> Result<PointSymmetry>;
// c with [X_i, X_j] = sum c[i][j][k] X_k, for at most 200 linearly independent fields with polynomial
// coefficients. domain_error when they are dependent or do not span a Lie algebra.
using StructureTable = std::vector<std::vector<std::vector<Rational>>>;
[[nodiscard]] auto symmetry_algebra(const Pde& pde, std::span<const PointSymmetry> basis) -> Result<StructureTable>;

// --- Conservation laws -----------------------------------------------------------

// E(L) = sum (-1)^|J| D_J (dL/du_J), which vanishes identically exactly for a total divergence. The equation of
// `space` is not used.
[[nodiscard]] auto euler_operator(const Pde& space, const Expr& lagrangian) -> Result<Expr>;

// P with sum D_i P_i = G, for a polynomial G; domain_error when G is not a total divergence.
[[nodiscard]] auto divergence_potential(const Pde& space, const Expr& g) -> Result<std::vector<Expr>>;

// sum D_i fluxes_i = multiplier F identically, so the divergence vanishes on every solution.
struct ConservationLaw {
    Expr multiplier = Expr::integer(0);
    std::vector<Expr> fluxes;  // one for each variable; for the time it is the density
};
// One law for each element of a basis of the multipliers that are polynomials of total degree <= degree in the
// variables, u and its derivatives of order <= order, except the derivative that F = 0 determines.
// degree <= 4, order <= 4, at most 2000 monomials.
[[nodiscard]] auto conservation_laws(const Pde& pde, std::size_t degree, std::size_t order) -> Result<std::vector<ConservationLaw>>;

// Noether: when X is a symmetry of the integral of the Lagrangian up to a divergence, its characteristic
// phi - sum xi_i u_i is a multiplier of the Euler-Lagrange equation E(L) = 0. domain_error when X is not one.
// L (of order <= 4) and the coefficients of X are polynomials; other symbols are allowed as constants.
[[nodiscard]] auto noether_law(const Pde& space, const Expr& lagrangian, const PointSymmetry& field) -> Result<ConservationLaw>;

}  // namespace nimblecas
