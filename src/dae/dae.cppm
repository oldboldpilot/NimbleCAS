// NimbleCAS exact linear differential-algebraic equations (DAE): index-1 semi-explicit
// plus arbitrary-index regular pencils via shuffle-algorithm index reduction.
// @author Olumuyiwa Oluwasanmi
//
// A semi-explicit linear DAE couples a differential block to an algebraic constraint:
//
//     x'(t) = A x(t) + B y(t) + p(t)     (differential part; x has nd components)
//     0     = C x(t) + D y(t) + q(t)     (algebraic part;    y has na components)
//
// where A (nd x nd), B (nd x na), C (na x nd), D (na x na) are EXACT rational matrices and
// the forcings p, q are vectors of truncated power series over Q. Such a system is index 1
// exactly when the constraint Jacobian D is INVERTIBLE: then the algebraic variables are
// determined pointwise by the differential ones,
//
//     y = -D^{-1} (C x + q),
//
// and substituting this into the differential block collapses the DAE to a plain linear ODE
// in x alone,
//
//     x' = (A - B D^{-1} C) x + (p - B D^{-1} q).
//
// We form the reduced coefficient matrix M = A - B D^{-1} C and the reduced forcing vector
// r = p - B D^{-1} q (a matrix-times-series-vector product, exact over Q), solve the linear
// ODE system x' = M x + r with x(0) = x0 EXACTLY via the power-series engine
// nimblecas.ode::solve_first_order_system (the graded Picard/Taylor recursion), and then
// recover y = -D^{-1}(C x + q) coefficient by coefficient.
//
// HONESTY. Everything here is EXACT over Q, returned as truncated power series to the
// requested `order` (terms x^0 .. x^{order-1}); there is no floating point and no rounding.
// The reduction is valid precisely for the LINEAR INDEX-1 case, i.e. D invertible. A
// SINGULAR D means the constraint does not pin down y and the problem has higher index
// (index >= 2), which requires index reduction (repeated differentiation of the constraint)
// that this module does NOT perform — such a system is rejected here with
// MathError::domain_error as the honest boundary of the method. The caller supplies only the
// differential initial data x0; the algebraic initial value is NOT free but DETERMINED by
// consistency, y(0) = -D^{-1}(C x0 + q(0)), and is produced as the x^0 coefficient of the
// returned y. Rule 32 railway: every rational/series/matrix error is propagated; dimension
// mismatches, a non-invertible D, and order 0 surface as MathError::domain_error.

export module nimblecas.dae;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.powerseries;

export namespace nimblecas {

// The exact solution of a linear index-1 DAE as truncated power series over Q: x holds the
// nd differential components and y the na algebraic components, each a PowerSeries of the
// requested order. y is the consistent algebraic trajectory -D^{-1}(C x + q).
struct DaeSolution {
    std::vector<PowerSeries> x;  // differential variables, nd components
    std::vector<PowerSeries> y;  // algebraic variables, na components
};

// Solve the semi-explicit linear index-1 DAE
//     x' = A x + B y + p,     0 = C x + D y + q,     x(0) = x0
// exactly as truncated power series with `order` coefficients (terms x^0 .. x^{order-1}).
//
// Shapes (else MathError::domain_error): A is nd x nd, B is nd x na, C is na x nd, D is
// na x na; p has length nd, q has length na, x0 has length nd; order >= 1. D must be
// INVERTIBLE — a singular D is a higher-index (not index-1) problem and is rejected with
// domain_error (see the module honesty note). The forcing series p, q may carry any order;
// each component is retruncated to `order` (zero-padded or truncated) before use.
//
// Method: reduce to M = A - B D^{-1} C and r = p - B D^{-1} q, solve x' = M x + r with
// x(0) = x0 via nimblecas.ode::solve_first_order_system, then set y = -D^{-1}(C x + q).
// Every error from the rational, matrix, power-series, or ODE layers is propagated.
[[nodiscard]] auto solve_linear_index1_dae(const Matrix& A, const Matrix& B, const Matrix& C,
                                           const Matrix& D, const std::vector<PowerSeries>& p,
                                           const std::vector<PowerSeries>& q,
                                           const std::vector<Rational>& x0, std::size_t order)
    -> Result<DaeSolution>;

// ===========================================================================
// Higher-index LINEAR CONSTANT-COEFFICIENT DAEs via index reduction.
// ===========================================================================
//
// General linear constant-coefficient DAE (a matrix pencil driven by a forcing series):
//
//     E x'(t) = A x(t) + f(t),     x(0) = x0,
//
// with E, A EXACT rational n x n matrices (E MAY BE SINGULAR) and f a vector of truncated
// power series over Q. When E is invertible this is already an ODE (index 0); when it is
// singular the constraints hidden in the zero rows of E must be DIFFERENTIATED to expose the
// dynamics. We reduce the index by the classical SHUFFLE ALGORITHM (Gantmacher): at each step
// split off the left null space W of E (the rows w with w E = 0), giving the algebraic
// constraints (W A) x + (W f) = 0; differentiate them, (W A) x' = -(W f)', and replace the
// zero rows of the pencil with W A while carrying the surviving differential rows of E along.
// Each pass raises the rank of E; the number of passes needed until E becomes invertible is
// the DIFFERENTIATION INDEX of the DAE (index 0 = already an ODE). Once E is invertible the
// system is a plain linear ODE x' = E^{-1} A x + E^{-1} f, solved EXACTLY over Q by the
// power-series engine nimblecas.ode::solve_first_order_system, exactly as the index-1 path
// reduces onto ode.
//
// HIDDEN CONSTRAINTS / CONSISTENCY. Every constraint (W A) x + (W f) = 0 accumulated during
// reduction must hold along the true trajectory, hence at t = 0 it constrains x0. The union of
// these rows defines the affine CONSISTENCY MANIFOLD of admissible initial vectors. We expose
// whether a given x0 lies on it, and can orthogonally PROJECT x0 onto it (exactly over Q).
//
// HONESTY. This is scoped to LINEAR CONSTANT-COEFFICIENT DAEs with a REGULAR pencil (that is,
// det(sE - A) is not identically zero). NONLINEAR or VARIABLE-COEFFICIENT higher-index DAEs
// are OUT OF SCOPE and are not attempted here (a caller reaching for them should treat this as
// not_implemented). A genuinely SINGULAR / non-regular pencil (the shuffle never terminates:
// E stays singular after n passes) is rejected with MathError::domain_error rather than
// returning a wrong answer. The DIFFERENTIATION INDEX used is the number of constraint
// differentiations to reach an ODE. Index reduction differentiates f, and the forcing is
// truncated to `order` BEFORE reduction, so for a genuinely non-terminating forcing the top
// ~index coefficients of the solution are lost under differentiation — and this is NOT
// recovered by supplying f at a higher input order (it is retruncated to `order` first).
// The exact case is therefore POLYNOMIAL / TERMINATING forcing (as nimblecas.ode supports)
// whose terms all lie within `order`: that is exact to `order`. Everything is EXACT over Q.

// How to treat an initial vector that does not lie on the DAE's hidden constraint manifold.
enum class ConsistencyPolicy : std::uint8_t {
    require,     // reject an inconsistent initial vector with MathError::domain_error
    project,     // orthogonally project it (over Q) onto the manifold, then solve
    underlying,  // solve the underlying ODE from the given vector as-is (may leave the manifold)
};

// Exact solution of a general linear constant-coefficient DAE obtained by index reduction.
// x holds the n state components as truncated power series to the requested order; index is
// the computed differentiation index (0 = the pencil is already an ODE, 1 = index-1, ...);
// consistent reports whether the ORIGINALLY supplied initial vector satisfied every hidden
// constraint at t = 0 (before any projection under ConsistencyPolicy::project).
struct LinearDaeSolution {
    std::vector<PowerSeries> x;  // n state components
    std::size_t index{0};        // differentiation index
    bool consistent{true};       // did the supplied x0 lie on the constraint manifold?
};

// Split solution of a possibly higher-index SEMI-EXPLICIT linear DAE (same block layout as
// solve_linear_index1_dae, but D need NOT be invertible): x are the nd differential and y the
// na algebraic components, plus the computed index and the consistency of the supplied guess.
struct SemiExplicitDaeSolution {
    std::vector<PowerSeries> x;  // differential components, nd
    std::vector<PowerSeries> y;  // algebraic components, na
    std::size_t index{0};
    bool consistent{true};
};

// The differentiation index of the regular matrix pencil (E, A): the number of times the
// algebraic constraints must be differentiated to expose an explicit ODE for x'. E and A must
// be square and equal-sized (else domain_error). Index 0 means E is already invertible. A
// non-regular pencil (det(sE - A) identically zero — the shuffle fails to terminate) yields
// domain_error. Forcing-independent.
[[nodiscard]] auto linear_dae_index(const Matrix& E, const Matrix& A) -> Result<std::size_t>;

// Whether x0 is a consistent initial value for E x' = A x + f, i.e. it satisfies every hidden
// algebraic constraint accumulated during index reduction, evaluated at t = 0. Shapes: E, A
// are n x n, f and x0 have length n, order >= 1 (else domain_error); non-regular pencil is
// domain_error.
[[nodiscard]] auto linear_dae_is_consistent(const Matrix& E, const Matrix& A,
                                            const std::vector<PowerSeries>& f,
                                            const std::vector<Rational>& x0, std::size_t order)
    -> Result<bool>;

// Orthogonally project x0 (exactly over Q) onto the affine constraint manifold of
// E x' = A x + f at t = 0, returning the nearest consistent initial vector; an already
// consistent x0 is returned unchanged. Shapes / non-regular pencil errors as above.
[[nodiscard]] auto project_to_consistent(const Matrix& E, const Matrix& A,
                                          const std::vector<PowerSeries>& f,
                                          const std::vector<Rational>& x0, std::size_t order)
    -> Result<std::vector<Rational>>;

// Solve the general linear constant-coefficient DAE E x' = A x + f(t), x(0) = x0, exactly as
// truncated power series with `order` coefficients (terms x^0 .. x^{order-1}), by index
// reduction (the shuffle algorithm) onto nimblecas.ode. Shapes (else domain_error): E, A are
// n x n; f and x0 have length n; order >= 1. E may be singular. `policy` selects how an
// inconsistent x0 is handled (require / project / underlying). Returns the state trajectory,
// the computed differentiation index, and whether the supplied x0 was consistent. A
// non-regular pencil is rejected with domain_error; every rational/series/matrix/ode error is
// propagated.
[[nodiscard]] auto solve_linear_dae(const Matrix& E, const Matrix& A,
                                    const std::vector<PowerSeries>& f,
                                    const std::vector<Rational>& x0, std::size_t order,
                                    ConsistencyPolicy policy = ConsistencyPolicy::require)
    -> Result<LinearDaeSolution>;

// Solve a possibly HIGHER-INDEX semi-explicit linear DAE
//     x' = A x + B y + p,     0 = C x + D y + q,     [x; y](0) = [x0; y0]
// (the block layout of solve_linear_index1_dae, but with NO requirement that D be invertible).
// It is embedded as the general DAE E z' = M z + f with z = [x; y], E = diag(I_nd, 0_na),
// M = [[A, B], [C, D]], f = [p; q], solved by solve_linear_dae, then split back into x and y.
// Because higher index constrains the initial data, the FULL guess [x0; y0] is supplied and,
// under the default ConsistencyPolicy::project, projected onto the constraint manifold (so a
// merely approximate y0 guess is corrected exactly). Shapes as in solve_linear_index1_dae with
// y0 of length na; order >= 1. Non-regular pencil / shape errors are domain_error.
[[nodiscard]] auto solve_semiexplicit_dae(const Matrix& A, const Matrix& B, const Matrix& C,
                                          const Matrix& D, const std::vector<PowerSeries>& p,
                                          const std::vector<PowerSeries>& q,
                                          const std::vector<Rational>& x0,
                                          const std::vector<Rational>& y0, std::size_t order,
                                          ConsistencyPolicy policy = ConsistencyPolicy::project)
    -> Result<SemiExplicitDaeSolution>;

// ===========================================================================
// Variable-coefficient & Nonlinear DAEs (exact over Q via Hensel/Taylor lifting)
// ===========================================================================

using SeriesMatrix = std::vector<std::vector<PowerSeries>>;
using DaeOperator = std::function<Result<std::vector<PowerSeries>>(
    const std::vector<PowerSeries>&, const std::vector<PowerSeries>&)>;
using DaeConstraintOperator =
    std::function<Result<std::vector<PowerSeries>>(const std::vector<PowerSeries>&)>;

// Solve a variable-coefficient semi-explicit index-1 DAE:
//     x'(t) = A(t) x(t) + B(t) y(t) + p(t),     0 = C(t) x(t) + D(t) y(t) + q(t),     x(0) = x0
// where A, B, C, D are matrices of PowerSeries over Q and D(0) is invertible.
// Exact over Q to `order` coefficients (t^0 .. t^{order-1}).
[[nodiscard]] auto solve_variable_coeff_index1_dae(
    const SeriesMatrix& A, const SeriesMatrix& B, const SeriesMatrix& C, const SeriesMatrix& D,
    const std::vector<PowerSeries>& p, const std::vector<PowerSeries>& q,
    const std::vector<Rational>& x0, std::size_t order) -> Result<DaeSolution>;

// Solve a nonlinear semi-explicit index-1 DAE:
//     x'(t) = f(x(t), y(t)),     0 = g(x(t), y(t)),     x(0) = x0, y(0) = y0
// via exact Hensel lifting over Q. Requires consistent (x0, y0) with g(x0, y0) == 0 and
// invertible algebraic Jacobian dg_dy0 = (dg/dy)(x0, y0).
[[nodiscard]] auto solve_nonlinear_index1_dae(const DaeOperator& f, const DaeOperator& g,
                                              const Matrix& dg_dy0,
                                              const std::vector<Rational>& x0,
                                              const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution>;

// Solve a nonlinear Hessenberg index-2 DAE:
//     x'(t) = f(x(t), y(t)),     0 = h(x(t)),     x(0) = x0, y(0) = y0
// via exact Hensel lifting over Q. Requires consistent (x0, y0) with h(x0) == 0 and
// d/dt h(x)(0) == 0, and invertible index-2 decoupling matrix
// dh_dx0_df_dy0 = (dh/dx)(x0) * (df/dy)(x0, y0).
[[nodiscard]] auto solve_nonlinear_index2_dae(const DaeOperator& f,
                                              const DaeConstraintOperator& h,
                                              const Matrix& dh_dx0_df_dy0,
                                              const std::vector<Rational>& x0,
                                              const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution>;

}  // namespace nimblecas
