// NimbleCAS numeric linear programming: primal-dual interior-point method (ROADMAP 7.22).
// @author Olumuyiwa Oluwasanmi
//
// Solves the standard-form linear program
//
//     minimize  c . x   subject to  A x = b,  x >= 0,
//
// by a **Mehrotra predictor-corrector primal-dual path-following** interior-point
// method. This is the NUMERICAL companion to the exact-rational Simplex in
// `nimblecas.lp`: where that solver pivots in closed rational arithmetic and reports a
// vertex as an exact `p/q`, an interior-point method is inherently iterative — it walks
// the central path driving the duality measure mu = (x . s)/n toward zero — and so it
// runs in floating point (`double`). The trade is deliberate: Simplex is exact but its
// worst case is exponential in the number of constraints; the interior-point method
// converges in a small, roughly problem-size-independent number of Newton iterations,
// which is the right tool for large models. The two are siblings, not rivals.
//
// -------------------------------------------------------------------------------------
// Honesty boundary (Rule 32)
// -------------------------------------------------------------------------------------
// Results here are accurate to a tolerance, NOT exact rationals. `solve_ipm` returns
// `IpmStatus::optimal` only after the primal residual ||A x - b||, the dual residual
// ||A^T y + s - c||, and the duality measure mu are ALL below `tolerance` — the small
// duality gap is what certifies optimality (weak duality: c^T x - b^T y = x . s = n*mu,
// so a tiny mu bounds the distance from the true optimum). The reported `objective`,
// `x`, and `y` are therefore correct to about `tolerance`, and a caller must not read
// them as exact. When the iteration cap is reached without meeting all three criteria
// and without a certificate, we do NOT invent a plausible "optimal": we return
// `MathError::not_implemented` (the closest honest variant in `MathError` for a genuine
// failure to converge; the enum has no dedicated `no_convergence`). `infeasible` and
// `unbounded` are reported only with a certificate (see below), never because an iterate
// is large.
//
// -------------------------------------------------------------------------------------
// The method
// -------------------------------------------------------------------------------------
// State: primal x > 0 (length n), dual multipliers y (length m, free), dual slacks
// s > 0 (length n). The perturbed KKT conditions of the central path are
//
//     A x = b,   A^T y + s = c,   x_i s_i = mu,   x, s >= 0.
//
// Each iteration applies one Newton step, reduced to the **normal equations**
//
//     (A D A^T) dy = r,     D = diag(x / s)  (m x m, symmetric positive definite),
//
// solved by a dense **Cholesky factorization written inline in this module** (no
// external double-Cholesky is assumed). From dy: ds = r_d - A^T dy and
// dx = -D ds + r_xs / s. Mehrotra's scheme takes an affine (predictor) step with
// target mu = 0, derives a centering parameter sigma = (mu_aff / mu)^3 from the
// affine step lengths, then a corrector step whose complementarity target is
// -x_i s_i + sigma*mu - dx_aff_i * ds_aff_i (the second-order term is Mehrotra's
// correction). A **fraction-to-the-boundary** rule scales the step so x, s stay
// strictly positive. The same D — and hence the same Cholesky factor — serves both the
// predictor and corrector solves, so we factor once per iteration and solve twice.
//
// A Mehrotra-style starting point (computed from A A^T, reusing the same solver with
// D = I) places the initial iterate well inside the positive orthant; if that AA^T
// system is not factorable the solver falls back to x = s = 1, y = 0.
//
// Every fallible step returns via `Result` (Rule 32): dimension/domain checks up front,
// a Cholesky breakdown or non-convergence as an honest `MathError`.

export module nimblecas.ipm;

import std;
import nimblecas.core;

export namespace nimblecas {

// The largest m * m * n solve_ipm accepts: one iteration costs that many multiplications.
inline constexpr std::size_t kMaxIpmWork = 200'000'000;

// Outcome classification. `optimal` is gap-certified to `tolerance`. `infeasible` comes with
// a Farkas certificate and `unbounded` with a feasible point and a cost-decreasing ray, both
// checked to a relative tolerance of 1e-9.
enum class IpmStatus : std::uint8_t { optimal, infeasible, unbounded };

// The result of a solved LP. On `optimal`, `objective` is c . x (accurate to about the
// solve tolerance), `x` is the primal optimum (length n), and `y` is the dual optimum /
// shadow prices (length m). On `infeasible` / `unbounded`, `objective` is 0 and `x`,
// `y` are empty — they are not meaningful.
struct IpmSolution {
    IpmStatus status;
    double objective;
    std::vector<double> x;
    std::vector<double> y;
};

// Solve  min c . x  s.t.  A x = b, x >= 0  with A an m x n matrix (m constraints, n
// variables), b of length m, c of length n. Dimensions are derived as m = A.size() and
// n = c.size().
//
// Domain errors (MathError::domain_error): m == 0 or n == 0; a ragged A (some row's
// width != n); b.size() != m; or any non-finite entry in A, b, or c.
//
// On success `IpmStatus::optimal` is returned once the primal residual, dual residual,
// and duality measure mu are all below the internal tolerance (1e-9). The size of an
// iterate decides nothing, since a legitimate solution may be large. If the iteration cap is
// reached with neither convergence nor a certificate, or m * m * n exceeds kMaxIpmWork,
// `MathError::not_implemented` is returned to signal
// an honest failure to converge (see the header's honesty boundary). A Cholesky
// breakdown on the normal equations (numerically rank-deficient A) likewise surfaces as
// `MathError::not_implemented` rather than a fabricated answer.
[[nodiscard]] auto solve_ipm(const std::vector<std::vector<double>>& A,
                             const std::vector<double>& b,
                             const std::vector<double>& c) -> Result<IpmSolution>;

}  // namespace nimblecas
