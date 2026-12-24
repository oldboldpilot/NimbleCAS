// NimbleCAS nonlinear/higher-index differential-algebraic equations (DAE).
// @author Olumuyiwa Oluwasanmi
//
// Companion to nimblecas.dae (which is scoped to LINEAR constant-coefficient DAEs).
// This module handles NONLINEAR F(t, x, x') = 0 systems, in three tiers of decreasing
// exactness:
//
//   1. solve_semiexplicit_nonlinear_series — EXACT power series over Q for the
//      semi-explicit form x' = f(x,y,t), 0 = g(x,y,t). RESTRICTED (honestly, not
//      silently): dg/dy must be a CONSTANT rational matrix (i.e. g is affine in y with
//      x/t-independent coefficients — g = A y + h(x,t)); f, g may only be built from
//      +, *, integer powers (positive or negative), exp, and ln. Anything outside that
//      (a non-constant dg/dy, a fractional/symbolic exponent, sin/cos/..., a floating
//      literal) is rejected with MathError::not_implemented rather than guessed at.
//      Under those conditions the reduction y' = -A^{-1}(dg/dx f + dg/dt) is exact, and
//      the result is verified by checking g == 0 to the requested truncation order.
//
//   2. analyze_structure — a structural (Pantelides-style) index/consistency analysis:
//      symbolically differentiate the whole residual system, sweep by sweep, until the
//      bipartite incidence between equations and derivative symbols admits a perfect
//      matching (Kuhn's algorithm), or max_index sweeps are exhausted
//      (MathError::not_implemented). This is a SIMPLER, non-minimal variant of
//      Pantelides (it differentiates the whole most-recent batch rather than selecting
//      the minimal unmatched subset), so it can over-differentiate relative to the
//      textbook algorithm, but every equation/symbol relation it reports is exact
//      symbolic differentiation, and it never claims an index it has not verified by
//      matching.
//
//   3. consistent_initial_values / solve_nonlinear_dae — NUMERICAL. Given a candidate
//      state x (held fixed) and a derivative guess, consistent_initial_values solves
//      the augmented (index-reduced) system from analyze_structure for the derivative
//      levels via Newton (nlsolve), so xdot (and the internal higher derivatives used
//      only to satisfy the chain rule) is exact only in the sense of solving that
//      nonlinear system to nlsolve's tolerance — non-convergence is reported as
//      MathError::not_converged, never as a silently-approximate answer.
//      solve_nonlinear_dae time-steps an implicit Euler / BDF-2 scheme on the ORIGINAL
//      residuals; it is HONEST about its own limits and refuses (not_implemented) any
//      system whose structural_index != 1, because reliably stabilising the trajectory
//      of a higher-index system needs projection/dummy-derivative machinery this module
//      does not implement. Every Newton non-convergence, or post-step residual drift
//      beyond opts.constraint_tol, is reported as MathError::not_converged rather than
//      accepted as a state.

export module nimblecas.daenl;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.nlsolve;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.powerseries;
import nimblecas.ode;
import nimblecas.dae;

export namespace nimblecas::daenl {

// A nonlinear DAE residual system F(t, x, x') = 0: residuals[i] is an Expr over the
// symbols vars (the state x) and ders (the corresponding x', matched positionally:
// ders[j] is the symbol standing for d(vars[j])/dt) plus the independent variable
// `time`. residuals, vars, and ders must have equal length.
struct DaeSystem {
    std::vector<Expr> residuals;
    std::vector<std::string> vars;
    std::vector<std::string> ders;
    std::string time{"t"};
};

// Result of the structural sweep: structural_index is (differentiation sweeps + 1);
// diff_count[j] is how many times original equation j was differentiated;
// augmented_residuals is the full accumulated equation set (original + all
// differentiated batches) whose incidence against the derivative-symbol columns
// admitted a perfect matching.
struct StructuralInfo {
    std::size_t structural_index{0};
    std::vector<std::size_t> diff_count;
    std::vector<Expr> augmented_residuals;
};

// A max_index above 8, or more than 64 equations, is not_implemented: every sweep
// differentiates the whole last batch and the expressions grow with each one.
[[nodiscard]] auto analyze_structure(const DaeSystem& sys, std::size_t max_index = 3)
    -> Result<StructuralInfo>;

struct NlDaeOptions {
    std::size_t max_index{3};
    std::size_t bdf_order{2};
    double constraint_tol{1e-8};
    nlsolve::Options newton{};
};

struct NlDaeSolution {
    std::vector<double> times;
    std::vector<std::vector<double>> states;  // states[k] is x at times[k] (length n)
    std::size_t structural_index{0};
    bool initial_guess_consistent{false};
};

// Fix x = x_guess and solve for a consistent derivative (and, internally, any higher
// derivative levels the structural analysis needs) via Newton on the index-reduced
// system. Returns (x_guess unchanged, the corrected xdot).
[[nodiscard]] auto consistent_initial_values(const DaeSystem& sys,
                                             std::span<const double> x_guess,
                                             std::span<const double> xdot_guess, double t0,
                                             const NlDaeOptions& opts = {})
    -> Result<std::pair<std::vector<double>, std::vector<double>>>;

// Time-step F(t, x, x') = 0 from t0 to t1 over `steps` equal steps by implicit Euler
// (bdf_order == 1) or BDF-2 (bdf_order == 2, falling back to Euler for the first step).
// Only structural_index == 1 systems are integrated; anything else is
// MathError::not_implemented (see module header), as is steps * n above 2^22.
[[nodiscard]] auto solve_nonlinear_dae(const DaeSystem& sys, std::span<const double> x0_guess,
                                       std::span<const double> xdot0_guess, double t0,
                                       double t1, std::uint64_t steps,
                                       const NlDaeOptions& opts = {}) -> Result<NlDaeSolution>;

// EXACT power-series solution of the semi-explicit nonlinear DAE x' = f(x,y,t),
// 0 = g(x,y,t), x(0) = x0, y(0) = y0. See the module header for the (honestly stated)
// restrictions on f and g.
[[nodiscard]] auto solve_semiexplicit_nonlinear_series(
    const std::vector<Expr>& f, const std::vector<Expr>& g, const std::vector<std::string>& xvars,
    const std::vector<std::string>& yvars, std::string_view time, const std::vector<Rational>& x0,
    const std::vector<Rational>& y0, std::size_t order) -> Result<DaeSolution>;

}  // namespace nimblecas::daenl
