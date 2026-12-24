// NimbleCAS optimize module: unconstrained NUMERICAL optimization over R^n.
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] on every observer / fallible call, std::span non-owning views.
//
// ---------------------------------------------------------------------------
// HONESTY BOUNDARY (this is a NUMERICAL module — read before trusting a result)
// ---------------------------------------------------------------------------
// Everything here is IEEE-754 double-precision, LOCAL, iterative optimization.
//   * It finds a LOCAL stationary point (grad ~ 0), NOT a global minimum. There is
//     NO claim of global optimality and NO claim of exactness.
//   * Convergence is NOT guaranteed for non-convex, ill-conditioned, discontinuous,
//     or non-smooth objectives. On a convex/well-conditioned problem the methods
//     converge; elsewhere they may stall, cycle, or crawl.
//   * Results DEPEND ON THE INITIAL GUESS x0 (different basins -> different minima).
//   * Finite-difference gradients/Hessians carry discretization error O(h^2) plus
//     round-off O(eps/h); the reported gradient norm is therefore approximate.
//   * Line searches, damping, and the simplex are heuristics with tuning constants;
//     they trade robustness for guarantees.
// A run that exhausts max_iterations is NOT an error: it returns a valid
// OptimizeResult with converged == false and the best iterate found. Only genuinely
// invalid input (empty x0, or a non-finite entry / non-finite objective at the start)
// is reported as MathError::domain_error.

export module nimblecas.optimize;

import std;
import nimblecas.core;
import nimblecas.parallel;

export namespace nimblecas::optimize {

// ---------------------------------------------------------------------------
// Callable contracts.
// ---------------------------------------------------------------------------
// Objective   : x -> f(x), a scalar. x is a non-owning view valid only for the call.
// Gradient    : x -> grad f(x), an n-vector (same length as x). Optional; when absent
//               a central finite-difference gradient is used.
// HessianFn   : x -> Hessian, ROW-MAJOR n*n (H[i*n+j]). Optional; when absent a
//               finite-difference Hessian is used (from the gradient if one is given,
//               else from a second difference of the objective).
using Objective = std::function<double(std::span<const double>)>;
using Gradient  = std::function<std::vector<double>(std::span<const double>)>;
using HessianFn = std::function<std::vector<double>(std::span<const double>)>;

// Univariate scalar objective for the 1-D line minimizers (golden_section /
// brent_minimize): t -> f(t). Distinct from Objective, which takes an R^n view.
using ScalarObjective = std::function<double(double)>;

// Nonlinear-CG update rule for the conjugate direction coefficient beta.
enum class CGVariant : std::uint8_t {
    fletcher_reeves,  // beta = (g'.g') / (g.g)
    polak_ribiere,    // beta = max(0, g'.(g'-g) / (g.g))  (PR+, auto-restart)
};

// ---------------------------------------------------------------------------
// Tuning knobs. All defaults are conservative, general-purpose values.
// ---------------------------------------------------------------------------
struct Options {
    // Convergence.
    double grad_tol = 1e-6;             // stop when ||grad f||_2 <= grad_tol.
    double step_tol = 1e-12;            // stop when ||x_{k+1}-x_k||_2 <= step_tol.
    std::size_t max_iterations = 1000;  // hard cap; hitting it => converged=false.

    // Finite differences.
    double fd_step = 1e-6;              // base step h; per-coord h_i = h*max(1,|x_i|).

    // Line search (Armijo sufficient-decrease + strong-Wolfe curvature).
    double armijo_c1 = 1e-4;            // sufficient-decrease constant (0 < c1 < c2 < 1).
    double wolfe_c2 = 0.9;             // curvature constant (0.9 quasi-Newton, 0.1 CG).
    double backtrack_rho = 0.5;        // Armijo step contraction factor.
    std::size_t max_line_search = 50;  // max line-search / zoom iterations.

    // L-BFGS history length (number of (s,y) pairs retained).
    std::size_t lbfgs_memory = 10;

    // Implicit filtering stencil-scale schedule.
    double imf_h0 = 0.5;        // initial finite-difference / stencil scale.
    double imf_h_min = 1e-8;    // finest scale; the schedule halves h down to this.

    // Nelder-Mead simplex coefficients.
    double nm_reflect = 1.0;
    double nm_expand = 2.0;
    double nm_contract = 0.5;
    double nm_shrink = 0.5;
};

// ---------------------------------------------------------------------------
// Outcome of an optimization run.
// ---------------------------------------------------------------------------
struct OptimizeResult {
    std::vector<double> x;        // best iterate found.
    double fx = 0.0;              // objective at x.
    std::size_t iterations = 0;   // iterations actually performed.
    bool converged = false;       // true iff a stopping tolerance was met (NOT max-iter).
    double grad_norm = 0.0;       // ||grad f(x)||_2 (approx; 0 reported for derivative-free).
};

// Outcome of a univariate (1-D) minimization over a bracket [a, b].
struct ScalarMinimum {
    double x = 0.0;   // minimizer x* within [a, b].
    double fx = 0.0;  // objective value f(x*).
};

// ===========================================================================
// Public numerical utilities (exported: tests exercise the FD gradient directly).
// ===========================================================================

// Central finite-difference gradient of f at x with base step h. Per-coordinate step
// h_i = h * max(1, |x_i|) balances truncation vs. round-off. O(2n) evaluations.
[[nodiscard]] auto finite_difference_gradient(const Objective& f, std::span<const double> x,
                                              double h) -> std::vector<double>;

// Finite-difference Hessian (ROW-MAJOR n*n, symmetrized). If `grad` is provided the
// Hessian is a central difference of the gradient (O(2n) grad calls); otherwise it is a
// second difference of f (O(2n^2) f calls). Both carry the usual FD error.
[[nodiscard]] auto finite_difference_hessian(const Objective& f, const Gradient& grad,
                                             std::span<const double> x, double h)
    -> std::vector<double>;

// ===========================================================================
// Optimizers. Each returns Result<OptimizeResult>:
//   * domain_error  — x0 empty, or a non-finite x0 / f(x0) / grad(x0).
//   * otherwise a value (which may have converged == false on max-iter).
// A default-constructed (empty) Gradient/HessianFn selects finite differences.
// ===========================================================================

// Steepest descent with Armijo backtracking line search. Robust but linearly
// convergent; slow on ill-conditioned (elongated) valleys.
[[nodiscard]] auto gradient_descent(const Objective& f, std::span<const double> x0,
                                    const Gradient& grad = {}, Options opts = {})
    -> Result<OptimizeResult>;

// Damped Newton. Uses the Hessian (given or finite-difference); solves H p = -g by
// dense LU with partial pivoting. When H is not positive definite (or singular) a
// Levenberg-style multiple of the identity, tau*I, is added and grown until p is a
// genuine descent direction; if that fails it falls back to steepest descent. Then an
// Armijo backtracking line search globalizes the step.
[[nodiscard]] auto newton_method(const Objective& f, std::span<const double> x0, const Gradient& grad = {},
                                 const HessianFn& hess = {}, Options opts = {})
    -> Result<OptimizeResult>;

// BFGS quasi-Newton with a maintained INVERSE-Hessian approximation and strong-Wolfe
// line search. Skips the rank-2 update when the curvature condition s.y > 0 fails
// (keeps the approximation positive definite). Superlinear near the solution.
[[nodiscard]] auto bfgs(const Objective& f, std::span<const double> x0, const Gradient& grad = {},
                        Options opts = {}) -> Result<OptimizeResult>;

// Limited-memory BFGS: the two-loop recursion over the last `lbfgs_memory` (s,y)
// pairs, with the Nocedal H0 = (s.y)/(y.y) I scaling. O(n * memory) per step, no n*n
// storage — the method of choice for large n.
[[nodiscard]] auto l_bfgs(const Objective& f, std::span<const double> x0, const Gradient& grad = {},
                          Options opts = {}) -> Result<OptimizeResult>;

// Nonlinear conjugate gradient (Fletcher-Reeves or Polak-Ribiere) with strong-Wolfe
// line search, automatic restart every n steps and whenever the new direction is not a
// descent direction.
[[nodiscard]] auto conjugate_gradient(const Objective& f, std::span<const double> x0,
                                      const Gradient& grad = {},
                                      CGVariant variant = CGVariant::polak_ribiere,
                                      Options opts = {}) -> Result<OptimizeResult>;

// Nelder-Mead downhill simplex: DERIVATIVE-FREE (no gradient used or needed). Uses
// reflection / expansion / contraction / shrink on an (n+1)-vertex simplex seeded
// around x0. Robust on non-smooth / noisy objectives but only linearly convergent and
// with no stationary-point guarantee. Convergence here means the simplex's relative
// spread of objective values fell below grad_tol.
[[nodiscard]] auto nelder_mead(Objective f, std::span<const double> x0, Options opts = {})
    -> Result<OptimizeResult>;

// C.T. Kelley's IMPLICIT FILTERING (derivative-free, for NOISY / nondifferentiable
// objectives that are a smooth trend plus low-amplitude noise). At each outer step it
// forms a central finite-difference "simplex gradient" at the current stencil scale h,
// takes a BFGS-style (or steepest-descent) step, and accepts it only via an Armijo test
// that demands decrease beyond what the scale-h model predicts — so the shrinking scale
// filters the noise. On a "stencil failure" (no productive step at h) it HALVES h and
// retries, down to opts.imf_h_min. Optional box constraints [lo, hi] are honoured by
// projecting every iterate and stencil point onto the box (bound-constrained implicit
// filtering); pass empty lo/hi for the unconstrained problem.
//
// HONESTY: numerical, derivative-free, LOCAL. It suits functions with low-amplitude
// noise on a smooth trend; it filters noise through the scale schedule but gives NO
// global-optimality guarantee, and convergence depends on the noise level relative to
// the scale schedule. Non-convergence returns converged==false (not an error). Empty x0,
// non-finite inputs, a bounds/x0 length mismatch, or lo > hi all yield domain_error.
[[nodiscard]] auto implicit_filtering(const Objective& f, std::span<const double> x0,
                                      std::span<const double> lo = {},
                                      std::span<const double> hi = {}, Options opts = {})
    -> Result<OptimizeResult>;

// ===========================================================================
// Univariate (1-D) minimizers over a bracket [a, b]  (ROADMAP §7.14).
// ===========================================================================
// These minimize a UNIMODAL scalar f : [a, b] -> R. Note the DIFFERENT
// non-convergence contract from the R^n optimizers above: where those treat an
// exhausted max_iterations as a normal converged==false outcome, these
// bracketing searches follow the numeric-solver convention — a run that fails to
// shrink the bracket to `tol` within max_iter is an honest
// MathError::not_implemented, never a wrong minimizer.
//
// HONESTY: numerical, IEEE-754 double, LOCAL. They ASSUME f is unimodal on
// [a, b]; on a multimodal f they return one local minimizer with no global
// guarantee. Accuracy is tol-limited — the minimizer is bracketed to ~tol in x,
// so near a smooth minimum f is pinned only to ~tol^2. Genuinely invalid input
// (a / b / tol non-finite, tol <= 0, or a non-finite f at a bracket endpoint) is
// MathError::domain_error.

// Golden-section search: shrink [a, b] by the golden ratio each step, retaining
// the interior point with the smaller value. Guaranteed (but only linear)
// reduction; one new objective evaluation per iteration.
[[nodiscard]] auto golden_section(const ScalarObjective& f, double a, double b, double tol = 1e-8,
                                  std::size_t max_iter = 1000) -> Result<ScalarMinimum>;

// Brent's method: successive parabolic interpolation through the three best
// points where it makes progress, with a golden-section fallback that guarantees
// convergence. Superlinear on a smooth f near the minimum, robust elsewhere.
[[nodiscard]] auto brent_minimize(const ScalarObjective& f, double a, double b, double tol = 1e-8,
                                  std::size_t max_iter = 1000) -> Result<ScalarMinimum>;

// ===========================================================================
// PARALLEL + DISTRIBUTED multistart (built on nimblecas.parallel).
// ===========================================================================
// HONESTY (read before trusting a multistart result)
// ---------------------------------------------------------------------------
// Multistart runs a LOCAL optimizer (bfgs / newton / nelder_mead / ...) from many
// initial points and keeps the best. This is the standard way to attack multimodal /
// non-convex problems with local methods, but it inherits every caveat of the
// underlying local method:
//   * Each local run finds a LOCAL stationary point, NOT a global minimum. Trying more
//     starts IMPROVES THE CHANCE of finding a good/global basin but gives NO
//     global-optimality guarantee and NO exactness claim.
//   * A start whose local run ends with converged == false is NOT an error; it is a
//     valid (if unpolished) candidate and still competes for "best". Only genuinely
//     invalid input (empty x0 / non-finite entry / non-finite f(x0)) makes a start's
//     Result an error, and such starts are simply skipped in the reduction.
//   * DETERMINISM: the argmin over starts is fixed as (lowest fx, then LOWEST start
//     index). Because every local run is itself deterministic (same start -> identical
//     result), the winner is identical regardless of thread count, of serial vs.
//     parallel execution, and of how the starts are partitioned across distributed
//     shards. parallel_multistart therefore returns exactly what a serial loop with the
//     same tie-break would return.
// PRECONDITION (parallel path): the objective, gradient, Hessian and the selected local
// optimizer must be safe to INVOKE CONCURRENTLY for distinct starts (stateless or
// internally synchronised). The starts are optimized on multiple threads at once.

// Local optimizers multistart can dispatch to (see make_local_optimizer).
enum class Method : std::uint8_t {
    gradient_descent,
    newton,
    bfgs,
    l_bfgs,
    conjugate_gradient,
    nelder_mead,
};

// A local optimizer bound to its objective / derivatives / options: it maps a single
// start x0 to a Result<OptimizeResult>. This is the general "method selector" the caller
// supplies to parallel_multistart / multistart_shard; use make_local_optimizer to build
// one from a Method, or provide any custom callable with this shape.
// PRECONDITION: must be safe to invoke concurrently for distinct start points.
using LocalOptimizer = std::function<Result<OptimizeResult>(std::span<const double>)>;

// Outcome of a multistart (or shard) run.
struct MultistartResult {
    OptimizeResult best;          // best local result: lowest fx, ties broken by start index.
    std::size_t best_start = 0;   // GLOBAL index (into `starts`) of the winning start.
    std::size_t succeeded = 0;    // number of starts that produced a value (not a domain_error).
};

// Bind `method` (with the given optional gradient / Hessian / CG variant / Options) into
// a LocalOptimizer. Methods that ignore a callback simply never read it (nelder_mead uses
// neither gradient nor Hessian; only newton reads the Hessian; only conjugate_gradient
// reads the CG variant). A default-constructed Gradient/HessianFn selects finite
// differences, exactly as in the single-method entry points.
[[nodiscard]] auto make_local_optimizer(Method method, Objective f, Gradient grad = {},
                                        HessianFn hess = {},
                                        CGVariant cg_variant = CGVariant::polak_ribiere,
                                        Options opts = {}) -> LocalOptimizer;

// Run `local` from every start in `starts` IN PARALLEL (nimblecas.parallel; serial below
// the runtime's grain, or when parallel == false) and return the deterministic best
// (lowest fx, ties -> lowest start index). Starts whose local run errors are skipped.
//   * domain_error — `starts` empty, or EVERY start errored (the first/lowest-index
//     start's error code is propagated).
//   * otherwise a MultistartResult whose best_start identifies the winning start.
[[nodiscard]] auto parallel_multistart(const LocalOptimizer& local,
                                       std::span<const std::vector<double>> starts,
                                       bool parallel = true) -> Result<MultistartResult>;

// Convenience overload: pick the local method by enum instead of pre-binding a
// LocalOptimizer. Equivalent to parallel_multistart(make_local_optimizer(...), starts).
[[nodiscard]] auto multistart(Method method, Objective f,
                              std::span<const std::vector<double>> starts, Gradient grad = {},
                              HessianFn hess = {},
                              CGVariant cg_variant = CGVariant::polak_ribiere, Options opts = {},
                              bool parallel = true) -> Result<MultistartResult>;

// DISTRIBUTED shard entry point (stateless, pure — safe to map across processes / nodes
// via SGE, Ray, etc.). Runs `local` over ONLY this shard's subset of starts, namely every
// starts[i] with i % num_shards == shard_index, and returns THIS shard's best local result
// with best_start set to the GLOBAL index. A driver then takes reduce_shards over the
// per-shard results to recover the global winner — identical to a single-process
// parallel_multistart over the same starts, for any num_shards.
//   * domain_error — num_shards == 0, shard_index >= num_shards, `starts` empty, this
//     shard was assigned no starts, or every assigned start errored.
[[nodiscard]] auto multistart_shard(const LocalOptimizer& local,
                                    std::span<const std::vector<double>> starts,
                                    std::size_t shard_index, std::size_t num_shards,
                                    bool parallel = true) -> Result<MultistartResult>;

// Driver reduction over per-shard MultistartResults: the global argmin (lowest fx, ties
// -> smallest GLOBAL best_start). Order-independent — the shards may be gathered in any
// order — because best_start values are disjoint across shards, so the (fx, best_start)
// order is total. `succeeded` in the result is the sum across shards. Empty span ->
// domain_error.
[[nodiscard]] auto reduce_shards(std::span<const MultistartResult> shard_results)
    -> Result<MultistartResult>;

}  // namespace nimblecas::optimize
