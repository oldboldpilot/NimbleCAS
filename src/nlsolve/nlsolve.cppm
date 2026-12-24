// NimbleCAS nlsolve module: iterative methods for nonlinear systems F(x)=0 in R^n
// (C.T. Kelley, "Iterative Methods for Linear and Nonlinear Equations" / "Solving
// Nonlinear Equations with Newton's Method"). ROADMAP §7.14 — the numeric counterpart
// to nimblecas.optimize (minimization).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] throughout.
//
// ---------------------------------------------------------------------------
// HONESTY BOUNDARY — read before trusting a result.
// ---------------------------------------------------------------------------
// This is a NUMERIC module: every quantity is an IEEE-754 double and every method is
// LOCALLY convergent. Concretely:
//   * Newton's method is LOCALLY quadratically convergent near a SIMPLE root (nonsingular
//     Jacobian); it is NOT globally convergent. From a poor initial guess plain Newton
//     can diverge — the Armijo line search (opts.line_search, on by default) is what
//     turns most such runs into progress, and even it can stall.
//   * chord / Shamanskii / Broyden / Newton-Krylov (JFNK) are APPROXIMATE Newton
//     variants: they trade Jacobian accuracy for cost and are only locally convergent,
//     typically superlinearly (or linearly for the chord method).
//   * Finite-difference Jacobians and Jacobian-vector products add TRUNCATION error on
//     top of rounding; an analytic Jacobian is always more accurate when available.
//   * Anderson acceleration accelerates a fixed-point map g(x)=x; it is a heuristic with
//     no global guarantee and can diverge if the map is not (locally) contractive.
//   * Levenberg-Marquardt finds a STATIONARY point of ||F(x)||^2, which need not be a
//     global minimiser and need not have F=0.
// Results depend on the initial guess. NO exactness and NO global-convergence claims are
// made anywhere. Failure policy:
//   * Non-finite inputs (x0), or F/g/Jacobian returning a wrong-dimension or non-finite
//     value at the START point, or an empty system -> MathError::domain_error.
//   * Options that make no sense (tol negative or NaN, fd_step not positive and finite,
//     armijo_reduction outside (0, 1), armijo_alpha negative or not finite) ->
//     MathError::domain_error.
//   * More than kMaxDenseUnknowns unknowns for a method that stores a dense matrix, more
//     than kMaxDenseEntries Jacobian entries, max_iter above kMaxIterations or
//     max_backtrack above kMaxBacktrack -> MathError::not_implemented.
//   * Running out of iterations, stagnation (line-search collapse), or a singular
//     Jacobian encountered mid-iteration -> a VALID Result carrying converged=false
//     (NOT an error): the best iterate found is returned with its residual norm.
//
// Dense linear steps go to the service of nimblecas.port.linear_solver; every function that needs it returns
// not_implemented when there is none. The restarted GMRES(m) of newton_krylov is part of this module.

export module nimblecas.nlsolve;

import std;
import nimblecas.core;
import nimblecas.parallel;  // deterministic fork-join runtime (TBB/standard library/serial)

// ===========================================================================
// Public types.
// ===========================================================================
export namespace nimblecas::nlsolve {

// A residual map F : R^n -> R^m, evaluated at the point given as a span. For the
// square-system solvers (newton, chord, shamanskii, broyden, newton_krylov) m == n.
// For a fixed-point map (anderson) it returns g(x) with m == n. For least squares
// (levenberg_marquardt) m may exceed n. The callable MUST NOT retain the span.
using ResidualFn = std::function<std::vector<double>(std::span<const double>)>;

// An analytic Jacobian J : R^n -> R^{m x n}, returned DENSE and ROW-MAJOR: entry
// (i, j) = dF_i/dx_j lives at index i*n + j, so the returned vector has size m*n.
using JacobianFn = std::function<std::vector<double>(std::span<const double>)>;

// Outcome of a solve. `x` is the best iterate found (always populated on a non-error
// return, even when converged == false). `residual_norm` is ||F(x)||_2 at that iterate.
struct SolveResult {
    std::vector<double> x;            // best iterate located
    double residual_norm{0.0};          // ||F(x)||_2 there
    std::size_t iterations{0};          // outer iterations performed
    bool converged{false};              // did the stopping test pass?
    std::size_t function_evals{0};      // number of F/g evaluations (diagnostics)
};

// Shared tuning knobs. Sensible defaults are provided; the globalisation (Armijo line
// search) is ON by default because plain Newton is not globally convergent.
struct Options {
    double tol{1e-10};                  // absolute stopping tolerance on ||F||_2
    std::size_t max_iter{100};          // maximum outer iterations
    double fd_step{1e-7};               // base finite-difference step (relative-scaled)
    bool central_diff{false};           // central (2 evals/col) vs forward FD Jacobian
    bool line_search{true};             // Armijo backtracking on ||F|| (globalisation)
    double armijo_alpha{1e-4};          // sufficient-decrease parameter
    double armijo_reduction{0.5};       // backtracking step-length factor in (0,1)
    std::size_t max_backtrack{30};      // maximum backtracking halvings per step
};

// Sizes beyond these are refused rather than allocated or run.
inline constexpr std::size_t kMaxDenseUnknowns = 2000;
inline constexpr std::size_t kMaxDenseEntries = 4'000'000;
inline constexpr std::size_t kMaxIterations = 100'000;
inline constexpr std::size_t kMaxBacktrack = 200;

// Which Broyden rank-1 update to apply to the approximate inverse Jacobian.
enum class BroydenVariant : std::uint8_t { good, bad };

// ===========================================================================
// Public API.
// ===========================================================================

// --- finite-difference Jacobian (exposed for verification / callers) --------

// Dense forward (default) or central finite-difference Jacobian of F at x, ROW-MAJOR
// with m = |F(x)| rows and n = |x| columns. Non-finite x, or a non-finite / mismatched
// F evaluation, yields domain_error. Carries O(step) (forward) or O(step^2) (central)
// truncation error — see the module honesty note.
[[nodiscard]] auto finite_difference_jacobian(const ResidualFn& F, std::span<const double> x,
                                              double step = 1e-7, bool central = false)
    -> Result<std::vector<double>>;

// --- Newton (full) ----------------------------------------------------------

// Newton's method with a finite-difference Jacobian. Locally quadratically convergent
// near a simple root; globalised by the Armijo line search (opts.line_search).
[[nodiscard]] auto newton(const ResidualFn& F, std::span<const double> x0,
                          const Options& opts = {}) -> Result<SolveResult>;

// Newton's method with a user-supplied analytic Jacobian (more accurate than FD).
[[nodiscard]] auto newton(const ResidualFn& F, const JacobianFn& J,
                          std::span<const double> x0, const Options& opts = {})
    -> Result<SolveResult>;

// One equation f(x) = 0.
struct ScalarResult {
    double x{0.0};
    double residual{0.0};       // |f(x)|
    std::size_t iterations{0};
    bool converged{false};
};

// newton for one unknown: the same steps with the same rounding, and no memory from the heap, for callers
// that solve one equation per step of a long loop. An empty `slope` stands for finite differences.
[[nodiscard]] auto newton_scalar(const std::function<double(double)>& f, const std::function<double(double)>& slope,
                                 double x0, const Options& opts = {}) -> Result<ScalarResult>;

// --- chord (frozen Jacobian) ------------------------------------------------

// The chord method: the Jacobian is formed ONCE at x0 and reused for every step. Cheap
// per iteration but only linearly convergent.
[[nodiscard]] auto chord(const ResidualFn& F, std::span<const double> x0,
                         const Options& opts = {}) -> Result<SolveResult>;

[[nodiscard]] auto chord(const ResidualFn& F, const JacobianFn& J,
                         std::span<const double> x0, const Options& opts = {})
    -> Result<SolveResult>;

// --- Shamanskii (Jacobian reused for m steps) -------------------------------

// The Shamanskii method: the Jacobian is refreshed every `m` steps (m == 1 recovers
// Newton; m -> infinity recovers the chord method). Superlinear for small m > 1.
[[nodiscard]] auto shamanskii(const ResidualFn& F, std::span<const double> x0,
                              std::size_t m, const Options& opts = {})
    -> Result<SolveResult>;

[[nodiscard]] auto shamanskii(const ResidualFn& F, const JacobianFn& J,
                              std::span<const double> x0, std::size_t m,
                              const Options& opts = {}) -> Result<SolveResult>;

// --- Broyden (quasi-Newton, rank-1 inverse update) --------------------------

// Broyden's method maintaining an approximate INVERSE Jacobian H (seeded from the FD
// Jacobian at x0, or the identity if that is singular) and updating it by a rank-1
// correction each step. `good` uses the Sherman-Morrison inverse update; `bad` uses the
// (often less robust) alternative. Locally superlinearly convergent.
[[nodiscard]] auto broyden(const ResidualFn& F, std::span<const double> x0,
                           const Options& opts = {},
                           BroydenVariant variant = BroydenVariant::good)
    -> Result<SolveResult>;

// --- Newton-Krylov (JFNK) ---------------------------------------------------

// Jacobian-FREE Newton-Krylov: each Newton step is solved inexactly by an inner GMRES(m)
// that never forms the Jacobian, using finite-difference Jacobian-vector products
// Jv ~= (F(x+eps v) - F(x))/eps. The inner tolerance eta_k is chosen adaptively by the
// Eisenstat-Walker "Choice 2" forcing term (with the standard safeguards) to avoid
// oversolving the linear system far from the root. Globalised by the Armijo line search.
// `krylov_dim` is the GMRES restart length m.
[[nodiscard]] auto newton_krylov(const ResidualFn& F, std::span<const double> x0,
                                 const Options& opts = {}, std::size_t krylov_dim = 30)
    -> Result<SolveResult>;

// --- Anderson acceleration (fixed-point g(x) = x) ---------------------------

// Anderson acceleration for a fixed-point iteration x <- g(x) (Kelley / Walker-Ni),
// mixing over a window of the last `window` residuals f = g(x) - x via a small
// least-squares problem. `window == 0` degenerates to plain Picard iteration. Accelerates
// linearly-convergent fixed points; it is a heuristic with no global guarantee.
[[nodiscard]] auto anderson(const ResidualFn& g, std::span<const double> x0,
                            std::size_t window = 5, const Options& opts = {})
    -> Result<SolveResult>;

// Levenberg-Marquardt for the nonlinear least-squares problem min ||F(x)||^2, where F may
// be over-determined (|F(x)| = m >= n). The damping lambda interpolates between the
// Gauss-Newton step (small lambda) and scaled gradient descent (large lambda); it is
// grown on rejected steps and shrunk on accepted ones. Uses a finite-difference Jacobian.
// Finds a STATIONARY point of the cost, which need not be a global minimiser or a root.
[[nodiscard]] auto levenberg_marquardt(const ResidualFn& F, std::span<const double> x0,
                                       const Options& opts = {}, double lambda0 = 1e-3)
    -> Result<SolveResult>;

// Levenberg-Marquardt with a user-supplied analytic Jacobian J : R^n -> R^{m x n}
// (row-major). More accurate than the finite-difference variant.
[[nodiscard]] auto levenberg_marquardt(const ResidualFn& F, const JacobianFn& J,
                                       std::span<const double> x0, const Options& opts = {},
                                       double lambda0 = 1e-3) -> Result<SolveResult>;

// ===========================================================================
// PARALLEL + DISTRIBUTED multistart (ROADMAP §7 acceleration layer).
// ---------------------------------------------------------------------------
// ADDITIVE: none of the solvers above change. This layer runs an EXISTING solver
// (newton / broyden / chord / ... — the caller picks) from MANY starting points and
// keeps the single best result, using nimblecas.parallel for the fan-out.
//
// HONESTY BOUNDARY — read before trusting a multistart result.
//   * Nonlinear solving is NUMERIC with LOCAL convergence (see the module header). A
//     multistart sweep only improves the CHANCE of locating a root of a system with
//     several solutions by seeding the local solver from many basins; it is NOT a global
//     solver and gives NO guarantee that a root exists or was found. If nothing converges
//     the layer still returns a value: the smallest-residual iterate it saw.
//   * converged == false is a RESULT, not an error. An individual start that hits a hard
//     domain_error (e.g. a non-finite start, or F breaking down at the start point) is
//     simply not a candidate; only if NO start yields a value does the whole sweep report
//     domain_error.
//   * The reduction is DETERMINISTIC. Candidates are ordered by a fixed TOTAL order —
//     (converged desc, residual_norm asc, then lowest GLOBAL start index) — so the answer
//     is bit-identical regardless of thread count, backend (tbb/std/serial), or how the
//     starts are partitioned across distributed shards. It equals the serial sweep over
//     the same starts, and reducing per-shard results equals the single-process sweep
//     (partition independence), because the winner is the global optimum of that total
//     order and the globally-best start is, a fortiori, the best within whichever shard
//     owns it. Ties never depend on scheduling: the global start index is unique.
//
// CONCURRENCY PRECONDITION: F and the chosen solver are invoked concurrently for distinct
// starts, so both callables MUST be safe to call from multiple threads at once (stateless
// or internally synchronised). Each start is solved independently over its own point; the
// per-start numeric result is identical to solving it in isolation.
// ===========================================================================

// A solver adaptor: (F, x0, opts) -> Result<SolveResult>. Bind any solver above whose
// square-system signature matches, e.g. newton or broyden:
//   Solver s = [](const ResidualFn& F, std::span<const double> x0, const Options& o) {
//                  return broyden(F, x0, o); };
using Solver =
    std::function<Result<SolveResult>(const ResidualFn&, std::span<const double>, const Options&)>;

// Default solver used when the caller does not pass one: finite-difference Newton.
//
// A function-local static, not a namespace-scope object. Constructing a std::function
// allocates, and an allocation failure during dynamic initialisation happens before main --
// where nothing can catch it, and where this library has no way to report a MathError. On
// first use it is at least inside the program.
[[nodiscard]] inline auto default_solver() -> const Solver& {
    static const Solver s =
        [](const ResidualFn& F, std::span<const double> x0, const Options& o)
        -> Result<SolveResult> { return newton(F, x0, o); };
    return s;
}

// A shard's best result over its subset of starts. `start_index` is the GLOBAL index of
// the winning start (carried so a distributed driver can reproduce the exact tie-break
// when reducing across shards). `valid == false` means the subset produced no candidate
// (empty subset, or every start errored), in which case `result` is unspecified.
struct MultistartResult {
    SolveResult result{};
    std::size_t start_index{0};
    bool valid{false};
};


// Run `solver` from EVERY start in `starts` in parallel and return the deterministic best:
// the converged root of smallest residual (ties broken by lowest start index), or — if
// nothing converged — the smallest-residual iterate seen. Bit-identical to the serial
// sweep over the same starts, for any thread count / backend. Returns domain_error only
// when no start produced a value at all (e.g. empty `starts`, or all starts errored).
// `grain` forwards to the parallel runtime (1 = one task per start; the backend chunks).
[[nodiscard]] auto parallel_multistart(const ResidualFn& F,
                                       std::span<const std::vector<double>> starts,
                                       const Options& opts = {},
                                       const Solver& solver = default_solver(),
                                       std::size_t grain = 1) -> Result<SolveResult>;

// DISTRIBUTED shard entrypoint: a stateless PURE function returning THIS shard's best
// result over its subset of `starts` (the global indices i with i % num_shards ==
// shard_index). Intended to run one-per-worker under SGE / Ray / etc.; a driver collects
// the MultistartResults and calls reduce_multistart to obtain the final answer. Returns an
// invalid MultistartResult when the shard spec is degenerate (num_shards == 0 or
// shard_index >= num_shards) or its subset produced no candidate.
[[nodiscard]] auto multistart_shard(const ResidualFn& F,
                                    std::span<const std::vector<double>> starts,
                                    std::size_t shard_index, std::size_t num_shards,
                                    const Options& opts = {},
                                    const Solver& solver = default_solver()) -> MultistartResult;

// Driver-side reduction over shard results, using the SAME deterministic total order as
// the single-process sweep. Because shards partition the starts (disjoint global indices)
// and each shard reports its own best, folding the shard bests reproduces the global best
// exactly — the sweep is partition-independent. Returns domain_error when no shard yielded
// a candidate.
[[nodiscard]] auto reduce_multistart(std::span<const MultistartResult> shard_results)
    -> Result<SolveResult>;
}  // namespace nimblecas::nlsolve
