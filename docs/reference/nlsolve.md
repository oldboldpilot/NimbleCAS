# `nimblecas.nlsolve` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/nlsolve/nlsolve.cppm`

**C.T. Kelley iterative solvers** for a nonlinear system `F(x) = 0` in `Rⁿ`
(ROADMAP §7.14) — the numeric counterpart to minimization. This is a
**NUMERIC** module: every quantity is an IEEE-754 `double` and every method is
only **LOCALLY convergent**. Newton's method is locally *quadratically*
convergent near a **simple root** (nonsingular Jacobian) but is **not** globally
convergent; the approximate-Newton variants (chord, Shamanskii, Broyden,
Newton–Krylov) trade Jacobian accuracy for cost and converge at best
superlinearly (linearly for the chord method). Finite-difference Jacobians and
Jacobian–vector products add **truncation error** on top of rounding — an
analytic Jacobian is always more accurate when available. **No exactness and no
global-convergence claims are made anywhere**, and every result depends on the
initial guess. Running out of iterations, a line-search stall, or a mid-iteration
singular Jacobian is **not** an error: it returns a valid `SolveResult` carrying
`converged == false` and the best iterate found.

```cpp
import nimblecas.nlsolve;   // namespace nimblecas::nlsolve
```

Depends on [`core`](core.md) only. The module is self-contained: it implements
its own dense Gaussian-elimination linear solver and a compact restarted
GMRES(m), so no external linear-algebra dependency is pulled in.

## The exact-vs-numerical boundary

Nothing here is exact. Concretely:

- **Newton** is locally quadratically convergent near a simple root and diverges
  from a poor start unless globalised. The **Armijo line search**
  (`Options::line_search`, **on by default**) is what turns most such runs into
  progress — and even it can stall.
- **chord / Shamanskii / Broyden / Newton–Krylov (JFNK)** are approximate-Newton
  variants: only locally convergent, typically superlinearly (linearly for
  chord).
- **Anderson acceleration** accelerates a fixed-point map `g(x) = x`. It is a
  heuristic with **no global guarantee** and can diverge if the map is not
  (locally) contractive.
- **Levenberg–Marquardt** finds a **stationary point** of `||F(x)||²`, which need
  not be a global minimiser and **need not have `F = 0`**.

## API

Everything below lives in `namespace nimblecas::nlsolve`.

### Callable and result types

```cpp
using ResidualFn = std::function<std::vector<double>(std::span<const double>)>;
using JacobianFn = std::function<std::vector<double>(std::span<const double>)>;

struct SolveResult {
    std::vector<double> x{};            // best iterate located
    double residual_norm{0.0};          // ||F(x)||_2 there
    std::size_t iterations{0};          // outer iterations performed
    bool converged{false};              // did the stopping test pass?
    std::size_t function_evals{0};      // number of F/g evaluations (diagnostics)
};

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

enum class BroydenVariant : std::uint8_t { good, bad };
```

| Type | Notes |
| :--- | :--- |
| `ResidualFn` | The residual map `F : Rⁿ → Rᵐ`, evaluated at the point given as a span. For the square solvers (`newton`, `chord`, `shamanskii`, `broyden`, `newton_krylov`) `m == n`; for `anderson` it is the fixed-point map `g(x)` with `m == n`; for `levenberg_marquardt` `m` may exceed `n`. The callable **must not retain the span**. |
| `JacobianFn` | An analytic Jacobian `J : Rⁿ → R^{m×n}`, returned **DENSE and ROW-MAJOR**: entry `(i, j) = ∂Fᵢ/∂xⱼ` lives at index `i*n + j`, so the returned vector has size `m*n`. |
| `SolveResult` | Outcome of a solve. `x` is the best iterate found (always populated on a non-error return, even when `converged == false`); `residual_norm` is `||F(x)||₂` there. |
| `Options` | Shared tuning knobs. The Armijo line search is **on by default** because plain Newton is not globally convergent. |
| `BroydenVariant` | Which Broyden rank-1 update to apply to the approximate inverse Jacobian. |

### Finite-difference Jacobian

```cpp
[[nodiscard]] auto finite_difference_jacobian(const ResidualFn& F, std::span<const double> x,
                                              double step = 1e-7, bool central = false)
    -> Result<std::vector<double>>;
```

Dense forward (default) or central finite-difference Jacobian of `F` at `x`,
**ROW-MAJOR** with `m = |F(x)|` rows and `n = |x|` columns. Column `j` perturbs
`xⱼ` by a relative step `h = step*(1 + |xⱼ|)` (which avoids a zero increment at
`xⱼ == 0`). Carries `O(step)` (forward) or `O(step²)` (central) truncation error.
A non-positive or non-finite `step`, non-finite `x`, or a non-finite / wrong-dimension `F` evaluation, yields
`domain_error`. Exposed for verification and for callers who want the estimate
directly.

### Newton (full Jacobian every step)

```cpp
[[nodiscard]] auto newton(const ResidualFn& F, std::span<const double> x0,
                          const Options& opts = {}) -> Result<SolveResult>;

[[nodiscard]] auto newton(const ResidualFn& F, const JacobianFn& J,
                          std::span<const double> x0, const Options& opts = {})
    -> Result<SolveResult>;
```

Newton's method: the linear step `J s = −F` is solved by dense Gaussian
elimination with partial pivoting. Locally quadratically convergent near a simple
root; globalised by the Armijo line search. The first overload estimates `J` by
finite differences (those inner evaluations are counted in
`SolveResult::function_evals`); the second uses your analytic `J`, which is more
accurate.

### chord (Jacobian frozen at `x0`)

```cpp
[[nodiscard]] auto chord(const ResidualFn& F, std::span<const double> x0,
                         const Options& opts = {}) -> Result<SolveResult>;

[[nodiscard]] auto chord(const ResidualFn& F, const JacobianFn& J,
                         std::span<const double> x0, const Options& opts = {})
    -> Result<SolveResult>;
```

The chord method forms the Jacobian **once** at `x0` and reuses it for every
step. Cheap per iteration but only **linearly** convergent.

### Shamanskii (Jacobian refreshed every `m` steps)

```cpp
[[nodiscard]] auto shamanskii(const ResidualFn& F, std::span<const double> x0,
                              std::size_t m, const Options& opts = {})
    -> Result<SolveResult>;

[[nodiscard]] auto shamanskii(const ResidualFn& F, const JacobianFn& J,
                              std::span<const double> x0, std::size_t m,
                              const Options& opts = {}) -> Result<SolveResult>;
```

Refreshes the Jacobian every `m` steps: `m == 1` recovers Newton, `m → ∞`
recovers the chord method, and small `m > 1` is superlinear. `m == 0` is treated
as `m == 1` (Newton).

### Broyden (quasi-Newton, rank-1 inverse update)

```cpp
[[nodiscard]] auto broyden(const ResidualFn& F, std::span<const double> x0,
                           const Options& opts = {},
                           BroydenVariant variant = BroydenVariant::good)
    -> Result<SolveResult>;
```

Maintains an approximate **inverse** Jacobian `H` (seeded from the FD Jacobian at
`x0`, or the identity when that seed is singular) and updates it by a rank-1
correction each step. `BroydenVariant::good` uses the Sherman–Morrison inverse
update; `BroydenVariant::bad` uses the (often less robust) alternative. Locally
superlinearly convergent.

### Newton–Krylov (JFNK, matrix-free)

```cpp
[[nodiscard]] auto newton_krylov(const ResidualFn& F, std::span<const double> x0,
                                 const Options& opts = {}, std::size_t krylov_dim = 30)
    -> Result<SolveResult>;
```

Jacobian-**free** Newton–Krylov: each Newton step is solved inexactly by an inner
GMRES(m) that never forms the Jacobian, using finite-difference Jacobian–vector
products `Jv ≈ (F(x + εv) − F(x))/ε`. The inner tolerance `η_k` is chosen
adaptively by the **Eisenstat–Walker "Choice 2"** forcing term (with the standard
safeguards) to avoid oversolving the linear system far from the root. Globalised
by the Armijo line search. `krylov_dim` is the GMRES restart length `m`; `0`
means 30. The restart length is capped at `n` and at 500.

### Anderson acceleration (fixed-point `g(x) = x`)

```cpp
[[nodiscard]] auto anderson(const ResidualFn& g, std::span<const double> x0,
                            std::size_t window = 5, const Options& opts = {})
    -> Result<SolveResult>;
```

Anderson acceleration (Kelley / Walker–Ni) for a fixed-point iteration
`x ← g(x)`, mixing over a `window` of the most recent residuals `f = g(x) − x`
via a small Tikhonov-regularised least-squares problem over at most `min(window, n, 64)` of them. `window == 0` degenerates
to plain Picard iteration; an ill-conditioned mixing step falls back to a safe
Picard step. Accelerates linearly-convergent fixed points but is a heuristic with
no global guarantee.

### Levenberg–Marquardt (nonlinear least squares)

```cpp
[[nodiscard]] auto levenberg_marquardt(const ResidualFn& F, std::span<const double> x0,
                                       const Options& opts = {}, double lambda0 = 1e-3)
    -> Result<SolveResult>;

[[nodiscard]] auto levenberg_marquardt(const ResidualFn& F, const JacobianFn& J,
                                       std::span<const double> x0, const Options& opts = {},
                                       double lambda0 = 1e-3) -> Result<SolveResult>;
```

Levenberg–Marquardt for the least-squares problem `min ||F(x)||²`, where `F` may
be **over-determined** (`m = |F(x)| ≥ n`). The damping `λ` interpolates between
the Gauss–Newton step (small `λ`) and scaled gradient descent (large `λ`); it is
grown on rejected steps and shrunk on accepted ones. It converges when either
`||F||₂ ≤ tol` **or** the max component of `JᵀF` (half the gradient of
`||F||²`) is `≤ tol`. Finds
a **stationary point** of the cost, which need not be a global minimiser or a
root. The first overload uses a finite-difference Jacobian; the second uses your
analytic `J`. An under-determined system (`m < n`) is rejected up front with
`domain_error`.

## Multistart

Runs a solver from many starting points. The result is the same for any number of threads.

| Name | Meaning |
| :--- | :--- |
| `Solver` | The adaptor type `std::function<Result<SolveResult>(const ResidualFn&, std::span<const double>, const Options&)>`. Bind any square-system solver above to it. |
| `default_solver()` | The solver used when none is given: `newton`. |
| `MultistartResult` | `result` (a `SolveResult`), `start_index` (the global index of the winning start) and `valid` (false when the subset gave no candidate). |
| `parallel_multistart(F, starts, opts, solver, grain)` | Runs `solver` from every start, in parallel. Returns the converged root of smallest residual, ties to the lowest start index; if nothing converged, the smallest-residual iterate seen. Domain error only when no start gave a value, for example when `starts` is empty. |
| `multistart_shard(F, starts, shard_index, num_shards, opts, solver)` | Runs the starts whose index i satisfies i modulo `num_shards` equal to `shard_index`. Returns this shard's best as a `MultistartResult`. An invalid result when `num_shards` is 0, `shard_index` is not below `num_shards`, or the shard gave no candidate. Stateless, for distribution across workers. |
| `reduce_multistart(shard_results)` | The driver's reduction over the `MultistartResult`s of the shards. It uses the same order as `parallel_multistart`, so the answer is the same as one sweep over all the starts. Domain error when no shard gave a candidate. |

```cpp
[[nodiscard]] inline auto default_solver() -> const Solver&;
[[nodiscard]] auto parallel_multistart(const ResidualFn& F, std::span<const std::vector<double>> starts, const Options& opts = {}, const Solver& solver = default_solver(), std::size_t grain = 1) -> Result<SolveResult>;
[[nodiscard]] auto multistart_shard(const ResidualFn& F, std::span<const std::vector<double>> starts, std::size_t shard_index, std::size_t num_shards, const Options& opts = {}, const Solver& solver = default_solver()) -> MultistartResult;
[[nodiscard]] auto reduce_multistart(std::span<const MultistartResult> shard_results) -> Result<SolveResult>;
```

## Error model

The failure policy distinguishes a **bad problem** (an error) from **failure to
converge** (a valid `converged == false` result).

| Condition | Outcome |
| :--- | :--- |
| Empty system (`x0` empty) | `MathError::domain_error` |
| Non-finite `x0` | `MathError::domain_error` |
| `F` / `g` / Jacobian returns a wrong-dimension or non-finite value **at the start point** | `MathError::domain_error` |
| Analytic Jacobian of wrong size (`≠ m*n`) or non-finite at the start | `MathError::domain_error` |
| `levenberg_marquardt` given an under-determined system (`m < n`) | `MathError::domain_error` |
| `finite_difference_jacobian` at a non-finite `x`, or non-finite / mismatched `F` | `MathError::domain_error` |
| Ran out of `max_iter` iterations | valid `SolveResult`, `converged == false` |
| Line-search stagnation (no sufficient decrease within `max_backtrack`) | valid `SolveResult`, `converged == false` |
| `tol` negative or NaN; `fd_step` not positive and finite; `armijo_reduction` outside `(0, 1)`; `armijo_alpha` negative or not finite | `MathError::domain_error` |
| `max_iter` above 100 000, or `max_backtrack` above 200 | `MathError::not_implemented` |
| More than 2000 unknowns for `newton`, `chord`, `shamanskii`, `broyden` or `levenberg_marquardt`; more than 4 000 000 Jacobian entries (`finite_difference_jacobian`, `levenberg_marquardt`) | `MathError::not_implemented` |
| Singular Jacobian / breakdown encountered **mid-iteration** | valid `SolveResult`, `converged == false` |

A wrong-dimension or non-finite Jacobian *after* the first iteration is a
mid-iteration breakdown (a `converged == false` result), not an error — only the
**start point** promotes such a failure to `domain_error`.

## Worked examples

Copied from the `newton_scalar_sqrt2` test in `tests/nlsolve_tests.cpp`; value
comparisons are checked to `< 1e-6`:

```cpp
import nimblecas.nlsolve;
namespace nl = nimblecas::nlsolve;

const std::array<double, 1> x0{1.5};
auto r = nl::newton(scalar_sq_minus_two, scalar_sq_minus_two_jac, x0);
t.expect(r.has_value(), "newton returns a result");
t.expect(r.has_value() && r->converged, "converged on x^2 - 2");
t.expect(r.has_value() && close(r->x[0], root2), "root == sqrt(2)");
t.expect(r.has_value() && r->residual_norm < 1e-6, "||F|| ~ 0");
```

These lines solve x² − 2 = 0 from 1.5 and check that the root is √2 with a residual near zero.

## See also

- [`nimblecas.numeric`](numeric.md) — the **scalar / single-polynomial**
  floating-point root-finders (Newton–Raphson, bisection, secant), where this
  module solves general nonlinear **systems** `F(x) = 0` in `Rⁿ`.
- [`nimblecas.roots`](roots.md) — the **exact** rational-root counterpart for a
  polynomial over `Q[x]` (rational root theorem + deflation), with no
  floating-point.
- [`nimblecas.matrix`](matrix.md) / [`nimblecas.matdecomp`](matdecomp.md) — dense
  linear algebra, the exact analogue of the internal dense solver used here.
- [Documentation hub](../Index.md)
