# `nimblecas.ipm` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/ipm/ipm.cppm`

**Linear programming done numerically** by a primal–dual interior-point method
(ROADMAP §7.22). `solve_ipm` solves a standard-form linear program

```
minimize  c · x    subject to   A x = b,   x >= 0,
```

with a **Mehrotra predictor–corrector path-following** algorithm in
floating-point (`double`). It is the *numerical companion* to the exact-rational
Simplex of [`nimblecas.lp`](lp.md): the same §7.22 standard form, solved by a
different engine with a different honesty contract.

```cpp
import nimblecas.ipm;
```

Depends only on [`core`](core.md).

## Honesty boundary — numerical, not exact

This module is the deliberate opposite of [`lp.md`](lp.md) on precision:

| | `nimblecas.lp` (Simplex) | `nimblecas.ipm` (interior-point) |
| :--- | :--- | :--- |
| Arithmetic | exact `Rational` | `double` (floating point) |
| Nature | combinatorial pivoting to a vertex | iterative walk down the central path, `mu → 0` |
| Result | exact `p/q` | accurate to `tolerance` (`1e-9`) |
| Optimality proof | Bland's rule termination | small **duality gap** `mu` |
| Cost | exact, worst-case exponential | fixed small iteration count, ill-suited to exactness |

An interior-point method **cannot** return an exact rational: it approaches the
optimum asymptotically and stops when the primal residual `‖A x − b‖`, the dual
residual `‖Aᵀy + s − c‖`, and the duality measure `mu = (x · s)/n` are **all**
below `tolerance`. By weak duality `c·x − b·y = x·s = n·mu`, so a tiny `mu`
*certifies* that the reported objective is within `≈ tolerance` of optimal — that
gap certificate is the whole point of the method. The returned `objective`, `x`,
and `y` are therefore correct to about `tolerance` and **must not** be read as
exact. For an exact answer on a small problem, use [`nimblecas.lp`](lp.md)
instead.

Non-convergence is reported honestly (Rule 32): if the iteration cap is reached
without meeting all three criteria or a certificate, `solve_ipm` returns
`MathError::not_implemented` — the closest honest variant, since `MathError` has
no dedicated `no_convergence` code — rather than a fabricated "optimal".
Infeasibility and unboundedness are reported only with a certificate (see below),
never because an iterate is large.

## The method

- **State.** Primal `x > 0` (length `n`), free dual multipliers `y` (length `m`),
  dual slacks `s > 0` (length `n`). The central path enforces the perturbed KKT
  system `A x = b`, `Aᵀy + s = c`, `xᵢ sᵢ = mu`, `x, s ≥ 0`.
- **Newton via normal equations.** Each iteration reduces the Newton system to
  `(A D Aᵀ) Δy = r` with `D = diag(x / s)`, an `m × m` **symmetric positive
  definite** system, and recovers `Δs = r_d − Aᵀ Δy`, `Δx = −D Δs + r_xs / s`.
- **Inline Cholesky.** `A D Aᵀ` is factored by a dense `L Lᵀ` Cholesky **written
  inline in this module** — `nimblecas.matdecomp` offers only exact-`Rational` LU,
  so no external `double` Cholesky is assumed. A tiny `1e-12` diagonal
  regularization keeps the factorization robust as `D` stretches toward the
  boundary. Because that jitter nudges an ordinarily rank-deficient (PSD) `A D Aᵀ`
  strictly positive-definite, mild rank loss is *absorbed* rather than rejected.
  Only a NaN pivot is a breakdown (`not_implemented`). A pivot that is rounding
  noise (at most `1e-15` times its diagonal entry) is replaced by `1e64`, which
  leaves that multiplier unmoved; the stopping test uses only `A`, `b` and `c`, so
  the answer is still checked.
- **Mehrotra predictor–corrector.** An affine (predictor) step with
  complementarity target `0` yields step lengths `α_aff`; from them the centering
  parameter `σ = (mu_aff / mu)³`. The corrector step retargets complementarity to
  `−xᵢ sᵢ + σ·mu − Δx_affᵢ Δs_affᵢ` (Mehrotra's second-order term). Because `D` is
  unchanged between predictor and corrector, the Cholesky factor is computed
  **once per iteration and reused for both solves**.
- **Fraction-to-the-boundary.** Steps are scaled by `γ = 0.99` times the largest
  factor keeping `x, s` strictly positive, so the iterate never leaves the
  interior.
- **Starting point.** A Mehrotra-style start from `A Aᵀ` (the same solver with
  `D = I`) places the initial iterate well inside the positive orthant; if `A Aᵀ`
  is not factorable it falls back to `x = s = 1`, `y = 0`.

## Defaults

| Constant | Value | Meaning |
| :--- | :--- | :--- |
| `tolerance` | `1e-9` | threshold on scaled primal residual, dual residual, and `mu` |
| max iterations | `200` | Newton-iteration cap before an honest `not_implemented` |
| `γ` (fraction-to-boundary) | `0.99` | keeps `x, s > 0` strictly |
| certificate tolerance | `1e-9` | relative tolerance of an infeasibility or unboundedness certificate |
| work limit | `m · m · n ≤ 200 000 000` | larger problems are refused with `not_implemented` |
| regularization | `1e-12` | diagonal nudge keeping `A D Aᵀ` factorable |

## API

```cpp declaration
enum class IpmStatus : std::uint8_t { optimal, infeasible, unbounded };

struct IpmSolution {
    IpmStatus status;
    double objective;         // c · x at the optimum (accurate to ~tolerance)
    std::vector<double> x;    // primal optimum, length n
    std::vector<double> y;    // dual optimum / shadow prices, length m
};

[[nodiscard]] auto solve_ipm(const std::vector<std::vector<double>>& A,
                             const std::vector<double>& b,
                             const std::vector<double>& c) -> Result<IpmSolution>;
```

### `solve_ipm`

Solve `min c · x` over `{ x : A x = b, x ≥ 0 }`, with `A` an `m × n` matrix
(`m` constraints, `n` variables), `b` of length `m`, and `c` of length `n`. The
dimensions are derived as `m = A.size()` and `n = c.size()`. Inequality problems
are cast to this form by the caller through slack variables (see the worked
example).

On success:

- **`IpmStatus::optimal`** — the gap-certified optimum: `objective` is `c · x`,
  `x` the primal solution, and `y` the dual solution / shadow prices, each
  accurate to about `tolerance`.
- **`IpmStatus::unbounded`** — certified by a feasible point and a cost-decreasing
  ray: `x ≥ 0` with `c · x < 0` and `A x ≈ 0`, both checked to a relative `1e-9`.
  A feasible point is found by solving the same problem with `c = 0`. `objective`
  is `0` and `x`, `y` are empty and not meaningful.
- **`IpmStatus::infeasible`** — certified by a Farkas vector: `y` with `Aᵀ y ≤ 0`
  and `b · y > 0`, checked to a relative `1e-9`. The feasible set is then empty.
  `objective` is `0` and `x`, `y` are empty and not meaningful.

Infeasibility and unboundedness are returned only when their certificate checks
out. The size of an iterate decides nothing, since a legitimate solution may be
large. A problem that is neither solved nor certified is `not_implemented`.

## Error model

| Condition | Error |
| :--- | :--- |
| `m == 0` or `n == 0` (`m = A.size()`, `n = c.size()`) | `MathError::domain_error` |
| `b.size()` disagrees with the number of constraints `m` | `MathError::domain_error` |
| A ragged `A` — some row's width `!= n` | `MathError::domain_error` |
| A non-finite (`NaN`/`Inf`) entry in `A`, `b`, or `c` | `MathError::domain_error` |
| Cholesky breakdown of `A D Aᵀ` — a NaN pivot (rounding-noise pivots are replaced, not refused) | `MathError::not_implemented` |
| `m · m · n` above `kMaxIpmWork` (200 000 000) | `MathError::not_implemented` |
| Iteration cap reached without convergence or a certificate | `MathError::not_implemented` |
| Numerical blow-up to non-finite iterates | `MathError::not_implemented` |

`not_implemented` is used for the "did not converge" cases because `MathError`
exposes no dedicated `no_convergence` code; it is the honest stand-in for a
genuine solver failure and is documented as such rather than masked by a wrong
"optimal".

## Worked examples

From `tests/ipm_tests.cpp`. Inequality LPs are converted to standard form by
adding slack variables and negating the objective to turn a `max` into a `min`.
Usage, one call per case:

```cpp
import nimblecas.ipm;
using namespace nimblecas;

// max 2x + 3y  s.t.  x + y <= 4,  x + 2y <= 5,  x,y >= 0.
// Standard form  min -2x - 3y  s.t.
//    x +  y + s1      = 4
//    x + 2y      + s2 = 5,     all vars >= 0.
// Known optimum: x = 3, y = 1, s1 = s2 = 0,  max = 9  (min objective = -9).
solve_ipm({{1, 1, 1, 0}, {1, 2, 0, 1}}, {4, 5}, {-2, -3, 0, 0}).value();
//   status = optimal,  objective ≈ -9,  x ≈ [3, 1, 0, 0]   (to ~1e-9; measurement conditions not stated)

// A native standard-form LP:  min x1 + 2 x2  s.t.  x1 + x2 = 1,  x >= 0.
// Known optimum: x1 = 1, x2 = 0, objective = 1, shadow price y1 = 1.
solve_ipm({{1, 1}}, {1}, {1, 2}).value();
//   status = optimal,  objective ≈ 1,  x ≈ [1, 0],  y ≈ [1]

// Unbounded:  min -x1  s.t.  x1 - x2 = 0,  x >= 0  (x1 = x2 grows freely).
solve_ipm({{1, -1}}, {0}, {-1, 0}).value();
//   status = unbounded   (never reported optimal)

// Infeasible:  x1 + x2 = -1 with x >= 0 is impossible; x3 = 1 keeps A full-rank.
solve_ipm({{1, 1, 0}, {0, 0, 1}}, {-1, 1}, {1, 1, 1}).value();
//   status = infeasible  (never reported optimal)
```

Exact lines from the test `classic_max_2x_3y`:

```cpp
[[nodiscard]] auto approx(double a, double b, double tol) -> bool {
    return std::fabs(a - b) < tol;
}

inline constexpr double kTol = 1e-6;

                  // max 2x + 3y  s.t.  x + y <= 4, x + 2y <= 5, x,y >= 0.
                  // Convert to standard form by adding slacks s1, s2 and negating the
                  // objective (max -> min):  min -2x - 3y  s.t.
                  //   x +  y + s1      = 4
                  //   x + 2y      + s2 = 5,   all vars >= 0.
                  // Known optimum: x = 3, y = 1, s1 = s2 = 0, max = 9  (min = -9).
                  const std::vector<std::vector<double>> A{{1, 1, 1, 0}, {1, 2, 0, 1}};
                  const std::vector<double> b{4, 5};
                  const std::vector<double> c{-2, -3, 0, 0};
                  auto r = solve_ipm(A, b, c);
                  t.expect(r.has_value(), "solve returned a value");
                  if (r.has_value()) {
                      t.expect(r->status == IpmStatus::optimal, "status is optimal");
                      t.expect(approx(r->objective, -9.0, kTol), "objective is -9 (max 9)");
                      t.expect(approx(r->x[0], 3.0, kTol), "x = 3");
                      t.expect(approx(r->x[1], 1.0, kTol), "y = 1");
                      t.expect(approx(r->x[2], 0.0, kTol), "slack s1 = 0 (binding)");
                      t.expect(approx(r->x[3], 0.0, kTol), "slack s2 = 0 (binding)");
                  }
```

The test passes when the status is `optimal`, the objective is within `1e-6` of `-9`, and `x` is within `1e-6` of `[3, 1, 0, 0]`.

Because the solve is numerical, the tests assert `|got − expected| < 1e-6`
against the known exact optima rather than exact equality — the honest reflection
of a tolerance-converged, gap-certified result.

## See also

- [`nimblecas.lp`](lp.md) — the **exact-rational** Simplex over the same §7.22
  standard form; use it when an exact `p/q` optimum is required on a small
  problem, and `ipm` when a numerical solve of a larger model is wanted.
- [`nimblecas.matdecomp`](matdecomp.md) — exact-`Rational` LU and structural
  predicates; the `double` Cholesky here is separate and inline because that
  module is exact-only.
- [`nimblecas.core`](core.md) — the `Result` / `MathError` error model this
  module reports through.
- [Documentation hub](../Index.md)
