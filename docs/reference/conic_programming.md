# `nimblecas.conic_programming` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/conic_programming/conic_programming.cppm`, `src/conic_programming/conic_programming.cpp`

Linear objectives over linear, second-order cone (norm), and semidefinite (matrix) inequalities. The solver uses an interior-point method on the homogeneous self-dual embedding. A result is optimal only when a feasible point and a dual point exist whose objectives agree, infeasible only with a certificate, unbounded only with a ray and a feasible point.

```cpp
import nimblecas.conic_programming;
```

Depends on [`core`](core.md) and [`statbase`](statbase.md) in the interface. `RealMatrix` comes from [`statbase`](statbase.md).

## Choosing a solver

| Problem | Use |
|---|---|
| Minimize a linear objective over linear inequalities | `solve_conic` with `ConicProgram`. |
| Sum of norms subject to linear constraints | `solve_conic` with `NormConstraint`. |
| Matrix inequalities; the least trace of a product | `solve_conic` with `MatrixInequality`, or `minimize_trace`. |
| Mixed: linear, norm, and matrix constraints together | `solve_conic` with `ConicProgram` combining all. |

## Exported types and functions

| Type or function | Purpose |
|---|---|
| `NormConstraint` | A second-order cone constraint: `\|a x + b\| <= c . x + d` in Euclidean norm. |
| `MatrixInequality` | A semidefinite constraint: `constant + sum x_i coefficients[i]` is positive semidefinite. |
| `ConicProgram` | The objective, linear inequalities, equalities, norm constraints, and matrix inequalities. |
| `ConicStatus` | Enum: `optimal`, `infeasible`, `unbounded`. |
| `ConicSolution` | Status, the primal `x`, dual multipliers, objective, gap and violations. |
| `ConicOptions` | Tolerance and maximum iterations. |
| `solve_conic` | Solve a `ConicProgram`. Returns `Result<ConicSolution>`. |
| `kMaxConicWork` | Work limit: 1e9 multiplications per iteration. |
| `TraceProgram` | The least `trace(cost X)` over positive semidefinite `X` with given values of `trace(constraints[i] X)`. |
| `TraceSolution` | Status, the optimal matrix `x`, dual multipliers, objective and gap. |
| `minimize_trace` | Solve a `TraceProgram`. Returns `Result<TraceSolution>`. |

## Constraints and multipliers

A `ConicProgram` has the form: minimize `objective . x` subject to `g x <= bound`, `e x = value`, norm constraints `|a_k x + b_k| <= c_k . x + d_k`, and matrix constraints `constant_k + sum x_i coefficients_k[i]` positive semidefinite.

| Constraint | Multiplier | Sign |
|---|---|---|
| `g x <= bound` | `inequality_multipliers` | Not negative. |
| `e x = value` | `equality_multipliers` | No sign restriction. |
| Each norm `\|a x + b\| <= c . x + d` | `norm_multipliers[k]`: first `t`, then `u` | `\|u\| <= t`. |
| Each matrix `constant + sum x_i coefficients[i]` | `matrix_multipliers[k]` | Positive semidefinite. |

The dual objective is `-bound . z - value . y - sum (d_k t_k + b_k . u_k) - sum trace(constant_k Z_k)`. At an optimum it equals `objective . x`, and `gap` is what is left of the difference.

## Writing problems

**Linear program:** Minimize `c . x` with `g x <= h` and `x >= 0` becomes `ConicProgram{.objective = c, .g = [g; -I], .bound = [h; 0]}` where `I` is the identity.

**Sum of norms:** To minimize `sum |a_i x + b_i|`, add one unknown `t_i` for each norm. The objective is the sum of the `t_i`. Each norm is a `NormConstraint` whose `a` has zeros in the columns of the `t`, and whose `c` is 1 at `t_i` and 0 elsewhere.

**Eigenvalue problem:** The least eigenvalue of `A` with constraint `trace(X) = 1` is solved by `minimize_trace({.cost = A, .constraints = {I}, .values = {1}})` where `I` is the identity.

## Errors

Both functions return `domain_error` for shapes that do not match, matrices that are not symmetric, numbers that are not finite, a tolerance outside (0, 0.01), or a program without unknowns; `not_implemented` above `kMaxConicWork`; `not_converged` when neither an optimum nor a certificate is found; `overflow` when the answer does not fit a double.

## Limits

- The tolerance is relative: the violation of each constraint to its terms, the gap to the terms of the objective.
- Where the optimum is flat, `x` has only about half as many digits as the objective.
- Where no point lies inside all inequalities, the optimum may move by far more than the violation. Some of these programs end in `not_converged`.
- An optimum that exists only as a limit (the least `x` with `x y >= 1`) ends in `not_converged` or in a point near the limit.
- Matrices are dense. The work of one iteration is about n (n + p) (m + p) and (n + 20) times the sum of k^3, for n unknowns, p equations, m numbers in all inequalities and matrices of orders k.

## Example

Minimize `x + y` subject to `(x, y)` in the unit ball (Euclidean norm at most 1), and also solve a linear program: maximize `3x + 5y` with `x <= 4`, `2y <= 12`, `3x + 2y <= 18`, `x >= 0`, `y >= 0`.

```cpp
import std;
import nimblecas.core;
import nimblecas.conic_programming;
import nimblecas.statbase;
using namespace nimblecas;

auto main() -> int {
    // Minimize x + y subject to ||[x, y]|| <= 1: solution (-1/sqrt(2), -1/sqrt(2)), objective -1.41421356
    const auto ball = solve_conic({
        .objective = {1.0, 1.0},
        .norms = {{
            .a = RealMatrix::from_rows({{1.0, 0.0}, {0.0, 1.0}}).value(),
            .b = {0.0, 0.0},
            .c = {},
            .d = 1.0
        }}
    });
    if (ball && ball->status == ConicStatus::optimal) {
        std::println("Ball: x = ({:.8}, {:.8}), objective = {:.8}", ball->x[0], ball->x[1], ball->objective);
    }

    // Maximize 3x + 5y with x <= 4, 2y <= 12, 3x + 2y <= 18, x >= 0, y >= 0: solution (2, 6), objective 36
    const auto lp = solve_conic({
        .objective = {-3.0, -5.0},
        .g = RealMatrix::from_rows({{1.0, 0.0}, {0.0, 2.0}, {3.0, 2.0}, {-1.0, 0.0}, {0.0, -1.0}}).value(),
        .bound = {4.0, 12.0, 18.0, 0.0, 0.0}
    });
    if (lp && lp->status == ConicStatus::optimal) {
        std::println("LP: x = ({:.8}, {:.8}), objective = {:.8}", lp->x[0], lp->x[1], -lp->objective);
    }

    return 0;
}
```

## Tests

`tests/conic_programming_tests.cpp` compares with closed-form solutions and Clarabel. It tests linear programs, norm constraints, semidefinite programs, and mixed formulations.
