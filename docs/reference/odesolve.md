# nimblecas.odesolve

Numerical solution of initial value problems `y' = f(t, y)` and `M y' = f(t, y)`, of separable
Hamiltonian systems, of two-point boundary value problems, and forward sensitivities.

`nimblecas.ode` gives series solutions symbolically; this module computes in double precision.

## Types

| Name | Meaning |
|---|---|
| `OdeStatistics` | `steps` (accepted), `rejected`, `evaluations` (of the right-hand side, differencing included), `jacobians`, `factorizations`, and `method_switches` (automatic only). |
| `OdeEventRecord` | `event` (the index into `OdeOptions::events`), `t`, `before` (the state at the event) and `after` (after its reset; equal to `before` when there is no reset). |
| `SeparableSystem` | `velocity` and `force`, for q' = velocity(t, p) and p' = force(t, q). A separable Hamiltonian H = T(p) + V(q) has velocity dT/dp and force -dV/dq. Both spans have the size of q. |
| `BvpOptions` | `tolerance` (1e-6 by default; applies to the scaled residual of the equation and to the boundary residual), `initial_intervals` (10), `max_intervals` (5000), `max_newton` (40 for each mesh), and `ode` (the options of the shooting method, with relative 1e-10 and absolute 1e-12). |
| `TableauEntry` | A coefficient as a quotient `numerator` / `denominator`, so that a rational coefficient can be checked exactly. `value()` gives the double. A coefficient known only in decimals has denominator 1. |
| `ButcherTableau` | `stages`, and the coefficient lists `c`, `a` (row by row), `b`, `b_embedded` (or empty), `b_embedded_low` (the third-order one of dop853, or empty), and `dense` (the continuous output coefficients, or empty). |
| `RosenbrockTableau` | `stages`, `gamma`, `alpha`, `gammas`, `b`, `b_embedded`, `c` (the times of the stages) and `d` (the coefficients of h f_t). The method is k_i = h f(y + sum alpha_ij k_j) + h J sum gamma_ij k_j, with y1 = y + sum b_i k_i. |

## Honesty boundary

- Every result is **numerical**. `relative` and `absolute` bound an estimate of the local error of
  each step. The error at the end also depends on how the problem amplifies errors.
- The fixed step methods (`rk4`, `implicit_midpoint`, `gauss4`, `gauss6`, `verlet`, `yoshida4`,
  `yoshida6`, `yoshida8`) have **no error estimate**. The tolerances do not apply to them.
- A solver reaches the end of the interval, or a terminal event, or returns an error. It never
  returns part of a solution.
- Events are sampled 8 times in each step. Where the samples show `g` turning back from zero, its
  extremum on the continuous output is searched, so a pair of crossings between samples is found. A
  pair that leaves no such trace in the samples is not seen.
- `OdeEvent::samples` (1 to 8) and `OdeEvent::dips` lower that for an event that moves slowly:
  fewer looks at `g` cost less and can miss more crossings.
- `OdeOptions::continuous = false` skips the continuous output where only the nodes are read: the
  nodes, states and events are the same, and `at()` between the nodes gives `domain_error`. `dop853`
  then needs three evaluations fewer in each step.
- The continuous output has a lower order than some of the steps: 4 for `dormand_prince54`, 7 for
  `dop853`, 3 for `rk4`, `radau5`, `rodas4` and the splitting methods, the number of stages for
  `implicit_midpoint`, `gauss4` and `gauss6`, the current order for `bdf` and one more for `adams`.
  Event times are located on it.
- Differential-algebraic systems of index 1 only.
- The choice between stiff and non-stiff (`automatic`) is a heuristic.
- Linear algebra is dense: no banded or sparse Jacobians.
- Boundary value problems: the mesh is refined until the residual of the continuous solution is
  within tolerance, which is not a bound on the error. Unknown parameters are not supported.
  `solve_bvp_collocation` returns `not_converged` when a change of the equations by the size of the
  residual would change the solution by more than a tenth. That is the case for a singular problem,
  such as `y'' + pi^2 y = 1`, `y(0) = y(1) = 0`, which has no solution.
- `solve_sensitivities` differentiates `f` by differences whose step shrinks until halving it changes
  nothing. Their error is about 1e-10 of the derivative, plus the rounding error of `f` over the step.
  At a parameter that is exactly 0, a feature much narrower than 6e-9 that is flat beyond is not seen.

## API

| Name | What it does |
|---|---|
| `solve_ivp(f, t0, y0, t1, options)` | Integrates from `t0` to `t1`, forwards or backwards. |
| `solve_separable(system, t0, q0, p0, t1, options)` | `q' = velocity(t, p)`, `p' = force(t, q)` by a symplectic splitting. |
| `solve_sensitivities(f, t0, y0, parameters, t1, options)` | `y` and `dy/dp`, by the augmented system with central differences. |
| `solve_bvp_collocation(f, boundary, a, b, guess, options)` | 3-point Lobatto IIIA collocation of order 4 with mesh refinement. |
| `solve_bvp_shooting(f, boundary, a, b, initial_guess, options)` | Single shooting with damped Newton. |
| `butcher_tableau(method)` | The coefficients of a Runge-Kutta method. |
| `rodas4_tableau()` | The Rosenbrock coefficients in the standard form. |

`OdeSolution`: `dimension()`, `times()`, `state(node)`, `final_time()`, `final_state()`, `at(t)`,
`statistics()`, `stop_reason()`, `events()`.
`SensitivitySolution`: `augmented()`, `state(t)`, `sensitivity(t)`.
`BvpSolution`: `mesh()`, `residual()`, `at(t)`.

### Methods (`OdeOptions::method`)

| Method | Kind | Step |
|---|---|---|
| `dormand_prince54` (default) | explicit Runge-Kutta, order 5(4) | adaptive |
| `dop853` | explicit Runge-Kutta, order 8(5,3) | adaptive |
| `adams` | Adams-Bashforth-Moulton, order 1 to 8 | adaptive |
| `radau5` | Radau IIA, order 5, L-stable | adaptive, mass matrix |
| `bdf` | NDF/BDF, order 1 to 5 | adaptive, mass matrix |
| `rodas4` | Rosenbrock, order 4(3), L-stable | adaptive, mass matrix |
| `automatic` | `dormand_prince54`, `radau5` while stiff | adaptive |
| `rk4` | classical Runge-Kutta | fixed |
| `implicit_midpoint`, `gauss4`, `gauss6` | Gauss collocation, symplectic | fixed |
| `verlet`, `yoshida4`, `yoshida6`, `yoshida8` | splitting, `solve_separable` only | fixed |

A fixed step method needs `initial_step`, and shortens it so that equal steps reach the end.

### Events

An `OdeEvent` has a function `g(t, y)`, a `direction` (in the direction of integration), a
`terminal` flag and an optional `reset` of the state. A crossing is a change of `g` from a strictly
nonzero sign to zero or to the other sign. Where `g` is zero to rounding at the start or after an
event, the sign it is leaving with counts, so that the same zero is not reported twice, and a zero that
`g` only touches is one event. Events that
accumulate, such as a bouncing ball coming to rest, give `not_converged`.

## Errors

| Error | When |
|---|---|
| `domain_error` | bad sizes, non-finite input, options that do not fit the method (a mass matrix with a method that takes none, `automatic` included), inconsistent initial values, a `t` outside the solution |
| `undefined_value` | the right-hand side, an event function or the state is not finite and a smaller step does not help |
| `not_converged` | `max_steps` or `max_events` exhausted, step below `min_step` or the resolution of `t`, accumulating events, failed nonlinear iteration or boundary value problem |
| `not_implemented` | a differential-algebraic system of index above 1 |
| any other | returned by a function of the caller |

## Example

From `tests/odesolve_tests.cpp`: a ball dropped from height 10 that keeps 0.8 of its speed at each
bounce.

```cpp
const auto fall = [](double, std::span<const double> y, std::span<double> d) -> Result<void> {
    d[0] = y[1];
    d[1] = -9.81;
    return {};
};
OdeOptions o{.method = OdeMethod::dop853, .relative = 1e-10, .absolute = 1e-12};
o.events = {{.g = [](double, std::span<const double> y) -> Result<double> { return y[0]; },
             .direction = -1,
             .reset = [](double, std::span<double> y) -> Result<void> {
                 y[1] = -0.8 * y[1];
                 return {};
             }}};
const auto s = solve_ivp(fall, 0.0, std::vector{10.0, 0.0}, t1, o);
// s->events()[0].t is sqrt(20 / 9.81)
```

## Verification

The order conditions of every tableau are evaluated over all rooted trees, for the method, the
embedded methods and the continuous output, exactly for `dormand_prince54` and `rk4`. Reference
values for the Robertson, Van der Pol and HIRES problems are those of the initial value problem test
set after Hairer and Wanner, *Solving Ordinary Differential Equations II*, confirmed with SciPy.

## Sources of the coefficients

Dormand-Prince with Shampine's continuous extension; DOP853 and the constants of Radau IIA in the
digits SciPy gives; RODAS4 of Hairer and Wanner; the NDF constants of Shampine and Reichelt;
Yoshida, *Physics Letters A* 150 (1990) 262.
