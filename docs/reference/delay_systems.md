# `nimblecas.delay_systems` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/delay_systems/delay_systems.cppm`

Systems of delay differential equations. The module solves equations with one or more delays,
delays that depend on time and state, and neutral equations. The method is collocation at
8 Gauss points with step control. Jumps of derivatives that travel through delays are found while solving.

```cpp
import nimblecas.delay_systems;
```

Depends on [`core`](core.md). [`dde`](dde.md) solves one equation with one constant delay exactly.

## Conventions

A delay differential equation has the form y'(t) = rhs(t, y(t), y(a_1), y(a_2), ...,
y'(b_1), y'(b_2), ...) for t > start, and y is given by the history before the start.
The a_k and b_k are delayed times: t - tau for a constant delay tau, or a function a(t, y) for a
delay that depends on time or on the state.

A neutral equation has delayed derivatives y'(b_k) in the right-hand side. The history must
include not only y(t) but also y'(t) for t before start.

## Types

- `DelayedTime` is a function that takes time t and state y, and returns the delayed time
  a(t, y) where a delayed value is taken. It must satisfy a(t, y) <= t.
- `DelayedValues` holds the delayed values and delayed slopes. `values` is a span of vectors
  of y(a_k). `slopes` is a span of vectors of y'(b_k).
- `DelayRhs` is a function that takes time t, state y, delayed values and slopes, and fills
  an output span with the right-hand side slope dy/dt. It returns Result<void>.
- `DelayProblem` describes the equation and history. `rhs` is the right-hand side function.
  `values_at` holds the delayed times a_k at which y is needed. `slopes_at` holds the
  delayed times b_k at which y' is needed; it is not empty only for neutral equations. `history`
  gives y(t) for t before start. `history_slope` gives y'(t) for t before start; it is
  required when the equation is neutral. `start` is the time at which solving begins.
  `initial` is y(start) if it differs from history(start). `history_jumps` is a vector of
  times before start where the history jumps or bends.
- `DelayOptions` holds solver options. `relative` is the relative error tolerance, default
  1e-9. `absolute` is the absolute error tolerance, default 1e-11. `max_step` is the longest
  step allowed, default infinity. `max_steps` is the maximum number of steps, default 100,000;
  refused steps are counted.
- `BreakingPoint` holds a time and the order. The order is the lowest derivative of y that
  may jump at that time.
- `DelaySolution` holds the solution from start to final_time(). `dimension()` returns the
  dimension of y. `final_time()` returns the time to which the solution was computed.
  `at(t)` returns y(t) as a vector, before the start from the history, and domain_error for t
  beyond final_time(). `slope(t)` returns y'(t) in the same way; it also returns domain_error for
  t before the start when no history_slope is given. At a breaking point both return the value
  after it. `breaking_points()` returns the times where derivatives may jump,
  up to derivative 5, in ascending order, including start. `steps()` returns the number of
  steps taken. `error()` returns the largest distance from a second solution with tolerances
  30 times as large, an estimate of the global error usually too large.
- `DelaySolution::Step` holds one collocation step. `from` is the start time, `width` is
  the step size, `value` is y at from, and `slope` holds the coefficients
  of y' as a sum of Legendre polynomials, by degree, then by component. y is `value` plus the
  integral of this slope.

## Functions

- `constant_delay(tau)` returns a DelayedTime for a constant delay tau. tau must be
  non-negative and finite.
- `solve_delay_system(problem, end, options)` returns Result<DelaySolution>: the solution
  from problem.start to end. options is optional and defaults to DelayOptions().

### Errors of solve_delay_system

- `domain_error` for end <= start, mismatched dimensions of y, a missing or non-finite
  value, a tolerance that is not positive, a constant delay that is negative or not finite,
  a delayed time after t, or a neutral equation without history_slope.
- `not_converged` when a step becomes too small, as at a singularity or where a
  state-dependent equation ceases to have a solution, or when max_steps is reached.

Errors of rhs and of the delayed times are passed on.

## Limits

- The number of steps is at most max_steps. Refused steps count toward the limit.
- Derivatives up to order 5 are found as breaking points.
- The method is collocation at 8 Gauss points with step control, for equations that are not
  stiff: its equations are solved by iteration, which needs steps shorter than about 1 / |df/dy|.
- A delay may vanish at a point or be shorter than a step.

## Example

```cpp
import nimblecas.delay_systems;

// y' = -y(t - 1), y = 1 before 0, solve to t = 3.
const DelayProblem p{
    .rhs = [](double, std::span<const double>, const DelayedValues& late,
              std::span<double> out) -> Result<void> {
        out.front() = -late.values.front().front();
        return {};
    },
    .values_at = {constant_delay(1.0)},
    .history = [](double) { return std::vector<double>{1.0}; }
};

const auto y = solve_delay_system(p, 3.0);
if (y) {
    auto at_one_five = y->at(1.5);     // -0.375
    auto slope = y->slope(1.5);     // -0.5
    auto estimate = y->error();
}
```

## Tests

`tests/delay_systems_tests.cpp` has four groups: `constant_delays`, `moving_delays`,
`neutral`, and `jumps_and_refusals`.

The `constant_delays` group checks systems with one and two constant delays. The solutions
are polynomials computed by hand using the method of steps. It checks values, slopes,
breaking points, and history queries.

The `moving_delays` group checks state-dependent delays. It includes the Feldstein-Neves
equation, whose solution is sqrt(t) up to t = 2 and a piecewise formula after it, and the
pantograph equation with a delay that vanishes at the start.

The `neutral` group checks equations with delayed derivatives. It verifies that jumps of the
slope that do not fade are detected and that a missing history_slope is refused.

The `jumps_and_refusals` group checks history with jumps and bends, and verifies that
negative delays, times in the future, and singularities are refused.
