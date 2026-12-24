# `nimblecas.low_thrust` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/low_thrust/low_thrust.cppm`, `low_thrust.cpp` · Tests: `tests/low_thrust_tests.cpp`

Low-thrust transfers by two methods: Petropoulos's Q-law, a feedback law between classical
elements, and direct minimum-energy control by Radau collocation. Depends on
[`astrodynamics`](astrodynamics.md) (for `State` and `ClassicalElements`), [`core`](core.md),
[`odesolve`](odesolve.md), [`collocation`](collocation.md), [`quadrature`](quadrature.md) and
[`eigensolve`](eigensolve.md).

```cpp
import nimblecas.low_thrust;   // namespace nimblecas::astro
```

## Limits and honesty boundary

- The Q-law is a feedback law, not an optimum. It reaches the targets, or it fails. A transfer
  that does not arrive within `max_time`, or within `max_steps`, is `not_converged`.
- The Q-law thrust has constant magnitude. `delta_v` is that magnitude times the transfer time.
  It is not the integral of the steering.
- Targets are checked: `a > 0`, `0 <= e < 1`, `0 <= i <= pi`, and at least one target is needed.
  The law is singular, and is refused with `domain_error`, where the orbit has `e` at least
  `0.999`. An `raan` or `argp` target needs `sin i > 1e-3`. An `argp` target needs `e > 1e-3`.
- The steering reads each element's largest rate over the orbit, from 360 true anomalies. It is
  `domain_error` at the target itself.
- The collocation has no bounds on controls or states. Its result is a local solution of the
  discretised problem. The error against the continuous problem is not estimated beyond the
  `defect` it reports.
- The collocation takes at most 20 states, 10 controls, 40 segments of degree 2 to 12, and at most
  2000 unknowns and equations together. Anything larger is `domain_error`.
- The dynamics function `f` may return an error, which is passed on unchanged.

## API

| Function | Result |
| :--- | :--- |
| `q_law_direction` | the unit thrust, radial, transverse and normal, that the law asks for at a state |
| `q_law_transfer` | constant thrust steered by the law until every targeted element is within tolerance |
| `minimum_energy_control` | the control of least energy, half the integral of its squared norm, that takes `x0` to `x1` in a given time |

| Type | Contents |
| :--- | :--- |
| `ElementTargets` | optional `a`, `e`, `i`, `raan`, `argp`; the empty ones are free |
| `QLawOptions` | `tolerance` 1e-3, `max_time` (required, above 0), `weights` (of `a, e, i, raan, argp`, all 1), `max_steps` 20 000 |
| `LowThrustArrival` | `state`, `elements`, `time`, `delta_v` |
| `TranscriptionOptions` | `segments` 4 (1 to 40), `degree` 5 (2 to 12), `iterations` 60 (at most 10000), `tolerance` 1e-9 |
| `ControlSolution` | `times` (of the collocation points, then the end), `states`, `controls`, `cost`, `defect`, `iterations` |
| `ControlDynamics` | `dx/dt = f(t, x, u)`, returning `Result<void>` |

`minimum_energy_control(f, x0, x1, duration, controls, options = {}, guess = {})`. An empty `guess`
gives a straight line from `x0` to `x1`. A `guess` returns the states at a time in `[0, duration]`.
The Q-law's `delta_v` is the acceleration times the time, and the control's `cost` is half the
integral of `|u|²`, by quadrature over the collocation weights.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input; no target, or a target out of range; a non-positive acceleration or `max_time`; a tolerance outside (0, 1); elements where the law is singular or the target itself; for the collocation, sizes, segments, degree, duration out of range or `iterations` above 10000, more than 2000 unknowns and equations, a guess of the wrong size |
| `not_converged` | the target was not reached in time or steps; the collocation iteration did not settle within `iterations`, or its defect was too large at the end |
| `undefined_value` | the collocation's dynamics gave a non-finite residual |
| `overflow` | a result is not finite |

## Example

From `tests/low_thrust_tests.cpp`. `circle(r, i)` there is a helper for a circular orbit of radius
`r` and inclination `i`, with `mu = 1`.

```cpp
const ControlDynamics f = [](double, std::span<const double> x, std::span<const double> u,
                             std::span<double> d) -> Result<void> {
    d[0] = x[1];
    d[1] = u[0];
    return {};
};

auto circle(double r, double i) -> State {
    const double v = 1.0 / std::sqrt(r);
    return {{r, 0.0, 0.0}, {0.0, v * std::cos(i), v * std::sin(i)}};
}

const auto up = q_law_transfer(circle(1.0, 0.3), {.a = 1.2}, 0.005, 1.0, {.max_time = 200.0});

// f is x' = v, v' = u (a double integrator). From rest at 0 to rest at 1 in unit time, the
// least-energy control is u = 6 - 12 t, with cost 6.
const auto s = minimum_energy_control(f, std::array{0.0, 0.0}, std::array{1.0, 0.0}, 1.0, 1);
```

## How it is tested

The Q-law spiral from radius 1 to radius 1.2 is checked to arrive within `1.3e-3` of the target
`a`, and its `delta_v` to lie between 0.98 and 1.05 times the difference of the two circular
speeds. A pure inclination change of 0.1 rad, from 0.3 to 0.4 at constant radius, must turn to
within `1e-3`, and its `delta_v` must lie between 0.95 and 1.4 times Edelbaum's value. The
collocation is checked against the closed-form double integrator: its cost matches `6` to `1e-8`,
and its control and path match the closed form to `1e-7`. For the planar orbit transfer, the
control is interpolated between the nodes and flown with [`odesolve`](odesolve.md) DOP853. It
arrives within `1e-5` of the target.
