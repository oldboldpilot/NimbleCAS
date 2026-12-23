# `nimblecas.regularisation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/regularisation/regularisation.cppm`, `regularisation.cpp` · Tests: `tests/regularisation_tests.cpp`

Kustaanheimo–Stiefel (KS) and Levi-Civita variables, Sundman's change of time, and perturbed
propagation in them. Depends on [`core`](core.md), [`orbit_perturbations`](orbit_perturbations.md)
(for `State` and `Acceleration`) and [`odesolve`](odesolve.md).

```cpp
import nimblecas.regularisation;   // namespace nimblecas::astro
```

## Purpose

Near a centre of attraction the Cartesian equations are stiff, and a body that passes through the
centre cannot be followed in them at all. KS variables `u` in four dimensions give the position as
`x = L(u) u`, a quadratic map, with fictitious time `s` where `dt = r ds` and `r = |u|²`. The
unperturbed motion is then linear, and it continues through the centre by reflecting the body.

Levi-Civita variables are the KS variables restricted to the x-y plane: `x1 + i x2 = (u1 + i u2)²`.

The Sundman variant keeps Cartesian coordinates and uses `dt = r^alpha ds`. It steps finely where
the body is close, but it does not regularise the centre.

## Coordinates

Of the KS fibre over a position, `ks_from_state` picks the point with `u4 = 0` where `x1 >= 0`,
and `u3 = 0` where `x1 < 0`. The velocity becomes `w = du/ds` through the same lift. A zero
position is refused.

`levi_civita_from_state` refuses any state with a nonzero `z` component of position or velocity.

## Limits

- The disturbing acceleration is added to the central pull `-mu r / r³`. Only that central term
  is regularised. The caller's acceleration is evaluated at the Cartesian state, so its own
  accuracy is the caller's.
- The start must be off the centre. In KS variables the path may pass through the centre. In
  Sundman variables it may not: a path that reaches the centre fails with `domain_error`.
- The end time may not be at the centre either, since the Cartesian state is then undefined.
- The integrator uses relative and absolute tolerances of `1e-13` (DOP853, from
  [`odesolve`](odesolve.md)). The step budget is `max_steps`, 20 000 by default. Running out of
  steps before the time is reached is `not_converged`.
- Sundman steps follow the distance from the centre, but the singularity remains: when a close
  passage lost more than `1e-8` of the energy the answer is `inexact`. The exponent must lie in `[0, 2]`.
- Any units of length and time: the equations are integrated in units of the start.
- `RegularisedResult::fictitious_time` is the value of `s` at the end. It is not a physical time.

## API

| Function | Result |
| :--- | :--- |
| `ks_from_state`, `ks_to_state` | Cartesian state to KS variables and back |
| `levi_civita_from_state`, `levi_civita_to_state` | the planar case, two components |
| `propagate_ks` | perturbed motion from time 0 to `t` in KS variables |
| `propagate_sundman` | the same in Cartesian variables, with `dt = r^alpha ds` |

| Type | Contents |
| :--- | :--- |
| `KsState` | `u` (four components) and `w = du/ds` |
| `LeviCivitaState` | `u` and `w`, two components each |
| `RegularisedResult` | `state`, `fictitious_time`, `steps` (accepted steps of the integration) |

`propagate_ks(state, t, mu, disturbing = {}, max_steps = 20000)` and
`propagate_sundman(state, t, mu, alpha, disturbing = {}, max_steps = 20000)`. `t` may be negative.
`t == 0` returns the start unchanged.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | non-finite input, `mu <= 0`, a zero position where one is needed, a Sundman exponent outside `[0, 2]`, a Levi-Civita state off the x-y plane, a path through the centre in Sundman variables, an end at the centre |
| `not_converged` | the step budget ran out before the time was reached |
| `inexact` | in Sundman variables, a close passage lost the energy |
| `overflow` | a result, or `mu` in units of the start, is not finite |

An error returned by the caller's `disturbing` acceleration is passed on unchanged.

## Example

From `tests/regularisation_tests.cpp`:

```cpp
const State start{{1.0, 0.2, 0.1}, {-0.1, 1.1, 0.3}};
const Acceleration push = [](double, const State&) -> Result<Vec3> { return Vec3{0.01, -0.02, 0.015}; };

const auto later = propagate_ks(start, 5.0, 1.0, push);                    // KS variables
const auto sundman = propagate_sundman(start, 5.0, 1.0, 1.0, push);        // Sundman time, alpha = 1
```

A body released at rest at distance 2 about `mu = 1` falls through the centre in time `pi`, and
`propagate_ks(rest, 2 pi, 1.0)` returns it to its start.

## How it is tested

Without a disturbance, the KS and Sundman results are compared with the universal-variable
propagation of [`astrodynamics`](astrodynamics.md) for times `5`, `-3` and `40`: KS to `1e-9`,
Sundman for `alpha` in `{0, 1, 1.5, 2}` to `1e-8`. Perturbed states are compared with scipy 1.16
DOP853 at `rtol` 3e-14. The KS round trip is checked to `1e-14`, and the radial fall to `1e-10`.
The tests also check that the caller's error is passed on and that a too-small step budget is
`not_converged`.
