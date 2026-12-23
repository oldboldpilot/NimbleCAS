# `nimblecas.three_body` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/three_body/three_body.cppm`, `three_body.cpp`

The circular restricted three-body problem with its periodic orbits and manifolds, N bodies, Hill's
problem and Edelbaum's low-thrust estimate. Depends on [`core`](core.md),
[`astrodynamics`](astrodynamics.md) and [`odesolve`](odesolve.md).

```cpp
import nimblecas.three_body;   // namespace nimblecas::astro
```

## API

| Function | Result |
| :--- | :--- |
| `libration_points`, `jacobi_constant` | the five equilibria and the integral |
| `cr3bp_propagate`, `cr3bp_transition` | motion and its 6 by 6 transition matrix |
| `cr3bp_rate` | the time derivative of position and velocity at a state |
| `zero_velocity_curve` | line segments of `2 Omega = C` in the plane |
| `periodic_orbit` | the orbit through a state with a given period: its Jacobi constant, monodromy and stability indices, refused unless it closes |
| `correct_periodic_orbit`, `continue_family` | differential correction and natural continuation of symmetric orbits |
| `lyapunov_orbit`, `halo_orbit` | planar orbits about L1 to L3, halo orbits about L1 and L2 |
| `linear_libration_state` | the linearised (Lissajous) motion |
| `manifold_states` | departures along the stable or unstable eigenvector |
| `nbody_integrate`, `nbody_invariants`, `figure_eight` | symplectic N bodies and the figure-eight choreography |
| `hill_propagate`, `hill_jacobi_constant` | Hill's problem |
| `edelbaum_delta_v` | low-thrust transfer between inclined circular orbits |

A periodic orbit carries its monodromy matrix and the two stability indices
`(lambda + 1/lambda) / 2`, found from the traces of the matrix and of its square; an orbit is
linearly stable when both are real and at most 1 in magnitude. `periodic_orbit` accepts a state
and a period only if the state returns to itself within `1e-7` times the larger of 1 and the
stability indices.

## Types

| Name | Meaning |
| :--- | :--- |
| `Body` | `mass` and `state` (a `State`). Input to `nbody_integrate` and `nbody_invariants`. |
| `Invariants` | `energy`, `momentum`, `angular_momentum` and `centre_of_mass`. Returned by `nbody_invariants`. |
| `PeriodicOrbit` | `state` (on the x-z plane, crossing it at right angles), `period`, `jacobi` (the Jacobi constant), `monodromy` (a 6 by 6 matrix), `stability` (the pairs of multipliers other than the pair at 1, as (lambda + 1/lambda) / 2, the larger in magnitude first) and `stability_imaginary` (their common imaginary part, when the two are complex conjugates). |
| `Segment` | `from` and `to`, two points (x, y) of a line segment of the zero-velocity curve. Returned by `zero_velocity_curve`. |

## Limits

- Lissajous orbits are the linear motion only. Invariant tori about periodic orbits, the
  quasi-periodic counterparts, are in [`orbit_families`](orbit_families.md).
- Only orbits symmetric about the x-z plane are corrected; there are no vertical, axial,
  butterfly or resonant families, no period doubling and no pseudo-arclength continuation, so a
  family cannot be followed round a fold here. Orbits without symmetry, multiple shooting and
  continuation through bifurcations are in [`orbit_families`](orbit_families.md).
- `halo_orbit` returns `not_converged` where the family turns in z or the correction is lost.
- No regularisation here: a close approach to a primary or between bodies fails or loses accuracy.
  Kustaanheimo-Stiefel and Sundman propagation of the two-body problem are in
  [`regularisation`](regularisation.md).
- Low thrust here is Edelbaum's formula only. The Q-law and the collocation method are in
  [`low_thrust`](low_thrust.md).

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, a point on a primary, coincident bodies, no unstable direction |
| `not_converged` | a correction or an integration did not finish |
| `inexact` | `cr3bp_propagate`, `cr3bp_transition`, `hill_propagate`: a passage so close to a primary that the Jacobi constant was lost |
| `overflow` | a result is not finite |
| `not_implemented` | a Lyapunov amplitude beyond half the distance to the nearer primary |

## Example

From `tests/three_body_tests.cpp`:

```cpp
const auto l1 = lyapunov_orbit(0.012150585, 1, 0.01);        // Earth and Moon
const auto states = manifold_states(*l1, 0.012150585, Manifold::unstable, 1e-6, 4);
const auto north = halo_orbit(0.012150585, 1, 0.02);
const Choreography eight = figure_eight();
const auto after = nbody_integrate(eight.bodies, 1.0, eight.period, 4000);
```
