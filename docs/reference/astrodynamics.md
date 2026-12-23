# `nimblecas.astrodynamics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/astrodynamics/astrodynamics.cppm`, `kepler.cpp`, `mission.cpp`

Numerical astrodynamics of two bodies, transfers and mission geometry. Depends on [`core`](core.md)
only. The symbolic theory is in [`celestial`](celestial.md).

```cpp
import nimblecas.astrodynamics;   // namespace nimblecas::astro
```

Everything is double precision. Units are free but must agree: `mu` is length³/time². Angles are
radians. The frame is inertial and right-handed, its x-y plane the reference plane.

## API

| Function | Result |
| :--- | :--- |
| `eccentric_from_mean`, `mean_from_eccentric` | Kepler's equation and its inverse for any `e >= 0` |
| `true_from_eccentric`, `eccentric_from_true`, `true_from_mean`, `mean_from_true` | anomalies |
| `stumpff` | `c0` to `c3` |
| `state_from_classical`, `classical_from_state` | classical elements, with `p` in place of `a` |
| `state_from_equinoctial`, `equinoctial_from_state` | modified equinoctial elements |
| `delaunay_from_classical`, `classical_from_delaunay` | Delaunay variables (elliptic orbits) |
| `propagate`, `propagate_with_transition` | two-body motion; the 6×6 state transition matrix |
| `lambert` | every transfer with up to `max_revolutions` turns, both branches |
| `hohmann`, `bielliptic`, `combined_maneuver`, `plane_change`, `phasing` | impulsive transfers |
| `sphere_of_influence`, `hyperbolic_impulse`, `turn_angle`, `flyby` | patched conics, gravity assist |
| `powered_flyby`, `gravity_assist_tour` | a flyby with a periapsis impulse; a tour of Lambert legs with a flyby at each body between |
| `synodic_period`, `hohmann_phase_angle`, `porkchop` | launch windows; C3 and arrival excess speed |
| `clohessy_wiltshire`, `relative_transition` | relative motion about circular and Keplerian chiefs |
| `sub_point`, `shadow_fraction`, `line_of_sight`, `coverage_angle` | ground track, eclipse, visibility |
| `j2_secular_rates`, `sun_synchronous_inclination`, `repeat_ground_track`, `walker` | orbit design |

## Types

| Name | Meaning |
| :--- | :--- |
| `State` | `r` (position) and `v` (velocity), as `Vec3`. |
| `ClassicalElements` | The classical elements with the semi-latus rectum `p` in place of `a`, so that parabolas are included. For an equatorial orbit `raan` is 0 and `argp` is measured from the x axis. |
| `EquinoctialElements` | Modified equinoctial elements: f = e cos(argp + raan), g = e sin(argp + raan), h = tan(i/2) cos raan, k = tan(i/2) sin raan, l = raan + argp + nu. Regular for circular and equatorial orbits. Domain error within 1e-7 rad of i = pi. |
| `DelaunayElements` | The angles `l` (mean anomaly), `g` (argp) and `h` (raan), and the actions `L` = sqrt(mu a), `G` = L sqrt(1 - e^2) and `H` = G cos i. Open orbits are a domain error. |
| `Propagation` | `state` and the 6 by 6 `transition` matrix, the derivative of the state at dt with respect to the state at 0. |
| `LambertSolution` | `revolutions`, `branch` (0 for no complete revolution, otherwise 1 or 2 for the two solutions of each revolution count), and the velocities `v1` and `v2`. |
| `Transfer` | `first`, `second` and `third` (the magnitudes of the impulses; `third` is 0 for two impulses), `total` and `time`. |
| `PorkchopPoint` | `departure`, `arrival`, `solved` (false when the arrival is not after the departure or no orbit is found), `c3` (departure excess speed squared) and `v_infinity` (at arrival). |
| `SubPoint` | `latitude` (geocentric), `longitude` (east, in (-pi, pi]) and `radius`. |
| `SecularRates` | `raan`, `argp` and `mean_anomaly`: the first-order averaged J2 rates, with the two-body mean motion in the last. |
| `WalkerSlot` | `plane`, `slot`, `raan` and `argument_of_latitude` of one satellite of a Walker pattern. |

`Ephemeris` is a function from a time to a `State`, for the bodies of `porkchop`.

## Kepler's equation

The "eccentric anomaly" is `E` for `e < 1`, the hyperbolic anomaly `F` for `e > 1` and
`D = tan(nu/2)` for `e == 1`; the "mean anomaly" is `E - e sin E`, `e sinh F - F` and Barker's
`D + D³/3`. The differences are formed without cancellation near `e = 1`, and the root is found by
Newton's method kept inside a bracket.

## Conventions for singular orbits

- Equatorial (the angular momentum within 1e-12 rad of ±z): `raan = 0`.
- Circular (`e <= 1e-12`): `argp = 0`.
- Rectilinear (`h <= 1e-12 r v`): every state function refuses with `domain_error`.
- Modified equinoctial elements refuse an inclination within 1e-7 rad of π.
- Delaunay variables recover `e` and `i` from ratios of actions, so near-circular and
  near-equatorial orbits keep only about half the digits.

## Powered flybys and tours

`powered_flyby(v_in, v_out, mu)` finds the periapsis radius at which two hyperbolas, with excess
velocities `v_in` and `v_out` relative to the body, turn one into the other. It returns that
radius, the tangential impulse there (zero for equal speeds) and the angle between the velocities.
Velocities within 1e-9 rad of parallel are `domain_error`: no finite radius turns them.

`gravity_assist_tour(encounters, central_mu)` joins the bodies met at the given times by
single-revolution prograde Lambert legs, with a `powered_flyby` at each body between the first and
the last. An `Encounter` holds an `Ephemeris`, its time, and the body's `mu`, which is not used for
the first and last. The `Tour` gives the departure and arrival excess speeds and one `PoweredFlyby`
for each intermediate body.

- Between 2 and 100 encounters, with strictly increasing times.
- The periapsis radii are not checked against the bodies' sizes. Compare them yourself.

## Limits

- `propagate` reduces elliptic orbits by whole periods; the phase error grows with their number,
  and more than 1e12 periods is refused.
- The transition matrix is obtained by differentiating the universal-variable solution. For a long
  hyperbolic arc that passes through periapsis it loses digits to cancellation.
- `lambert` uses Izzo's variables with bisection. Positions within 1e-8 rad of parallel or opposite
  are refused: the transfer plane is not determined. A solution whose time of flight is not met to
  a relative 1e-8 is `not_converged`.
- `shadow_fraction` treats the two bodies as spheres and their discs as plane circles.
- `j2_secular_rates`, `sun_synchronous_inclination` and `repeat_ground_track` are first order in J2.
- `porkchop` takes at most 250000 pairs, `lambert` 1000 revolutions, `walker` 100000 satellites.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | non-finite or out-of-range argument, zero or rectilinear state, a case not covered |
| `overflow` | a result is not finite |
| `not_converged` | Lambert's equation was not satisfied to tolerance |

## Example

From `tests/astrodynamics_tests.cpp`:

```cpp
const auto h = hohmann(7000.0, 42164.0, 398600.4418);   // h->total == 3.77072723330...
const auto later = propagate(state, 3000.0, 398600.4418);
const auto found = lambert(r1, r2, tof, mu, /*max_revolutions=*/0, /*retrograde=*/false);

const Vec3 in{3.0, 0.0, 0.0};
const Vec3 out{3.0 * std::cos(0.8), 3.0 * std::sin(0.8), 0.0};
const auto turned = powered_flyby(in, out, 2.0);         // equal speeds: turn == 0.8, delta_v == 0
const auto tour = gravity_assist_tour(met, 1.0);         // met: three Encounter, one flyby
```

## How it is tested

Reference values come from mpmath at 50 digits (classical Kepler and vis-viva formulas, 1F2 for
the Stumpff functions) and from scipy DOP853; the transition matrix is also checked against states
integrated by [`odesolve`](odesolve.md). `tests/fuzz/astrodynamics_fuzz.cpp` checks round trips,
conservation, symmetries, symplecticity and that Lambert solutions arrive.
