# nimblecas.multibody

Rigid bodies in space, joined into mechanisms, simulated by the Newton-Euler equations with the
joints as constraints. Orientations are unit quaternions. Namespace `nimblecas::sim`. The module
imports `nimblecas.core`, `nimblecas.quaternion` and [`nimblecas.simulation`](simulation.md).

## Purpose

`simulate_mechanism` runs a set of rigid bodies from time 0 to a given end time and returns their
states at sample times, together with the kinetic and gravitational energy, the work done by the
loads, and the largest constraint error. `angular_momentum` returns the angular momentum of the
bodies about the origin of the world for one set of states.

## Method and limits

- **Coordinates.** Each body carries its own coordinates: the position and velocity of its centre
  of mass in the world, its orientation as a unit quaternion (`w x y z`), and its angular velocity
  in the body frame. The body-to-world map is `world = rotate(orientation, body)`. Because each
  body carries its own coordinates, a closed loop of joints needs no special treatment.
- **Equations.** At each instant the accelerations and the joint forces solve one linear system.
  Constraint equations that repeat others, as in a planar linkage built in space, are found and
  left out. The number found at the start is reported as `redundant`.
- **Constraints are approximate.** The joints are held by Baumgarte stabilisation, at the rate
  `stabilisation` (5 by default; 0 leaves it out). The constraints are met to about the integration
  tolerance, not exactly. `drift` reports the largest constraint error at the sample times.
- **Integration.** The tolerances are `relative` and `absolute` in `MotionOptions`, and `samples`
  sets the number of sample times. The integrator itself is not named in the interface.
- **Loads.** A load is a user function of time and of all body states, returning a wrench. The
  module does not model springs, dampers or motors itself; they are supplied as loads.
- **Not covered.** No contacts, no collisions, no friction, no joint limits, no flexible bodies.
- **Energy.** `energy` holds kinetic energy and the energy of gravity, and `work` holds the work
  done by the loads so far. The known answers below check that the first equals the second plus
  the initial energy, to the tolerance given there.

## API

| Name | Kind | Contents and defaults |
|---|---|---|
| `RigidBody` | struct | `name` (string); `mass` (1.0); `inertia` (identity `RotationMatrix`, about the centre of mass, in the body frame, symmetric positive definite); `position` (of the centre of mass, in the world); `velocity` (of the centre of mass, in the world); `orientation` (`{1, 0, 0, 0}`, `w x y z`, unit length); `angular_velocity` (in the body frame) |
| `JointType` | enum class (`std::uint8_t`) | `spherical`, `revolute`, `universal`, `cylindrical`, `prismatic`, `fixed`; see the table of values below |
| `world_body` | `constexpr std::size_t` | `std::numeric_limits<std::size_t>::max()`; names the world as a joint end |
| `Joint` | struct | `type` (`spherical`); `a` (`world_body`); `b` (0); `point_a`, `point_b` (zero); `axis_a`, `axis_b` (`{0, 0, 1}`) |
| `BodyState` | struct | `position`, `velocity` (of the centre of mass, in the world); `orientation` (`{1, 0, 0, 0}`); `angular_velocity` (in the body frame) |
| `Wrench` | struct | `force`, `torque` (zero); `point` (zero, always in the body frame); `body_frame` (`false`: force and torque are in the world frame) |
| `Load` | struct | `body` (0); `wrench`, a `std::function<Wrench(double, std::span<const BodyState>)>` of time and the states of all bodies |
| `Mechanism` | struct | `bodies` (vector of `RigidBody`); `joints` (vector of `Joint`); `loads` (vector of `Load`); `gravity` (`{0, 0, -9.81}`) |
| `MotionOptions` | struct | `relative` (1e-9); `absolute` (1e-11); `samples` (101); `stabilisation` (5.0; the rate at which a constraint error dies out, 0 to leave it) |
| `Motion` | struct | `times` (vector of double); `states` (per time, then per body, `BodyState`); `energy` (kinetic and of gravity, per time); `work` (done by the loads so far, per time); `drift` (0.0; largest constraint error at the samples); `redundant` (0; constraint equations that repeat others, at the start) |
| `simulate_mechanism(mechanism, end, options)` | function, `[[nodiscard]]` | From time 0 to `end`, with `MotionOptions` defaulting to `{}`. Returns `Checked<Motion>`. |
| `angular_momentum(mechanism, states)` | function, `[[nodiscard]]` | The angular momentum of the bodies about the origin of the world, for one set of `BodyState`s. Returns `Result<Vector3>`. |

Values of `JointType`:

| Value | Meaning in the interface comments |
|---|---|
| `spherical` | the two points meet |
| `revolute` | the two points meet, and the bodies turn about one axis |
| `universal` | the two points meet, and the two axes stay perpendicular |
| `cylindrical` | the bodies turn about and slide along the axis of `a` |
| `prismatic` | the bodies slide along the axis of `a` without turning |
| `fixed` | one rigid piece |

Joint conventions, from the interface: points are in the frame of their body, from its centre of
mass, or in the world for `world_body`; axes likewise. `axis_b` must start parallel to `axis_a` for
`revolute`, `cylindrical`, `prismatic` and `fixed`, and perpendicular to it for `universal`.

## Errors

Both functions return a result type. `simulate_mechanism` returns `Checked<Motion>`; its errors are
the two below. The interface lists no error conditions for `angular_momentum`.

| Function | Error | When |
|---|---|---|
| `simulate_mechanism` | `domain_error` | There are no bodies or more than 200, the gravity is not finite, or a body has no mass or its inertia is not symmetric positive definite. |
| `simulate_mechanism` | `domain_error` | An orientation is not of unit length. |
| `simulate_mechanism` | `domain_error` | A joint is between a body and itself, or has a body index out of range. |
| `simulate_mechanism` | `domain_error` | The axes do not fit the joint type (see the joint conventions above). |
| `simulate_mechanism` | `domain_error` | The start does not satisfy the joints, or the velocities do not. |
| `simulate_mechanism` | `not_converged` | The integration fails. |

The tests exercise two of these refusals: a body of mass 0, and a spherical joint whose two points
are apart at the start. The others are stated by the interface only.

## Example

From the torque-free symmetric top test in `tests/multibody_tests.cpp` (the test named `torque-free symmetric top`). The test's `run` helper calls `simulate_mechanism(m, end, {.samples = samples})` and
returns the `Motion`, or an empty one on failure. `diagonal(2, 2, 3)` is the test helper that returns
`{{{2, 0, 0}, {0, 2, 0}, {0, 0, 3}}}`. The test checks the body-frame angular velocity at t = 4 against
`(0.4 cos 10, 0.4 sin 10, 5)`.

```cpp
                  const Mechanism m{.bodies = {{.name = "top", .inertia = diagonal(2, 2, 3),
                                                .angular_velocity = {0.4, 0, 5}}},
                                    .joints = {}, .loads = {}, .gravity = {0, 0, 0}};
                  const auto r = run(t, m, 4, 9);
                  const auto& last = r.states.back().front();
```

The last state is the body state at t = 4.

## Known answers

The tests check the following. Each closed form is stated beside its test in the test file.

- **Torque-free symmetric top.** Inertia `diag(2, 2, 3)`, initial angular velocity `(0.4, 0, 5)`,
  no gravity, to t = 4. The body-frame angular velocity at t = 4 is `(0.4 cos 10, 0.4 sin 10, 5)`,
  within 1e-8 for the first two components and 1e-9 for the third. The world angular momentum is
  the same at the start and the end, within 1e-8 per component. The energy balance holds to 1e-9.
- **The intermediate axis.** Inertia `diag(1, 2, 3)`. Starting near a spin about the second axis,
  with angular velocity `(1e-7, 3, 0)`, the first component at t = 6 equals
  `1e-7 cosh(sqrt(3) · 6)` within a relative 1e-3. Starting from `(3, 0.001, 0)` and from
  `(0, 0.001, 3)`, the second component stays below 0.0025 in absolute value for all samples up to
  t = 20.
- **Heavy symmetric top.** Mass 1, centre of mass 0.5 from the fixed point on the body z axis,
  inertia `diag(0.02, 0.02, 0.01)`, spin 60 about z, initial tilt 0.6 rad, gravity 9.81, released
  with no precession. The height of the centre over its length, `u = z / l`, follows
  `u(t) = u1 + (u0 - u1) sn²(k t + K, m)`, with `u0 = cos 0.6` and the roots `u1 < u0 < u3` of the
  test's quadratic. The test checks this to 1e-7 at 21 samples up to t = 1. The energy balance
  holds to 1e-7, the joint drift is below 1e-8, and `redundant` is 0.
- **Four-bar linkage.** Ground pivots at distance 1 apart in the x-z plane, crank 0.4, coupler 1.0,
  follower 0.8, initial crank angle 1.2, four revolute joints in space. The test expects
  `redundant == 3`. Over t up to 2 with 41 samples, the follower's centre stays within 1e-7 of the
  position that the closed-form four-bar geometry gives for the crank's tip, the crank's tip moves
  more than 0.1 in x, and the energy balance holds to 1e-7.
- **Each joint keeps its freedom.** A body of mass 2 with identity inertia, loaded by a force
  `(3, 0, 0)` and a torque `(2, 0, 0)` in the world, under gravity `(0, 0, -9.81)`, with the joint
  axis along world x, to t = 1. Along the axis the centre moves `3 t² / 4`, and the angle about it
  is `t²`. At t = 1, to 1e-8:
  - `revolute`: x = 0, angle 1 about x.
  - `prismatic`: x = 0.75, no turn.
  - `cylindrical`: x = 0.75, angle 1 about x.
  - `fixed`: x = 0, no turn.
  - `universal` with `axis_b = (0, 1, 0)`: x = 0, angle 1 about x.
  - `spherical` with `axis_b = (1, 0, 0)`: x = 0, angle 1 about x.

  The test also checks that the z component is 0, and that the energy balance for the prismatic
  case holds to 1e-8.
- **Forces in the body frame.** A body with angular velocity `(0, 0, 1)`, mass 1, a force `(1, 0, 0)`
  in the body frame at the origin, no gravity and no joints, to t = 2. The velocity is
  `(sin 2, 1 - cos 2)` to 1e-8. The test also checks that a body of mass 0 is refused, and that a
  spherical joint whose two points are apart at the start is refused.

Author: Olumuyiwa Oluwasanmi
