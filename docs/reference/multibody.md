# nimblecas.multibody

Rigid bodies in space, joined into mechanisms, simulated by the Newton-Euler equations with the
joints as constraints. Orientations are unit quaternions. Namespace `nimblecas::sim`. The module
imports `nimblecas.core`, `nimblecas.quaternion` and [`nimblecas.simulation`](simulation.md).
Between bodies it also has springs and dampers, joint limits, joint friction, and impacts and
resting contact with fixed planes and joint limits, with sticking friction in joints and at
contacts.

## Purpose

`simulate_mechanism` runs a set of rigid bodies from time 0 to a given end time and returns their
states at sample times, together with the kinetic, gravitational and bushing energy, the work done
on the mechanism so far, the impacts, and the largest constraint error. `angular_momentum` returns
the angular momentum of the bodies about the origin of the world for one set of states.

## Method and limits

- **Coordinates.** Each body carries its own coordinates: the position and velocity of its centre
  of mass in the world, its orientation as a unit quaternion (`w x y z`), and its angular velocity
  in the body frame. The body-to-world map is `world = rotate(orientation, body)`. Because each
  body carries its own coordinates, a closed loop of joints needs no special treatment.
- **Equations.** At each instant the accelerations and the joint forces solve one linear system.
  At an impact the impulses solve one. Constraint equations that repeat others, as in a planar
  linkage built in space, are found and left out. The number found at the start is reported as
  `redundant`.
- **Constraints are approximate.** The joints are held by Baumgarte stabilisation, at the rate
  `stabilisation` (5 by default; 0 leaves it out). The constraints are met to about the integration
  tolerance, not exactly. `drift` reports the largest constraint error at the sample times.
- **Integration.** The tolerances are `relative` and `absolute` in `MotionOptions`, and `samples`
  sets the number of sample times, spread evenly from 0 to the end time, the last at the end. The
  integrator is the `dop853` method of `nimblecas.odesolve`. Its events stop the integration at
  each plane and each joint limit that a body reaches, and the impact is then applied.
- **Loads.** A load is a user function of time and of all body states, returning a wrench. Its
  power is counted in `work`. Motors and similar devices are supplied as loads.
- **Bushings.** A bushing is a spring and damper between a point of `a` and a point of `b`
  (either may be `world_body`), and one against their relative turning from the orientations at the
  start. Its stored energy (the `stiffness` and `torsional_stiffness` terms) is counted in `energy`.
  Its damping power is counted in `work` as negative; the spring's own power is not in `work`.
- **Joint limits.** A `Limit` restricts a revolute joint's angle (within [-3, 3] radians, 0 at the
  start) or a prismatic joint's distance along the axis. Reaching an end is an impact with the
  limit, answered with `restitution`. A limit is also rested on, in the way described under
  Contacts.
- **Joint friction.** A `JointFriction` acts against the motion of a revolute (a torque) or
  prismatic (a force) joint: `coulomb * tanh(rate / slip) + viscous * rate`, with the sign opposing
  the motion. `coulomb` is given, not found from the joint's load. With `slip` above 0 there is no
  sticking: a joint under a smaller load creeps at a speed below `slip`. With `slip` = 0 the
  friction is exact: the joint holds while that needs at most `coulomb`, and else slides against
  `coulomb`. Its power is counted in `work` as negative.
- **Contacts.** A `Contact` holds a point of a body against the fixed half space
  `normal . x < offset`. Reaching the plane is an impact: the speed along the normal becomes
  `restitution` times itself, away from the plane. The impulse along the plane stops the sliding
  unless that needs more than `friction` times the normal impulse; then that limit acts, in the
  direction that sticking would have taken.
- **Resting.** A point that would leave an impact no faster than `rest_speed`, or that starts on
  the plane that slowly, rests on it. The plane holds it with a force that only pushes, and the
  friction holds the point still within `friction` times that force; past that, the friction
  opposes its sliding. The point leaves the plane when the force would have to pull. A limit is
  rested on in the same way. What is held is chosen by these conditions at every change. Where
  bodies are carried by more points than they need, the forces of least size are taken. A sliding
  speed below 1e-5 turns the friction towards the way in which the sliding began.
- **Impacts.** Each impact is recorded in `Motion::impacts` with its time, its impulse and its
  friction impulse. An impact that would leave a speed below `rest_speed` ends in rest instead
  (see Resting). More than `max_impacts` impacts is refused, and so are more than 20 times
  `max_impacts` changes of what is held.
- **Not modelled.** Contact between bodies, shapes, friction that depends on the force a joint
  carries (`coulomb` is given), and flexible bodies.
- **Energy.** `energy` holds the kinetic energy, the energy of gravity and the stored energy of the
  bushings. `work` holds the work done so far by the loads, the dampers, the joint frictions and,
  as negative numbers, the impacts. The known answers below check that the first equals the second
  plus the initial energy, to the tolerance given there.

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
| `Bushing` | struct | `a` (`world_body`); `b` (0); `point_a`, `point_b` (zero, in the body frames); `stiffness` (0; force per distance of the points); `damping` (0; force per speed); `torsional_stiffness` (0; torque per angle, from the orientations at the start); `torsional_damping` (0; torque per angular speed) |
| `Limit` | struct | `joint` (0; index into `joints`); `lower` (-1.0); `upper` (1.0); `restitution` (1.0; `0 < restitution <= 1`) |
| `JointFriction` | struct | `joint` (0; index into `joints`); `coulomb` (0.0); `viscous` (0.0); `slip` (1e-3; the speed below which the Coulomb part falls off, `>= 0`; 0 makes the friction exact, with sticking) |
| `Contact` | struct | `body` (0); `point` (zero, in the body frame); `normal` (`{0, 0, 1}`, unit length); `offset` (0.0); `restitution` (1.0; `0 < restitution <= 1`); `friction` (0.0) |
| `Impact` | struct | `time` (0.0); `at_limit` (`false`: a contact); `index` (0; into `limits` or `contacts`); `impulse` (0.0; along the normal, or about the axis; positive); `friction` (0.0; size of the impulse along the plane) |
| `Mechanism` | struct | `bodies` (vector of `RigidBody`); `joints` (vector of `Joint`); `loads` (vector of `Load`); `gravity` (`{0, 0, -9.81}`); `bushings` (vector of `Bushing`); `limits` (vector of `Limit`); `frictions` (vector of `JointFriction`); `contacts` (vector of `Contact`) |
| `MotionOptions` | struct | `relative` (1e-9); `absolute` (1e-11); `samples` (101); `stabilisation` (5.0; the rate at which a constraint error dies out, 0 to leave it); `rest_speed` (1e-6; an impact that would leave a smaller speed ends in rest instead); `max_impacts` (1000) |
| `Motion` | struct | `times` (vector of double); `states` (per time, then per body, `BodyState`); `energy` (kinetic, of gravity and of the bushings, per time); `work` (done so far by the loads, dampers and joint frictions, and by the impacts (negative), per time); `impacts` (vector of `Impact`); `drift` (0.0; largest constraint error at the samples); `redundant` (0; constraint equations that repeat others, at the start) |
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
`Limit` and `JointFriction` apply only to `revolute` and `prismatic` joints.

## Errors

`simulate_mechanism` returns `Checked<Motion>`. `angular_momentum` returns `Result<Vector3>`.

| Function | Error | When |
|---|---|---|
| `simulate_mechanism` | `domain_error` | The end time is not positive and finite; `samples` is below 2 or above 1,000,000; a tolerance is not positive; `stabilisation` or `rest_speed` is negative or not finite. |
| `simulate_mechanism` | `domain_error` | There are no bodies or more than 200, or the gravity is not finite. |
| `simulate_mechanism` | `domain_error` | A body has no mass or its inertia is not symmetric positive definite; its orientation is not of unit length; or its values are not finite. |
| `simulate_mechanism` | `domain_error` | A load has a body out of range or no function. |
| `simulate_mechanism` | `domain_error` | A joint is between a body and itself, has a body index out of range, or has a point that is not finite. |
| `simulate_mechanism` | `domain_error` | A joint's axis is zero or not finite, or the axes do not fit the joint type (see the joint conventions above). |
| `simulate_mechanism` | `domain_error` | A body has no orientation. |
| `simulate_mechanism` | `domain_error` | A bushing has a body out of range, is between a body and itself, has a point that is not finite, or has a constant that is negative or not finite. |
| `simulate_mechanism` | `domain_error` | A limit is not on a revolute or prismatic joint; its range is empty or not finite; its range of an angle is outside [-3, 3]; or its restitution is not in `(0, 1]`. |
| `simulate_mechanism` | `domain_error` | A joint friction is not on a revolute or prismatic joint, or has a constant or a `slip` that is negative or not finite. |
| `simulate_mechanism` | `domain_error` | A contact has a body out of range, a point or offset that is not finite, a normal that is not of unit length (within 1e-9), a restitution not in `(0, 1]`, or a negative friction. |
| `simulate_mechanism` | `domain_error` | The start does not satisfy the joints (error above 1e-8 or rate above 1e-7), or the velocities do not. |
| `simulate_mechanism` | `domain_error` | The start is at or beyond a contact's plane, or at or beyond a limit's end. |
| `simulate_mechanism` | `not_converged` | The integration fails, the friction of an impact does not settle, there are more than `max_impacts` impacts, or more than 20 times `max_impacts` changes of what is held. |
| `simulate_mechanism` | `not_implemented` | The impact law would give the bodies energy: friction or several contacts make Newton's restitution inconsistent. |
| `simulate_mechanism` | `not_implemented` | No consistent choice of holding, sliding and leaving is found. |
| `angular_momentum` | `domain_error` | The number of states is not the number of bodies. |
| `angular_momentum` | (the quaternion's error) | A body's orientation cannot be converted to a rotation. |
| `angular_momentum` | `overflow` | The result is not finite. |

The tests exercise these refusals: a body of mass 0, a spherical joint whose two points are apart at
the start, a limit on a body with no joint, a contact whose plane is below the start, a contact with
restitution 0 (`domain_error`); a ball that comes to rest on a plane (`not_implemented`); and two
impacts allowed with `max_impacts = 2` (`not_converged`). A tilted rod with friction is refused in
some throws (`not_implemented`), and no throw that is accepted gains energy beyond a relative 1e-7.
The others are stated by the interface and the implementation only.

## Example

From the torque-free symmetric top test in `tests/multibody_tests.cpp` (the test named `torque-free symmetric top`). The test's `run` helper calls `simulate_mechanism(m, end, {.samples = samples})` and
returns the `Motion`, or an empty one on failure. `diagonal(2, 2, 3)` is the test helper that returns
`{{{2, 0, 0}, {0, 2, 0}, {0, 0, 3}}}`. The test checks the body-frame angular velocity at t = 4 against
`(0.4 cos 10, 0.4 sin 10, 5)`.

```cpp
import nimblecas.quaternion;

auto diagonal(double a, double b, double c) -> RotationMatrix {
    return {{{a, 0, 0}, {0, b, 0}, {0, 0, c}}};
}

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
- **Resting and sticking.** A ball dropped from height 1 with `restitution` 1/2 and a contact at
  its centre lies at height 0 with zero velocity at t = 3, to 1e-8, with the energy balance to
  1e-6. Lying on the plane, lifted by an upward force `2 t` against a weight of 9.81, it leaves at
  `T = 9.81 / 2` and is at `(t - T)³ / 3` at t = 7, to 1e-6. A slider on a prismatic joint with a
  lower limit at `-0.5` and `restitution` 0.2 falls under gravity to that end, z = 0.5, and stays
  there at t = 3, to 1e-8. A prismatic joint with `slip` 0 and `coulomb` 1, pushed by a force `t`, breaks away at
  t = 1 and is at `(t - 1)³ / 6` after; at t = 3 that is 4/3. Thrown at speed 2 with no load, it
  stops at z = 2 at t = 5, to 1e-6, and stays. A box of mass 1 on four corners with friction 1/2
  holds on a slope at angle 0.4 (x = 0 at t = 2, to 1e-9), and on a slope at angle 0.6 it moves
  `2 g (sin 0.6 - cos 0.6 / 2)` at t = 2, to 1e-6. Thrown at speed 3 on level ground it stops at
  `9 / g`, to 1e-6, and stays.
- **Forces in the body frame.** A body with angular velocity `(0, 0, 1)`, mass 1, a force `(1, 0, 0)`
  in the body frame at the origin, no gravity and no joints, to t = 2. The velocity is
  `(sin 2, 1 - cos 2)` to 1e-8. The test also checks that a body of mass 0 is refused, and that a
  spherical joint whose two points are apart at the start is refused.
- **Bouncing with restitution.** A point contact with `restitution` 1/2 and a body dropped from
  height 1 under the default gravity, with `t1 = sqrt(2 / g)`, to 2.2 t1. There are two impacts. The
  first is at t1 with impulse `1.5 g t1`; each later one comes after a flight of `2 e^k t1`, with
  the impulse 1.5 times the speed then. Times agree to 1e-8, impulses to 1e-7, and the energy balance
  holds to 1e-7.
- **Friction at an impact.** A point at height 1 with velocity `(vx, 0, -2)`, no gravity, a contact
  with `restitution` 1/2 and `friction` 1/4, to t = 1, for `vx` 5 and 0.5. The normal impulse is 3,
  so friction removes at most 3/4 of `vx`. After the impact the velocity is
  `(max(vx - 3/4, 0), 0, 1)`, to 1e-9.
- **A rod striking with one end.** Mass 1, inertia `diag(0.01, 1/3, 1/3)`, at 0.3 rad to the plane,
  falling at speed 1, with its end `(1, 0, 0)` in the body frame as the contact and elastic
  restitution. The impulse is `2 / (1 + 3 cos² 0.3)`, to 1e-8, the centre then moves at that impulse
  minus 1, to 1e-8, and the energy is unchanged to 1e-8.
- **Ends of a joint's travel.** A revolute joint, and separately a prismatic one, turning or sliding
  at speed 2 between limits `-1` and `1` with `restitution` 1/2, to t = 3. There are two impacts,
  and the position is `-3/4` at t = 3, to 1e-7.
- **Friction in a joint.** A unit mass on a prismatic joint along z at speed 2, no gravity, to t = 1.
  With `coulomb` 1 and `slip` 1e-4 it is at z = 3/2, to 1e-6. With `viscous` 1 its speed is `2 / e`,
  to 1e-8. The energy balance holds to 1e-7 in both.
- **Flexible connections.** A unit body at `(1, 0, 0)` joined to the world by a bushing with
  `stiffness` 4, to t = 2: `x = cos 4`, to 1e-8. With `torsional_stiffness` 9 and spin 0.3 about z:
  the angle is `0.1 sin 6`, to 1e-8, and the energy balance holds to 1e-8. Two free bodies joined by a
  bushing with damping keep their angular momentum to 1e-7 and their energy balance to 1e-7.
- **Refusals.** `max_impacts = 2` is `not_converged`; a plane below the start, a contact with restitution 0 and a limit on a body with
  no joint are `domain_error`. A tilted rod with friction is refused in some throws, and no accepted
  throw ends with more energy than it began, to 1e-7.

Author: Olumuyiwa Oluwasanmi
