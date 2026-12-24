# `nimblecas.attitude_control` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/attitude_control/attitude_control.cppm`, `attitude_control.cpp`

The rotation of a rigid spacecraft with momentum wheels, and the torques that turn it, hold it and slow it down. The spacecraft's state is its attitude, angular velocity and wheel momentum, all in body axes. Double precision.

```cpp
import nimblecas.attitude_control;   // namespace nimblecas::astro
```

Depends on [`core`](core.md) and [`attitude`](attitude.md).

## API

| Function or Type | Use for |
| :--- | :--- |
| `propagate_attitude` | The motion over a list of times under Euler's equations with external and wheel torques. |
| `angular_momentum` | The total angular momentum in the reference frame (conserved without external torque). |
| `gravity_gradient_torque` | The torque from the gradient of gravity at a given position. |
| `damping_dipole` | The magnetic dipole moment for damping. Its cross product with the magnetic field gives the torque. |
| `magnetic_torque` | Dipole crossed with the field. |
| `wheel_torques` | The torques on each wheel axis that sum to a given total. |
| `pointing_gains` | The gains for linear pointing control from a frequency and damping ratio. |
| `pointing_torque` | The torque that brings the motion to a target and keeps it there. |
| `AxisSlew` | A planned turn from rest to rest over a fixed axis with limited rate and acceleration. |

## Types

| Name | Meaning |
| :--- | :--- |
| `AttitudeMotion` | `attitude`, angular `rate` (against the reference frame), and `wheels`, the angular momentum of the wheels from their own spin. |
| `TorqueLaw` | A function `Vec3(double time, const AttitudeMotion& motion)` that returns the torque at a given time and state. Empty means 0. |
| `TorqueLaws` | `external` torque (changes total angular momentum) and `wheels` torque (what the wheels exert on the body). |
| `PointingGains` | Matrices for `attitude` and `rate` feedback in a pointing law. |
| `AttitudeTarget` | Where the body should be: its `attitude`, angular `rate` and `acceleration` in its own axes there. |
| `SlewLimits` | Maximum `rate` and `acceleration` for the rotation. |
| `AxisSlew` | A planned slew. Access with `duration`, `angle`, and `at(time)` to get the target at a time. |

## Motion

The equation is `J w' = external + wheels - w x (J w + h)` where J is the inertia with wheels at rest, w is the angular velocity, h is the wheel momentum, and the external and wheel torques are given as functions of time and motion. The attitude integrates from `q' = q (0, w) / 2`.

## Limits

- The times increase. The first one is that of the start.
- The inertia must be symmetric and positive definite.
- Pointing control uses feedback of twice the vector part of the error quaternion and the error rate. With the gains from `pointing_gains`, the error vanishes from every attitude but one at half a turn at rest.
- An axis slew is the fastest turn about a fixed axis from rest to rest: full acceleration, the largest rate if reached, full deceleration. The fastest turn of all is a little shorter and leaves the axis.
- The local error is held near `relative` (1e-13 to 1e-2), against 1 for the attitude.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Times that do not increase, an inertia that is not symmetric and positive definite, numbers that are not finite, a frequency, damping, gain, limit, largest rate or acceleration that is not positive, a position at the centre, a magnetic field of 0, or wheel axes that do not span space. |
| `not_converged` | The integration needs too many steps. |
| `overflow` | A result is not finite. |

## Example

A wheel pushes with 0.5 about z for 4 time units. The body, with the moment 4 there, turns by one radian and has the rate 0.5; the wheel has the opposite momentum:

```cpp
const Matrix3 inertia{{{1, 0, 0}, {0, 2, 0}, {0, 0, 4}}};
const TorqueLaws laws{.wheels = [](double, const AttitudeMotion&) { return Vec3{0, 0, 0.5}; }};
const auto motion = propagate_attitude(inertia, AttitudeMotion{}, laws, std::vector{0.0, 4.0});

// A quarter of a turn about z from rest to rest: one time unit with the acceleration 2 pi.
const auto quarter = Attitude{}.turned({0, 0, 0.5 * std::numbers::pi});
const auto slew = AxisSlew::make(Attitude{}, quarter, {.rate = 10.0, .acceleration = 2.0 * std::numbers::pi});
const auto half_way = slew.and_then([](const AxisSlew& s) { return s.at(0.5 * s.duration()); });
```

## See also

[`attitude`](attitude.md), [`astrodynamics`](astrodynamics.md)
