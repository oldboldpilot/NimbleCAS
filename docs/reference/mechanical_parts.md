# `nimblecas.mechanical_parts` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mechanical_parts/mechanical_parts.cppm`, `mechanical_parts.cpp`

Mechanical components for simulation: gears, belts, clutches, stops, play and sensors, along a line and about an axis. Each function returns a `Component` with the name and pins described. Pins carry a position or an angle (the `across` variable), and the force or torque that flows into the part (the `through` variable). Parameters are not validated: incorrect values give the solution of the equations as written or an error from the simulator.

```cpp
import nimblecas.mechanical_parts;   // namespace nimblecas::sim
```

Depends on [`core`](core.md) and [`simulation`](simulation.md).

| Group | Name | Pins | Equation |
|---|---|---|---|
| Transmissions | `rack_and_pinion(name, radius)` | `shaft` (rotational), `rack` (translational) | The rack moves by `radius * angle` |
| Transmissions | `lossy_gear(name, ratio, efficiency, smoothing)` | `a`, `b` (rotational) | `angle(a) = ratio * angle(b)`; of the power entering at one side, `efficiency` fraction leaves at the other |
| Transmissions | `planetary_gear(name, teeth)` | `sun`, `carrier`, `ring` (rotational) | `w(sun) + teeth * w(ring) = (1 + teeth) * w(carrier)` |
| Transmissions | `differential_gear(name, ratio)` | `shaft`, `left`, `right` (rotational) | `angle(shaft) = ratio * mean(angle(left), angle(right))` |
| Transmissions | `belt_drive(name, ra, rb, stiffness, damping)` | `a`, `b` (rotational on radii ra, rb) | Force `stiffness * stretch + damping * d(stretch)/dt`, where `stretch = ra * angle(a) - rb * angle(b)` |
| Transmissions | `shaft_play(name, stiffness, gap)` | `a`, `b` (rotational) | No torque while angles differ by less than `gap / 2`; then `stiffness * (excess)` |
| Friction and stops | `rotational_friction(name, viscous, coulomb, smoothing)` | `flange` (rotational) | `torque = -(viscous * w + coulomb * tanh(w / smoothing))` |
| Friction and stops | `clutch(name, smoothing)` | `a`, `b` (rotational), input `u` | `torque(u) = u * tanh((w(a) - w(b)) / smoothing)` from `a` to `b`; creeps (no sticking) |
| Friction and stops | `end_stop(name, low, high, stiffness, damping)` | `flange` (translational) | Free between limits; beyond pushed back by `stiffness * d * (1 + damping * d')` where `d` is depth |
| Friction and stops | `rotary_end_stop(name, low, high, stiffness, damping)` | `flange` (rotational) | Like end stop but for angles |
| Sensors | `motion_sensor(name)` | `a`, `b` (translational or rotational), outputs `x`, `v` | `x = position(b) - position(a)`, `v = x'` |
| Sensors | `rotary_motion_sensor(name)` | `a`, `b` (rotational), outputs `x`, `v` | `x = angle(b) - angle(a)`, `v = x'` |
| Sensors | `force_sensor(name)` | `a`, `b` (translational), output `f` | `f = force from a to b`; pins are rigidly connected |
| Sensors | `torque_sensor(name)` | `a`, `b` (rotational), output `f` | `f = torque from a to b`; pins are rigidly connected |

## Limits

- The rack-and-pinion is ideal; the direction of motion determines the sign.
- The lossy gear loses power (efficiency < 1) equally in both directions. The loss is smoothed near zero rotation to avoid a discontinuity in the torque.
- The planetary gear is ideal. The sum `w(sun) + teeth * w(ring) = (1 + teeth) * w(carrier)` must hold; other constraints come from the connections.
- The differential is ideal. The shaft angle is the average of the two side angles, weighted by the ratio.
- The belt drive pulls with a stiffness and damping term. It goes slack (tension becomes zero) but is not modeled in the slack state; the stiffness becomes zero from that instant.
- Shaft play is a gap; there is no torque until the gap is crossed. Then a stiffness term acts.
- The rotational friction is Coulomb plus viscous, smoothed by `tanh` near zero.
- The clutch can transmit torque `u * force_limit` where `force_limit` depends on the slip speed. It creeps: there is no static friction.
- End stops are Hunt-Crossley models: the contact stiffness acts with a damping term. At the limits themselves the gap is zero; outside the gap the force is zero.
- The sensors take no power. The motion sensor reads the difference of positions or angles and its rate. The force sensor reads what goes from pin `a` to pin `b`.

## Errors

Errors are from the simulator `simulate`. Components refuse `domain_error` if the efficiency of a gear is outside (0, 1] or if other parameters are out of range.

## Example

A pinion of radius 0.5 m with 3 N·m torque on an inertia of 2 kg·m² is connected through a rack-and-pinion to a mass of 4 kg. The combined inertia is 2 + 4 / 0.25 = 3 kg·m². The angular acceleration is 1 rad/s²:

```cpp
const auto torque_in = torque("t", num(3));
const auto pinion = inertia("j", 2);
const auto gear = rack_and_pinion("k", 0.5);
const auto load = mass("m", 4);
const Model m{
    .components = {torque_in, pinion, gear, load},
    .connections = {{"t.flange", "j.flange"}, {"j.flange", "k.shaft"}, {"k.rack", "m.flange"}}
};
const auto result = simulate(m, 2.0);
```

## See also

[`simulation`](simulation.md), [`electronic_parts`](electronic_parts.md)
