# `nimblecas.bounded_thrust` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bounded_thrust/bounded_thrust.cppm`, `bounded_thrust.cpp`

Transfers with an engine of bounded thrust: the least fuel in a given time, and the least time. By Pontryagin's principle, the thrust points against the costate of the velocity, and the engine is on or off by the sign of a switching function. The costates at the start are found by Newton's method, led to the answer from the orbit without thrust through easier problems. The answer satisfies the necessary conditions of a minimum and reaches the target; that no other transfer is better is not proven. Double precision, any consistent units.

```cpp
import nimblecas.bounded_thrust;   // namespace nimblecas::astro
```

Depends on [`core`](core.md) and [`astrodynamics`](astrodynamics.md).

## API

| Function | Result |
| :--- | :--- |
| `minimum_fuel_transfer` | The transfer that meets the target at a given time with the most mass left. |
| `minimum_time_transfer` | The transfer that meets the target as early as possible, with full thrust all the way. |

## Types

| Name | Meaning |
| :--- | :--- |
| `ThrustProblem` | `start` and `target` orbits (each a `State`, at time 0), gravitational parameter `mu`, spacecraft `mass`, maximum `thrust`, and `exhaust_speed` (infinite means mass is constant). The target moves freely in the same field from time 0, and the transfer meets it. |
| `ThrustOptions` | `revolutions` (the number of whole turns round the centre, by true longitude in the plane of the start orbit; empty means the number closest to what the mean of the two orbits makes in that time), and `samples` (2 to 1e6, spread evenly over the time). |
| `ThrustPoint` | One point along the transfer: `time`, `state`, `mass`, and `thrust` vector in the same units as in `ThrustProblem`. |
| `ThrustTransfer` | `duration`, `final_mass`, `impulse` (the integral of thrust over mass, a change of speed), `switches` (times at which the engine turns on or off), and `points` (the trajectory sampled). The `position_costate`, `velocity_costate` and `mass_costate` at the start satisfy Pontryagin's principle. |

## Limits

- The start and target orbits must have the same sense of rotation around the centre (determined by the cross product of the positions with the velocities).
- The start and target must not be at the centre.
- The mass must be positive. Mass falls by `thrust / exhaust_speed` per unit time.
- For minimum fuel, if full thrust all the way cannot meet the target in the given time, the solver fails.
- For minimum time, the given time must be an upper bound on the time to reach the target. The search goes down from there.
- The necessary conditions are satisfied; sufficiency is not checked. Local minima exist for transfers with multiple revolutions.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A number that is not finite or out of range, a start or target whose orbit has no elements (see `astrodynamics`), or a target orbit that turns the opposite way of the start. |
| `not_converged` | No transfer was found: the time is too small, the thrust is too small for the given time, or the search failed. |
| `overflow` | A result is not finite. |

## Example

From `tests/bounded_thrust_tests.cpp`:

```cpp
const ThrustProblem p{.start = {.r = {5, 0, 0}, .v = {0, 1, 0}}, .target = {.r = {5, 0, 1}, .v = {0, 1, 0}}, .mu = 0.0, .mass = 1.0, .thrust = 1.0};
const auto fuel = minimum_fuel_transfer(p, 2.5, {.samples = 6});
const auto time = minimum_time_transfer(p, 10.0);
// Over 1 m from rest to rest: the engine is off from 0.5 to 2.0, and the least time is 2.
```

## See also

[`astrodynamics`](astrodynamics.md), [`low_thrust`](low_thrust.md)
