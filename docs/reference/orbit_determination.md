# `nimblecas.orbit_determination` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/orbit_determination/orbit_determination.cppm`, `orbit_determination.cpp`

Initial orbits from three positions or three lines of sight, batch least squares and sequential
filtering, all with two-body dynamics. Depends on [`core`](core.md),
[`astrodynamics`](astrodynamics.md) and [`kalman`](kalman.md).

```cpp
import nimblecas.orbit_determination;   // namespace nimblecas::astro
```

## API

| Function | Result |
| :--- | :--- |
| `gibbs`, `herrick_gibbs` | velocity at the second of three positions (Gibbs: spacing at least 1 degree; Herrick-Gibbs: 1e-6 radian to 5 degrees) |
| `line_of_sight_direction` | unit vector from right ascension and declination |
| `gauss_angles`, `laplace_angles` | every orbit found through three lines of sight |
| `double_r` | one orbit, from guesses of the first and last distances |
| `predicted_observation` | what a direction, range or range-rate observation of a state would read |
| `batch_least_squares` | state at an epoch with its 6 by 6 covariance |
| `orbit_estimate`, `orbit_predict`, `orbit_update` | extended or unscented filter of `nimblecas.kalman` |

## Types

| Name | Meaning |
| :--- | :--- |
| `Observation` | `time`, `kind` (a `Measurement`), `station` and `station_velocity` (used by range-rate), `value`, `value2` (zero except for directions), and `sigma` (for one component; for directions, in radians on the sky). Input to `predicted_observation`. |
| `Sighting` | `time`, `station` (of the observer) and `direction` (towards the object, any length). |
| `Fit` | `state` (at the epoch), `covariance` (for the sigmas given; not rescaled by the residuals), `rms` (of the weighted residuals) and `iterations`. Returned by the fit. |

## Limits

- No perturbations, light time, aberration or refraction.
- An angles-only answer is a two-body orbit that reproduces the three directions to 1e-12 rad. Three
  directions can fit more than one orbit, so `gauss_angles` and `laplace_angles` return every one
  they find, and the caller must choose.
- Three positions must be less than one revolution apart. Given out of time order, they yield the
  velocity of the reverse motion, not an error.
- Laplace's method takes derivatives of the direction, so its arc must be short.
- The covariance is for the sigmas given; it is not rescaled by the residuals.
- A filter's prediction is as linear as its step is short; the process noise is the caller's.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, coplanar lines of sight, collinear positions, vectors out of a plane, a singular normal matrix |
| `not_implemented` | Gibbs below 1 degree, Herrick-Gibbs below 1e-6 radian or above 5 degrees |
| `not_converged` | no refinement or fit settled |
| `overflow` | a result is not finite |

## Example

From `tests/orbit_determination_tests.cpp`:

```cpp
const auto velocity = gibbs(r1, r2, r3, mu, 1e-6);
const auto orbits = gauss_angles(sightings, mu);            // states at the second time
const auto fit = batch_least_squares(observations, guess, 0.0, mu, 30);
```
