# `nimblecas.attitude` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/attitude/attitude.cppm`, `attitude.cpp`

The attitude of a spacecraft from directions it sees, at one time and filtered with gyroscopes. The attitude is the rotation from the body axes to the reference frame, held as a unit quaternion. Double precision, radians.

```cpp
import nimblecas.attitude;   // namespace nimblecas::astro
```

Depends on [`core`](core.md) and [`astrodynamics`](astrodynamics.md).

## API

| Function or Type | Use for |
| :--- | :--- |
| `Attitude` | The rotation from body to reference axes. Build with `make`, `about` or `from_matrix`. Use `to_reference` and `to_body` to rotate vectors. `turned` rotates the attitude further; `rotation_to` finds the rotation between two attitudes. |
| `DirectionPair` | One direction in both frames, with its measurement error sigma in radians. |
| `triad` | The attitude from two directions (Black's method). |
| `attitude_from_directions` | The attitude of least misfit from two directions on (Wahba's problem), by Davenport's matrix. |
| `AttitudeFilter` | A Kalman filter for the attitude and the gyroscope bias. `turn` advances it over a time step; `observe` takes in one direction. |
| `GyroErrors` | The process noise of the filter: angle walk and bias walk of the gyroscopes. |

## Types

| Name | Meaning |
| :--- | :--- |
| `Attitude` | Holds a unit quaternion w + x i + y j + z k. No arguments gives the identity (no rotation). |
| `DirectionPair` | `body` (as measured), `reference` (as known), and `sigma` (the measurement error in radians, in each of the two axes across the direction). The lengths of the directions do not matter. |
| `AttitudeFix` | From `attitude_from_directions`: the `attitude`, its `covariance` (for the rotation error in body axes), and `misfit` (the sum of squared distances over sigma squared; about 2 n - 3 for n directions and the right sigmas). |
| `AttitudeFilter` | A filter state. Access with `attitude`, `bias` and `covariance`. |
| `GyroErrors` | `angle_walk` (radians per root of the time unit) and `bias_walk` (radians per time unit per root of the time unit). |
| `Covariance6` | A 6 by 6 symmetric matrix for the covariance of the rotation and the bias. |

## Limits

- Directions less than 1e-9 apart, or from the opposite, in one of the frames do not determine an attitude.
- For `attitude_from_directions`, at least two directions are needed. The eigenvector of Davenport's matrix is refined by three Gauss-Newton steps. Two attitudes that fit equally well are `domain_error`. With the right sigmas and n directions, the misfit is about 2 n - 3.
- The covariance is for the sigmas given in the `DirectionPair` entries; it is not rescaled by the residuals.
- The error of the filter is a small rotation in body axes. Its noise is that for a rotation of much less than a radian in one step.
- A step that is refused leaves the filter as it was.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A quaternion of 0, an axis of 0, a matrix that is not orthonormal within 1e-8 or not right-handed, a direction of 0, a sigma that is not positive, numbers that are not finite, directions that do not determine an attitude, or a covariance that is not symmetric and positive semi-definite. |
| `overflow` | A result is not finite. |

## Example

The axes x and y of the body along y and z of the reference frame are a third of a turn about (1, 1, 1):

```cpp
const std::vector<DirectionPair> seen{{.body = {1, 0, 0}, .reference = {0, 1, 0}, .sigma = 1e-3},
                                      {.body = {0, 1, 0}, .reference = {0, 0, 1}, .sigma = 1e-3}};
const auto fix = attitude_from_directions(seen);
const auto x_axis = fix.transform([](const AttitudeFix& f) { return f.attitude.to_reference({1, 0, 0}); });  // (0, 1, 0)

// One step of a filter that starts from it.
Covariance6 start{};
for (std::size_t i = 0; i < 6; ++i) {
    start[i][i] = 1e-6;
}
auto filter = AttitudeFilter::make(fix.transform([](const AttitudeFix& f) { return f.attitude; }).value_or(Attitude{}), {}, start, {.angle_walk = 1e-6, .bias_walk = 1e-8});
const auto misfit = filter.and_then([](AttitudeFilter& f) {
    return f.turn({0, 0, 0.01}, 1.0).and_then([&] { return f.observe({.body = {1, 0, 0}, .reference = {0, 1, 0}, .sigma = 1e-3}); });
});
```

## See also

[`astrodynamics`](astrodynamics.md), [`attitude_control`](attitude_control.md)
