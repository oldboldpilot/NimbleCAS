# `nimblecas.orbit_perturbations` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/orbit_perturbations/orbit_perturbations.cppm`, `forces.cpp`, `propagation.cpp`,
`sgp4.cpp`

Perturbing accelerations, three formulations of perturbed motion, element rates, lifetime and SGP4.
Depends on [`core`](core.md), [`astrodynamics`](astrodynamics.md) and [`odesolve`](odesolve.md).

```cpp
import nimblecas.orbit_perturbations;   // namespace nimblecas::astro
```

## API

| Function | Result |
| :--- | :--- |
| `zonal_field`, `harmonic_acceleration`, `harmonic_potential` | zonal, sectoral and tesseral terms to degree 360 by Cunningham's normalized recursion |
| `third_body`, `air_density`, `drag`, `solar_pressure`, `relativity`, `local_components` | disturbing accelerations |
| `cowell`, `encke`, `gauss_variation` | propagation under any acceleration, by dop853 |
| `gauss_rates`, `lagrange_rates` | rates of the modified equinoctial and of the Keplerian elements |
| `averaged_elements` | mean elements by averaging over one period |
| `decay_rates`, `orbital_lifetime` | orbit-averaged drag and time to re-entry |
| `parse_tle`, `sgp4_initialize`, `sgp4` | two-line elements and SGP4/SDP4 |

## Limits

- `gauss_variation` uses equinoctial elements, singular at an inclination of pi.
- `averaged_elements` is its own definition of mean elements, not Brouwer's and not SGP4's.
- The atmosphere is one exponential layer on a spherical body; a lifetime is no better than it.
- Tides, albedo and the precession of the harmonic field's frame are not included: the caller
  rotates the position into the body frame (`nimblecas.astro_time`) and the acceleration back.

## SGP4

The model is that of Vallado, Crawford, Hujsak and Kelso, "Revisiting Spacetrack Report #3" (AIAA
2006-6753), ported from python-sgp4 2.27 (Brandon Rhodes, MIT licence). The test carries their
verification set (`SGP4-VER.TLE`, `tcppver.out`, as distributed with python-sgp4): 187 states of
their satellites agree to 4.1e-6 km and 1.9e-9 km/s with WGS-72 constants and the improved mode.
The largest differences are on satellite 23333, and python-sgp4 shows the same 4.1e-6 km when
given the epoch without the rounding of a double Julian date.

Where the reference code reports an error (decay, eccentricity out of range) this returns
`undefined_value`. A mean motion below 4e-5 rad/min (outside the Earth's sphere of influence) is
`domain_error`, which refuses the error case 33334 at once. Three
lines of the set (33333 to 33335) have wrong checksums and are refused unless column 69 is removed.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, a wrong checksum, a point inside half the reference radius |
| `overflow` | a result is not finite |
| `not_converged` | the integration ran out of steps, or the lifetime exceeds the limit |
| `undefined_value` | SGP4 has no state at that time |

## Example

From `tests/orbit_perturbations_tests.cpp`:

```cpp
const auto field = *zonal_field(mu, radius, std::array{1.08262668e-3, -2.53265649e-6});
const Acceleration extra = [&](double, const State& s) { return harmonic_acceleration(field, s.r); };
const auto later = encke(start, 0.0, 86400.0, mu, extra, {.tolerance = 1e-13});

const auto satellite = sgp4_initialize(*parse_tle(line1, line2), Sgp4Gravity::wgs72, Sgp4Mode::improved);
const auto state = sgp4(*satellite, 360.0);   // km and km/s, TEME
```
