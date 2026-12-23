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
- The atmosphere is a single exponential layer on a spherical body, so a lifetime is only as good
  as that model.
- Tides and albedo are not modelled. The harmonic field is in the body-fixed frame: the caller
  rotates the position into that frame, and the acceleration back (see `nimblecas.astro_time`).

## SGP4

The model is that of Vallado, Crawford, Hujsak and Kelso, "Revisiting Spacetrack Report #3" (AIAA
2006-6753), ported from python-sgp4 2.27 (Brandon Rhodes, MIT licence). The test carries their
verification set (`SGP4-VER.TLE`, `tcppver.out`, as distributed with python-sgp4). The test runs
every row with WGS-72 constants and the improved mode, and asserts agreement within 1e-5 km and
3e-9 km/s. The largest difference is on satellite 23333, about 4e-6 km. The test notes that the
unrounded epoch moves by the same amount on that satellite.

Where the reference code reports an error (decay, eccentricity out of range) this returns
`undefined_value`. `sgp4_initialize` refuses a mean motion below 4e-5 rad/min with `domain_error`,
because such an orbit lies outside the Earth's sphere of influence. Three lines of the set
(33333 to 33335) have wrong checksums, so `parse_tle` refuses them as published. The test reads
them with column 69 removed.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, a wrong checksum, a point inside half the reference radius |
| `overflow` | a result is not finite |
| `not_converged` | the integration ran out of steps, or the periapsis altitude had not reached re-entry by `max_time` |
| `undefined_value` | SGP4 has no state at that time (decay, eccentricity out of range) |
| any other | an error returned by the caller's acceleration, which stops the integration |

## Example

From `tests/orbit_perturbations_tests.cpp`:

```cpp
const auto field = *zonal_field(mu, radius, std::array{1.08262668e-3, -2.53265649e-6});
const Acceleration extra = [&](double, const State& s) { return harmonic_acceleration(field, s.r); };
const auto later = encke(start, 0.0, 86400.0, mu, extra, {.tolerance = 1e-13});

const auto satellite = sgp4_initialize(*parse_tle(line1, line2), Sgp4Gravity::wgs72, Sgp4Mode::improved);
const auto state = sgp4(*satellite, 360.0);   // km and km/s, TEME
```
