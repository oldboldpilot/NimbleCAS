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

## Types

| Name | Meaning |
| :--- | :--- |
| `GravityField` | `mu`, `radius`, and the fully normalized coefficients `c[n][m]` and `s[n][m]` for 0 <= m <= n. Degree-0 terms are ignored; `mu` is the central term. Built by `zonal_field` or taken from a geodetic model. |
| `Atmosphere` | `reference_density`, `reference_altitude`, `scale_height`, `body_radius` (altitude is |r| minus this) and `rotation_rate` (about z; the air turns with the body). |
| `Radiation` | `pressure`, `unit_distance`, `body_radius` and `sun_radius`, for `solar_pressure`. |
| `Integration` | `tolerance` (the relative local error of a step, from 1e-14 to 1e-2; default 1e-12) and `max_steps` (default 100000). |
| `KeplerElements` | `a`, `e`, `i`, `raan`, `argp` and `mean_anomaly`. |
| `DecayRates` | `a` and `e`: the orbit-averaged rates of the semi-major axis and eccentricity from drag. |
| `Tle` | The fields of a two-line element set: `number`, `epoch_year`, `epoch_day` (1.0 is 1 January, 0 h UTC), `ndot` and `nddot` (as printed, rev/day^2 and rev/day^3), `bstar` (1 / Earth radii), the angles in radians (`inclination`, `raan`, `eccentricity`, `argp`, `mean_anomaly`), and `mean_motion` (radians per minute, the Kozai mean motion). |
| `Sgp4Gravity` | `wgs72_old`, `wgs72` or `wgs84`: the gravity constants used by SGP4. |
| `Sgp4Mode` | `improved`, or `afspc` to reproduce the operational code where it differs. |
| `Sgp4` | An initialized satellite: a shared record and `deep_space` (true for a deep-space orbit). Made by `sgp4_initialize`. |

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
| `inexact` | `cowell`, `gauss_variation`: a passage so close to the centre that the steps lost the energy; use [`propagate_ks`](regularisation.md) |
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
