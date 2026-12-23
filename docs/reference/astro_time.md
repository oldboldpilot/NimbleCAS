# `nimblecas.astro_time` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/astro_time/astro_time.cppm`, `time.cpp`, `ephemeris.cpp`, `data.cpp`

Time scales, Earth orientation, coordinate frames and low-precision ephemerides. Depends on
[`core`](core.md) and [`astrodynamics`](astrodynamics.md), whose vector types it uses.

```cpp
import nimblecas.astro_time;   // namespace nimblecas::astro
```

## Models

| Quantity | Model |
| :--- | :--- |
| Precession and frame bias | IAU 2006, Fukushima-Williams angles |
| Nutation | IAU 2000B (77 terms and a constant planetary offset) |
| Earth rotation, sidereal time | IAU 2000 angle, GMST 2006; apparent time adds the equation of the equinoxes with two complementary terms |
| Polar motion | IAU 2000, with the TIO locator |
| TDB - TT | USNO Circular 179, eq. 2.6 (about 10 µs, 1600 to 2200) |
| Leap seconds | IERS table, 1972-01-01 to 2027-06-28 |
| Planets | Simon et al. (1994) mean elements (ERFA `plan94`) |
| Moon | Meeus's truncation of ELP 2000-82 (ERFA `moon98`) |

The coefficient tables are generated from the sources of ERFA 2.0.1, which derives from the IAU
SOFA collection (Copyright (C) 2013-2023, NumFOCUS Foundation, BSD 3-clause).

GCRS to ITRS built here differs from astropy (ERFA `c2t06a`, IAU 2006/2000A) by at most 0.73 mas
at 54 dates from 1996 to 2050. UT1 - UTC and the pole coordinates are the caller's.

## API

| Function | Result |
| :--- | :--- |
| `julian_date`, `calendar_from_julian`, `add_seconds`, `seconds_between` | two-part Julian dates, Gregorian or Julian calendar |
| `delta_at`, `utc_to_tai`, `tai_to_utc`, `utc_to_ut1` | leap seconds and UTC, second 60 included |
| `tai_to_tt`, `tt_to_tai`, `tt_to_tdb`, `tdb_to_tt` | uniform scales |
| `earth_rotation_angle`, `mean_sidereal_time`, `apparent_sidereal_time` | Greenwich angles |
| `mean_obliquity`, `nutation`, `bias_precession_matrix`, `precession_nutation_matrix` | GCRS to the equator and equinox of date |
| `polar_motion_matrix`, `terrestrial_matrix`, `rotate_vector`, `rotate_back` | GCRS to ITRS |
| `wgs84`, `grs80`, `geocentric_from_geodetic`, `geodetic_from_geocentric`, `look_angles` | ellipsoid and topocentric coordinates |
| `spherical_from_vector`, `vector_from_spherical`, `ecliptic_from_equatorial`, `equatorial_from_ecliptic`, `galactic_from_icrs`, `icrs_from_galactic` | celestial coordinates |
| `planet_state`, `sun_position`, `moon_position` | au and au/day on the J2000 equator |

## Types

| Name | Meaning |
| :--- | :--- |
| `JulianDate` | Two parts: `day` and `fraction`, the fraction of the day since the day's start. |
| `CalendarTime` | `year`, `month`, `day`, `hour`, `minute` and `second`. The second is below 60, or below 61 in a UTC leap second. |
| `CalendarKind` | `gregorian` or `julian`: the calendar of `julian_date` and `calendar_from_julian`. |
| `Ellipsoid` | `radius` (equatorial) and `flattening` (0 <= f < 0.5). `wgs84()` and `grs80()` give the standard ones, in metres. |
| `Geodetic` | `latitude`, `longitude` (east) and `height` above the ellipsoid, in the unit of its radius. |
| `Horizontal` | `azimuth` (from north through east, in [0, 2 pi)), `elevation` and `range`. Returned by `look_angles`. |
| `Spherical` | `longitude` (in [0, 2 pi)), `latitude` and `radius`. Used by `spherical_from_vector` and `vector_from_spherical`. |

## Accuracy of the ephemerides

Planets, heliocentric, against JPL DE200, as stated in ERFA `plan94.c`: RMS position error over
1960-2025 and largest longitude error over 1800-2100.

| Body | RMS (km) | Longitude (arcsec) |
| :--- | ---: | ---: |
| Mercury | 334 | 7 |
| Venus | 1060 | 7 |
| Earth-Moon barycentre | 2010 | 9 |
| Mars | 7690 | 26 |
| Jupiter | 71700 | 78 |
| Saturn | 199000 | 87 |
| Uranus | 564000 | 86 |
| Neptune | 158000 | 11 |

Dates from the years 1000 to 3000 are accepted; the figures above are for the intervals named.
`sun_position` is minus the Earth-Moon barycentre. The Earth lies up to 4700 km (6.5 arcsec) from
that point, so the Sun is in error by that much more.

`moon_position` (1950 to 2100), against ELP/MPP02 as stated in ERFA `moon98.c`: RMS 2.9 arcsec and
6.1 km, at worst 18.3 arcsec and 31.7 km.

## Not included

TCG, TCB and UTC before 1972; IAU 2000A nutation and the CIO-based matrices; refraction,
aberration, light time and parallax of observed places; velocities of the Moon.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | non-finite argument, a date or time that does not exist, a bad ellipsoid, a point near the centre |
| `not_implemented` | a date outside the span of a table or a stated accuracy |
| `overflow` | a result is not finite |
| `not_converged` | geodetic coordinates did not reproduce the point |

## Example

From `tests/astro_time_tests.cpp`:

```cpp
const auto tai = utc_to_tai({2016, 12, 31, 23, 59, 60.5});           // the leap second
const auto site = geocentric_from_geodetic({-1.2, 0.7, 1234.5}, wgs84());
const auto moon = moon_position({2460000.5, 0.25});                   // au
```
