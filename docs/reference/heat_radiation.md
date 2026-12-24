# `nimblecas.heat_radiation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/heat_radiation/heat_radiation.cppm`

Thermal radiation: blackbodies, view factors, and the exchange between diffuse gray surfaces. The calculations are in
double precision and SI units. Surfaces are opaque, diffuse and gray, with a uniform radiosity, and the medium between
them does not take part.

References: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 12
and 13.

| Group | Name | What it is |
|---|---|---|
| Blackbodies | `kStefanBoltzmann` | The Stefan-Boltzmann constant sigma, 5.670374419184429e-8 W/(m^2 K^4), from the exact constants of the SI |
| Blackbodies | `blackbody_power` | sigma T^4, for T >= 0 |
| Blackbodies | `spectral_power` | Planck's law: the power for each meter of wavelength, in W/m^3, for a wavelength above 0 and a temperature above 0 |
| Blackbodies | `peak_wavelength` | Wien's law: the wavelength at which `spectral_power` is greatest, at a temperature |
| Blackbodies | `band_fraction` | The part of the power at wavelengths from `shortest` >= 0 to `longest`, which may be infinite |
| View factors | `parallel_rectangles_view` | The view factor between two equal rectangles a x b that face each other at a `distance`. The ratios of a and b to the distance are from 1e-3 to 1e3 |
| View factors | `perpendicular_rectangles_view` | The view factor between two rectangles at a right angle with the common `edge`, of the widths `first` and `second`. The ratios of the widths to the edge are from 1e-3 to 1e3 |
| View factors | `coaxial_disks_view` | The view factor between two disks on one axis, of the radii `radius1` and `radius2`, at a `distance` |
| View factors | `PlanePoint` | The alias `std::array<double, 2>`, a point in the plane |
| View factors | `segment_view` | The view factor between long strips, whose sections are the segments from `a` to `b` and from `c` to `d`, by Hottel's crossed strings. The segments have to see each other fully, with nothing between them. Only a check that neither crosses the line through the other is made |
| Exchange | `RadiatingSurface` | `area`, `emissivity` (in (0, 1], 1 by default), `temperature` (optional; without it `heat` is given, and it is 0 for a surface that only reradiates) and `heat` (net, leaving the surface, in W) |
| Exchange | `SurfaceRadiation` | `temperature`, `radiosity` (W/m^2) and `heat` (net, leaving) |
| Exchange | `solve_enclosure` | The `SurfaceRadiation` of each surface of an enclosure of 1 to 200 surfaces, with the view factors F_ij given row by row in `view` |
| Exchange | `two_surface_exchange` | The heat from the first to the second of two surfaces that see only each other or themselves, with the temperatures given: sigma (T1^4 - T2^4) / ((1 - e1) / (e1 A1) + 1 / (A1 F12) + (1 - e2) / (e2 A2)), where `view` is F12 |
| Exchange | `shielded_plates` | The heat for one square meter of two large parallel plates, with thin shields between them that have the emissivities of the `shields` on both sides. The areas are not used |
| Exchange | `radiation_coefficient` | h = e sigma (T1 + T2) (T1^2 + T2^2), for a small surface in large surroundings, so that e sigma (T1^4 - T2^4) = h (T1 - T2) |

## Limits

- The calculations are in double precision and SI units. Surfaces are opaque, diffuse and gray, with a uniform
  radiosity. The medium between them does not take part.
- `blackbody_power` needs T >= 0. `spectral_power` needs a wavelength above 0 and a temperature above 0.
- `band_fraction` needs `shortest` >= 0.
- The ratios of the sides of the rectangles to their distance or edge are from 1e-3 to 1e3.
- `RadiatingSurface.emissivity` is in (0, 1].
- `solve_enclosure` takes 1 to 200 surfaces. Each row of `view` adds up to 1 within 1e-6. A_i F_ij = A_j F_ji holds
  within 1e-6 of the larger area. The heats of the result add up to 0 within these errors. A given heat that would
  need a temperature below 0 is a domain error.
- `segment_view` takes segments that see each other fully.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside its range, or view factors that contradict each other. Examples: `band_fraction` with `shortest` above `longest`; `solve_enclosure` with a row of `view` that does not add up to 1 |
| `division_by_zero` | `solve_enclosure`, when the data do not determine the solution. Examples: only heats are given, or a group of surfaces sees no surface with a given temperature |

## Example

The tests use the helper `near`, defined in the anonymous namespace of `tests/heat_radiation_tests.cpp`. `near` checks
that the relative error of `got` against `want` is within `relative`. The lines below are copied from the
`exchange` test:

```cpp
auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

const RadiatingSurface hot{.area = 2, .emissivity = 0.8, .temperature = 1000};
const RadiatingSurface cold{.area = 2, .emissivity = 0.5, .temperature = 500};
const double net = 53159.76017985402;  // sigma (1000^4 - 500^4)
// Parallel plates: 1 / (1 / e1 + 1 / e2 - 1) = 4 / 9.
near(t, two_surface_exchange(hot, cold, 1).value(), 2 * net * 4 / 9, 1e-14, "plates");
```

The check passes when the heat from the hot plate to the cold one is 2 * net * 4 / 9 W, the value for parallel
plates, to a relative error of 1e-14.

## Verification

`tests/heat_radiation_tests.cpp` checks known answers. Its header says that Planck's law and its integral were checked
with mpmath, that the view factors were checked by numerical integration of their definition, and that simple
enclosures were checked against textbook formulas (Incropera and DeWitt, chapter 13). The tests cover these cases:

- Blackbodies: the power at 1000 K, Planck's law at one point, Wien's law against the CODATA constant, and band
  fractions at a few wavelengths with the rest of the power. A band from a longer to a shorter wavelength is
  `domain_error`, and so is a negative temperature.
- View factors: the parallel, perpendicular and coaxial closed forms. The six faces of a cube add up to 1. Two long
  strips at a right angle and opposite strips give the closed values. Segments that cross each other are
  `domain_error`.
- Exchange: parallel plates, plates without a shield and with one shield, and the coefficient of a small surface. A
  long triangular duct of equal sides, black, with one side insulated, gives the stated heat of its hot and cold sides
  and the temperature of the insulated side. Given heats instead of temperatures give the same temperatures.
- Errors: an enclosure whose view factors do not add up to 1 is `domain_error`. Given heats alone, and two pairs of
  surfaces that do not see each other, are `division_by_zero`.

`tests/fuzz/heat_radiation_fuzz.cpp` checks each function with the properties of its physics, on random inputs from a
seed. The checks are these:

- `spectral_power`, `band_fraction`: the integral of the spectral power over a band, by a Gauss rule on a logarithmic
  scale, equals the band fraction times the blackbody power. The fractions of the bands that cover all wavelengths add
  up to 1.
- `peak_wavelength`: the spectral power at the peak is not below its value at any other wavelength tried.
- `blackbody_power`: the power at T times u is u^4 times the power at T.
- `parallel_rectangles_view` and `perpendicular_rectangles_view`: the view factors of a closed box add up to 1, and
  reciprocity holds for each pair of faces.
- `coaxial_disks_view`: the view factors are reciprocal, and a small disk sees a large one by the stated formula. Two
  disks in a common sphere agree with the cap formula.
- `segment_view` and `solve_enclosure`: the view factors of a convex polygon add up to 1 in each row. Each surface
  meets its own heat balance, and the heats add up to 0. The same state is found when some temperatures are given as
  heats.
- `two_surface_exchange`, `shielded_plates` and `radiation_coefficient`: the coefficient times the temperature
  difference equals the radiative flow of the surface. With one shield of the plates' emissivity, the flow is half
  that without the shield.
- Any argument: the values that are returned are finite, and the view factors are in [0, 1].
