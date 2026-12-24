# `nimblecas.heat_conduction` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/heat_conduction/heat_conduction.cppm`

Heat conduction in solids: resistances, shape factors, fins, and transients of lumped, semi-infinite and finite
bodies. The calculations are closed formulas and series in double precision, for constant properties, in SI units.
Solutions on general domains are in `nimblecas.finite_elements` and `nimblecas.pde_separation`.

References: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 3 to
5.

| Group | Name | What it is |
|---|---|---|
| Steady conduction | `BodyShape` | The shapes `plate` (positions from the middle, half thickness L), `cylinder` (from the axis, radius L) and `sphere` (from the centre, radius L) |
| Steady conduction | `layer_resistance` | The resistance in K/W of a layer between the positions `inner` and `outer`. For a plate, (outer - inner) / (k A) with the area `extent`. For a cylinder, log(outer / inner) / (2 pi k extent) with the length `extent`. For a sphere, (1/inner - 1/outer) / (4 pi k), where `extent` is not used |
| Steady conduction | `film_resistance` | 1 / (h A) of a surface with the film coefficient `coefficient` and the `area` |
| Steady conduction | `series_resistance` | The sum of resistances >= 0 |
| Steady conduction | `parallel_resistance` | The inverse of the sum of the inverses of resistances >= 0 |
| Steady conduction | `critical_insulation_radius` | The outer radius of insulation at which most heat is lost: k / h for a cylinder and 2 k / h for a sphere. A plate has none |
| Steady conduction | `source_temperature` | The temperature at `position` in a body of size L with a uniform source (W/m^3) and a surface temperature `surface` |
| Shape factors | `ShapeFactor` | The kinds `buried_sphere`, `buried_cylinder`, `two_cylinders`, `eccentric`, `disk_on_medium`, `cube_edge` and `cube_corner`. The heat flow is S k (T1 - T2) |
| Shape factors | `shape_factor` | The shape factor S of a `ShapeFactor` with the arguments a, b and c. For `buried_sphere`, a is the diameter and b the depth of the centre, more than a / 2, below an isothermal plane. For `buried_cylinder`, a is the diameter, b the depth of the axis, more than a / 2, and c the length, at least 10 a, without the heat of the ends. For `two_cylinders`, a and b are diameters and c the distance of the axes, for a unit length. For `eccentric`, a is the inner and b the outer diameter, and c the distance of the axes, for a unit length. For `disk_on_medium`, a is the diameter of an isothermal disk on a half space. For `cube_edge`, a is the length of an edge between two walls. For `cube_corner`, a is the thickness of the walls at a corner |
| Fins | `FinShape` | The shapes `straight` (constant thickness, for a unit width), `triangular` (thickness at the base and zero at the tip, for a unit width), `pin` (a rod, where the thickness is its diameter) and `annular` (constant thickness on a tube with the radius `base_radius`) |
| Fins | `Fin` | A fin with `shape` (`straight` by default), `length` from the base to the tip, `thickness`, `base_radius`, `conductivity` and `coefficient` of the film |
| Fins | `FinPerformance` | `area` of the surface, `efficiency` (the heat over that of a fin as hot as its base), `heat` (for each kelvin between base and fluid, in W/K), `effectiveness` (the heat over that of the base without a fin) and `biot`, h t / (2 k) or h d / (4 k) |
| Fins | `fin_performance` | The `FinPerformance` of a `Fin`. The tip is taken by a corrected length, except for the triangular fin |
| Fins | `finned_surface_efficiency` | The efficiency of a surface with fins of total area `fin_area` and efficiency `fin_efficiency`, among a `total_area` that includes the bare part |
| Fins | `FinTip` | The tip conditions `infinite` (the length has no effect), `insulated`, `convective` (`value` is h / (m k) of the tip, >= 0) and `fixed` (`value` is the excess temperature of the tip over that of the base) |
| Fins | `fin_temperature` | The excess temperature over that of the base at `x` from the base, for a fin of constant section with m = sqrt(h P / (k A)) |
| Fins | `fin_heat` | The heat into the base over sqrt(h P k A), and its excess temperature. For an insulated tip it is tanh(m L) |
| Transients | `biot_number` | h L / k |
| Transients | `fourier_number` | alpha t / L^2 |
| Transients | `lumped_response` | (T - T_fluid) / (T_0 - T_fluid) = exp(-Bi Fo), with L = volume / surface, for a body without inner differences |
| Transients | `transient_roots` | The first `count` roots, at most 1000, of z tan z = Bi for a `plate`, z J1(z) = Bi J0(z) for a `cylinder`, or 1 - z cot z = Bi for a `sphere` |
| Transients | `TransientResponse` | `temperature`, (T - T_fluid) / (T_0 - T_fluid) at the position, and `heat`, the part of the heat that has been exchanged of all that will be |
| Transients | `transient_response` | Heisler's charts, by sqrt(35 / Fo) / pi + 2 terms of the series (no count parameter), at the position from 0, the middle, to 1. A product of plates, or of a plate and a cylinder, gives the temperatures of bars and short cylinders |
| Transients | `heisler_response` | The first term of the series alone, Heisler's approximation |
| Half spaces | `HalfSpace` | A half space with `conductivity` (1 by default) and `diffusivity` (1 by default), first at the uniform temperature T_0 |
| Half spaces | `half_space_jump` | (T - T_0) / (T_surface - T_0) at depth `x` and `time`, for a surface temperature that jumps |
| Half spaces | `half_space_flux` | T - T_0 at depth `x` and `time`, for a constant heat flux (W/m^2) into the surface |
| Half spaces | `half_space_film` | (T - T_0) / (T_fluid - T_0) at depth `x` and `time`, for a film with the `coefficient` |
| Half spaces | `contact_temperature` | The temperature at which two half spaces, at temperatures `temperature1` and `temperature2`, meet. It is weighted by sqrt(k rho c) = k / sqrt(alpha) |

## Limits

- The calculations are closed formulas and series in double precision, for constant properties, in SI units.
- `layer_resistance` needs `inner` above 0, except for a plate.
- `shape_factor` needs b above a / 2 for `buried_sphere` and `buried_cylinder`, and c at least 10 a for
  `buried_cylinder`.
- `fin_performance` is for a Biot number up to 0.1. The theory of thin fins needs `biot` to be small.
- `transient_roots` takes `count` from 1 to 1000. Its Biot numbers are from 1e-4 to 1e6, or infinity for a surface at
  the temperature of the fluid.
- `transient_response` is not used for a Fourier number below 1e-4. Its position is from 0 to 1.
- `heisler_response` is for a Fourier number of at least 0.2.
- `lumped_response` is for a Biot number up to 0.1.
- `HalfSpace` is for x >= 0 and a time above 0.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside the range that is stated, or a formula used where it is not valid. Examples: `lumped_response` with a Biot number above 0.1; `fin_performance` with a Biot number above 0.1; `heisler_response` with a Fourier number below 0.2; `shape_factor` for `buried_cylinder` with c below 10 a |
| `not_implemented` | `transient_response` for a Fourier number below 1e-4, where the half space is the better model. `fin_performance` for a ring where sqrt(2 h / (k t)) r is above 600 at the rim and not at the base |

## Example

The tests use the helper `near`, defined at the top of the anonymous namespace in `tests/heat_conduction_tests.cpp`.
`near` checks that the relative error of `got` against `want` is within `relative`. The lines below are copied from
the `steady` test:

```cpp
auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

// Example 3.5: k = 0.055, h = 5 give 11 mm.
near(t, critical_insulation_radius(BodyShape::cylinder, 0.055, 5).value(), 0.011, 1e-14, "insulation");
```

The check passes when the critical radius of insulation of a cylinder, for k = 0.055 and h = 5, is 0.011 m, to a
relative error of 1e-14.

## Verification

`tests/heat_conduction_tests.cpp` checks known answers. Its header says that the transients were computed by inverting
the Laplace transform, and the fins by integrating the temperature, both with mpmath at 25 digits. It also uses the
worked examples of Incropera and DeWitt (6th edition). The tests cover these cases:

- Steady conduction: a wall, a tube and a shell; the critical radius of insulation; a source in a sphere; eccentric
  cylinders with one axis, which are a tube; the image of a buried cylinder below a plane. Invalid arguments are
  `domain_error`.
- Fins: a ring, a triangular fin, a pin, the insulated, convective and fixed tips, and a finned surface. A fin that is
  too thick is `domain_error`.
- Transients: the temperature and heat of a plate, a cylinder and a sphere; the roots for Biot number 1, from Table
  5.1; the contact temperature. A Fourier number of 1e-5 is `not_implemented`. The lumped and Heisler forms refuse
  values outside their range.
- Half spaces: the film, jump and flux responses, and the water mains of Example 5.6.

`tests/fuzz/heat_conduction_fuzz.cpp` checks each function with the properties of its physics, on random inputs from a
seed. The checks are these:

- `layer_resistance`, `film_resistance`, `series_resistance`, `parallel_resistance` and `critical_insulation_radius`:
  two layers of one material are one layer. A thin layer is flat. The total resistance of insulation and film is least
  at the critical radius.
- `source_temperature`: the temperature satisfies the steady equation with the source, and equals the surface
  temperature at the surface.
- `shape_factor`: the factor of two cylinders is symmetric and falls with the distance. An eccentric place gives more
  heat. A deep buried sphere has the factor of a sphere alone. A disk factor scales with its diameter.
- `fin_performance` and `finned_surface_efficiency`: the efficiency is between 0 and 1, and the heat is the efficiency
  times the coefficient and the area. A longer or better fin gives more heat. A ring on a large tube is a straight
  fin.
- `fin_temperature` and `fin_heat`: the temperature satisfies the fin equation, with the base and tip conditions.
- `biot_number` and `fourier_number`: they are the stated products.
- `lumped_response`, `transient_roots`, `transient_response` and `heisler_response`: the roots are sorted and
  positive. The temperature and heat stay in [0, 1]. The temperature satisfies the heat equation, and the heat
  balances at the surface. The lumped form agrees at a small Biot number. The first term agrees with the full series
  at a Fourier number of 0.2 or more.
- `half_space_jump`, `half_space_flux`, `half_space_film` and `contact_temperature`: the bounds hold. The boundary
  conditions hold at the surface. A contact of two equal bodies gives their mean.
- Any argument: the values that are returned are finite. Counts outside the range are rejected.
