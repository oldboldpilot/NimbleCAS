# `nimblecas.heat_convection` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/heat_convection/heat_convection.cppm`

Convective heat transfer: correlations for the Nusselt number with their ranges, tube friction, and heat exchangers.
Correlations are fits to measurements with errors of 10 to 25 percent, whatever the digits of the result.

Each is refused outside a range. The coefficients and the published ranges agree with a second source: the library `ht` for
Python, which cites the original papers, and lecture notes for the plates. These bounds are not from a source and only keep the
arguments reasonable:

- the Prandtl number above 1e4 or below 0.7, where the source says only "at least 0.6" or nothing, for `plate_laminar` and
  `plate_laminar_local`, `cylinder_crossflow`, `tube_laminar_wall`, `tube_laminar_flux`, `tube_laminar_entry` and all of the
  natural correlations;
- the Reynolds number up to 1e7 of `cylinder_crossflow`, `tube_heating`, `tube_cooling` and `tube_sieder_tate`;
- the length ratios of the laminar tubes, and the viscosity ratio of `tube_sieder_tate`, which is that of the laminar equation of
  the same authors.

`natural_sphere` leaves out Churchill's factor for turbulence. With it the result is 10 percent greater at a Rayleigh number of
1e8, and 60 percent at 1e10.

References: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 6 to
9 and 11.

| Group | Name | What it is |
|---|---|---|
| Numbers | `reynolds_number` | V L / nu for V >= 0 |
| Numbers | `rayleigh_number` | g beta dT L^3 / (nu alpha) for dT >= 0 |
| Numbers | `film_coefficient` | h = Nu k / L, from the Nusselt number, the conductivity and the length |
| Correlations | `FlowCorrelation` | The correlations `plate_laminar_local` (0.332 Re^(1/2) Pr^(1/3)), `plate_laminar` (the mean, twice that), `plate_turbulent_local` (0.0296 Re^(4/5) Pr^(1/3)), `plate_mixed` (the mean, with transition at Re = 5e5), `cylinder_crossflow` (Churchill and Bernstein), `sphere_flow` (Whitaker, with the viscosity ratio), `tube_laminar_wall` (3.66: developed, uniform wall temperature), `tube_laminar_flux` (4.36: developed, uniform heat flux), `tube_laminar_entry` (Hausen: the mean over the length, developed velocity, uniform wall temperature), `tube_heating` (Dittus and Boelter with Pr^0.4), `tube_cooling` (the same with Pr^0.3), `tube_sieder_tate` (with the viscosity ratio), `tube_gnielinski` (smooth tubes, also between laminar and turbulent flow), `natural_plate` (vertical: Churchill and Chu), `natural_cylinder` (horizontal: Churchill and Chu), `natural_sphere` (Churchill), `natural_hot_top` (a horizontal plate that is hot above or cold below, with the length area / perimeter) and `natural_hot_bottom` (hot below or cold above) |
| Correlations | `FlowState` | `flow` (the Reynolds number, or the Rayleigh number of natural convection), `prandtl`, `length_ratio` (length over diameter, for tubes; infinity by default) and `viscosity_ratio` (of the fluid over that at the wall; 1 by default) |
| Correlations | `CorrelationRange` | The bounds of the range of a correlation, all inclusive: `flow` and `prandtl`, each with two bounds, `least_length_ratio`, and `viscosity_ratio`, with {1, 1} where the correlation has none |
| Correlations | `correlation_range` | The `CorrelationRange` of a `FlowCorrelation`. The ranges are listed under Limits |
| Correlations | `nusselt_number` | The Nusselt number of a `FlowCorrelation` at a `FlowState`, or a domain error outside its range |
| Friction | `tube_friction` | Darcy's friction factor at a Reynolds number and a `roughness` over the diameter (0 by default): 64 / Re up to 2300, and Colebrook's equation from 4000 to 1e8. There is no answer between 2300 and 4000 |
| Heat exchangers | `ExchangerKind` | The arrangements `parallel_flow`, `counter_flow`, `shell_and_tube` (each shell with an even number of tube passes), `cross_unmixed` (both fluids unmixed: Mason's series, for NTU up to 500), `cross_max_mixed` (the fluid with the larger capacity rate is mixed) and `cross_min_mixed` (the other one is mixed) |
| Heat exchangers | `exchanger_effectiveness` | The heat over the greatest possible, for NTU = UA / C_min >= 0, 0 <= ratio = C_min / C_max <= 1 and 1 to 100 shells in series, which only `shell_and_tube` uses. NTU is the total of all shells |
| Heat exchangers | `exchanger_ntu` | The inverse of `exchanger_effectiveness`, up to an NTU of 500. A domain error for an effectiveness that this kind does not reach. Very near its limit the effectiveness no longer changes in double precision, and rounding decides between an error and some large NTU |
| Heat exchangers | `log_mean_difference` | (d1 - d2) / log(d1 / d2) of two differences > 0 |
| Heat exchangers | `log_mean_correction` | The F with heat = F U A, where the log mean difference is that of counter flow, for NTU > 0. A domain error when the effectiveness rounds to 1 |
| Heat exchangers | `FluidStream` | `capacity_rate` (mass flow times heat capacity, W/K, > 0) and `inlet` temperature |
| Heat exchangers | `ExchangerRating` | `heat`, `hot_outlet`, `cold_outlet`, `effectiveness`, `ntu` and `ratio` |
| Heat exchangers | `rate_exchanger` | The `ExchangerRating` of an exchanger of a `kind` with the conductance UA >= 0, a hot and a cold `FluidStream`, and `shells` (1 by default). The hot inlet is not colder than the other |
| Heat exchangers | `required_conductance` | The conductance that transfers `heat` > 0, for the same kind, streams and shells |

## Limits

- The correlations are refused outside their ranges, which are listed below. The fits have errors of 10 to 25 percent.
- `reynolds_number` needs V >= 0 and `rayleigh_number` needs dT >= 0. `film_coefficient` needs a length above 0.
- `tube_friction` needs a roughness from 0 to 0.05 and a Reynolds number above 0.
- `cylinder_crossflow` also needs Re Pr of at least 0.2.
- `exchanger_effectiveness` needs a ratio from 0 to 1 and shells from 1 to 100.
- `cross_unmixed` is for NTU up to 500. `exchanger_ntu` searches up to an NTU of 500.
- `log_mean_difference` needs both differences above 0.
- `rate_exchanger` needs UA >= 0 and a hot inlet that is not colder than the cold one.
- `required_conductance` needs a heat above 0.

The range of each correlation, from `correlation_range`. The flow is the Reynolds number, or for the natural
correlations the Rayleigh number. The bounds are inclusive.

| Correlation | Reynolds or Rayleigh number | Prandtl number | Least length ratio | Viscosity ratio |
|---|---|---|---|---|
| `plate_laminar_local` | 0 to 5e5 | 0.6 to 1e4 | 0 | 1 and 1 (none) |
| `plate_laminar` | 0 to 5e5 | 0.6 to 1e4 | 0 | 1 and 1 (none) |
| `plate_turbulent_local` | 5e5 to 1e8 | 0.6 to 60 | 0 | 1 and 1 (none) |
| `plate_mixed` | 5e5 to 1e8 | 0.6 to 60 | 0 | 1 and 1 (none) |
| `cylinder_crossflow` | 0 to 1e7 | 1e-3 to 1e4 | 0 | 1 and 1 (none) |
| `sphere_flow` | 3.5 to 7.6e4 | 0.71 to 380 | 0 | 1 to 3.2 |
| `tube_laminar_wall` | 0 to 2300 | 0 to 1e4 | 10 | 1 and 1 (none) |
| `tube_laminar_flux` | 0 to 2300 | 0 to 1e4 | 10 | 1 and 1 (none) |
| `tube_laminar_entry` | 0 to 2300 | 5 to 1e4 | 0.1 | 1 and 1 (none) |
| `tube_heating` | 1e4 to 1e7 | 0.6 to 160 | 10 | 1 and 1 (none) |
| `tube_cooling` | 1e4 to 1e7 | 0.6 to 160 | 10 | 1 and 1 (none) |
| `tube_sieder_tate` | 1e4 to 1e7 | 0.7 to 16700 | 10 | 0.0044 to 9.75 |
| `tube_gnielinski` | 3000 to 5e6 | 0.5 to 2000 | 10 | 1 and 1 (none) |
| `natural_plate` | 0.1 to 1e12 | 1e-3 to 1e5 | 0 | 1 and 1 (none) |
| `natural_cylinder` | 1e-5 to 1e12 | 1e-3 to 1e5 | 0 | 1 and 1 (none) |
| `natural_sphere` | 0 to 1e11 | 0.7 to 1e5 | 0 | 1 and 1 (none) |
| `natural_hot_top` | 1e4 to 1e11 | 0.6 to 1e4 | 0 | 1 and 1 (none) |
| `natural_hot_bottom` | 1e5 to 1e10 | 0.6 to 1e4 | 0 | 1 and 1 (none) |

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside its range, or a duty that an exchanger cannot meet. Examples: `nusselt_number` for a flow outside the range of its correlation; `exchanger_ntu` for an effectiveness that the kind does not reach; `log_mean_correction` when the effectiveness rounds to 1 |

## Example

The tests use the helper `near`, defined in the anonymous namespace of `tests/heat_convection_tests.cpp`. `near`
checks that the relative error of `got` against `want` is within `relative`. The lines below are copied from the
`exchangers` test:

```cpp
auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

    using enum ExchangerKind;
    // Example 11.1: oil cooled by water in counter flow: 8524 W, differences 43.2 K, U = 37.8 over pi 0.025 L with L = 66.5 m.
    const FluidStream oil{.capacity_rate = 0.1 * 2131, .inlet = 100};
    const FluidStream water{.capacity_rate = 0.2 * 4178, .inlet = 30};
    near(t, log_mean_difference(100 - 40.2, 60 - 30).value(), 43.2, 1e-3, "example 11.1");
    near(t, required_conductance(counter_flow, 8524, oil, water).value(), 37.8 * std::numbers::pi * 0.025 * 66.5, 5e-3, "its size");
```

The checks pass: the log mean difference of Example 11.1 is 43.2 K, and the conductance for 8524 W is the size
that example gives, to within 5e-3.

## Verification

`tests/heat_convection_tests.cpp` checks known answers. Its header says that they are worked examples and tables of
Incropera and DeWitt (6th edition). Some values are printed in the book, and some are computed by hand from the
formulas at round numbers. The tests cover these cases:

- Correlations: the examples of a laminar plate, a cylinder in crossflow, a sphere, a vertical plate and a horizontal
  cylinder. The local laminar and turbulent plates, the mixed plate, Hausen's entry flow, Dittus and Boelter, Sieder
  and Tate, Gnielinski, and the natural sphere and horizontal plates. The developed tube values 3.66 and 4.36. A
  Reynolds number outside a range is `domain_error`.
- Friction: smooth and rough tubes against Moody's diagram, the laminar value 64 / Re, and `domain_error` between the
  laminar and the turbulent flow.
- Numbers: a film coefficient from a Nusselt number, and a Rayleigh number from its definition.
- Exchangers: Example 11.1, an oil cooler in counter flow, with its log mean difference and its size. The closed
  values of parallel, counter, one and two shells, and the three cross arrangements. An exchanger with equal capacity
  rates. An effectiveness that the kind does not reach, and a hot inlet that is colder than the cold one, are refused.

`tests/fuzz/heat_convection_fuzz.cpp` checks each function with the properties of its physics, on random inputs from a
seed. The checks are these:

- `correlation_range` and `nusselt_number`: inside the range the Nusselt number is positive and grows with the flow.
  Outside the range, at a flow or a Prandtl number beyond a bound, or with a length ratio below the least one, the
  result is `domain_error`. A viscosity ratio of 1.5 is refused by a correlation with no viscosity range, and accepted
  by one with a range.
- `tube_friction`: between the laminar and the turbulent flow there is no value. In laminar flow the product of the
  factor and the Reynolds number is 64. In turbulent flow the factor satisfies Colebrook's equation, and is close to
  Haaland's explicit formula.
- `reynolds_number`, `rayleigh_number` and `film_coefficient`: they are the stated products. A negative speed or
  temperature difference is refused, and so is a zero length in `film_coefficient`.
- `exchanger_effectiveness` and `exchanger_ntu`: the effectiveness lies between that of parallel flow and that of
  counter flow. The inverse gives back the NTU. `log_mean_correction` lies in (0, 1].
- `rate_exchanger` and `required_conductance`: the heat balances the two streams, and the outlets stay between the
  inlets. The conductance found from the heat gives the same heat.
- `log_mean_difference`: the mean lies between the geometric and the arithmetic mean, and it is symmetric.
- Limits of the effectiveness: many shells approach counter flow. With a boiling fluid all kinds give 1 - exp(-NTU).
  The formulas are continuous at a ratio of 1.
- Any argument: the values that are returned are finite.
