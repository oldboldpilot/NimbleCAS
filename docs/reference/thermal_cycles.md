# `nimblecas.thermal_cycles` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/thermal_cycles/thermal_cycles.cppm`

Thermodynamic cycles: heat engines and refrigerators, with their states, heats, work and efficiency. The values are
per mole, in SI units. The gas cycles take an ideal gas with constant heat capacities. The vapour cycles take a
`RealFluid` of `nimblecas.thermodynamics`, so they are as good as its cubic equation. Pressure losses in pipes and
heat exchangers, and changes of kinetic energy, are left out.

References: Cengel and Boles, Thermodynamics (8th edition), chapters 9 to 11; Curzon and Ahlborn, Am. J. Phys. 43
(1975) 22.

| Group | Name | What it is |
|---|---|---|
| Bounds | `carnot_efficiency` | 1 - cold / hot, for 0 < cold <= hot |
| Bounds | `curzon_ahlborn_efficiency` | 1 - sqrt(cold / hot): the efficiency at the greatest power of an engine that is reversible but for its heat transfer |
| Bounds | `carnot_refrigeration` | cold / (hot - cold), for 0 < cold < hot |
| Bounds | `carnot_heat_pump` | hot / (hot - cold), for 0 < cold < hot |
| Gas cycles | `PerfectGas` | `heat_ratio` (C_P / C_V, from 1.0001 to 10, 1.4 by default), `temperature` (at the start of the compression, 300.0 by default) and `pressure` (there, from 1e-6 to 1e12, 101325.0 by default) |
| Gas cycles | `dual_cycle` | Compression, heating at constant volume by the pressure ratio, then at constant pressure by the volume ratio `cutoff`, expansion and cooling. Sabathe's cycle |
| Gas cycles | `otto_cycle` | The Otto cycle, with the compression ratio and the heat `heat` absorbed at constant volume, above 0 and in J/mol |
| Gas cycles | `diesel_cycle` | The Diesel cycle, with the compression ratio and the `cutoff` at which heat is absorbed at constant pressure |
| Gas cycles | `BraytonOptions` | `compressor_efficiency` (isentropic), `turbine_efficiency`, `regenerator` (the effectiveness) and `stages` (of equal pressure ratio, with cooling and reheating between them) |
| Gas cycles | `brayton_cycle` | The gas turbine cycle with the pressure ratio and `hottest`, the temperature at the turbine inlet, and the `options` |
| Gas cycles | `stirling_cycle` | Two isotherms with two isochores, where the `compression` ratio is one of volumes. The `regenerator` is the part of the heat between the isotherms that is returned |
| Gas cycles | `ericsson_cycle` | Two isotherms with two isobars, where the `pressure_ratio` is one of pressures. The `regenerator` is as for `stirling_cycle` |
| Cycles | `ThermalCycle` | `states` in the order of the process, the first not repeated; `heat_in` (absorbed, > 0; for a refrigerator from the cold side); `heat_out` (rejected, >= 0); `work` (`heat_in` - `heat_out`, delivered if positive); and `performance` (an engine: work / heat_in; a refrigerator: heat_in / -work) |
| Vapour cycles | `WetState` | `state` and `quality`, the part of vapour in moles for a mixture of saturated liquid and vapour |
| Vapour cycles | `state_from_entropy` | The state of a `RealFluid` with this `pressure` and `entropy` |
| Vapour cycles | `state_from_enthalpy` | The state of a `RealFluid` with this `pressure` and `enthalpy` |
| Vapour cycles | `RankineOptions` | `superheat` (the temperature at the turbine inlet; saturated vapour without it), `reheat` (a pressure between the two, where the vapour is heated to `superheat` again), `pump_efficiency` (isentropic) and `turbine_efficiency` |
| Vapour cycles | `rankine_cycle` | From saturated liquid at the `low` pressure: pump, boiler, turbine and condenser, up to `high` |
| Vapour cycles | `CompressionOptions` | `superheat` (of the vapour that leaves the evaporator, in kelvin), `subcooling` (of the liquid that leaves the condenser, in kelvin) and `compressor_efficiency` (isentropic) |
| Vapour cycles | `vapour_compression_cycle` | A refrigerator that evaporates at `cold` and condenses at `hot`, with a throttle. The performance of the heat pump is 1 more |

## Limits

- The values are per mole, in SI units: kelvin, pascal, m^3/mol and J/mol.
- The gas cycles take an ideal gas with constant heat capacities. The vapour cycles take a `RealFluid`, so they are
  as good as its cubic equation.
- Pressure losses in pipes and heat exchangers, and changes of kinetic energy, are left out.
- For the gas cycles, enthalpy and entropy are 0 at 298.15 K and 101325 Pa.
- All temperatures of a cycle have to be from 1e-3 to 1e6.
- `PerfectGas`: `heat_ratio` is from 1.0001 to 10, and `pressure` is from 1e-6 to 1e12.
- `carnot_efficiency` needs 0 < cold <= hot. `carnot_refrigeration` and `carnot_heat_pump` need 0 < cold < hot.
- `dual_cycle`: the pressure ratio is from 1 to 1e6, and the cutoff is at least 1. The compression ratio is above 1,
  at least the cutoff, and at most 1e6.
- `brayton_cycle`: the pressure ratio is from 1 to 1e6. `hottest` is above the temperature of the compressed gas.
  The work can be negative with poor machines.
- `BraytonOptions`: both efficiencies are from 1e-6 to 1, `regenerator` is from 0 to 1, and `stages` is from 1
  to 100. The regenerator does nothing when the exhaust is colder than the compressed gas.
- `state_from_entropy` and `state_from_enthalpy` search temperatures from 0.2 to 5 times the critical one, where the
  heat capacity has to be positive.
- `RankineOptions`: both efficiencies are from 1e-6 to 1. A high pressure above the critical one needs `superheat`,
  as reheating does.
- `CompressionOptions`: `compressor_efficiency` is from 1e-6 to 1.
- `stirling_cycle` and `ericsson_cycle`: the ratio is above 1 and at most 1e6, `regenerator` is from 0 to 1, and
  `hottest` is above the first temperature.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside its range, or a cycle that is not possible with these data. Examples: `carnot_refrigeration` when `cold` equals `hot`; `diesel_cycle` when the compression ratio is less than the cutoff; `rankine_cycle` when the high pressure is above the critical one and no `superheat` is given |
| `not_converged` | `state_from_entropy` and `state_from_enthalpy`, between the pressure of saturation at 0.9999 times the critical temperature and the critical pressure, when the state is in the narrow region of two phases |

Other errors are those of `nimblecas.thermodynamics`.

## Example

The tests use the helper `near`, defined at the top of `tests/thermal_cycles_tests.cpp`. `near` checks that the
value agrees with the expected one to a relative tolerance. The lines below are copied from the `gases` test:

```cpp
import nimblecas.thermodynamics;

auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

constexpr double kR = kGasConstant;

const PerfectGas air{.heat_ratio = 1.4, .temperature = 290, .pressure = 95000};
const auto otto = otto_cycle(air, 8, 23000).value();
near(t, otto.performance, 1 - std::pow(8, -0.4), 1e-13, "Otto");
near(t, otto.heat_in, 23000, 1e-13, "Otto's heat");
near(t, otto.states.at(2).temperature, 290 * std::pow(8, 0.4) + 23000 / (2.5 * kR), 1e-13, "after the combustion");
t.expect(otto.states.size() == 4, "four states");
```

The checks pass: an Otto cycle with compression ratio 8 and 23000 J/mol of heat has the efficiency 1 - 8^-0.4, takes in
the heat, and has four states.

## Verification

`tests/thermal_cycles_tests.cpp` checks known answers. Its header says that the known answers are the closed
formulas of the air-standard cycles, from Cengel and Boles, chapter 9. The Diesel engine with ratio 18 and cutoff 2
is checked against the efficiency 0.632 of that book. A refrigerator with propane is checked against values computed
with mpmath from integrals of the Peng-Robinson equation. The tests cover these cases:

- Bounds: the four efficiency and performance bounds at given temperatures. A refrigerator with `cold` equal to
  `hot` is a `domain_error`.
- Gas cycles: the Otto, Diesel, dual, Brayton, regenerated Brayton, Brayton with losses, Stirling and Ericsson
  cycles, each against its closed formula. An impossible Diesel cycle is a `domain_error`.
- Vapour cycles: the states and the performance of a propane refrigerator, and the same with losses, which have a
  lower performance and a higher heat input. A state halfway between the saturated ones has the quality 1/2.
  The pump work of a Rankine cycle is close to v dp. A reheated cycle has six states and more work. A superheated
  state has no quality.

`tests/fuzz/thermal_cycles_fuzz.cpp` compares each function with another computation of the same quantity, on random
inputs from a seed.

- `carnot_efficiency`, `curzon_ahlborn_efficiency`, `carnot_refrigeration` and `carnot_heat_pump`: heat from cold to
  hot is rejected. 1 - eta equals the square of 1 - eta_CA, and eta_CA is not above the Carnot efficiency. The heat
  pump times the Carnot efficiency is 1, and the refrigerator plus 1 is the heat pump.
- `dual_cycle`, `otto_cycle` and `diesel_cycle`: the work is `heat_in` - `heat_out`, and the performance is not
  above the Carnot value between the lowest and the highest state temperature. At each state p v = R T. The area in
  the p-v plane equals the work, with the adiabats as (p v - p' v') / (k - 1) and the straight parts as trapezoids.
  The first and last states have the same volume, and the last two states have the same entropy. `diesel_cycle`
  agrees with the dual cycle at pressure ratio 1, and `otto_cycle` agrees with it at cutoff 1.
- `brayton_cycle`: the same balances as above. The shaft work from the enthalpies equals the work. The entropy does
  not fall across a machine. A better regenerator does not lower the performance. With a full regenerator and many
  stages, the performance approaches that of `ericsson_cycle` and does not exceed it.
- `stirling_cycle` and `ericsson_cycle`: with a full regenerator, the performance is the Carnot efficiency. A
  partial regenerator gives no higher performance and the same work. The states follow the isochores or the isobars,
  and the heat of an isotherm is T ds.
- `state_from_entropy` and `state_from_enthalpy`: a single-phase state from `fluid_state` is recovered, with its
  temperature and volume. A two-phase state made with a quality q along the saturation curve gives q back, from the
  enthalpy and from the entropy.
- `rankine_cycle`: the shaft work from the enthalpies equals the work, and the pump and turbines do not lose
  entropy. The performance is below the Carnot value at the highest temperature. The number of states is 6 with
  reheating and 4 without.
- `vapour_compression_cycle`: the work is minus the enthalpy rise through the compressor. The performance is
  positive, and below the Carnot refrigerator between the subcooled and the superheated temperatures. The enthalpy
  of the fourth state equals that of the third, and the entropy does not fall from the third to the fourth state.
- Any argument: the values that are returned are finite, and `heat_in` is positive. An empty `RealFluid` is
  rejected.
