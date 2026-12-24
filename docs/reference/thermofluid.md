# nimblecas.thermofluid

Thermofluid properties and lumped components: ideal gases and their mixtures with temperature,
moist air, saturated water and steam, and heat exchangers. SI units; temperatures in kelvin;
pressures absolute. Namespace `nimblecas::sim`. The module interface imports `nimblecas.core` and
[`nimblecas.simulation`](simulation.md); its implementation unit also imports `nimblecas.symbolic`.

## Purpose

The module has two parts. The property functions return gas constants, heat capacity ratios, gas
mixtures, saturation properties of water, two-phase states of water and steam, and moist-air
properties. The component functions return `Component`s for `nimblecas.simulation`: gas volumes,
gas restrictions and reservoirs, a two-phase tank, water restrictions and reservoirs, and a heat
exchanger. Components are joined by connections of their pins, as described under
[Connections](#how-connections-work).

## Method and limits

- **Gases** are ideal, with constant heat capacities. The gas table holds values near 300 K;
  for other temperatures the caller supplies its own `GasSpecies`.
- **Lumped volumes** have no momentum. A volume's state is its mass and internal energy, and its
  pressure follows from the ideal gas law.
- **Water** is covered at saturation only. Subcooled liquid and superheated steam are refused by
  the property functions, and the tank equations are not valid there.
- **Moist air** is an ideal mixture of dry air and water vapour, with no enhancement factor.
  Saturation comes from `water_saturation_pressure`, so it applies from 273.15 K upward.
- **Restrictions** pass a mass flow proportional to the pressure difference (`conductance`). The
  module has no choking.
- **Heat exchangers** are quasi-static, with no flow reversal: the mass flows must be positive.
- **Flow direction at restrictions.** The properties carried through a restriction or a
  connection are taken from the side the flow comes from. The switch between the two sides is
  smoothed over a scale of 1e-6 kg/s, so a junction without flow takes a mean of its surroundings.
- **Not covered.** No condensation in gas networks, no choking, no flow reversal in heat
  exchangers, no subcooled liquid, no superheated steam, no enhancement factor in moist air.
- **Integration** is left to `nimblecas.simulation`; this module sets no integrator tolerances.

## Property formulas

### Gases

| Quantity | Formula | Source and range |
|---|---|---|
| Gas constant | $R = \bar R / M$, with $\bar R = 8.314462618$ J/(mol K) | CODATA 2018, from the code |
| Heat capacity ratio | $\gamma = c_p / (c_p - R)$ | Ideal gas, constant $c_p$ |
| Heat capacity of a mixture | $c_p = \sum_i y_i\, c_{p,i}$ | Mass fractions $y_i$ |
| Molar mass of a mixture | $1/M = \sum_i y_i / M_i$ | Mass fractions $y_i$ |
| Gas constant of a mixture | $R_{\text{mix}} = \sum_i y_i R_i$ | Used by `thermal_gas_volume` |
| Specific heat at constant volume | $c_{v,i} = c_{p,i} - R_i$ | Used by `thermal_gas_volume` |

`gas_species` returns these values for the names in the table below. The interface gives them as
rounded ideal-gas values near 300 K from the tables of Cengel and Boles. For another name the call
is refused; for another temperature the caller gives its own values.

| Name | Molar mass (kg/mol) | $c_p$ (J/(kg K)) |
|---|---|---|
| `air` | 28.97e-3 | 1005 |
| `nitrogen` | 28.013e-3 | 1039 |
| `oxygen` | 31.999e-3 | 918 |
| `carbon_dioxide` | 44.01e-3 | 846 |
| `water_vapour` | 18.015e-3 | 1864 |
| `helium` | 4.0026e-3 | 5193 |
| `argon` | 39.948e-3 | 520.3 |
| `hydrogen` | 2.016e-3 | 14307 |
| `methane` | 16.043e-3 | 2226 |

A gas is accepted when its molar mass and $c_p$ are positive and finite and $c_p > R$.

### Saturated water and steam

| Quantity | Formula | Source and range |
|---|---|---|
| Saturation pressure $p_{\text{sat}}(T)$ | IAPWS-IF97 region 4 | 273.15 K to 647.096 K |
| Saturation temperature $T_{\text{sat}}(p)$ | IAPWS-IF97 region 4, inverse | 611.212 Pa to 22.064 MPa |
| Saturation densities, enthalpies, pressure | IAPWS supplementary release on saturation properties of ordinary water (Wagner and Pruss), SR1-86(1992) | 273.16 K to 647.096 K |

The enthalpy of the liquid at the triple point is nearly zero, as the interface states. The
enthalpies are in J/kg, the densities in kg/m³, and the pressure in Pa. The test that checks
these values cites IF97 tables 35 and 36, and steam tables for the saturated values.

`two_phase_state(mass, energy, volume)` finds the saturated state of a mass of water with the
given internal energy in the given volume. It searches temperature between 273.16 K and 640 K by
bisection, for the temperature at which the energy balances. The quality is
$x = (v - v_\ell)/(v_v - v_\ell)$ with $v = V/m$, and the liquid volume fraction is
$(1 - x)/(\rho_\ell v)$. The quality must lie in $[-10^{-12}, 1 + 10^{-12}]$, and is then clamped
to $[0, 1]$.

### Moist air

Let $\varepsilon = 0.621945$ (the ratio of the molar masses, from ASHRAE). Let $t$ be the
temperature in degrees Celsius and $W$ the humidity ratio in kg water per kg dry air.

| Quantity | Formula | Range |
|---|---|---|
| Humidity ratio | $W = \varepsilon\, p_v / (p - p_v)$, with $p_v = \varphi\, p_{\text{sat}}(T)$ | $0 \le \varphi \le 1$, $p_v < p$, $T$ from 273.15 K |
| Relative humidity | $\varphi = p\,W / ((\varepsilon + W)\, p_{\text{sat}}(T))$ | $W \ge 0$, $p > 0$; $\varphi$ above 1 by no more than $10^{-12}$ is clamped to 1 |
| Enthalpy per kg dry air | $h = 1006\, t + W\,(2\,501\,000 + 1860\, t)$ | 0 for dry air at 273.15 K; $T$ from 273.15 K to 647.096 K; $W \ge 0$ |
| Dew point | $T = T_{\text{sat}}(p_v)$, with $p_v = p\,W / (\varepsilon + W)$ | $p > 0$, $W > 0$ |
| Wet-bulb temperature | Solves $h(T, W) + (W_s(T_{wb}) - W)\cdot 4186\, t_{wb} = h(T_{wb}, W_s(T_{wb}))$ by bisection, where $W_s$ is the humidity ratio at saturation and $t_{wb}$ is in Celsius | Saturating adiabatically with liquid water at $T_{wb}$; refused if $T_{wb}$ would lie below 273.15 K |

The enthalpy constants come from ASHRAE Fundamentals with constant heat capacities; the liquid
water term uses 4186 J/(kg K), as the implementation does. Where saturation at $T_{wb}$ would
exceed the total pressure, the wet-bulb search treats that temperature as above the answer.

### Heat exchangers

With $C_{\min}$ and $C_{\max}$ the smaller and larger heat capacity rates, $C_r = C_{\min}/C_{\max}$
and $N = \mathrm{UA}/C_{\min}$:

| Arrangement | Effectiveness |
|---|---|
| `parallel` | $\varepsilon = \dfrac{1 - e^{-N(1 + C_r)}}{1 + C_r}$ |
| `counterflow` | $\varepsilon = \dfrac{1 - e^{-N(1 - C_r)}}{1 - C_r\, e^{-N(1 - C_r)}}$; $N/(1+N)$ when $C_r = 1$ |
| `shell_and_tube` | $\varepsilon = \dfrac{2}{1 + C_r + \sqrt{1 + C_r^2}\,\dfrac{1 + e^{-N\sqrt{1+C_r^2}}}{1 - e^{-N\sqrt{1+C_r^2}}}}$; 0 when $N = 0$ |
| `one_isothermal` | $\varepsilon = 1 - e^{-N}$ |

The function `heat_exchanger_effectiveness` takes $N$ and $C_r$ and requires $N \ge 0$ and
$0 \le C_r \le 1$. The component uses the same formulas. Within the component, $C_{\min}$ and
$C_{\max}$ are smoothed through $\sqrt{(C_1 - C_2)^2 + 10^{-12}}$, which keeps the expressions
differentiable where the two capacity rates are equal.

## How connections work

A **gas connection** named `x` is made of these pins:

| Pin | Domain | Across variable | Through variable |
|---|---|---|---|
| `x` | pneumatic | `x_x`: pressure (Pa) | `x_f`: mass flow (kg/s) |
| `x_h` | thermal | `x_h_x`: temperature (K) | `x_h_f`: enthalpy flow (W) |
| `x_y1`, `x_y2`, ... | chemical | `x_yi_x`: mass fraction | `x_yi_f`: mass flow of that species (kg/s) |

The chemical pins exist only with more than one species, and are present for every species after
the first. Connect all the pins of a gas connection to the same places on the other component.

A **water connection** is `x` and `x_h`. Its `x_h` pin has the specific enthalpy (J/kg) as its
across variable, and the energy flow (W) as its through variable.

Which components carry what:

| Component | Pins | What it does |
|---|---|---|
| `thermal_gas_volume` | `port`, `port_h`, `port_y1`..., `wall` | Sets its state at its pins: the port's temperature and fractions equal its own, and the ideal gas law gives the pressure at `port`. Mass flow in at `port` adds to its mass, and enthalpy flow at `port_h` plus heat at `wall` add to its energy. `wall` is a thermal pin, with temperature across and heat flow through; leave it open for an adiabatic volume. |
| `thermal_gas_restriction` | `a`, `a_h`, `a_y1`..., `b`, `b_h`, `b_y1`... | Mass flow from `a` to `b` is $G(p_a - p_b)$. The mass flows at the two ends sum to zero, and so do the enthalpy and species flows. Each flow carries the properties of the side it comes from. |
| `thermal_gas_reservoir` | `port`, `port_h`, `port_y1`... | Fixes pressure, temperature and fractions at its pins; the mass flow is free. Its supplied energy is minus its enthalpy flow. |
| `two_phase_tank` | `steam`, `steam_h`, `water`, `water_h`, `wall` | Its `steam` and `water` pins have the tank pressure. The specific enthalpy at `steam_h` is the saturated vapour enthalpy, and at `water_h` the saturated liquid enthalpy. Mass flows through both pins add to its mass, and energy flows plus `wall` heat add to its energy. |
| `water_restriction` | `a`, `a_h`, `b`, `b_h` | Mass flow from `a` to `b` is $G(p_a - p_b)$; the enthalpy flow carries the specific enthalpy of the side it comes from. |
| `water_reservoir` | `port`, `port_h` | Fixes pressure and specific enthalpy. Its supplied energy is minus its enthalpy flow. |
| `heat_exchanger` | `a1`, `a1_h`, `b1`, `b1_h`, and `a2`, `a2_h`, `b2`, `b2_h` | Two streams flowing from `a` to `b`. Temperatures are on the `_h` pins. Each stream's pressure drops by flow divided by conductance. Heat $Q = \varepsilon\, C_{\min}\,(T_{\text{in},1} - T_{\text{in},2})$ moves from stream 1 to stream 2. The variables `outlet1` and `outlet2` are the outlet temperatures. |

Between two volumes or reservoirs, put a restriction or an exchanger. A volume or a reservoir sets
the state at its pins, and so is the junction of everything connected there.

## API

| Name | Kind | Contents and defaults |
|---|---|---|
| `GasSpecies` | struct | `name` (string); `molar_mass` (0.0, kg/mol); `cp` (0.0, J/(kg K)) |
| `gas_constant_of(gas)` | function, `[[nodiscard]]` | The gas constant per kilogram, $\bar R / M$. Returns `Result<double>`. |
| `heat_capacity_ratio(gas)` | function, `[[nodiscard]]` | The ratio of heat capacities, $c_p / (c_p - R)$. Returns `Result<double>`. |
| `gas_species(name)` | function, `[[nodiscard]]` | The `GasSpecies` for one of the nine names in the gas table. Returns `Result<GasSpecies>`. |
| `gas_mixture(species, mass_fractions)` | function, `[[nodiscard]]` | A `GasSpecies` named `"mixture"` with $c_p = \sum y_i c_{p,i}$ and $1/M = \sum y_i/M_i$. Returns `Result<GasSpecies>`. |
| `Saturation` | struct | `pressure` (Pa); `liquid_density`, `vapour_density` (kg/m³); `liquid_enthalpy`, `vapour_enthalpy` (J/kg). All default to 0.0. |
| `water_saturation_pressure(temperature)` | function, `[[nodiscard]]` | $p_{\text{sat}}(T)$ in Pa, from 273.15 K to 647.096 K. Returns `Result<double>`. |
| `water_saturation_temperature(pressure)` | function, `[[nodiscard]]` | $T_{\text{sat}}(p)$ in K, for $611.212 \le p \le 22.064\times10^6$ Pa. Returns `Result<double>`. |
| `water_saturation(temperature)` | function, `[[nodiscard]]` | The `Saturation` at $T$, from 273.16 K to 647.096 K. Returns `Result<Saturation>`. |
| `TwoPhase` | struct | `temperature` (K); `pressure` (Pa); `quality` (mass of vapour per mass); `liquid_fraction` (of the volume). All default to 0.0. |
| `two_phase_state(mass, energy, volume)` | function, `[[nodiscard]]` | The `TwoPhase` state of water of this mass and internal energy in this volume, with the temperature between 273.16 K and 640 K. Returns `Result<TwoPhase>`. |
| `humidity_ratio(temperature, pressure, relative_humidity)` | function, `[[nodiscard]]` | The humidity ratio $W$ (kg/kg dry air). Returns `Result<double>`. |
| `relative_humidity(temperature, pressure, ratio)` | function, `[[nodiscard]]` | The relative humidity $\varphi$, at most 1. Returns `Result<double>`. |
| `moist_air_enthalpy(temperature, ratio)` | function, `[[nodiscard]]` | The enthalpy in J per kg of dry air. Returns `Result<double>`. |
| `dew_point(pressure, ratio)` | function, `[[nodiscard]]` | The dew point in K. Returns `Result<double>`. |
| `wet_bulb(temperature, pressure, ratio)` | function, `[[nodiscard]]` | The thermodynamic wet-bulb temperature in K. Returns `Result<double>`. |
| `Arrangement` | enum class (`std::uint8_t`) | `parallel`, `counterflow`, `shell_and_tube`, `one_isothermal`; see the table of values below. |
| `heat_exchanger_effectiveness(ntu, ratio, arrangement)` | function, `[[nodiscard]]` | The effectiveness for $N$ = `ntu` and $C_r$ = `ratio`. Returns `Result<double>`. |
| `thermal_gas_volume(name, species, volume, pressure, temperature, mass_fractions)` | function, `[[nodiscard]]` | A rigid volume (m³) at the given pressure (Pa), temperature (K) and fractions, with pins `port`, `port_h`, `port_y…`, `wall`. Returns `Result<Component>`. |
| `thermal_gas_restriction(name, species, conductance)` | function, `[[nodiscard]]` | A gas restriction with mass flow conductance $G$ in kg/(s Pa), pins `a…` and `b…`. Returns `Result<Component>`. |
| `thermal_gas_reservoir(name, species, pressure, temperature, mass_fractions)` | function, `[[nodiscard]]` | A gas reservoir at the given state, pins `port`, `port_h`, `port_y…`. Returns `Result<Component>`. |
| `two_phase_tank(name, volume, temperature, liquid_fraction)` | function, `[[nodiscard]]` | A tank of water and steam at a temperature (K) and with a liquid volume fraction at the start, pins `steam`, `steam_h`, `water`, `water_h`, `wall`. Returns `Result<Component>`. |
| `water_restriction(name, conductance)` | function, `[[nodiscard]]` | A water or steam restriction with conductance $G$ in kg/(s Pa), pins `a`, `a_h`, `b`, `b_h`. Returns `Result<Component>`. |
| `water_reservoir(name, pressure, enthalpy)` | function, `[[nodiscard]]` | A water or steam reservoir at a fixed pressure (Pa) and specific enthalpy (J/kg), pins `port`, `port_h`. Returns `Result<Component>`. |
| `heat_exchanger(name, cp1, cp2, ua, arrangement, conductance)` | function, `[[nodiscard]]` | A quasi-static exchanger between two streams with specific heat capacities `cp1`, `cp2` in J/(kg K), UA in W/K and conductance in kg/(s Pa). Pins `a1…`, `b1…`, `a2…`, `b2…`. Returns `Result<Component>`. |

Values of `Arrangement`:

| Value | Meaning in the interface comments |
|---|---|
| `parallel` | Parallel flow. |
| `counterflow` | Counterflow. |
| `shell_and_tube` | One shell pass, an even number of tube passes. |
| `one_isothermal` | One side evaporates or condenses. |

Every function returns `Result<T>` from `nimblecas.core`, whose error is a `MathError`.

## Errors

All refusals in this module are `domain_error`. The module reports no other error.

| Function | Error | When |
|---|---|---|
| `gas_constant_of`, `heat_capacity_ratio` | `domain_error` | The molar mass or $c_p$ is not positive and finite, or $c_p \le R$. |
| `gas_species` | `domain_error` | The name is not in the gas table. |
| `gas_mixture` | `domain_error` | There are no species, more than 32, or any species is invalid; the fractions do not match the species, are negative or not finite, or do not sum to 1 within $10^{-9}$. |
| `water_saturation_pressure` | `domain_error` | The temperature is outside 273.15 K to 647.096 K. |
| `water_saturation_temperature` | `domain_error` | The pressure is outside 611.212 Pa to 22.064 MPa. |
| `water_saturation` | `domain_error` | The temperature is outside 273.16 K to 647.096 K. |
| `two_phase_state` | `domain_error` | The mass or volume is not positive and finite, the energy is not finite, the state is not two-phase between 273.16 K and 640 K, or the quality is outside its range. |
| `humidity_ratio` | `domain_error` | The temperature is outside the range of `water_saturation_pressure`, the relative humidity is outside $[0, 1]$, the pressure is not positive, or the vapour pressure is not less than the total pressure. |
| `relative_humidity` | `domain_error` | The temperature is outside the range of `water_saturation_pressure`, the ratio is negative, the pressure is not positive, or the result exceeds 1 by more than $10^{-12}$. |
| `moist_air_enthalpy` | `domain_error` | The temperature is outside 273.15 K to 647.096 K, or the ratio is negative or not finite. |
| `dew_point` | `domain_error` | The pressure or the ratio is not positive, or the vapour pressure is outside the range of `water_saturation_temperature`. |
| `wet_bulb` | `domain_error` | Any refusal of `relative_humidity` (passed on), or the wet-bulb temperature would lie below 273.15 K. |
| `heat_exchanger_effectiveness` | `domain_error` | $N$ is negative or not finite, or $C_r$ is outside $[0, 1]$. |
| `thermal_gas_volume` | `domain_error` | The species or fractions are invalid, or the volume, pressure or temperature is not positive and finite. |
| `thermal_gas_restriction` | `domain_error` | The species are invalid, or the conductance is not positive and finite. |
| `thermal_gas_reservoir` | `domain_error` | The species or fractions are invalid, or the pressure or temperature is not positive and finite. |
| `two_phase_tank` | `domain_error` | The volume is not positive and finite, the temperature is outside 273.16 K to 640 K, or the liquid fraction is not in $(0, 1)$. |
| `water_restriction` | `domain_error` | The conductance is not positive and finite. |
| `water_reservoir` | `domain_error` | The pressure is not positive and finite, or the enthalpy is not finite. |
| `heat_exchanger` | `domain_error` | $c_{p,1}$ or $c_{p,2}$ is not positive and finite, UA is negative or not finite, or the conductance is not positive and finite. |

## Example

The example is the test `charging a rigid adiabatic tank` in `tests/thermofluid_tests.cpp`. The helpers
`part`, `pipe_to` and `air` are defined in that file (lines 19 to 61), and `run` calls
`simulate(model, end, {.samples = 11})`. The test lines are:

```cpp
import nimblecas.simulation;

auto air() -> std::vector<GasSpecies> {
    return {gas_species("air").value_or(GasSpecies{})};
}
auto pipe_to(Model& m, const std::string& one, const std::string& two) -> void {
    m.connections.emplace_back(one, two);
    m.connections.emplace_back(one + "_h", two + "_h");
}

                  // First law: T2 = g Ts / (1 + (p1 / p2) (g Ts / T1 - 1)).
                  const auto gas = air();
                  const std::array<double, 1> y{1};
                  const double p1 = 1e5;
                  const double t1 = 300;
                  const double p2 = 5e5;
                  const double ts = 320;
                  Model m;
                  m.components = {
                      part(t, thermal_gas_reservoir("supply", gas, p2, ts, y)),
                      part(t, thermal_gas_restriction("valve", gas, 2e-6)),
                      part(t, thermal_gas_volume("tank", gas, 0.1, p1, t1, y))};
                  pipe_to(m, "supply.port", "valve.a");
                  pipe_to(m, "valve.b", "tank.port");
                  m.open = {"tank.wall"};
                  const auto r = run(t, m, 40);
                  const double g = heat_capacity_ratio(gas.front()).value_or(0);
                  const double want = g * ts / (1 + p1 / p2 * (g * ts / t1 - 1));
                  t.expect(close(r.last("tank.port_x"), p2, 1e-3),
                           std::format("p {}", r.last("tank.port_x")));
                  t.expect(close(r.last("tank.temperature"), want, 1e-3),
                           std::format("{} {}", r.last("tank.temperature"), want));
```

The test checks that the final tank pressure is 5 bar, and that the final temperature matches the
first-law value, each within a relative 1e-3.

## Known answers

The tests check the following. The tolerances are relative unless stated.

- **Saturation line.** At 300, 500 and 600 K the saturation pressures are $0.353658941\times10^4$,
  $0.263889776\times10^7$ and $0.123443146\times10^8$ Pa, within $10^{-8}$. At 0.1, 1 and 10 MPa the
  saturation temperatures are 372.755919, 453.035632 and 584.149488 K, within $10^{-8}$. The test
  cites IF97 tables 35 and 36.
- **Saturated water and steam at 373.15 K.** Pressure 101.418 kPa (within $10^{-4}$), liquid
  density 958.35 kg/m³ ($10^{-4}$), vapour density 0.5982 kg/m³ ($3\times10^{-4}$), liquid enthalpy
  419.17 kJ/kg ($3\times10^{-4}$), vapour enthalpy 2675.6 kJ/kg ($10^{-4}$). At 573.15 K: pressure
  8.5879 MPa ($10^{-4}$), liquid enthalpy 1345.0 kJ/kg and vapour enthalpy 2749.6 kJ/kg (both
  $2\times10^{-3}$). `water_saturation(700)` is refused.
- **Moist air at 298.15 K, 101325 Pa, 50 % relative humidity.** The humidity ratio is 0.00988
  ($2\times10^{-3}$); the enthalpy at that ratio is 50.3 kJ/kg ($5\times10^{-3}$); the dew point is
  13.86 °C within 0.05 K; the wet-bulb temperature is 17.9 °C within 0.1 K; the relative humidity
  recovered from the ratio is 0.5 (within $10^{-12}$). The test cites the ASHRAE psychrometric
  chart.
- **Heat exchanger effectiveness.** Counterflow with $N = 3$ and $C_r = 1$ gives $N/(1+N) = 0.75$
  (within $10^{-12}$). Counterflow with $C_r = 1 - 10^{-6}$ gives 0.75 (within $10^{-5}$). Parallel
  with $N = 50$ and $C_r = 1$ gives 0.5. One-isothermal with $N = 1$ gives $1 - e^{-1}$. Shell and
  tube with $N = 1$ and $C_r = 1$ gives $2/(2 + \sqrt2\coth(\sqrt2/2))$, all within $10^{-12}$.
  The counterflow formula is from Kays and London.
- **Charging a rigid adiabatic tank.** Reservoir at 5 bar and 320 K, valve conductance $2\times10^{-6}$,
  tank of 0.1 m³ at 1 bar and 300 K, air, run to $t = 40$. The final tank pressure equals 5 bar
  (within $10^{-3}$). The final temperature equals $\gamma T_s / (1 + (p_1/p_2)(\gamma T_s/T_1 - 1))$
  (within $10^{-3}$), with $\gamma$ from `heat_capacity_ratio` of air.
- **Discharging a tank is isentropic.** Tank of 0.1 m³ at 8 bar and 400 K, air, valve $10^{-6}$,
  reservoir at 1 bar and 300 K, run to $t = 1$. The final pressure lies between 1.1 and 7 bar. The
  final temperature equals $400\,(p/8\times10^5)^{(\gamma-1)/\gamma}$ (within $10^{-5}$). The energy
  balance holds: the change in stored energy minus the energy supplied is below $10^{-6}$ times the
  initial stored energy.
- **A gas mixture fills with the composition of its source.** A nitrogen and carbon dioxide source
  with fractions 0.3 and 0.7 fills a tank that starts as pure nitrogen at 1 bar and 300 K. At
  $t = 20$ the carbon dioxide fraction in the tank equals $0.7\,(m - m_0)/m$ (within $10^{-4}$),
  and is above 0.3. `gas_mixture` gives $c_p = 0.3\cdot1039 + 0.7\cdot846$ and
  $1/M = 0.3/28.013\times10^{-3} + 0.7/44.01\times10^{-3}$, each within $10^{-12}$.
- **Boiling in a closed tank.** A tank of 0.05 m³ at 373.15 K with liquid fraction 0.4, heated at
  5 kW with the valves shut, run to $t = 600$ s. The final temperature, pressure and quality equal
  those of `two_phase_state` for the final mass and for the initial energy plus $5000 \times 600$ J,
  within $10^{-6}$, $10^{-5}$ and $10^{-5}$ respectively. The final temperature is above 400 K.
- **Letting steam out of a drum.** A drum of 0.05 m³ at 423.15 K with liquid fraction 0.4, a water
  restriction of conductance $2\times10^{-8}$ to a reservoir at 101418 Pa with the vapour enthalpy
  at 373.15 K, run to $t = 60$. The final mass is more than 0.1 kg below the initial mass, and the
  final temperature is more than 1 K below 423.15 K. The final state is saturated: its temperature
  matches `two_phase_state` within $10^{-6}$. The energy balance holds within $10^{-6}$ of the energy
  supplied.
- **A counterflow exchanger between two streams.** Stream 1 at 0.2 kg/s and 360 K gives heat to
  stream 2 at 0.3 kg/s and 290 K, with $\mathrm{UA} = 800$ W/K. At $t = 1$ the mass flow of stream 1
  is 0.2 (within $10^{-9}$). The heat equals $\varepsilon\cdot0.2\cdot4180\cdot70$, with $\varepsilon$
  from `heat_exchanger_effectiveness` at $N = 800/(0.2\cdot4180)$ and $C_r = 2/3$ (within $10^{-6}$).
  The outlet temperature of stream 1 equals $360 - Q/(0.2\cdot4180)$ (within $10^{-6}$).

Author: Olumuyiwa Oluwasanmi
