# nimblecas.multiphysics

**Author:** Olumuyiwa Oluwasanmi

Source: `src/multiphysics/multiphysics.cppm` and `src/multiphysics/units.cpp`

Lumped component libraries for coupled physics, for use in [`simulation`](simulation.md). They cover
magnetics, thermal couplings, electromechanical and fluid couplings, isothermal gas, reaction
kinetics, bodies in the plane and in space, and a check of physical dimensions. Namespace
`nimblecas::sim`.

```cpp
import nimblecas.multiphysics;
```

The models are idealised. Parameters are not validated: a value without physical meaning gives the
solution of the equations as written, or an error from the simulation.

## Types

| Name | Meaning |
| :--- | :--- |
| `Component` | From [`simulation`](simulation.md). Every function here returns one. |
| `Checked<T>` | `std::expected<T, ModelError>`, as in `simulation`. |

## API

Each function returns a `Component` unless the table says otherwise. Pin names are given in the
third column.

| Function | Takes and returns | Pins |
| :--- | :--- | :--- |
| `reluctance(name, value)` | Magnetic reluctance: mmf = reluctance flux. It holds reluctance flux squared over 2. | `a`, `b` |
| `saturable_core(name, r, saturation)` | mmf = r flux (1 + (flux / saturation)^2). | `a`, `b` |
| `winding(name, turns)` | Lossless: v = turns flux', mmf = -turns i. | electrical `p`, `n`; magnetic `a`, `b` |
| `magnetic_ground(name)` | A magnetic reference. | `port` |
| `electromagnet(name, permeability, area, gap)` | The gap is gap minus x, so the flux pulls the armature towards larger x with force flux squared over (2 permeability area). | magnetic `a`, `b`; translational flange |
| `thermistor(name, r0, beta, t0)` | Resistance r0 exp(beta (1/T - 1/t0)). The power goes into the thermal port. With beta = 0 it is a resistor that heats. | electrical `p`, `n`; thermal `port` |
| `thermoelectric(name, seebeck, resistance, conductance)` | v = r i + seebeck (Ta - Tb), with Peltier, Joule and conduction heat. What enters at the three sides sums to zero. | electrical `p`, `n`; thermal `a`, `b` |
| `heated_pipe(name, resistance)` | Pressure = resistance times flow. The dissipation goes into the thermal port. | fluid `a`, `b`; thermal `port` |
| `piezo(name, stiffness, coupling, capacitance)` | With x = x(b) - x(a): force k x - coupling v, and current i = coupling x' + capacitance v'. | electrical `p`, `n`; translational `a`, `b` |
| `piston(name, area)` | Flow = area x'. The pressure acts on the flange with force pressure times area. | fluid `port`; translational flange |
| `orifice(name, k, smoothing)` | Flow k dp / (dp^2 + smoothing^2)^(1/4), which is k times the square root of dp away from zero. | fluid `a`, `b` |
| `accumulator(name, compliance, p0)` | Flow = compliance times the rate of change of pressure. `p0` is the start pressure (default 0). | fluid `port` |
| `gas_volume(name, volume, gas_constant, temperature, p0)` | Isothermal gas: mass = pressure volume / (gas_constant temperature). `gas_constant` is per kilogram. No energy account: pressure times mass flow is not a power. | gas `port` |
| `gas_restriction(name, conductance)` | A gas flow path. | gas `a`, `b` |
| `gas_reservoir(name, pressure)` | A gas source at a fixed pressure. | gas `port` |
| `species(name, volume, c0)` | A well mixed amount of one species in a volume, starting at concentration `c0`. | `port` |
| `reaction(name, volume, forward, backward, reactants, products)` | Mass action: rate = forward times the product of reactant concentrations to their stoichiometric numbers, minus backward times the product for the products. Returns `Result<Component>`. | reactants `r0`, `r1`, ...; products `p0`, ... |
| `arrhenius_reaction(name, volume, factor, activation, heat)` | The reaction A to B, with rate factor exp(-activation / (R T)) times c_A. Each mole releases `heat` joules into the thermal port. | `r0`, `p0`, thermal `port` |
| `point_mass_2d(name, m, x0, y0, u0, w0, gravity)` | A point mass in the plane, with gravity along -y. | `x`, `y` |
| `anchor_2d(name, x, y)` | A fixed point in the plane. | `x`, `y` |
| `rod_2d(name, length)` | A rigid rod without mass between the two ends. | `ax`, `ay`, `bx`, `by` |
| `spring_2d(name, stiffness, length)` | Force = stiffness (distance - length) along the line. The ends must not meet. | planar pins |
| `rigid_body_2d(name, m, inertia, rx, ry, x0, y0, angle0, gravity)` | A rigid body at rest at the start. The pin `px`, `py` is at (rx, ry) from the centre of mass in the body's axes. `x0`, `y0` and `angle0` are the centre of mass and its angle at the start. | `px`, `py` |
| `point_mass_3d(name, m, position, velocity, gravity)` | A point mass in space, with gravity along -z. | `x`, `y`, `z` |
| `anchor_3d(name, position)` | A fixed point in space. | `x`, `y`, `z` |
| `rod_3d(name, length)` | A rigid rod between two points in space. | `ax`, `ay`, `az`, `bx`, `by`, `bz` |
| `check_units(model)` | `Checked<void>`. Checks that each component's equations and energy terms can be dimensionally consistent with the units its pins give. | |

A position is one translational pin per coordinate, so a joint is a connection of each coordinate.

### Dimension check

`check_units` works per component. Units come from the pins; the other names have free units. A
literal other than the integers 1 and -1 and the number 1/2 may carry any unit. Equations that use
discrete variables are not checked. The error is a `domain_error` that names the component and the
equation.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `reaction` with a stoichiometric number of 0, or with no reactant; `check_units` finds an inconsistent equation |
| simulation errors | from [`simulation`](simulation.md), when the model is run |

## Example

The coil of the test `magnetics` in `tests/multiphysics_tests.cpp`: a 1 V source behind 10 ohm,
with a winding of 100 turns on a reluctance of 1e5. The inductance is 100^2 / 1e5 = 0.1 H, so the
current at `r.i` is 0.1 (1 - e^(-100 t)).

```cpp
import nimblecas.simulation;
import nimblecas.symbolic;

using namespace nimblecas::sim;
const Model coil{
    .components = {voltage_source("s", nimblecas::Expr::real(1)), resistor("r", 10),
                   winding("w", 100), reluctance("core", 1e5), ground("g"), magnetic_ground("h")},
    .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"}, {"g.p", "s.n"},
                    {"w.a", "core.a"}, {"w.b", "core.b"}, {"h.port", "core.b"}}};
const auto run = simulate(coil, 0.05);   // r.i follows 0.1 (1 - e^(-100 t))
```

## See also

- [`simulation`](simulation.md): models, flattening and the simulator.
- [`fields`](fields.md): spatially distributed components.
- [`blocks`](blocks.md): block-diagram parts.
- [Documentation hub](../Index.md)
