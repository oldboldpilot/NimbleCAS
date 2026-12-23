# nimblecas.multiphysics

Component libraries for coupled physics, built on [`nimblecas.simulation`](simulation.md). Namespace
`nimblecas::sim`.

## Purpose

The functions here return `Component` values for couplings that the basic library does not have:
magnetic, thermal and fluid couplings, piezoelectric and piston couplings, isothermal gas, reaction
kinetics, and planar and spatial bodies. Each component is added to a `Model` and connected in the
same way as the components in [`nimblecas.simulation`](simulation.md). `check_units` checks that the
equations of a model can be dimensionally consistent.

## Honesty boundary

- The models are lumped and idealised. Parameters are not validated: a value without physical meaning
  gives the solution of the equations as written, or an error from the simulation.
- The gas components (`gas_volume`, `gas_restriction`, `gas_reservoir`) are isothermal. They have no
  energy account. Only mass is conserved. The temperature is a parameter of `gas_volume`.
- Chemical species have no energy account, except the heat that `arrhenius_reaction` releases.
  `reaction` has none.
- There are no end stops. An electromagnet whose armature moves past pull-in ends in an error from the
  simulation.
- Joints are pins with coordinates: a connection of each coordinate of a pin. There are no other
  planar or spatial joints. There is no three-dimensional rigid body; `rigid_body_2d` is the only rigid
  body.
- There is no two-phase flow and no gas mixture.
- `check_units` is a partial check. It treats some literals as any unit, skips equations that use
  discrete variables, checks each component on its own, and infers the units of parameters from the
  equations instead of reading declared units. See [Unit check](#unit-check).

## API

| Group | Functions |
|---|---|
| Magnetic | `reluctance`, `saturable_core`, `winding`, `magnetic_ground`, `electromagnet` |
| Thermal | `thermistor`, `thermoelectric`, `heated_pipe` |
| Electromechanical and fluid | `piezo`, `piston`, `orifice`, `accumulator` |
| Gas | `gas_volume`, `gas_restriction`, `gas_reservoir` |
| Reactions | `species`, `reaction`, `arrhenius_reaction` |
| Bodies in the plane | `point_mass_2d`, `anchor_2d`, `rod_2d`, `spring_2d`, `rigid_body_2d` |
| Bodies in space | `point_mass_3d`, `anchor_3d`, `rod_3d` |
| Dimensions | `check_units` |

- `reluctance(name, value)`: a magnetic reluctance between pins `a` and `b`. It holds the energy
  `r flux^2 / 2`.
- `saturable_core(name, r, saturation)`: a reluctance whose magnetomotive force is
  `r flux (1 + (flux / saturation)^2)`.
- `winding(name, turns)`: a lossless winding with electrical pins `p`, `n` and magnetic pins `a`, `b`.
- `magnetic_ground(name)`: sets the magnetic potential of its port to zero.
- `electromagnet(name, permeability, area, gap)`: magnetic pins `a`, `b` and a translational flange.
  The gap is `gap - x`, so the flux pulls the armature towards larger `x`.
- `thermistor(name, r0, beta, t0)`: an electrical resistance that depends on temperature. Its power
  goes into the thermal port.
- `thermoelectric(name, seebeck, resistance, conductance)`: a thermoelectric element with electrical
  pins `p`, `n` and thermal pins `a`, `b`. Peltier, Joule and conduction heat are included.
- `heated_pipe(name, resistance)`: a fluid resistance with pins `a`, `b`. Its dissipation goes into
  the thermal port.
- `piezo(name, stiffness, coupling, capacitance)`: a piezoelectric element with electrical pins `p`,
  `n` and translational pins `a`, `b`.
- `piston(name, area)`: a fluid port coupled to a translational flange.
- `orifice(name, k, smoothing)`: a fluid restriction between pins `a`, `b`. The flow is
  `k dp / (dp^2 + smoothing^2)^(1/4)`.
- `accumulator(name, compliance, p0 = 0)`: a fluid port with flow equal to `compliance` times the rate
  of change of pressure.
- `gas_volume(name, volume, gas_constant, temperature, p0)`: a gas volume at a port. Its mass is
  `pressure volume / (gas_constant temperature)`.
- `gas_restriction(name, conductance)`: a gas restriction between pins `a`, `b`. The mass flow is
  `conductance` times the pressure drop.
- `gas_reservoir(name, pressure)`: a gas port held at a fixed pressure.
- `species(name, volume, c0)`: a well mixed amount of one chemical species in a volume, starting at
  concentration `c0`.
- `reaction(name, volume, forward, backward, reactants, products)`: mass action between reactant pins
  `r0, r1, ...` and product pins `p0, p1, ...`, with the stoichiometric numbers as given.
- `arrhenius_reaction(name, volume, factor, activation, heat)`: the reaction A to B, with rate factor
  `exp(-activation / (R T))` times the concentration of A. It releases `heat` joules per mole into the
  thermal port.
- `point_mass_2d(name, m, x0, y0, u0, w0, gravity)`: a point mass with pins `x`, `y`. Gravity acts
  along -y.
- `anchor_2d(name, x, y)`: a fixed point with pins `x`, `y`.
- `rod_2d(name, length)`: a rigid massless rod between pins `ax`, `ay` and `bx`, `by`.
- `spring_2d(name, stiffness, length)`: a spring along the line between two ends. The ends must not
  meet.
- `rigid_body_2d(name, m, inertia, rx, ry, x0, y0, angle0, gravity)`: a rigid body with pins `px`,
  `py` at the point `(rx, ry)` from the centre of mass, in the body's axes. The body starts at rest.
- `point_mass_3d(name, m, position, velocity, gravity)`: a point mass with pins `x`, `y`, `z`. Gravity
  acts along -z.
- `anchor_3d(name, position)`: a fixed point with pins `x`, `y`, `z`.
- `rod_3d(name, length)`: a rigid massless rod with pins `ax`, `ay`, `az`, `bx`, `by`, `bz`.
- `check_units(model)`: checks the dimensions of each component. See [Unit check](#unit-check).

## Unit check

`check_units` gives each name in a component its own unknown exponents of the metre, kilogram,
second, ampere, kelvin and mole. The equations of the component then give linear conditions on those
exponents. The conditions are kept in echelon form, so a contradiction is found as soon as it arises.

- Each pin fixes the units of its across and through variables by its domain. For example, an
  electrical pin's across variable is in volts and its through variable in amperes. The table is in
  `units.cpp`. Input and output pins fix nothing.
- The terms of a sum or difference must have the same unit. A number without a symbol takes the unit
  of its neighbours.
- Arguments of functions such as `exp` and `sin` must be dimensionless. A derivative divides by
  seconds. `time` is in seconds. `sqrt` halves the exponents. `abs` keeps them. `sign` and `atan2`
  need their arguments to agree.
- A literal that is an integer 1 or -1, or the number 1/2, is dimensionless. Any other literal, and
  zero, may carry any unit.
- The stored energy of a component must be in joules. The lost and supplied power must be in watts.
  These terms are checked only when they contain a name.
- Equations that use discrete variables are not checked, and their energy terms are not checked
  either.
- The check runs on each component by itself. A name in one component is unrelated to the same name in
  another.
- The units of parameters are inferred from the equations. They are not declared.

## Errors

| Function | Error | When |
|---|---|---|
| `reaction` | `domain_error` | a stoichiometric number is 0, or there is no reactant |
| `check_units` | `domain_error` | the units of a pin, an equation or an energy term do not agree. The message names the component and what failed. |
| `simulate` (see [nimblecas.simulation](simulation.md)) | `not_converged`, `undefined_value`, `domain_error` | as described in the simulation reference |

The other functions return a `Component` directly and do not check their arguments.

## Example

From the reversible reaction test. The concentration of A is `1 + 2 exp(-3 t)`.

```cpp
using namespace nimblecas::sim;
const std::array<unsigned, 1> one{1};
const auto reversible = reaction("x", 0.5, 2, 1, one, one);  // A <-> B, rates 2 and 1
const Model r{.components = {species("a", 0.5, 3), *reversible, species("b", 0.5, 0)},
              .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"}}};
const auto run = simulate(r, 2);
const auto ca = series(*run, "a.port_x");
```

Author: Olumuyiwa Oluwasanmi
