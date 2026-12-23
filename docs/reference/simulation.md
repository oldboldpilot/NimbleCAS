# nimblecas.simulation

Models built from components with connectors and from causal blocks, flattened to a
differential-algebraic system of `nimblecas::Expr`, analysed, simulated and linearized. Namespace
`nimblecas::sim`.

A `Model` is a list of components, connections between pins (`"component.pin"`) and the pins left
open on purpose. `include` adds one model into another under a prefix. Connected electrical,
mechanical, thermal or fluid pins have equal across variables and flows that sum to zero; a signal
connection copies one output to its inputs.

## Analysis

`analyze` matches equations to variables, reduces the index by the algorithm of Pantelides, picks
dummy derivatives at the initial values, sorts the system into blocks (block lower triangular
form) and lists tearing variables for the loops.

## Honesty boundary

- Simulation is double precision; the tolerances bound an estimate of the error of each step.
- Dummy derivatives are chosen **once**, at the start. A model whose good choice changes during the
  run, such as a pendulum in Cartesian coordinates swinging past the horizontal, fails with a
  singular-equations error.
- Each block is solved by Newton's method from the last solution. Tearing variables are reported,
  not used to shrink the iteration. A block with several solutions gives the one near the guess.
- Events are found by `nimblecas.odesolve`: two crossings between neighbouring samples are not seen.
  Ideal diodes and switches change mode at events; a combination of modes with no consistent
  solution is an error. There is no search over mode combinations.
- The energy account covers continuous motion. Energy lost in a jump made by an event, such as a
  bounce, is not in `lost`.
- Events that pile up, as those of a ball coming to rest, are an error that names the component.
- It is slow: equations are evaluated by walking expression trees. A half-wave rectifier of four
  components took about 1.2 s to simulate 8 time units on the development machine.
- There is no generation of C++ code.

## API

| Group | Functions |
|---|---|
| Building | `der`, `time_symbol`, `include` |
| Electrical | `resistor`, `capacitor`, `inductor`, `voltage_source`, `current_source`, `signal_voltage_source`, `voltage_sensor`, `ground`, `diode`, `ideal_diode`, `ideal_switch`, `transformer`, `op_amp`, `dc_motor` |
| Translational | `mass`, `spring`, `damper`, `fixed_point`, `force`, `friction` |
| Rotational | `inertia`, `torsion_spring`, `torsion_damper`, `fixed_angle`, `torque`, `gear` |
| Thermal | `heat_capacitor`, `thermal_conductor`, `convection`, `radiation`, `heat_source`, `temperature_source` |
| Fluid | `tank`, `pipe`, `pump`, `reservoir` |
| Blocks | `source`, `gain`, `sum_block`, `product_block`, `integrator`, `function_block`, `sampled_block`, `unit_delay`, `linear_block` |
| Use | `flatten`, `analyze`, `simulate`, `series`, `linearize` |

## Errors

The model functions return `std::expected<T, ModelError>`: a `MathError` and a message that names
the component or pin.

| Error | When |
|---|---|
| `domain_error` | a bad name or connection, an unconnected pin, an over- or underdetermined or structurally singular model, inconsistent initial values |
| `not_converged` | Newton's method or the integration failed, or events pile up |
| `undefined_value` | an equation has no finite value |

## Example

```cpp
using namespace nimblecas::sim;
const Model rc{
    .components = {voltage_source("s", nimblecas::Expr::real(5)), resistor("r", 1000),
                   capacitor("c", 1e-3), ground("g")},
    .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
const auto run = simulate(rc, 3);          // c.v follows 5 (1 - exp(-t))
const auto v = series(*run, "c.v");
```
