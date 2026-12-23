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

## Simulation

`simulate` builds the equations into programs of [`nimblecas.tape`](tape.md) when the system is
built. The system is built again each time the states are chosen again. In each block, an unknown
that an equation gives by assignment alone, such as a coefficient fixed by parameters, is assigned
rather than solved for. An assignment also removes an alias. Newton's method, with step halving,
runs over the tearing variables only.

## Honesty boundary

- Simulation is double precision; the tolerances bound an estimate of the error of each step.
- Dummy derivatives are chosen at the start. During a run they are chosen again when the chosen
  pivots span less than half of the best that could be chosen. `Trajectory::reselections` counts
  these. A pendulum in Cartesian coordinates swinging past the horizontal is simulated this way.
- A block with several solutions gives the one near the guess.
- Events are found by `nimblecas.odesolve`, which samples the event function 8 times in each step.
  Where the samples show it turning back from zero, its extremum is searched for, so a pair of
  crossings between samples is found. A pair that leaves no trace in the samples is still missed.
  Ideal diodes and switches change mode at events; a combination of modes with no consistent
  solution is an error. There is no search over mode combinations.
- The energy account has `Trajectory::stored`, `supplied`, `lost` and `jumped`. `jumped` is the
  energy that left in jumps made by events and samples, such as a bounce, so far. Then
  `stored(t) - stored(0) = supplied - lost - jumped`.
- Events that pile up, as those of a ball coming to rest, are an error that names the component.
- Speed: on the development machine, in an unoptimised (-O0) build, a half-wave rectifier with an
  ideal diode simulated over 8 time units with 6 events took about 780 ms when the equations were
  walked as expression trees and about 47 ms with the compiled program.
- This module does not write C++ code. `nimblecas.tape` can write C++ for its programs, but
  simulation does not call that.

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
