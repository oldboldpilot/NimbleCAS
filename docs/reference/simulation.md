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

## Events and samplers

An `Event` has a `when` expression, a `direction` (+1 upward, -1 downward, 0 both) and
assignments. When `when` crosses zero in that direction, the assignments are made at once, each
value computed before any is stored. A target is a discrete variable or a state.

A `Sampler` has a `period`, an `offset`, assignments to discrete variables, a `stage` (default 1)
and `sequential` (default false). At offset + k period the assignments are made, and the
discrete variables hold between. At one instant the samplers act in stages 0, 1 and 2; those of
one stage all see the same values. A sequential sampler acts after the others of its stage and
makes its assignments one after another, each seeing those before.

## Honesty boundary

- Simulation is double precision; the tolerances bound an estimate of the error of each step.
- `SimulationOptions::absolute` (1e-10) is in the units of each state. States much smaller than 1,
  such as the flux of a small core, need it smaller in proportion.
- Dummy derivatives are chosen at the start. During a run they are chosen again when the chosen
  pivots span less than half of the best that could be chosen. `Trajectory::reselections` counts
  these. A pendulum in Cartesian coordinates swinging past the horizontal is simulated this way.
- A block with several solutions gives the one near the guess, and during a run the one the
  motion is on: the solution is followed from points already solved, in steps that move the
  unknowns little. A jump between solutions closer than that is not noticed.
- Events are found by `nimblecas.odesolve`, which samples the event function 8 times in each step.
  Where the samples show it turning back from zero, its extremum is searched for, so a pair of
  crossings between samples is found. A pair that leaves no trace in the samples is still missed.
  Ideal diodes and switches change mode at events; a combination of modes with no consistent
  solution is an error. There is no search over mode combinations.
- The energy account has `Trajectory::stored`, `supplied`, `lost` and `jumped`. `jumped` is the
  energy that left in jumps made by events and samples, such as a bounce, so far. Then
  `stored(t) - stored(0) = supplied - lost - jumped`.
- Events that pile up, as those of a ball coming to rest, are an error that names the component.
- `step_source` writes C++ for a model with no events, samplers or equations solved by iteration.
  The step is fixed and classical Runge-Kutta, so it has no error estimate, and the parameters are
  compiled in.
- `operating_point` stops when every rate is within 1e-9 of zero. Which rest point it finds depends
  on the initial values.

## Linearisation and generated code

`linearize` gives the linear model `x' = A x + B u`, `y = C x + D u` about the initial point, with
`u` named parameters and `y` named variables. `linearize_at` does the same with the named states
set to given values at time 0; the other states keep their initial values. `operating_point`
finds a rest point by Newton's method from the initial values, up to 50 steps, and returns the
states there with the linear model about it.

`step_source(model, name)` returns C++23 source, for a name that is an identifier, of
`<name>_rates` and `<name>_step`, a classical Runge-Kutta step with a step size chosen by the
caller. The states are in `<name>_states` and their start values in `<name>_start`. The source
needs `<algorithm>`, `<array>`, `<cmath>`, `<numbers>`, `<span>` and `<string_view>`, or `import std`.

## Types

| Name | Meaning |
|---|---|
| `ModelError` | A `MathError` (`code`) and a `message` that names the component or pin. |
| `Checked<T>` | `std::expected<T, ModelError>`, the result of the model functions. |
| `Domain` | The physical domain of a pin: `electrical`, `translational`, `rotational`, `thermal`, `fluid`, `input`, `output`, `magnetic`, `pneumatic` or `chemical`. |
| `Pin` | `name`, `domain`, and the names of its `across` and `through` variables. |
| `Event` | `when` (an expression that crosses zero), `direction` (+1 upward, -1 downward, 0 both) and the `assign` list. |
| `Sampler` | `period`, `offset`, the `assign` list and `stage` (0, 1 or 2; the samplers of one stage see the same values). |
| `Component` | A component: `name`, `variables`, `parameters`, `discrete`, `equations`, `pins`, `initial`, `guesses`, `events`, `samplers`, and the energy terms `stored`, `loss` and `supply`. |
| `Model` | `components`, `connections` ("component.pin" pairs) and `open` (pins left unconnected on purpose). |
| `Equation` | A `residual` (an expression that equals zero) and its `origin`. |
| `FlatModel` | The flattened model: `variables`, `equations`, and the parameters, discrete values, initial values, guesses, events, samplers and energy terms. |
| `Block`, `Choice`, `Structure` | The analysis: blocks of equations with their unknowns and tearing variables, the choices of dummy derivatives, the differentiation counts, the `index`, the `states`, `unknowns` and the sorted `system`. |
| `SimulationOptions` | `relative` (1e-8), `absolute` (1e-10), `samples` (101) and `max_events` (1000). |
| `EventRecord` | The `time` and `origin` of an event. |
| `Trajectory` | `times`, `names`, `values` (one row per time), the energy accounts `stored`, `supplied`, `lost` and `jumped`, the `reselections` count, the `events` and the `structure`. |
| `OperatingPoint` | The `states` at the rest point and the linear model `linear` about it. |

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
| Use | `flatten`, `analyze`, `simulate`, `series` |
| Linearisation and code | `linearize`, `linearize_at`, `operating_point`, `step_source`, `model_source` |
| Events and samplers | `Event`, `Sampler` (fields `stage`, `sequential`) |

## Errors

The model functions return `std::expected<T, ModelError>`: a `MathError` and a message that names
the component or pin.

| Error | When |
|---|---|
| `domain_error` | a bad name or connection, an unconnected pin, an over- or underdetermined or structurally singular model, inconsistent initial values |
| `not_converged` | Newton's method or the integration failed, or events pile up |
| `undefined_value` | an equation has no finite value |
| `domain_error` (`linearize_at`) | a name that is not a state, or a value that is not finite |
| `not_converged` (`operating_point`) | no rest point found in 50 steps |
| `domain_error` (`operating_point`) | the Jacobian at the rest point is singular: no isolated rest point |
| `domain_error` (`step_source`) | a name that is not an identifier |
| `not_implemented` (`step_source`) | events, samplers, or equations solved by iteration |
| `not_implemented` (`model_source`) | equations solved by iteration |

## See also

Three pages build on this one. [`nimblecas.multiphysics`](multiphysics.md) has component libraries
for coupled physics. [`nimblecas.fields`](fields.md) has spatially distributed components.
[`nimblecas.blocks`](blocks.md) has lookup tables, fixed-point quantisation, state machines,
enabled and triggered subsystems, models read from text, sweeps and a local optimiser.

## Example

From the test `RC and RLC circuits, energy and linearization` in `tests/simulation_tests.cpp`.
The voltage is 5 V, and `c.v` follows 5 (1 - e^-t).

```cpp
using namespace nimblecas::sim;
const Model rc{
    .components = {voltage_source("s", nimblecas::Expr::real(5)), resistor("r", 1000),
                   capacitor("c", 1e-3), ground("g")},
    .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
const auto run = simulate(rc, 3);          // c.v follows 5 (1 - exp(-t))
const auto v = series(*run, "c.v");
```
