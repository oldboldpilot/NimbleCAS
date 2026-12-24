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

`repeated_simulation(model, parameters, end, options)` flattens, analyzes and compiles the model
once and returns a `Repeated` (a callable from a span of values to a `Checked<Trajectory>`) that
simulates again with other values of the named parameters ("component.name", in the order the
call gives the values). A call gives what `simulate` would give for the model with those values,
except that the choice of which unknowns to solve for is the one made at the model's own
parameter values: where a quantity that choice depends on vanishes for other values, a call can
fail (for example with `not_converged`) where `simulate` on the full model would not. `domain_error`
for a parameter the model does not have, and in a call for a number of values that does not match
or one that is not finite.

## Events and samplers

An `Event` has a `when` expression, a `direction` (+1 upward, -1 downward, 0 both) and
assignments. When `when` crosses zero in that direction, the assignments are made at once, each
value computed before any is stored. A target is a discrete variable or a state.

A `Sampler` has a `period`, an `offset`, assignments to discrete variables, a `stage` (default 1)
and `sequential` (default false). At offset + k period the assignments are made, and the discrete
variables hold between. At one instant the samplers act in stages 0, 1 and 2 (any other stage is a
`domain_error`). Within a stage, a sampler that reads, through the equations, a value that another
one sets acts after it, so direct feedthrough takes no time; the others see the same values. A loop
of such readings is a `domain_error` that names the parts, unless the samplers have one period and
offsets that never meet. A part's direct reading of its own discrete variables is its memory, not a
loop. A sequential sampler acts after the others of its stage and makes its assignments one after
another, each seeing those before.

Events act on jumps as well as on the integration:

- A sampled value can carry an event's `when` over zero between two sampling instants, where the
  solver does not see it. When the samplers make that jump, the event acts at that instant, once.
  The jump is taken from the value before the samplers' assignments to the value after them, and
  counts as upward when it goes from zero or below to above zero, and downward when it goes from
  zero or above to below zero, as `direction` allows. What the event's own assignments carry over
  zero does not act.
- A condition that reaches zero, up to 1e-12, exactly where a segment of integration ends acts at
  that end, once, when the solver has not already found the event there. It must come from the
  side that `direction` allows, and be beyond 1e-12 on that side at the start of the segment.
- The generated code of `model_source` acts on sampled jumps too.

## Controlled sources

Four components have two ports: pins `p1` and `n1` are the control, `p2` and `n2` the output, and
`v = v(p) - v(n)` with `i` into `p`. The number given is held as the parameter `k`.

- `voltage_controlled_voltage_source(name, gain)`: the control draws no current, and `v2 = gain v1`.
- `voltage_controlled_current_source(name, conductance)`: no control current, and `i2 = conductance v1`.
- `current_controlled_voltage_source(name, resistance)`: no control voltage, and `v2 = resistance i1`.
- `current_controlled_current_source(name, gain)`: no control voltage, and `i2 = gain i1`.

## Vector signals

A vector signal is several scalar signals. `matrix_gain(name, k)` is a static map `y = K u` with
inputs `u1`, `u2`, ... and outputs `y1`, `y2`, ... (`u` and `y` where there is one), with 1 to 64
rows and columns; it does the work of a multiplexer, a selector or a sum of vector signals. `bus(from,
to, width)` returns the connections `from1` to `to1`, ..., `fromN` to `toN` for `N = width`, to add
to a model's connections. Nothing in `bus` checks that the pins exist; `flatten` does.

`linear_block(name, system)` takes the same form: `x' = A x + B u` and `y = C x + D u` from a zero
state, with inputs `u1`, ... and outputs `y1`, ... (or `u` and `y` where there is one), and 1 to 64 of
each. It needs a model without delay and with `dt = 0`.

## Transport delays

`transport_delay(name, tau, history)` is a component with input `u` and output `y`, where
`y(t) = u(t - tau)` exactly, and `y` is `history` while `t < tau`. The component carries a `Delay`
(`variable`, `input`, `tau`, `history`): the variable is declared by it and is known to the
equations, so it is no unknown of theirs. The input is kept as pieces of polynomials of degree 8,
within the simulation's tolerances. No step is longer than `tau`, and the instants at which the
input can jump or bend (the start, events and sampling instants) are met again `tau` later, and so
on through further delays to the eighth order. A `tau` that is not positive and finite is refused
by `flatten`. The delay is not linearized, and no code is generated for it.

## Honesty boundary

- Simulation is double precision; the tolerances bound an estimate of the error of each step.
- Where an equation has no finite value at a step the solver tries, the step is shortened and
  tried again. The error `undefined_value` comes only when a smaller step does not help, and at
  once for a fixed step.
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
- `SimulationOptions::max_step` bounds the longest step; 0, its default, does not mean no limit.
  A step is also kept from passing over a quarter period of `sin`, `cos` or `tan` of a linear
  function of time, half a unit of the argument of `floor`, the width of a Gaussian (`exp` of a
  negative quadratic in time, for 7 widths either side of its peak), and a zero crossing of the
  linear argument of `sign` or `abs`, or of a difference inside `min` or `max` — recognised by
  scanning the equations, events and samplers once at the start, and carried through further
  delays up to the third. A value given above 0 is a hard limit besides. An event or a short
  input that is not one of these forms — a chirp, a Lorentzian, a function of the states — can
  still be stepped over; give `max_step` for those. A pair of crossings that still leaves no
  trace in the 8 samples of a step can still be missed.
- The energy account has `Trajectory::stored`, `supplied`, `lost` and `jumped`. `jumped` is the
  energy that left in jumps made by events and samples, such as a bounce, so far. Then
  `stored(t) - stored(0) = supplied - lost - jumped`.
- Events that pile up, as those of a ball coming to rest, are an error that names the component.
- `step_source` writes C++ for a model with no events, samplers, delays or equations solved by iteration.
  The step is fixed and classical Runge-Kutta, so it has no error estimate, and the parameters are
  compiled in. It refuses events, samplers, delays and iteration.
- `model_source` writes C++ for a model with events and samplers (see below). Equations that need iteration are solved by Newton's method, and delayed inputs are kept as cubic pieces, one for each step. Its limits are those
  of its contract: events are found by halving the step, so two changes within one step are
  missed; `advance` returns false once more than 1000 events occur in one call, or when a value is
  not finite. The test "generated code with events and samplers against the simulation" in
  `tests/blocks_tests.cpp` runs the generated code on the model in `tests/step_model.inc`
  (`event_model`: a bouncing ball, a thermostat chart from `nimblecas.blocks`, a sampled copy and a
  unit delay) for 3 time units with 4 samples, and compares each named value with `simulate` to
  within 2e-5.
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

`model_source(model, name)` returns C++ source for a model with events and samplers, for a name
that is an identifier. It holds `struct <name>_model` with the time and every variable,
`<name>_names` for the variables, `<name>_model <name>_init()` and
`bool <name>_advance(<name>_model&, double dt)`. Each call to `advance` moves the states by
classical Runge-Kutta steps no longer than `dt` that end on the sampling instants. An event is
found by halving the step in which its condition changes sign, so two changes within one step are
missed, and `dt` has to be short against that. `advance` returns false once more than 1000 events
occur in one call, or when a value is not finite. The source needs what `step_source` needs, and
`<cstdint>`.

## Types

| Name | Meaning |
|---|---|
| `ModelError` | A `MathError` (`code`) and a `message` that names the component or pin. |
| `Checked<T>` | `std::expected<T, ModelError>`, the result of the model functions. |
| `Domain` | The physical domain of a pin: `electrical`, `translational`, `rotational`, `thermal`, `fluid`, `input`, `output`, `magnetic`, `pneumatic` or `chemical`. |
| `Pin` | `name`, `domain`, and the names of its `across` and `through` variables. |
| `Event` | `when` (an expression that crosses zero), `direction` (+1 upward, -1 downward, 0 both) and the `assign` list. |
| `Sampler` | `period`, `offset`, the `assign` list, `stage` (0, 1 or 2; default 1; within a stage, a sampler that reads a value another one sets acts after it, and the others see the same values) and `sequential` (default false: a sequential sampler acts after the others of its stage and makes its assignments one after another, each seeing those before). |
| `Delay` | `variable`, `input` (an expression), `tau` and `history`: `variable(t) = input(t - tau)`, with `history` while `t < tau`. A component carries a list of them. |
| `Component` | A component: `name`, `variables`, `parameters`, `discrete`, `equations`, `pins`, `initial`, `guesses`, `events`, `samplers`, `delays`, and the energy terms `stored`, `loss` and `supply`. |
| `Model` | `components`, `connections` ("component.pin" pairs) and `open` (pins left unconnected on purpose). |
| `Equation` | A `residual` (an expression that equals zero) and its `origin`. |
| `FlatModel` | The flattened model: `variables`, `equations`, and the parameters, discrete values, initial values, guesses, events, samplers and energy terms. |
| `Block`, `Choice`, `Structure` | The analysis: blocks of equations with their unknowns and tearing variables, the choices of dummy derivatives, the differentiation counts, the `index`, the `states`, `unknowns` and the sorted `system`. |
| `SimulationOptions` | `relative` (1e-8), `absolute` (1e-10), `samples` (101), `max_events` (1000), `max_step` (0, meaning the scale the inputs ask for, not unbounded), and `dense` (default false; keep the solution between samples for `values_between`). |
| `DensePiece` | All variables over `[from, to]` where nothing jumps: their values at the 9 Chebyshev points, by point and then by name. |
| `EventRecord` | The `time` and `origin` of an event. |
| `Trajectory` | `times`, `names` (every variable, derivative and discrete one), `values` (one row per time), the energy accounts `stored`, `supplied`, `lost` and `jumped`, the `reselections` count, the `events`, the `structure`, and `pieces` (dense output if requested). |
| `OperatingPoint` | The `states` at the rest point and the linear model `linear` about it. |
| `SteppedSimulation` | A model simulated in pieces, one state at a time, with inputs the caller sets for each piece. `start` creates one; `time`, `value`, and `advanced` read and advance it. |

## API

| Group | Functions |
|---|---|
| Building | `der`, `time_symbol`, `include` |
| Electrical | `resistor`, `capacitor`, `inductor`, `voltage_source`, `current_source`, `signal_voltage_source`, `voltage_sensor`, `ground`, `diode`, `ideal_diode`, `ideal_switch`, `transformer`, `voltage_controlled_voltage_source`, `voltage_controlled_current_source`, `current_controlled_voltage_source`, `current_controlled_current_source`, `op_amp`, `dc_motor` |
| Translational | `mass`, `spring`, `damper`, `fixed_point`, `force`, `friction` |
| Rotational | `inertia`, `torsion_spring`, `torsion_damper`, `fixed_angle`, `torque`, `gear` |
| Thermal | `heat_capacitor`, `thermal_conductor`, `convection`, `radiation`, `heat_source`, `temperature_source` |
| Fluid | `tank`, `pipe`, `pump`, `reservoir` |
| Blocks | `source`, `gain`, `sum_block`, `product_block`, `integrator`, `function_block`, `sampled_block`, `unit_delay`, `transport_delay`, `linear_block`, `matrix_gain` |
| Vector signals | `bus` |
| Use | `flatten`, `analyze`, `simulate`, `series`, `values_between`, `repeated_simulation`, `SteppedSimulation` |
| Linearisation and code | `linearize`, `linearize_at`, `operating_point`, `step_source`, `model_source` |

## Errors

The model functions return `std::expected<T, ModelError>`: a `MathError` and a message that names
the component or pin.

| Error | When |
|---|---|
| `domain_error` | a bad name or connection, an unconnected pin, an over- or underdetermined or structurally singular model, inconsistent initial values; a sampler stage that is not 0, 1 or 2; a loop among sampled parts that read one another at one instant (the message names the parts) |
| `not_converged` | Newton's method or the integration failed, or events pile up |
| `undefined_value` | an equation has no finite value, and a smaller step does not help |
| `domain_error` (`linearize_at`) | a name that is not a state, or a value that is not finite |
| `not_converged` (`operating_point`) | no rest point found in 50 steps |
| `domain_error` (`operating_point`) | the Jacobian at the rest point is singular: no isolated rest point |
| `domain_error` (`step_source`) | a name that is not an identifier |
| `not_implemented` (`step_source`) | events, samplers, delays, or equations solved by iteration |
| `domain_error` (`model_source`) | a name that is not an identifier |
| `domain_error` (`linear_block`) | a model with a delay or `dt` not zero, or without 1 to 64 inputs and outputs |
| `domain_error` (`matrix_gain`) | an empty matrix, an entry that is not finite, or more than 64 rows or columns |
| `domain_error` (`repeated_simulation`) | a named parameter the model does not have; in a call, a number of values that does not match the parameters given or a value that is not finite |
| `domain_error` (`SteppedSimulation::start`) | an input that is not a parameter |
| `domain_error` (`SteppedSimulation::advanced`) | another number of inputs or a time out of range |
| `domain_error` (`values_between`) | requested without `SimulationOptions::dense` or at a time outside the run |

## See also

Three pages build on this one. [`nimblecas.multiphysics`](multiphysics.md) has component libraries
for coupled physics. [`nimblecas.fields`](fields.md) has spatially distributed components.
[`nimblecas.blocks`](blocks.md) has lookup tables, fixed-point quantisation, state machines,
enabled and triggered subsystems, models read from text, sweeps and a local optimiser.

[`nimblecas.cosimulation`](cosimulation.md) couples independent simulation units by signal exchange at communication points. [`nimblecas.hybrid_automata`](hybrid_automata.md) adds modes with guards and transitions, and can run standalone or as a component.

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
