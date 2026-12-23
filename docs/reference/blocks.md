# `nimblecas.blocks` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/blocks/blocks.cppm`, `src/blocks/blocks.cpp` · Tests: `tests/blocks_tests.cpp`

Block diagram parts for [`nimblecas.simulation`](simulation.md): lookup tables, fixed-point
quantisation, state machines, enabled and triggered subsystems, models read from text, parameter
sweeps and a local optimiser. Namespace `nimblecas::sim`.

```cpp
import nimblecas.blocks;
```

Depends on [`simulation`](simulation.md), [`symbolic`](symbolic.md), [`reader`](reader.md),
[`evalnum`](evalnum.md) and [`optimize`](optimize.md).

## Honesty boundary

- Lookup tables are one-dimensional only: one input and one output.
- Fixed point covers sampled quantisation of signals. It does not model fixed-point arithmetic
  inside other equations. `quantizer` samples a signal at a period; `quantized` returns the
  expression for one value.
- State machines have no hierarchy, no parallel states and no entry or exit actions. A transition
  fires only when its guard crosses zero upward while the machine is in its `from` state. A guard
  already positive on entering `from` does not fire.
- Subsystems are causal signal blocks only. They are not physical components: they have no
  connectors, and their states are signals integrated in time.
- Several rates use the periods of the sampled parts. No separate rate is set here.
- Optimisation is a local Nelder-Mead search. It finds a local minimum of the cost of the
  trajectory from the start values, not a global one. It takes at most 60 (parameters + 1) steps;
  `Optimum::converged` is false when the costs had not settled by then, as happens when the least
  cost is zero.
- The text import reads only the kinds listed below. It does not read Simulink or Modelica files.

## API

Each function is in namespace `nimblecas::sim`.

| Function | Does |
|---|---|
| `lookup(points, values, x)` | Expression, piecewise linear in `x` through the points, held at the end values outside. |
| `lookup_block(name, points, values)` | Component with input `u` and output `y` = the table of `u`. |
| `quantize(v, format)` | The value that a `FixedFormat` holds for the number `v`. |
| `quantized(u, format)` | The same as an expression in `u`. |
| `quantizer(name, format, period)` | Sampled component with input `u` and output `y`, `u` quantised at every period. |
| `state_machine(name, machine)` | Component whose output `y` is the current state, numbered from 0. |
| `enabled_subsystem(name, system)` | Component with input `enable`: its states move while `enable` is above 1/2. |
| `triggered_subsystem(name, system)` | Component with input `trigger`: at each rising edge through 1/2 the outputs take new values and hold them. |
| `parse_model(text)` | `Model` read from the text format below. |
| `with_parameter(model, "component.name", value)` | Copy of the model with that parameter set. |
| `sweep(model, parameter, values, end, variable)` | The value of `variable` at time `end` for each value of `parameter`. |
| `optimize_parameters(model, parameters, start, end, cost)` | Nelder-Mead search over the parameters from `start`; returns an `Optimum`. |

Types: `Rounding` (`down`, `nearest`), `Overflow` (`saturate`, `wrap`), `FixedFormat`,
`Transition`, `Machine`, `SignalState`, `Subsystem`, `Optimum`.

`FixedFormat` has `bits` (1 to 52), `fraction` (-52 to 52, the lowest bit is worth
2^-fraction), `is_signed`, `rounding` (halves go up for `nearest`) and `overflow`. The default
is 16 bits, 8 fraction bits, signed, nearest, saturate.

A state machine has 2 to 16 states, an initial state, input names, memory (held values with
initial values, output pins `name_out`) and transitions with actions that set memory names.

## Text model format

One item per line. `#` starts a comment. Blank lines are skipped.

```
resistor r 100
voltage_source s 5*sin(time)
connect s.p r.p
open tip.x
```

- `connect a.p b.q` and `open a.p` take pins as `component.pin`.
- Expression kinds take the rest of the line as one expression: `voltage_source`,
  `current_source`, `force`, `torque`, `heat_source`, `temperature_source`, `source`, `function`.
- Numeric kinds take whitespace-separated words, each a number or an expression with no spaces
  (`1/3`, `2*pi`). Counts are given in brackets:
  `resistor` (1), `capacitor` (1 to 2), `inductor` (1 to 2), `ground` (0), `ideal_diode` (0),
  `mass` (1 to 3), `spring` (1 to 2), `damper` (1), `fixed_point` (0 to 1), `inertia` (1 to 3),
  `torsion_spring` (1 to 2), `torsion_damper` (1), `heat_capacitor` (2), `thermal_conductor` (1),
  `gain` (1), `sum` (2), `product` (0), `integrator` (0 to 1).
- Names are letters, digits and `_`, do not start with a digit, and are not `time`.
- Text longer than 1,000,000 characters is refused.

## Errors

The functions return `std::expected` with `MathError` or, for the model functions, a `ModelError`
with a message.

| Error | When |
|---|---|
| `domain_error` | a table that is not 2 to 1000 finite, strictly increasing points with as many values; a bad format or a value that is not finite in `quantize`; a state out of range, a repeated or unusable name, or an action on a name that is not memory; a text line that cannot be read (the message says the line number); an unknown parameter or a value that is not finite; a bad argument to `optimize_parameters`; a variable that `sweep` does not find |
| `overflow` | `quantize` when wrapping and |v 2^fraction| is 2^52 or more |
| errors of `simulate` | passed on by `sweep`; for `optimize_parameters`, the start values must simulate |
| `the search failed` | `optimize_parameters` when the optimiser reports an error |

In `optimize_parameters`, a parameter value at which the simulation fails counts as infinitely
costly. The search goes on around it.

## Example

From `tests/blocks_tests.cpp`. An RC circuit read from text, swept over three resistances. The
capacitor voltage at t = 1 is 2 (1 - exp(-1 / (R C))) for C = 1e-3.

```cpp
const auto m = parse_model(
    "voltage_source s 2\n"
    "resistor r 1000\n"
    "capacitor c 1e-3\n"
    "ground g\n"
    "connect s.p r.p\nconnect r.n c.p\nconnect c.n s.n\nconnect g.p s.n\n");
const std::vector<double> r{500, 1000, 2000};
const auto v = sweep(*m, "r.R", r, 1, "c.v");  // v holds three values, each within 1e-6 of the formula
```

## See also

- [`nimblecas.simulation`](simulation.md) — the models these parts go into.
- [`nimblecas.multiphysics`](multiphysics.md) — coupled physics components.
- [`nimblecas.fields`](fields.md) — spatially distributed components.
- [Documentation hub](../Index.md)
