# `nimblecas.blocks` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/blocks/blocks.cppm`, `src/blocks/blocks.cpp` · Tests: `tests/blocks_tests.cpp`

Block diagram parts for [`nimblecas.simulation`](simulation.md): lookup tables, fixed-point
quantisation, state machines and charts, enabled and triggered subsystems, models read from text,
parameter sweeps and a local optimiser. Namespace `nimblecas::sim`.

```cpp
import nimblecas.blocks;
```

Depends on [`simulation`](simulation.md), [`symbolic`](symbolic.md), [`reader`](reader.md),
[`evalnum`](evalnum.md) and [`optimize`](optimize.md).

## Honesty boundary

- Lookup tables are one-dimensional (one input) or two-dimensional (two inputs); each has one
  output.
- Fixed point covers sampled quantisation of signals. It does not model fixed-point arithmetic
  inside other equations. `quantizer` samples a signal at a period; `quantized` returns the
  expression for one value.
- State machines (`state_machine`) have no hierarchy, no parallel states and no entry or exit
  actions. A transition fires only when its guard crosses zero upward while the machine is in its
  `from` state. A guard already positive on entering `from` does not fire. `chart_block` has
  hierarchy, parallel regions and entry, during and exit actions, but no history states and no
  events other than its guards.
- Subsystems are causal signal blocks only. They are not physical components: they have no
  connectors, and their states are signals integrated in time.
- Several rates use the periods of the sampled parts. No separate rate is set here.
- Optimisation is a local Nelder-Mead search. It finds a local minimum of the cost of the
  trajectory from the start values, not a global one. It takes at most 30 (parameters + 1) steps;
  `Optimum::converged` is false when the costs had not settled by then, as happens when the least
  cost is zero.
- The text import reads only the kinds listed below. It does not read Simulink or Modelica files.

## API

Each function is in namespace `nimblecas::sim`.

| Function | Does |
|---|---|
| `lookup(points, values, x)` | Expression, piecewise linear in `x` through the points, held at the end values outside. |
| `lookup_block(name, points, values)` | Component with input `u` and output `y` = the table of `u`. |
| `lookup_2d(x_points, y_points, values, x, y)` | Expression, bilinear in `x` and `y` through the grid of points, held at the edges outside. |
| `lookup_2d_block(name, x_points, y_points, values)` | Component with inputs `u1`, `u2` and output `y` = the table of `(u1, u2)`. |
| `quantize(v, format)` | The value that a `FixedFormat` holds for the number `v`. |
| `quantized(u, format)` | The same as an expression in `u`. |
| `quantizer(name, format, period)` | Sampled component with input `u` and output `y`, `u` quantised at every period. |
| `state_machine(name, machine)` | Component whose output `y` is the current state, numbered from 0. |
| `chart_block(name, chart, period, offset = 0)` | Component with the input pins of `chart`; its regions run every `period` from `offset` and each region's output pin is its active state. |
| `enabled_subsystem(name, system)` | Component with input `enable`: its states move while `enable` is above 1/2. |
| `triggered_subsystem(name, system)` | Component with input `trigger`: at each rising edge through 1/2 the outputs take new values and hold them. |
| `parse_model(text)` | `Model` read from the text format below. |
| `with_parameter(model, "component.name", value)` | Copy of the model with that parameter set. |
| `sweep(model, parameter, values, end, variable)` | The value of `variable` at time `end` for each value of `parameter`. |
| `optimize_parameters(model, parameters, start, end, cost)` | Nelder-Mead search over the parameters from `start`; returns an `Optimum`. |

Types: `Rounding` (`down`, `nearest`), `Overflow` (`saturate`, `wrap`), `FixedFormat`,
`Transition`, `Machine`, `SignalState`, `Subsystem`, `Optimum`, `Action`, `Chart`, `Region`,
`ChartState`, `ChartTransition`. The constant `no_state` marks a missing state index.

`FixedFormat` has `bits` (1 to 52), `fraction` (-52 to 52, the lowest bit is worth
2^-fraction), `is_signed`, `rounding` (halves go up for `nearest`) and `overflow`. The default
is 16 bits, 8 fraction bits, signed, nearest, saturate.

A state machine has 2 to 16 states, an initial state, input names, memory (held values with
initial values, output pins `name_out`) and transitions with actions that set memory names.

## Charts

`chart_block(name, chart, period, offset)` is a component with the input pins listed in
`Chart::inputs`, one output pin per region (the number of its active state, for a state without
children) and one output pin per memory name. A `Chart` has `memory` (held values with initial
values), and `regions`, which act side by side. A `Region` has `states` (`ChartState`: a name, a
`parent` that is an earlier state or `no_state`, an `initial` child for a state with children, and
`entry`, `during` and `exit` action lists), an `initial` state with no parent, and `transitions`
(`ChartTransition`: `from`, `to`, a `guard` and `actions`). An `Action` is a memory name and the
expression stored in it; guards and actions are expressions in the input names, memory names and
`time`.

Order of execution, as stated in the contract comment in `src/blocks/blocks.cppm`:

1. The first run, at `offset`, enters the initial states.
2. At each later run, the regions act one after another, each seeing what the earlier ones did.
3. A region takes at most one transition. Transitions from outer states come first, then those
   from states further in; among equals, the listed order. The first whose guard is positive is
   taken. (A chart guard is tested for being positive; it does not have to cross zero, unlike a
   `state_machine` guard.)
4. The states left run their exit actions, innermost first; then the transition runs its actions;
   then the states entered run their entry actions, outermost first.
5. A transition leaves every state up to the nearest state that contains both `from` and `to` and
   is neither. So a transition from a state to itself leaves it and enters it again.
6. With no transition, the active states run their during actions, outermost first.

Actions run one after another in the order written, and each sees the memory values the
earlier ones stored.

Limits, from the same contract: names starting with `chart_` are reserved; a parent is an earlier
state; a state with children needs an initial child; an action must name a memory value; a region
has at most 64 states and 256 transitions, and a chart at most 8 regions. Breaks of these give
`domain_error`.

The test `hierarchical and parallel chart` in `tests/blocks_tests.cpp` builds two regions, the second
reading the state of the first, with a period of 1 from an offset of 0.5. Every action appends a
digit to `log`, so `log` records the order. Run to time 5, `m.log` ends at 12035678419.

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
| `domain_error` | a table that is not 2 to 1000 finite, strictly increasing points with as many values (`lookup_2d`: both point lists so, and a value for each pair that is not finite or more than 10000 pairs); a chart that breaks the limits under Charts; a bad format or a value that is not finite in `quantize`; a state out of range, a repeated or unusable name, or an action on a name that is not memory; a text line that cannot be read (the message says the line number); an unknown parameter or a value that is not finite; a bad argument to `optimize_parameters`; a variable that `sweep` does not find |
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

### Two-dimensional table example

From `tests/blocks_tests.cpp`, "two-dimensional lookup table". The table holds
f = 1 + 2x + 3y + xy on the grid x in {0, 1, 4}, y in {-1, 2}, which is bilinear, so the table gives
f back inside the grid. With x = time and y = 3 - time, the test checks the output at each sample
against the formula with x and y clamped to the grid.

```cpp
const std::vector<double> xs{0, 1, 4};
const std::vector<double> ys{-1, 2};
std::vector<std::vector<double>> values;  // values[i][j] = f(xs[i], ys[j])
for (const double x : xs) {
    values.emplace_back();
    for (const double y : ys) {
        values.back().push_back(1 + 2 * x + 3 * y + x * y);
    }
}
const auto block = lookup_2d_block("f", xs, ys, values);  // inputs u1 (x), u2 (y); output y
```

## See also

- [`nimblecas.simulation`](simulation.md) — the models these parts go into.
- [`nimblecas.multiphysics`](multiphysics.md) — coupled physics components.
- [`nimblecas.fields`](fields.md) — spatially distributed components.
- [Documentation hub](../Index.md)
