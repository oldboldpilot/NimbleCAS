# nimblecas.blocks

**Author:** Olumuyiwa Oluwasanmi

Source: `src/blocks/blocks.cppm` and `src/blocks/blocks.cpp`

Block-diagram parts for [`simulation`](simulation.md): lookup tables, fixed-point quantisation,
state machines, enabled and triggered subsystems, models read from text, parameter sweeps, and a
local parameter search. Namespace `nimblecas::sim`.

```cpp
import nimblecas.blocks;
```

Several rates need nothing here: every sampled part of `simulation` has its own period and offset.
A signal counts as high when it is above 1/2. A signal that starts at exactly 1/2 and rises from
there is not seen as an edge.

## Limits

- `lookup`, `lookup_block`: 2 to 1000 points. The points must be finite and strictly increasing, with as many finite values.
- `FixedFormat`: `bits` from 1 to 52, and `fraction` from -52 to 52. The value of the lowest bit is 2^-fraction.
- `quantize` with wrapping: |v 2^fraction| must be below 2^52.
- `state_machine`: 2 to 16 states, numbered from 0.
- `parse_model`: the text is refused above 1,000,000 characters.
- `optimize_parameters`: at most 500 iterations of the search.

## Types

| Name | Meaning |
| :--- | :--- |
| `Rounding` | `down` (towards minus infinity) or `nearest` (halves go up). |
| `Overflow` | `saturate` (hold at the nearest end of the range) or `wrap` (the value wraps around the range). |
| `FixedFormat` | `bits` (16 by default), `fraction` (8), `is_signed` (true; two's complement), `rounding` (nearest) and `overflow` (saturate). |
| `Transition` | `from` and `to` (state numbers), `guard` (an expression) and `actions` (pairs of a memory name and an expression). |
| `Machine` | `states` (2), `initial` (0), `inputs` (input pins), `memory` (held values, each a pair of a name and its start value, which are output pins) and `transitions`. |
| `SignalState` | `name`, `rate` (an expression: the derivative of the state) and `initial` (0). |
| `Subsystem` | `inputs`, `states` (a list of `SignalState`) and `outputs` (pairs of a name and an expression in the inputs, states and time). |
| `Optimum` | `x` (the best parameter values), `cost` and `converged`. |
| `Chart` | `inputs` (input pins), `memory` (pairs of a held value's name and its start value; these are output pins) and `regions`, in the order they act. |
| `Region` | `name` (its output pin: the number of the active state without children), `states`, `initial` (a state without parent) and `transitions`. |
| `ChartState` | `name`, `parent` (an earlier state, or none), `initial` (for a state with children: the child entered by default), and the actions `entry`, `during` and `exit`. |
| `ChartTransition` | `from` and `to` (state numbers), `guard` (an expression) and `actions`. |

## API

| Function | Takes and returns |
| :--- | :--- |
| `lookup(points, values, x)` | An expression: piecewise linear through the pairs, held at the end values outside the range. Returns `Result<Expr>`. |
| `lookup_block(name, points, values)` | A component with input `u` and output `y`, where y is the lookup of u. |
| `lookup_2d(x_points, y_points, values, x, y)` | An expression: bilinear through the points (x[i], y[j]) with values[i][j], held at the edges outside. Returns `Result<Expr>`. |
| `lookup_2d_block(name, x_points, y_points, values)` | A component with inputs `u1` (x) and `u2` (y) and output `y`. |
| `chart_block(name, chart, period, offset)` | A component that runs the state machine `chart` every `period` from `offset`. The first run enters the initial states. Each later run lets the regions act in order, and each region takes at most one transition. Names starting with `chart_` are reserved. |
| `quantize(v, format)` | The value that the format holds for `v`. |
| `quantized(u, format)` | The same as an expression in `u`. The caller keeps |u 2^fraction| below 2^52 when wrapping. |
| `quantizer(name, format, period)` | A component with input `u` and output `y`: u is quantised at every period. |
| `state_machine(name, machine)` | A component whose output `y` is the current state. Each transition fires when the machine is in `from` and its guard crosses zero upward. A guard already positive on entering `from` does not fire. Actions set memory values, computed before any is stored. If two transitions fire at one instant, both act, in their order. Guards that can coincide should therefore exclude each other. |
| `enabled_subsystem(name, system)` | A component with an input pin `enable`. Its states move only while `enable` is high. Its outputs follow the states and inputs throughout. |
| `triggered_subsystem(name, system)` | A component with an input pin `trigger`. At each rising edge the outputs take the values of their expressions and hold them, zero before the first edge. The subsystem must have no states. |
| `parse_model(text)` | A `Checked<Model>` read from text, one item per line. `#` starts a comment. |
| `with_parameter(model, parameter, value)` | The model with the parameter `component.name` set. |
| `sweep(model, parameter, values, end, variable)` | The value of `variable` at time `end` for each value of the parameter. |
| `optimize_parameters(model, parameters, start, end, cost)` | The best parameter values found by the Nelder-Mead method, from `start`, under the cost of the trajectory at time `end`. |

### Model text

One item per line. The item is a kind, a name and numbers, or for `voltage_source` and the source
kinds an expression that takes the rest of the line:

```
resistor r 100
voltage_source s 5*sin(time)
connect s.p r.p
open tip.x
```

The kinds are `resistor`, `capacitor`, `inductor`, `voltage_source`, `current_source`, `ground`,
`ideal_diode`, `mass`, `spring`, `damper`, `fixed_point`, `force`, `inertia`, `torsion_spring`,
`torsion_damper`, `torque`, `heat_capacitor`, `thermal_conductor`, `heat_source`,
`temperature_source`, `source`, `gain`, `sum`, `product`, `integrator` and `function`. An error names
the line.

### Optimisation

`optimize_parameters` searches a local minimum, not a global one. It takes at most 60 (parameters + 1)
steps. `Optimum::converged` says whether the costs had settled by then; it is false, for example, when
the least cost is zero. A parameter value at which the simulation fails counts as infinitely costly. The start must work, so a mistake is reported and not
searched around.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `lookup` with fewer than 2 or more than 1000 points, or points not increasing; a bad `FixedFormat`; a non-finite value; a state out of range; a repeated or unusable name; an action on a name that is not memory; a triggered subsystem with states; a parameter that does not exist; a start list that does not match the parameters |
| `overflow` | wrapping with |v 2^fraction| at or above 2^52 |
| `not_converged` | from the simulation within the model, or the search when it fails |

Model errors are returned as `ModelError`, with the message naming the cause.

## Example

From the test `lookup table` in `tests/blocks_tests.cpp`. A table with points 0, 1, 3 and values
2, 4, 0, driven by u = time - 1 from -1 to 4. The output is held, rises, falls and is held.

```cpp
using namespace nimblecas::sim;
const auto table = lookup_block("f", {0, 1, 3}, {2, 4, 0});
// Connected to a source s with output s.y = time - 1, over time 0 to 5 with 11 samples,
// f.y is 2, 2, 2, 3, 4, 3, 2, 1, 0, 0, 0.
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

- [`simulation`](simulation.md): the model, flattening and simulation these parts join.
- [`multiphysics`](multiphysics.md) and [`fields`](fields.md): other component libraries.
- [Documentation hub](../Index.md)
