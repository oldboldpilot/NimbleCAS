# nimblecas.blocks

**Author:** Olumuyiwa Oluwasanmi

Source: `src/blocks/blocks.cppm` and `src/blocks/blocks.cpp`

Block-diagram parts for [`simulation`](simulation.md): lookup tables in one and two dimensions,
fixed-point quantisation, discrete systems with several inputs and outputs, reset integrators, an
anti-windup PID controller, state machines, hierarchical and parallel charts, enabled and triggered
subsystems, models read from text, parameter sweeps, and a local parameter search. Namespace
`nimblecas::sim`.

```cpp
import nimblecas.blocks;
```

Several rates need nothing here: every sampled part of `simulation` has its own period and offset.
A signal counts as high when it is above 1/2. A signal that starts at exactly 1/2 and rises from
there is not seen as an edge.

## Limits

- `lookup`, `lookup_block`: 2 to 1000 points. The points must be finite and strictly increasing, with as many finite values.
- `lookup_2d`, `lookup_2d_block`: each of the two point lists as for `lookup`, and at most 10000
  values, one for each pair of points, all finite.
- `FixedFormat`: `bits` from 1 to 52, and `fraction` from -52 to 52. The value of the lowest bit is 2^-fraction.
- `quantize` with wrapping: |v 2^fraction| must be below 2^52.
- `state_machine`: 2 to 16 states, numbered from 0.
- `chart_block`: at most 8 regions, and in each region at most 64 states and 256 transitions.
  See [Charts](#charts).
- `parse_model`: the text is refused above 1,000,000 characters.
- `discrete_block`: `dt` of the system positive, no delay, and 1 to 64 inputs and 1 to 64 outputs; the offset is finite and not negative.
- `rate_limiter`: the two rates and the time are positive and finite, and `y0` is finite.
- `backlash`: `width` is not negative, `period` is positive, and all are finite.
- `limited_integrator`: `low` < `y0` < `high`, all finite.
- `reset_integrator`: `low` < `y0` < `high`, where either limit may be infinite.
- `anti_windup_pid`: `low` < `high`, `filter` > 0, `tracking` > 0, `kd` not negative, and all but the limits finite.
- `optimize_parameters`: each search takes at most 30 (parameters + 1) steps. After a settled point, at most three further searches start from a lower one; see [Optimisation](#optimisation).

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
| `AntiWindupPid` | `kp` (1), `ki` (0), `kd` (0), `filter` (100, the filter coefficient of the derivative term), `low` and `high` (infinite by default: the output limits) and `tracking` (1, which divides the back-calculation term of the integral). |
| `Action` | A pair of a memory name and the expression stored in it. |
| `ChartState` | `name`, `parent` (an earlier state, or `no_state` for none), `initial` (of a state with children, the child entered by default) and the `entry`, `during` and `exit` action lists. |
| `ChartTransition` | `from` and `to` (state numbers, `from` may have children), `guard` (an expression) and `actions`. |
| `Region` | `name` (its output pin), `states` (a list of `ChartState`), `initial` (a state with no parent) and `transitions`. |
| `Chart` | `inputs` (input pins), `memory` (held values, each a pair of a name and its start value, which are output pins) and `regions`, which act side by side. |
| `no_state` | The index that marks a missing state. |

## API

| Function | Takes and returns |
| :--- | :--- |
| `lookup(points, values, x)` | An expression: piecewise linear through the pairs, held at the end values outside the range. Returns `Result<Expr>`. |
| `lookup_block(name, points, values)` | A component with input `u` and output `y`, where y is the lookup of u. |
| `lookup_2d(x_points, y_points, values, x, y)` | An expression, bilinear in `x` and `y` through the grid `values[i][j]` at `(x_points[i], y_points[j])`, held at the edges outside. Returns `Result<Expr>`. |
| `lookup_2d_block(name, x_points, y_points, values)` | A component with inputs `u1` and `u2` and output `y`, where y is the `lookup_2d` of `(u1, u2)`. |
| `quantize(v, format)` | The value that the format holds for `v`. |
| `quantized(u, format)` | The same as an expression in `u`. The caller keeps |u 2^fraction| below 2^52 when wrapping. |
| `quantizer(name, format, period)` | A component with input `u` and output `y`: u is quantised at every period. |
| `discrete_block(name, system, offset = 0)` | A component with inputs `u1`, `u2`, ... and outputs `y1`, `y2`, ... (or `u` and `y` where there is one; 1 to 64 of each): a discrete `lti::StateSpace` (`dt` positive, no delay), run at offset + k dt from a zero state. Each run, y = C x + D u is held, then x becomes A x + B u. An output whose row of D is zero is ready before other parts sample at the same instant. An output with feedthrough is computed after only the inputs it reads through D, so a part that samples that output at the instant acts after it in the order of dependence. A loop back to such an input is a `domain_error` that names the parts, unless they have one period and offsets that never meet (see [`nimblecas.simulation`](simulation.md), Events and samplers). A transfer function or a controller in z comes here through `lti::to_state_space`. |
| `reset_integrator(name, y0 = 0, low = -inf, high = inf)` | A component with inputs `u`, `reset` and `to` and output `y`: y' = u, and y is set to `to` whenever `reset` rises through 1/2. With limits (either may be infinite), y is held at a limit as `limited_integrator` holds it, and a value to reset to beyond a limit is brought to it. What `u`, `reset` and `to` are just before the instant decides what happens. |
| `anti_windup_pid(name, pid)` | A component with input `u` (the error e) and output `y`: a PID controller, from zero state, with v = kp e + i + kd filter (e - w), w' = filter (e - w), y = v limited to [low, high], and i' = ki e + (y - v) / tracking. The integral is drawn back while the output is limited (back calculation). The instants at which v meets a limit are located. |
| `rate_limiter(name, rising, falling, time, y0 = 0)` | A component with input `u` and output `y`: `y` follows `u` at the rate (u - y) / time, but no faster than `rising` upward and `falling` downward. The corners, where a limit is met or left, are located as events. |
| `backlash(name, width, period, y0 = 0)` | A component with input `u` and output `y`: a play of the given width, looked at every `period`. `y` stays until u - width/2 or u + width/2 reaches it. Exact at the looks for an input that is monotone between them. |
| `limited_integrator(name, low, high, y0)` | A component with input `u` and output `y`: y' = u between the limits. At a limit `y` is held until `u` turns back; the limits are located by events. |
| `chart_block(name, chart, period, offset = 0)` | A component with the input pins of `chart`. Its regions run every `period` from `offset`. Each region's output pin is the number of its active state, and each memory name is an output pin. See [Charts](#charts). |
| `state_machine(name, machine)` | A component whose output `y` is the current state. Each transition fires when the machine is in `from` and its guard crosses zero upward. A guard already positive on entering `from` does not fire. Actions set memory values, computed before any is stored. If two transitions fire at one instant, both act, in their order. Guards that can coincide should therefore exclude each other. |
| `enabled_subsystem(name, system)` | A component with an input pin `enable`. Its states move only while `enable` is high. Its outputs follow the states and inputs throughout. |
| `triggered_subsystem(name, system)` | A component with an input pin `trigger`. At each rising edge the outputs take the values of their expressions and hold them, zero before the first edge. The subsystem must have no states. |
| `parse_model(text)` | A `Checked<Model>` read from text, one item per line. `#` starts a comment. |
| `with_parameter(model, parameter, value)` | The model with the parameter `component.name` set. |
| `sweep(model, parameter, values, end, variable)` | The value of `variable` at time `end` for each value of the parameter. |
| `optimize_parameters(model, parameters, start, end, cost)` | The best parameter values found by the Nelder-Mead method, from `start`, under the cost of the trajectory at time `end`. A settled point is probed on both sides of each parameter, and the search goes on from a lower one (see [Optimisation](#optimisation)). |

### Charts

`chart_block(name, chart, period, offset)` runs a hierarchical and parallel state machine. The
component has the input pins listed in `Chart::inputs`, one output pin per region (the number of
its active state, for a state without children) and one output pin per memory name. Its regions
run every `period` from `offset`. A `Chart` has `memory` (held values with initial values) and
`regions`. A `Region` has `states`, an `initial` state with no parent, and `transitions`. A
`ChartState` has a `parent` that is an earlier state or `no_state`, an `initial` child when it has
children, and `entry`, `during` and `exit` action lists. A `ChartTransition` has `from`, `to`, a
`guard` and `actions`. An `Action` is a memory name and the expression stored in it. Guards and
actions are expressions in the input names, memory names and `time`.

Order of execution, as stated in the contract comment in `src/blocks/blocks.cppm`:

1. The first run, at `offset`, enters the initial states.
2. At each later run, the regions act one after another, each seeing what the earlier ones did.
3. A region takes at most one transition. Transitions from outer states come first, then those
   from states further in; among equals, the listed order. The first whose guard is positive is
   taken. A chart guard is tested for being positive; it does not have to cross zero, unlike a
   `state_machine` guard.
4. The states left run their exit actions, innermost first; then the transition runs its actions;
   then the states entered run their entry actions, outermost first.
5. A transition leaves every state up to the nearest state that contains both `from` and `to` and
   is neither. So a transition from a state to itself leaves it and enters it again.
6. With no transition, the active states run their during actions, outermost first.

Actions run one after another in the order written, and each sees the memory values the earlier
ones stored. There are no history states and no events other than the guards.

Limits: names starting with `chart_` are reserved; a parent is an earlier state; a state with
children needs an initial child; an action must name a memory value; a region has at most 64
states and 256 transitions, and a chart at most 8 regions; `period` is positive and finite, and
`offset` is finite and not negative. Breaks of these give `domain_error`.

The test `hierarchical and parallel chart` in `tests/blocks_tests.cpp` builds two regions, the
second reading the state of the first, with a period of 1 from an offset of 0.5. Every action
appends a digit to `log`, so `log` records the order. Run to time 5 with 11 samples, `m.log` ends
at 12035678419.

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

`optimize_parameters` searches a local minimum, not a global one. Each search takes at most 30
(parameters + 1) steps. A simplex whose corners cost the same, one on each side of a minimum, has no
spread and stops there, so a point that a search calls settled is probed: each parameter is moved up
and then down by 1e-3 of its value (by 1e-3 where it is zero), and where one of these costs less, by
more than 1e-9 of the cost, a fresh search goes on from it. This repeats at most three times.
`Optimum::converged` is true only when the last search settled and no lower point was found; it is
false, for example, when the least cost is zero. A parameter value at which the simulation fails
counts as infinitely costly. The start must work, so a mistake is reported and not searched around.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `lookup` with fewer than 2 or more than 1000 points, or points not increasing; `lookup_2d` with a bad axis, or more than 10000 values; a bad `FixedFormat`; a `discrete_block` whose system is not discrete, has a delay, or lacks 1 to 64 inputs and outputs, or whose offset is bad; a bad rate, time, width, period or limit for `rate_limiter`, `backlash`, `limited_integrator`, `reset_integrator` or `anti_windup_pid`; a non-finite value; a state out of range; a repeated or unusable name; an action on a name that is not memory; a chart that breaks its limits (see [Charts](#charts)); a triggered subsystem with states; a parameter that does not exist; a start list that does not match the parameters; the optimiser's own domain error, reported with the message `the search failed` |
| `overflow` | wrapping with |v 2^fraction| at or above 2^52 |
| `not_converged` | from the simulation within the model, which `sweep` and `optimize_parameters` pass on |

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

From the test `two-dimensional lookup table` in `tests/blocks_tests.cpp`. The table holds
f = 1 + 2x + 3y + xy on the grid x in {0, 1, 4}, y in {-1, 2}. That function is bilinear, so the
table gives it back inside the grid. With x = time and y = 3 - time, the test checks the output at
each sample against the formula with x and y clamped to the grid.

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
