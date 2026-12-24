# `nimblecas.hybrid_automata` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hybrid_automata/hybrid_automata.cppm`

Hybrid automata: modes with continuous differential equations, transitions with guards and resets, composition of automata that share labels, runs in time, and integration as a component into a model. Namespace `nimblecas::sim`.

```cpp
import nimblecas.hybrid_automata;
```

Depends on [`core`](core.md), [`symbolic`](symbolic.md), and [`simulation`](simulation.md) in the interface.

## Honesty boundary

- Runs are double precision and approximate. Transitions are urgent: the first one in the list whose guards all hold is taken at once, so a run is determined by the automaton.
- When runs reach a Zeno condition (infinitely many transitions in finite time), or an invariant ends and no transition can be taken, they are refused with `not_converged` or `domain_error`.
- An automaton with inputs cannot run alone; it must be composed with another or wrapped as a component in a model.
- `values_at` follows the interpolation of the solver between its steps, to 10 times the tolerances.

## Types

| Name | Meaning |
|---|---|
| `ContinuousMode` | `name`, `rates` (derivative expressions for the variables), and `invariants` (expressions that must stay non-negative while the mode lasts). |
| `ModeTransition` | `from` and `to` (mode names), `guards` (expressions that must all be non-negative to take the transition), `resets` (assignments to variables), and `label` (for synchronization between composed automata; empty means no label). |
| `HybridAutomaton` | `variables` and their initial values, `modes`, `transitions`, `initial` (the starting mode name), `parameters` (optional, with values), and `inputs` (signal names; used only in `automaton_component`). |
| `ModeInterval` | `mode` (name), `from` and `to` (times), `pieces` (`DensePiece`s of all variables; empty when `to` equals `from`), and `start` (variable values where the mode begins). |
| `HybridRun` | `variables` (names of the automaton's variables), `intervals` (a ModeInterval for each continuous segment), and `taken` (which transition ends each interval but the last, as its index in the transitions list). |
| `HybridOptions` | `relative` (1e-9) and `absolute` (1e-11) tolerances for the differential equation solver, and `max_transitions` (10,000; more than this or 1000 at once → Zeno condition). |

## API

| Group | Functions |
|---|---|
| Validation | `validate` |
| Running | `run_automaton` |
| Reading results | `values_at`, `mode_at` |
| Composition | `compose` |
| Integration | `automaton_component` |

## Errors

| Error | When |
|---|---|
| `domain_error` | an automaton with inputs (must be composed or used as a component), a name used twice or not found, an expression using an unknown symbol, an invariant ending with no transition available to take, or incompatible parameters in `compose` |
| `not_converged` | more than max_transitions are taken, 1000 at one instant (Zeno), or a loop of instant transitions |

## Limits

- In `automaton_component` the rates of all modes must have values everywhere, since those of the modes that are not active are multiplied by 0.
- Invariants are checked during integration but not in `automaton_component` (where modes are wrapped as components).
- Transitions are urgent and are taken in the order they appear in the list; the first with all guards holding is taken.
- When composing, automata that share a label take that transition together; transitions without a label, or with one that only one automaton has, are taken by one alone.
- `automaton_component` gives an output pin for each variable and for the number of the mode, counted from 0. A transition acts when its guards come to hold; one that can be taken where its mode is entered waits until its guards fail and hold again.

## Example

From `tests/hybrid_automata_tests.cpp`. A thermostat that switches between off (T' = -T, while T >= 1) and on (T' = 5 - T, while T <= 2):

```cpp
using namespace nimblecas::sim;
auto s = [](const std::string& n) { return Expr::symbol(n); };
auto num = [](double v) { return Expr::real(v); };
const HybridAutomaton thermostat{
    .variables = {{"T", 2.0}},
    .modes = {
        {.name = "off", .rates = {{"T", num(-1).mul(s("T"))}}, .invariants = {s("T").add(num(-1))}},
        {.name = "on", .rates = {{"T", num(5).add(num(-1).mul(s("T")))}}, .invariants = {num(2).add(num(-1).mul(s("T")))}}
    },
    .transitions = {
        {.from = "off", .to = "on", .guards = {num(1).add(num(-1).mul(s("T")))}},
        {.from = "on", .to = "off", .guards = {s("T").add(num(-2))}}
    },
    .initial = "off"
};
const auto run = run_automaton(thermostat, 5.0).value();
// Inspect mode and temperature at any time
const auto temp_at_1 = values_at(run, 1.0).value();
const auto mode_at_1 = mode_at(run, 1.0).value();
```

## See also

[`nimblecas.simulation`](simulation.md) for building continuous models. [`nimblecas.cosimulation`](cosimulation.md) for coupling independent simulation units.
