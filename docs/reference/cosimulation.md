# `nimblecas.cosimulation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/cosimulation/cosimulation.cppm`

Co-simulation: independent units, each solving its own equations and exchanging signals at communication points. Units are coupled by signal links, with Jacobi, Gauss-Seidel, or iterated (Broyden) coupling. Each unit receives inputs as polynomials, so the coupling error can be controlled. Namespace `nimblecas::sim`.

```cpp
import nimblecas.cosimulation;
```

Depends on [`core`](core.md) and [`simulation`](simulation.md) in the interface.

## Honesty boundary

- Co-simulation is double precision and approximate: besides the numerical errors within each unit there is the error from the coupling, which depends on the degree of the input polynomials, the communication step, and which coupling method is chosen.
- States are values: a step that is refused is repeated from the state before it, so a co-simulation run is deterministic.
- Input polynomials are evaluated from their coefficients, the constant first, so a polynomial of degree 2 is `c0 + c1 * (t - t_start) + c2 * (t - t_start)^2`.
- Loops without delay are solved for together at the start and refined at each step. Jacobi and Gauss-Seidel give each unit the outputs of the others once more; a loop closes only up to one pass. Iterated coupling refines until the inputs at the new point match the outputs they stand for, to the iteration tolerance.
- With a tolerance the step is chosen such that the inputs used and the outputs that they stand for differ by about that much. Where a signal jumps the step becomes so short that the jump does as little harm.

## Types

| Name | Meaning |
|---|---|
| `UnitStep` | `state` (the new state from the step, as `std::any`), and `outputs` (the values of the signals at the end of the step). |
| `CosimulationUnit` | `name` (unique, without '.' characters), `inputs` and `outputs` (signal names), `start` (the state at time 0, as `std::any`), and `advance` (a function that returns the state and outputs at a time `to`, from a state at time `from` <= `to`, given input polynomials). |
| `SignalLink` | `from` and `to`: output name `from` feeds into input `to`, and an output can go to many inputs. |
| `Coupling` | An enum: `jacobi` (every unit takes the step with inputs extrapolated from the last points), `gauss_seidel` (in order, with new outputs of units before it), or `iterated` (until inputs at the new point are the outputs there, by Broyden's method). |
| `CosimulationOptions` | `coupling` (default Jacobi), `step` (default 1e-2, the longest communication interval), `degree` (0 to 3; default 1; coupling error is order `degree + 1` in the step), `tolerance` (default 0; above 0 chooses the step adaptively), `iteration_tolerance` (default 1e-10, for iterated coupling and initial loops), and `max_iterations` (default 50). |
| `CosimulationResult` | `times` (the communication points, 0 first), `names` (output names "unit.output"), `values` (one row per time, with values in the same order as names), `rejected` (steps done again with a shorter one), and `iterations` (total coupling iterations over all steps). |

## API

| Group | Functions |
|---|---|
| Unit creation | `model_unit` |
| Co-simulation | `cosimulate` |
| Extracting results | `series` |

## Errors

| Error | When |
|---|---|
| `domain_error` | an input with no source or with two, an input or output name that does not exist, a unit without a name of its own, or bad options |
| `undefined_value` | a unit gives an output that is not finite |
| `not_converged` | a loop without delay that Broyden's method does not close, or a step below 1e-12 of the end time |

## Limits

- An error of a unit's `advance` ends the co-simulation with that error.
- When `tolerance` is above 0, the step is chosen adaptively by comparing one step with two half steps.
- Initial loops (with no delay) are solved together at the start. At later points, only Jacobi and Gauss-Seidel give the outputs again; iterated coupling closes them fully.
- Without a tolerance the first `degree` steps are repeated together, until their inputs have the full degree. With one, the first steps are short.

## Example

From `tests/cosimulation_tests.cpp`. Two oscillators coupled by springs:

```cpp
using namespace nimblecas::sim;
const auto s = [](const std::string& name) { return Expr::symbol(name); };
const auto half = [&](double x0) {
    Component c;
    c.name = "m";
    c.variables = {"x", "v"};
    c.parameters = {{"other", 0.0}};
    c.equations = {der(s("x")).add(Expr::real(-1).mul(s("v"))),
                   der(s("v")).add(Expr::real(2).mul(s("x"))).add(Expr::real(-1).mul(s("other")))};
    c.initial = {{"x", x0}, {"v", 0.0}};
    return Model{.components = {c}};
};
const std::vector<std::string> in{"m.other"};
const std::vector<std::string> out{"m.x"};
const auto unit_a = model_unit("a", half(1.0), in, out, 5.0).value();
const auto unit_b = model_unit("b", half(0.0), in, out, 5.0).value();
const std::vector<CosimulationUnit> units{unit_a, unit_b};
const std::vector<SignalLink> links{{"a.m.x", "b.m.other"}, {"b.m.x", "a.m.other"}};
const auto result = cosimulate(units, links, {}, 4.0, {.coupling = Coupling::iterated, .step = 0.08}).value();
```

## See also

[`nimblecas.simulation`](simulation.md) for building individual units as models. [`nimblecas.hybrid_automata`](hybrid_automata.md) for coupling discrete-mode models.
