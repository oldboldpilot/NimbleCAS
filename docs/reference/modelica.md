# nimblecas.modelica

Import of a small, stated subset of Modelica into models of `nimblecas.simulation`. This is not
Modelica support in general: the module accepts the forms listed below and refuses everything else
with the line where it stops. Namespace `nimblecas::sim`. The module imports `nimblecas.core` and
[`nimblecas.simulation`](simulation.md).

## Purpose

`import_modelica` reads source text in the subset and returns a `Model` that `simulate` can run.
The source may hold connectors, models with parameters, variables, equations and `connect`
statements, and a model used as a component. The model imported is the one named by the caller, or
the last model in the source when no name is given.

## Accepted subset

The accepted forms, exactly as the interface comment in `src/modelica/modelica.cppm` states them:

- **Connectors:** `connector Name ... end Name;` with exactly one `Real` and one `flow Real` member.
- **Models:** `model Name declarations [equation equations] end Name;`
- **Declarations:**
  - `parameter Real p = expression;`
  - `constant Real c = expression;`
  - `Real x;`
  - `Real x(start = expression, fixed = true or false, unit = "text");`
  - `input Real u;` and `output Real y;`, in models used as components
  - `ConnectorName a, b;`, in models used as components
  - `ModelName m(p = expression, ...);`, in the imported model; the used model has no components
    of its own
- **Equations:**
  - `expression = expression;`
  - `connect(a.b, c.d);`, in the imported model only
- **Expressions:** numbers; names declared in the same model; `time`; the operators `+ - * / ^`
  (`^` is not chained); unary minus; parentheses; `der(name)`; and the functions `sin cos tan asin
  acos atan sinh cosh tanh exp log sqrt abs`.

Comments, description strings and `annotation(...)` are skipped. A unit is kept by nobody.
Parameter values, modifications and start values are numbers computed from the parameters and
constants declared before them.

That is the complete list. Nothing else is accepted.

## What is refused

Refused with error code `not_implemented`, with the line of the source: `if`, `when`, `for`,
`algorithm`, `initial equation`, functions, packages, inheritance (`extends`), arrays, other types
(for example `Integer`), dotted names outside `connect`, and names of the standard library.

Examples from the tests. Each line is the source text given to `import_modelica`:

- `model A Real x; equation x = if time > 1 then 1 else 0; end A;` is refused at line 1.
- `model A Real x[3]; end A;` is refused at line 1 (arrays).
- `model A Integer n; end A;` is refused at line 1 (another type).
- `model A extends B; end A;` is refused at line 1 (inheritance).
- `model A Modelica.Electrical.Resistor r; end A;` is refused at line 1 (standard library name).
- `model A Real x; algorithm x := 1; end A;` is refused at line 1 (`algorithm`).
- `model A Real x(min = 0); equation x = 1; end A;` is refused at line 1 (an attribute outside
  `start`, `fixed` and `unit`).
- `model A Real x; equation x = sign(time); end A;` is refused at line 1 (a function outside the list).
- A `when` clause in an equation section is refused at line 3.

Refused with error code `domain_error`, because the text is wrong in the subset:

- `model A Real x; equation x = y; end A;`: a name not declared in the model.
- `model A Real x, x; end A;`: a name declared twice.
- `model A Real x; equation x = 2^3^2; end A;`: a chained power.
- `model A parameter Real p; Real x; equation x = p; end A;`: a parameter without a value.
- `model A Real x; equation x = 1 end A;`: a missing semicolon.
- `model A Real x; equation x = 1; end B;`: an end name that does not match.
- an empty source, and a source with an unterminated comment (`model A /* x`).

Expressions nested more than 200 levels deep are refused with `not_implemented` (the limit is `kMaxDepth`
in `src/modelica/modelica.cpp`). The test nests 5000 parentheses and checks that the source is refused at
line 1.

## API

| Name | Kind | Contents |
|---|---|---|
| `import_modelica(source, name = "")` | function, `[[nodiscard]]` | Parses the source and returns the model called `name`, or the last model in the source when `name` is empty. Returns `Checked<Model>`. |

The model's own variables are in a component named after the model. Each used model is in a
component named after its instance. For example, the test `signals` reads the state `s.y`, where
`s` is an instance of the model `Sum`, and the test `connectors and connect` reads `cap.v`.

Pins that nothing connects carry no flow, as in Modelica. An input that nothing connects is an error
of the simulation, not of the import.

Run the result with `simulate(model, end)` and read a variable with `series(run, name)`, both from
`nimblecas.simulation`.

## Errors

`import_modelica` returns an error with a `code` and a `message`. The message starts with `line N:`
for the line where the problem was found.

| Code | When | Message |
|---|---|---|
| `not_implemented` | Outside the subset: a form listed under "What is refused". | `line N: not supported: <what>` |
| `domain_error` | Wrong inside the subset: an undeclared name, a duplicate name, a chained power, a syntax error, an end name that does not match, an empty source. | `line N: <what>` |

## Example

From the `connectors and connect` test in `tests/modelica_tests.cpp`. A resistor and a capacitor charged by a
source, with `R C` equal to 1 and the source at 5. The `final_of` helper of the test imports the source,
simulates it to time 2, and returns the last value of `cap.v`. The test checks `cap.v` against
`5 (1 - exp(-2))` within 1e-6.

```cpp
const double v = final_of(t, kCircuit, 2, "cap.v");
t.expect(std::abs(v - 5 * (1 - std::exp(-2.0))) < 1e-6, std::format("{}", v));
```

The source of `kCircuit` defines the connectors `Pin`, the models `Resistor`, `Capacitor`, `Source`
and `Ground`, and the imported model `RC`, which connects them in a loop. Its parameters are
`r = 2e3`, `R = r`, `C = 1 / r`, `E = 5`.

## Known answers

The tests check the following.

- **Oscillator.** `x'' = -w^2 x` with `w = 3`, `x(0) = 1`, `v(0) = 0`, to t = 2. The value of `x` is
  `cos(6)` within 1e-6.
- **Precedence.** `-2^2 = -4`, `1 - 2 - 3 + time = -3` at t = 1, and `8 / 4 / 2 * sqrt(abs(-16)) = 4`.
  The tests check these exactly.
- **RC circuit.** The capacitor voltage is `v = 5 (1 - exp(-t / (R C)))` with `R C = 1`. At t = 2 the
  test checks `cap.v` against `5 (1 - exp(-2))` within 1e-6.
- **Integral.** A model `Ramp` with `y = k time` and `k = 2`, connected to a model `Sum` with
  `der(y) = u`. At t = 3, `s.y` equals 9 within 1e-6, which is the integral of `2 t`.
- **Interface refused.** Importing the model `Sum` by name from the same source gives no model; the
  test checks that this import fails.

