# nimblecas.modelica

Import of a small, stated subset of Modelica into models of `nimblecas.simulation`. This is not
Modelica support in general: the module accepts the forms listed below and refuses everything else
with the line where it stops. Namespace `nimblecas::sim`. The module imports `nimblecas.core` and
[`nimblecas.simulation`](simulation.md).

## Purpose

`import_modelica` reads source text in the subset and returns a `Model` that `simulate` can run.
The source may hold connectors, records, functions, models with parameters, variables, arrays,
equations, `for` loops and `connect` statements, and a model used as a component. The model imported
is the one named by the caller, or the last model in the source when no name is given.

## Accepted subset

The accepted forms, exactly as the interface comment in `src/modelica/modelica.cppm` states them
(the comment's `//` markers are removed here; the dash in the last paragraph is an em dash in place
of a byte that the source file does not encode correctly):

```text
Accepted, and nothing else:
  connector Name  ... end Name;   with exactly one `Real` and one `flow Real` member
  record Name  Real declarations  end Name;
  function Name  input Real a; output Real y; [protected Real t;] algorithm y := expression;
    ... end Name;                 one output; only assignments to it and to protected names
  model Name  declarations  [equation  equations]  end Name;
Records, functions and component models are defined before they are used.
declarations:
  parameter Real p = expression;            constant Real c = expression;
  parameter Real p[n] = {e1, ..., en};
  Real x;    Real x(start = expression, fixed = true or false, unit = "text");
  Real x[n](each start = expression, each fixed = true or false);   or start = {e1, ..., en}
  RecordName r, s;                          without modifications
  input Real u;    output Real y;          in models used as components
  ConnectorName a, b;                      in models used as components
  ModelName m(p = expression, ...);        in the imported model; the used model has no
                                           components of its own
equations:
  expression = expression;                 connect(a.b, c.d);  (imported model only)
  for i in low:high loop equations end for;   up to four deep, a range that is not empty
expressions: numbers, names declared in the same model, x[k] and r.a, time, + - * / ^ (not
chained), unary minus, parentheses, der(name), sin cos tan asin acos atan sinh cosh tanh exp
log sqrt abs, and calls of the functions above.
A size and a subscript are whole numbers from numbers, parameters, constants and loop
variables, at most 100. Values and sizes are computed when the source is read, so a
modification of a parameter that the used model computes other values or sizes from is refused. Comments, description strings and annotation(...) are
skipped. A unit is kept by nobody. Parameter values, modifications and start values are numbers
computed from the parameters and constants declared before. Everything else of the language,
among it if, when, algorithm in a model, initial equation, packages, inheritance, arrays of
more than one dimension or of components, other types, dotted names outside connect, and names
of the standard library, is refused with its line.
```

That is the complete list. Nothing else is accepted.

## What is refused

Refused with error code `not_implemented`, with the line of the source: `if`, `when`, `algorithm` in
a model, `initial equation`, packages, inheritance (`extends`), arrays of more than one dimension or
of components, other types (for example `Integer`), dotted names outside `connect`, names of the
standard library, a `for` loop over an empty range, a function outside the list or with other than
one output, and a modification of a parameter from which the used model computes other values or
sizes.

Examples from the tests. Each line is the source text given to `import_modelica`:

- `model A Real x; equation x = if time > 1 then 1 else 0; end A;` is refused at line 1.
- `model A Integer n; end A;` is refused at line 1 (another type).
- `model A extends B; end A;` is refused at line 1 (inheritance).
- `model A Modelica.Electrical.Resistor r; end A;` is refused at line 1 (standard library name).
- `model A Real x; algorithm x := 1; end A;` is refused at line 1 (`algorithm` in a model).
- `model A Real x(min = 0); equation x = 1; end A;` is refused at line 1 (an attribute outside
  `start`, `fixed` and `unit`).
- `model A Real x; equation x = sign(time); end A;` is refused at line 1 (a function outside the list).
- `model A Real x[2]; equation for i in 2:1 loop x[i] = 1; end for; end A;` is refused at line 1 (a
  loop over an empty range).
- `function f input Real a; output Real y; algorithm y := time; end f;` with a use of `f(1)` in a
  model is refused at line 1 (`time` in a function, which sees only its inputs).
- A `when` clause in an equation section is refused at line 3.
- In the source `model B parameter Real a = 1; parameter Real b = 2 * a; Real x;` / `equation x = b;
  end B;` / `model A B m(a = 3); end A;`, the modification of `a` is refused at line 3, because `B`
  computes `b` from `a`.

Refused with error code `domain_error`, because the text is wrong in the subset:

- `model A Real x; equation x = y; end A;`: a name not declared in the model.
- `model A Real x, x; end A;`: a name declared twice.
- `model A Real x; equation x = 2^3^2; end A;`: a chained power.
- `model A parameter Real p; Real x; equation x = p; end A;`: a parameter without a value.
- `model A Real x; equation x = 1 end A;`: a missing semicolon.
- `model A Real x; equation x = 1; end B;`: an end name that does not match.
- `model A Real x[3, 3]; end A;`: an array of more than one dimension.
- `model A Real x[0]; end A;`: a size outside 1 to 100.
- `model A Real x[2]; equation x[3] = 1; end A;`: a subscript outside the array.
- `model A Real x[2](start = 1); end A;`: a modification of an array without `each`.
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
| `domain_error` | Wrong inside the subset: an undeclared name, a duplicate name, a chained power, a syntax error, an end name that does not match, an empty source, a size outside 1 to 100, a subscript outside its array, an array of more than one dimension. | `line N: <what>` |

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
- **Chain.** An array `x[3]` with `der(x[1]) = -x[1]` and, in a `for i in 2:n` loop,
  `der(x[i]) = x[i - 1] - x[i]`, starting from `(1, 0, 0)`. At t = 2, `Chain.x[3]` equals
  `2 exp(-2)` within 1e-7.
- **Record and function.** A record `State` with a position `p` and a speed `v`, and a function
  `spring` with a protected local value that calls the function `square`. With `der(p) = v` and
  `der(v) = -spring(p, w[1])` where `w[1] = 2`, `p = cos 2t`. At t = 2, `Swing.s.p` equals `cos 4`
  within 1e-7.
- **Interface refused.** Importing the model `Sum` by name from the same source gives no model; the
  test checks that this import fails.
