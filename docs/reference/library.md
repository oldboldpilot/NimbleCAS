# `nimblecas.library` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/library/library.cppm`, `src/library/library.cpp`

Functions called by name, with values known only at run time. It connects text (a document, a request
from an agent) to the typed functions of the other modules.

```cpp
import nimblecas.library;
```

## Values

A `Value` is nothing, true or false, an exact number, a floating-point number, a complex number, text,
an expression, a `List`, a `Record` of named fields or a `Graphic` (a shared
[`graphics::Scene`](graphics.md), which is written as `graphic(640x480)` and does not read back).

`parse_value` reads `12`, `-1.5`, `2e-3`, `7/3`, `true`, `"text"`, `[1, [2, x]]` and expressions such as
`x^2 + 1`. Every number in text is exact and has no size limit. `Value::to_string` writes the same form.
A bare symbol is accepted where text is needed.

## Library

| Member | Meaning |
|---|---|
| `add(module, name, callable)` | registers a function; the argument checks come from its signature |
| `call(name, values)` | calls `name` or `module.name` |
| `evaluate(text)` | reads text and replaces each call by its result |
| `evaluate(text, names)` | the same, with names bound to values |
| `revision()` | changes whenever a function is added |
| `functions()`, `contains(name)` | what is registered |

```cpp
Library library;
library.add("special", "gamma", [](double x) { return gamma(x); });
library.evaluate("gamma(5) / 2");      // 12
library.evaluate("gamma(\"five\")");   // gamma: argument 1 must be a real number, not text
```

A parameter or result type needs a `Conversion`. Those present: `bool`, the integer types, `double`,
`std::complex<double>`, `std::string`, `BigInt`, `Rational`, `BigRational`, `Expr`, `RationalPoly`,
`BigRationalPoly` (coefficients, constant term first), `Matrix`, `BigMatrix` (rows), `Value`,
`graphics::Scene`, and
`std::vector` or `std::span<const T>` of these; as results also `std::optional`, `std::pair`,
`std::tuple`, `std::array` and `Result<T>`.

## Errors and limits

- A `CallError` has a `MathError`, a message for a reader, and `unfit`: true when no function ran,
  because none has the name or the arguments do not fit.
- An exact number is accepted for a `double` parameter. A floating-point number is refused for an
  exact parameter: it is never turned into an exact value.
- When several modules have a name, the short name is refused and the message lists the full names.
  Full names work only as the outermost call or as an item of a list or of another call, not within
  arithmetic.
- `Expr` holds 64-bit numbers. A larger result cannot take part in arithmetic; `overflow` is returned.
- Nesting is limited to 64 lists, an expression to 20,000 characters, and a decimal exponent to 10,000.
- The library does not limit the time or memory of the functions it calls.
