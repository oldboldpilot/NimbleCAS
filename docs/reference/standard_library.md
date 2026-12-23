# `nimblecas.standard_library` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/standard_library/standard_library.cppm`, `src/standard_library/standard_library.cpp`;
generated: `src/standard_library/bind_*.cpp`, `bindings.cpp`, `sources.cmake`

Every function of NimbleCAS that text can call, as one [`Library`](library.md).

```cpp
import nimblecas.standard_library;
standard_library().evaluate("stats.mean([1, 2, 4])");                  // 7/3
standard_library().evaluate("bigcombinatorics.partition_count(100)");  // 190569292
standard_library().evaluate("diff.differentiate(x^3, x)");             // (3 * x^2)
```

Use [`catalog`](catalog.md) to find a function; its name here is `module.function`.

## What is bound

`python scripts/bindings.py write` generates the registrations from the module interfaces, and the test
`bindings_check` fails when they are out of date. A free function is bound when each parameter can be
read from a `Value` and the result can be made into one:

- numbers, text, expressions, polynomials, matrices and lists, as in [`library`](library.md);
- an enumeration, by the name of its value: `"half_even"`;
- a parameter `std::function<double(double)>`, given as an expression with at most one symbol. Where
  the expression has no value, the function returns a NaN;
- a result that is a struct of public data, as a record of its fields; a result of a class with
  `to_string()`, as text.

A parameter with a default may be left out.

## Limits

- `python scripts/bindings.py missing` lists the functions that are not bound, and why. Most take an
  object as an argument (a graph, an option contract, a tensor), which text cannot give yet.
- Member functions and templates are not bound.
- Modules that act outside the program (files, network, devices, threads, plugins, compilers) are
  left out on purpose; `EXCLUDED` in the script names them.
- Time and memory are not limited. Some functions take exponential time in their arguments.

## Tests

`tests/fuzz/standard_library_fuzz.cpp` calls the bound functions with drawn arguments; a crash, an
exception or a hang is a defect of the function called.
