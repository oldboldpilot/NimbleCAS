# `nimblecas.jit` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/jit/jit.cppm` · Tests: `tests/jit_tests.cpp`

Flat Polish Notation (stack-bytecode) compiler and evaluator (`FlatPolishProgram`) for
symbolic `Expr` DAGs (ROADMAP §5).

```cpp
import nimblecas.jit;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Honesty boundary

Evaluates in **numerical `double`** precision. Unbound symbols, mismatched arities,
or domain violations (`sqrt(-1)`, `ln(0)`) return `MathError::domain_error`; unsupported
symbolic functions return `MathError::not_implemented`.

## API

| Symbol | Role |
| :--- | :--- |
| `FlatPolishProgram::compile(expr, vars)` | Compile `Expr` into a flat Reverse-Polish instruction stream. |
| `eval(vars)` / `eval_batch(var_columns)` | Single-point and columnar batch evaluation. |

## See also

- [Documentation hub](../Index.md) · [`evalnum`](evalnum.md)
