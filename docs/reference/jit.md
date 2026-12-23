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

## Program members and instruction type

| Name | Meaning |
| :--- | :--- |
| `PolishInstr` | One instruction: `op` (a `PolishOp`) and `operand`. The operand is the variable index for `load_var` and the constant index for `push_const`. |
| `PolishOp` | `push_const`, `load_var`, `add`, `mul`, `pow`, `fn_sin`, `fn_cos`, `fn_tan`, `fn_exp`, `fn_ln`, `fn_sqrt`, `fn_abs`, `fn_sinh`, `fn_cosh`, `fn_tanh`. |
| `arity()` | The number of variables the program takes. |
| `instruction_count()` | The number of instructions in the program. |
| `eval_batch_partitioned(var_columns, num_workers)` | `eval_batch` split over `num_workers` workers. The result is bit-identical to `eval_batch`. Domain error when `num_workers` is 0, when the number of columns is not `arity()`, or when the columns differ in length. |
| `to_cuda_source(kernel_name)` | CUDA source for a kernel that evaluates the program with one thread per point. The name is `nimblecas_jit_eval` by default. Domain error for an empty name. The source is text only; it is not compiled here. |
| `to_triton_source(kernel_name)` | The same as `to_cuda_source`, for Triton. Domain error for an empty name. |

Compiling an expression that uses a function other than those in `PolishOp` is `not_implemented`.

## See also

- [Documentation hub](../Index.md) · [`evalnum`](evalnum.md)
