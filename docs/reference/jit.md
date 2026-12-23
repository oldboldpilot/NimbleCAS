# `nimblecas.jit` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/jit/jit.cppm` · Tests: `tests/jit_tests.cpp` · `tests/fuzz/jit_fuzz.cpp`

Flat Polish Notation (stack-bytecode) compiler and evaluator (`FlatPolishProgram`) for
symbolic `Expr` DAGs (ROADMAP §5).

```cpp
import nimblecas.jit;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Honesty boundary

Evaluates in **numerical `double`** precision. Unbound symbols, mismatched arities,
or domain violations (`sqrt(-1)`, `ln(0)`) return `MathError::domain_error`; unsupported
symbolic functions return `MathError::not_implemented`. Compilation refuses any constant that
is not finite (infinity, NaN) with `MathError::undefined_value`.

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
| `eval_batch_partitioned(var_columns, num_workers)` | `eval_batch` split over at most `num_workers` workers, using no more threads than the machine can run at once. The result does not depend on the number of workers and is bit-identical to `eval_batch`. Domain error when `num_workers` is 0, when the number of columns is not `arity()`, or when the columns differ in length. |
| `to_cuda_source(kernel_name)` | CUDA source for a kernel that evaluates the program with one thread per point. Writes NaN exactly where `eval` refuses (domain_error or undefined_value), tracking this with a flag because NaN can disappear during computation (e.g., `pow(NaN, 0) = 1`, `exp(-inf) = 0`). The kernel's stack has the size the expression needs. The kernel name must be an identifier (letters, digits and underscore, not starting with a digit, no double underscore, no underscore followed by a capital letter, and not a word that C++, CUDA, Python or the emitted source uses); domain_error if not. Default name is `nimblecas_jit_eval`. The emitted string is text only; `scripts/verify-generated.sh` compiles and runs both kernels. |
| `to_triton_source(kernel_name)` | Triton source for CUDA that evaluates the program, taking tensors of `torch.float64`. Writes NaN exactly where `eval` refuses, with a flag for the same reason as CUDA. Uses `triton.language.extra.libdevice` for every function but `abs`, since `triton.language` has no `pow`, `tan`, `sinh`, `cosh` or `tanh`. The kernel name must be an identifier (see `to_cuda_source`); domain_error if not or if the name is empty. Verified with Triton 3.7.1 and nvcc on sm_120 (RTX PRO 4500). |

Compiling an expression that uses a function other than those in `PolishOp` is `not_implemented`.

## GPU execution

GPU and CPU results can differ by rounding, and so can the refusal of a value at the very edge of a domain. `scripts/verify-generated.sh` compiles and runs both kernels for 101 random expressions (program `jit_cases`; `NIMBLECAS_FUZZ_SEED` changes them, `NIMBLECAS_TRITON_PYTHON` names a python that has Triton) and compares them with `eval` within a running error bound.

## See also

- [Documentation hub](../Index.md) · [`evalnum`](evalnum.md)
