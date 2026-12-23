# `nimblecas.tape` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/tape/tape.cppm`, `src/tape/tape.cpp` · Tests: `tests/tape_tests.cpp`

Compiles several `nimblecas.symbolic` `Expr` trees into one straight-line program in which
equal subexpressions are computed once. The program runs on `double` values, can differentiate
a node with respect to an input, and can be written out as a C++ function.

```cpp
import nimblecas.tape;
```

Depends on [`core`](core.md) (`Result` / `MathError`) and [`symbolic`](symbolic.md) (the `Expr`
trees it compiles).

## How it differs from `nimblecas.jit`

[`nimblecas.jit`](jit.md) compiles one expression to a stack program. `nimblecas.tape` compiles
a list of expressions to a register program: each instruction writes one slot, and an operand
refers to an earlier slot. Subexpressions that occur in several outputs, or several times in one
output, get one slot. A name can be bound to a node already built, so that a later expression
reads it and a chain of assignments stays one program. The `Builder` can also build the
derivative of a node and replace a node inside another.

## Instruction

| Name | Meaning |
| :--- | :--- |
| `Node` | A `std::uint32_t` index of a value on the tape. |
| `Op` | The operation: `constant`, `input`, the arithmetic operations (`add`, `mul`, `divide`, `power`, `atan2`), and the elementary functions (`sin`, `exp`, `log`, `sqrt`, and others). |
| `Instruction` | `op`, the operands `a` and `b` (a `Node`; for `input`, `a` is the position among the inputs) and `value` (the constant, for `constant`). |

## Limits

- Double precision throughout.
- `run()` returns `domain_error` as soon as an intermediate value is not finite. Constant folding
  that would give a value that is not finite is not done, so the error is raised at run time.
- `derivative()` returns `not_implemented` through `gamma` and `lgamma`.
- `derivative()` of `floor` is zero, with no term for the jumps at integers. Of `min` and `max` it
  is the derivative of the argument taken; where the two arguments are equal, it is the mean of
  their derivatives.
- `to_cpp()` does not check for values that are not finite. The tests check only that the text has
  the function header and a call to `std::log`. The C++ it writes has not been compiled in a test.

## API

All entry points are in namespace `nimblecas::tape`.

| Function | Behavior |
| :--- | :--- |
| `Tape::compile(outputs, inputs)` | Compile the expressions in `outputs` over the named `inputs`. `pi` and `e` are known symbols. `floor`, `min` and `max` are also compiled. Returns a `Tape`. |
| `Tape::run(in, work, out)` | Fill `out` with the outputs for the values `in`. `work` is scratch space, resized as needed. |
| `Tape::input_count()` | Number of inputs. |
| `Tape::output_count()` | Number of outputs. |
| `Tape::instruction_count()` | Number of instructions after sharing. |
| `Tape::to_cpp(name)` | Text of a C++23 function `inline void name(std::span<const double, I> in, std::span<double, O> out)`. Constants are written in hexadecimal, so every bit is kept. |
| `Builder(inputs)` | Start a builder with the named inputs, in order. |
| `Builder::constant(v)` | Node for a constant. Constants fold when their operands are constants. |
| `Builder::named(name)` | Node of an input or a bound name. |
| `Builder::bind(name, node)` | Later expressions read `name` as `node`. |
| `Builder::compile(expr)` | Node for an `Expr`. |
| `Builder::sum`, `product`, `quotient`, `negate` | Nodes for the arithmetic operations. |
| `Builder::derivative(of, by)` | Node for the derivative of `of` with respect to the node `by`. |
| `Builder::replace(of, from, to)` | Node `of` with `from` replaced by `to`. |
| `Builder::support(of)` | The inputs that `of` depends on, by position, sorted. |
| `Builder::evaluate(of, in)` | Value of the node at the inputs. |
| `Builder::finish(outputs)` | A `Tape` that computes only the given nodes. |

## Error model

| Condition | Error |
| :--- | :--- |
| `compile`: a symbol that is neither an input, a bound name, `pi` nor `e` | `MathError::domain_error` |
| `compile`: a function outside the supported names, or the wrong number of arguments (`atan2`, `min` and `max` take two, the others one) | `MathError::domain_error` |
| `compile`: a constant that is not finite | `MathError::domain_error` |
| `run`: `in` or `out` has the wrong size | `MathError::domain_error` |
| `run`: an intermediate value is not finite | `MathError::domain_error` |
| `to_cpp`: the name is empty, has a character other than a letter, digit or `_`, or starts with a digit | `MathError::domain_error` |
| `derivative`: through `gamma` or `lgamma` | `MathError::not_implemented` |

## Example

Taken from `tests/tape_tests.cpp`. Two outputs share the subexpression `sin(x y)`.

```cpp
import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tape;
using namespace nimblecas;

const std::vector<std::string> in{"x", "y"};
const auto u = Expr::apply("sin", {Expr::symbol("x").mul(Expr::symbol("y"))});
const std::vector<Expr> out{u.add(Expr::integer(1)), u.mul(u)};
const auto tape = tape::Tape::compile(out, in);  // a Result<tape::Tape>

std::vector<double> work;
std::array<double, 2> got{};
const std::array<double, 2> at{0.5, 3.0};
const auto ran = tape->run(at, work, got);  // ran.has_value() is true
// got[0] == sin(1.5) + 1, got[1] == sin(1.5) * sin(1.5)
```

## See also

- [`nimblecas.jit`](jit.md) — compiles one expression to a stack program for batch evaluation.
- [`nimblecas.evalnum`](evalnum.md) — walks one `Expr` tree to a `double`.
- [`nimblecas.symbolic`](symbolic.md) — the `Expr` trees this module compiles.
- [`nimblecas.simulation`](simulation.md) — compiles its equations with this module.
- [Documentation hub](../Index.md)
