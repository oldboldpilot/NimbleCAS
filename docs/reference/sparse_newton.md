# `nimblecas.sparse_newton` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/sparse_newton/sparse_newton.cppm`, `src/sparse_newton/sparse_newton.cpp`

Newton's method for systems of equations whose Jacobian has few nonzero elements. The Jacobian is
found by differences in groups of columns, or it is given. A pattern lists the nonzero elements.

```cpp
import nimblecas.sparse_newton;
```

Depends on [`core`](core.md) and [`stationary`](stationary.md) in the interface. Stationary gives
`SparseRows`. Inside, it uses [`sparse_solvers`](sparse_solvers.md).

For small or dense systems, use [`nlsolve`](nlsolve.md).

## Types and layout

| Name | Meaning |
|---|---|
| `SparseField` | `fx = f(x)`, from n numbers to n numbers or, for a Jacobian alone, to m. |
| `SparsityPattern` | `std::vector<std::vector<std::size_t>>`. For each row, the columns that can be nonzero, ascending. |
| `SparseRows` | From `stationary`. For each row, a list of `{column, value}` entries. |

## Functions

| Function | Use it for |
|---|---|
| `banded_pattern` | A pattern with `\|i - j\|` at most `below` under the diagonal and at most `above` over it. |
| `find_pattern` | The pattern of f at a point, found from n evaluations. |
| `SparseJacobian::make` | Grouping the columns for a pattern. |
| `SparseJacobian::groups` | The number of evaluations for one Jacobian. |
| `SparseJacobian::evaluate` | The Jacobian at x by forward differences, from `fx = f(x)`. |
| `solve_sparse_newton` | A zero of f, from a start, with a pattern. |

`find_pattern` replaces element j of x by NaN and sees what becomes NaN. So a dependence whose
derivative is 0 at x is found too. A dependence through a comparison or a branch not taken at x is
not. The function f must not refuse NaN input.

## Options and results

`SparseNewtonOptions`

| Field | Default | Meaning |
|---|---|---|
| `tolerance` | `1e-10` | Stop when the last step is at most `tolerance * max(\|x\|, typical)`, in the maximum norm. |
| `typical` | `1.0` | The size of an element of x that matters. |
| `max_iterations` | `50` | The number of Newton steps allowed. |
| `jacobian` | empty | The Jacobian at x. When empty, differences are used. |

`SparseNewtonResult`

| Field | Meaning |
|---|---|
| `x` | The zero found. |
| `error` | An estimate: the length of one more step. |
| `residual` | The largest `\|f_i(x)\|`. |
| `iterations` | The number of Newton steps taken. |
| `evaluations` | The number of evaluations of f, those of the differences included. |

## Cost

- `SparseJacobian::make` finds columns with no common row, from one evaluation together. This is
  the method of Curtis, Powell and Reid. A band of width w costs w + 1 evaluations, whatever n is.
- `evaluate` by differences costs one evaluation of f for each group.

## Errors

| Error | When |
|---|---|
| `domain_error` | Sizes that do not match. Columns out of range or not ascending. Values that are not finite. A tolerance of 0. |
| `not_converged` | Too many iterations. The iteration ends where `\|f\|` has a minimum that is not 0. |
| `division_by_zero` | A singular Jacobian. |

## Limits

- The zero found depends on the start.
- A pattern that misses an element slows the iteration or makes it fail.
- `find_pattern` costs one evaluation for each unknown.
- For small or dense systems, use [`nlsolve`](nlsolve.md).

## Example

This solves Broyden's tridiagonal function with 5 unknowns, from the start at -1. The pattern is a
band of width 1 on each side.

```cpp
import std;
import nimblecas.core;
import nimblecas.sparse_newton;

using namespace nimblecas;

namespace {

// Broyden's tridiagonal function: (3 - 2 x_i) x_i - x_(i-1) - 2 x_(i+1) + 1.
auto broyden(std::span<const double> x, std::span<double> f) -> Result<void> {
    for (std::size_t i = 0; i < x.size(); ++i) {
        f[i] = (3.0 - 2.0 * x[i]) * x[i] + 1.0;
    }
    for (std::size_t i = 1; i < x.size(); ++i) {
        f[i] -= x[i - 1];
        f[i - 1] -= 2.0 * x[i];
    }
    return {};
}

}  // namespace

auto main() -> int {
    const auto pattern = banded_pattern(5, 1, 1);
    if (!pattern) {
        return 1;
    }
    const auto s = solve_sparse_newton(broyden, std::vector<double>(5, -1.0), *pattern, {});
    if (!s) {
        return 1;
    }
    for (std::size_t i = 0; i < s->x.size(); ++i) {
        std::println("x[{}] = {}", i, s->x[i]);
    }
    std::println("error {}, residual {}, iterations {}", s->error, s->residual, s->iterations);
    return 0;
}
```

The zero found is -0.5648283986150788, -0.666273717804693, -0.6609170444367877,
-0.595050047379894 and -0.416201107738261. The test checks each element to 1e-13.

## Tests

`tests/sparse_newton_tests.cpp` checks the banded and found patterns, and the Jacobian against
derivatives in closed form. It solves Broyden's function with 5 unknowns, and with 20000 unknowns.
It also checks a damped case and the refusals listed above. The zero with 5 unknowns comes from SciPy
`fsolve`.

`tests/fuzz/sparse_newton_fuzz.cpp` draws patterns. It checks the Jacobian and the zero against a
known Jacobian and a known zero.
