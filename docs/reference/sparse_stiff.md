# `nimblecas.sparse_stiff` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/sparse_stiff/sparse_stiff.cppm`, `src/sparse_stiff/sparse_stiff.cpp`

Stiff systems of ordinary differential equations whose Jacobian has few nonzero elements. The
solver takes an initial value problem and returns the states at the times asked for.

```cpp
import nimblecas.sparse_stiff;
```

Depends on [`core`](core.md), [`odesolve`](odesolve.md), [`sparse_newton`](sparse_newton.md) and
[`stationary`](stationary.md) in the interface. Inside, it uses [`sparse_solvers`](sparse_solvers.md).

For small or dense systems, and for events, continuous output or mass matrices, use
[`odesolve`](odesolve.md) (radau5, bdf, rodas4).

## Method

The method is a singly diagonally implicit Runge-Kutta method of order 4. It has an embedded method
of order 3 (Kennedy and Carpenter, ARK4(3)6L[2]SA). It is L-stable. A step ends at each of the times
asked for, so many times cost many steps. Each step solves sparse systems with one matrix. The
matrix is kept as long as it serves.

## Types and layout

| Name | Meaning |
|---|---|
| `OdeRhs` | From `odesolve`: `f(t, y, dydt)`, returning `Result<void>`. |
| `SparsityPattern` | From `sparse_newton`. For each row, the columns that can be nonzero, ascending. |
| `SparseRows` | From `stationary`. For each row, a list of `{column, value}` entries. |
| `OdeStatistics` | From `odesolve`: `steps`, `rejected`, `evaluations`, `jacobians`, `factorizations`, `method_switches`. |

## Functions

| Function | Use it for |
|---|---|
| `solve_sparse_stiff` | The states of y' = f(t, y) at the times asked for, from `(times.front(), y0)`. |

The times may ascend or descend. The last of them is where the solve ends.

## Options and results

`SparseStiffOptions`

| Field | Default | Meaning |
|---|---|---|
| `relative` | `1e-6` | The local error of component i is held near `absolute + relative * \|y_i\|`, in the mean. |
| `absolute` | `1e-9` | Must be positive. |
| `initial_step` | `0.0` | `0` means the step is chosen. |
| `max_step` | `0.0` | `0` means no limit. |
| `max_steps` | `100000` | The number of attempted steps allowed. |
| `jacobian` | empty | `df/dy` at `(t, y)`, with the pattern given or less. When empty, differences are used. |
| `mass` | empty | M for M y' = f(t, y), square and constant. The columns of a row ascend. No rows stand for the unit matrix. If singular, some equations have no derivative (a differential-algebraic system). They must determine the rest of y once the other part is given (index 1), and y0 must satisfy them: domain_error when it is further from that than the tolerances. |

`SparseStiffSolution`

| Field | Meaning |
|---|---|
| `states` | The state at each time asked for. |
| `statistics` | The `OdeStatistics` of the solve. |

## Errors

| Error | When |
|---|---|
| `domain_error` | Times not in order. Sizes that do not match. Values that are not finite. An `f` with no value at the start. A non-positive `absolute`. |
| `not_converged` | A step below rounding, or too many steps. |

## Limits

- There are no events.
- There is no output between the times asked for.
- The tolerance holds for the local error. The error at the end can be larger.
- `statistics.method_switches` is always 0.
- The direct factorization fills in for problems in three dimensions.
- With a singular mass matrix, the system is differential-algebraic of index 1. The algebraic equations must determine the remaining components once the others are given, and y0 must satisfy them. A row of the mass matrix without entries is an equation without a derivative.
- For small or dense systems, and for events, continuous output, use [`odesolve`](odesolve.md).

## Example

This solves Robertson's reaction at the times 0, 0.4, 40, 4000 and 40000. The state at t = 40 is
printed.

```cpp
import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.sparse_newton;
import nimblecas.sparse_stiff;

using namespace nimblecas;

namespace {

// Robertson's reaction. With y0, y1, y2 the components:
// y0' = -0.04 y0 + 1e4 y1 y2, y2' = 3e7 y1^2, and y1' = -y0' - y2'.
auto robertson(double, std::span<const double> y, std::span<double> d) -> Result<void> {
    d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
    d[2] = 3e7 * y[1] * y[1];
    d[1] = -d[0] - d[2];
    return {};
}

}  // namespace

auto main() -> int {
    const std::vector<double> times{0.0, 0.4, 40.0, 4000.0, 40000.0};
    const std::vector<double> y0{1.0, 0.0, 0.0};
    const auto pattern = banded_pattern(3, 2, 2);
    if (!pattern) {
        return 1;
    }
    const SparseStiffOptions options{.relative = 1e-7, .absolute = 1e-12};
    const auto s = solve_sparse_stiff(robertson, times, y0, *pattern, options);
    if (!s) {
        return 1;
    }
    const auto& at_40 = s->states[2];
    std::println("{} {} {}", at_40[0], at_40[1], at_40[2]);
    std::println("steps {}, factorizations {}", s->statistics.steps, s->statistics.factorizations);
    return 0;
}
```

At t = 40 the states are 0.7158270687, 9.18553e-06 and 0.2841637457. The test accepts a relative
error of 1e-5 in each component.

## Tests

`tests/sparse_stiff_tests.cpp` checks Robertson's reaction. The reference values come from SciPy
Radau, with a tolerance of 1e-12. It checks the heat equation in differences with 2000 unknowns. Its
sine modes decay at the rates of the closed form. It checks solves backwards, with `t` in `f`, and a
very stiff problem with its Jacobian given. It also checks the refusals listed above.

`tests/fuzz/sparse_stiff_fuzz.cpp` draws chains with known solutions. The rates go up to about a
million, and the solves run forwards and backwards. It also checks logistic growth.
