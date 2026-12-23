# `nimblecas.parametric_bvp` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/parametric_bvp/parametric_bvp.cppm`

Boundary value problems with unknown parameters, among them eigenvalues, and with conditions at inner
points. The solver works by collocation.

```cpp
import nimblecas.parametric_bvp;
```

Depends on [`core`](core.md) and [`odesolve`](odesolve.md) in the interface. `BvpOptions`, `BvpGuess`
and `ParametricRhs` come from `odesolve`.

## Method

Every interval between two neighbouring points is mapped to [0, 1]. All the intervals are solved as one
system, with the parameters as constant functions. So the size of the system is

    (size of y) * (number of intervals) + (number of parameters).

The problem is solved twice, with the tolerance and with a tolerance 16 times smaller. The second
solution is the one returned. The two are compared to estimate the errors.

## Useful for

- Eigenvalues.
- Unknown frequencies or rates.
- An unknown length of the interval. Map it to [0, 1] and make the length a parameter.
- Conditions at inner points.
- Right-hand sides that jump at known points.

## Types

| Name | Meaning |
|---|---|
| `MultipointResidual` | The conditions. Given `y` at the points and the parameters, it fills the residual. |
| `ParametricBvp` | The problem. It has the five fields below. |
| `ParametricBvpSolution` | The result. |

The states hold `y` at the points of the problem, a row for each. The residual has as many elements as `y` and
the parameters together. It is zero at a solution.

`ParametricBvp` has these fields:

| Field | Meaning |
|---|---|
| `rhs` | `y' = f(t, y, parameters)`, of type `ParametricRhs`. |
| `conditions` | A `MultipointResidual`. |
| `points` | At least two, ascending: the ends, and inner points for conditions or jumps of `f`. |
| `guess` | A `BvpGuess` for `y` at any `t` between the ends. Its size is the size of the system. |
| `parameters` | A guess for each parameter. It may be empty. |

`f` is not evaluated at the inner points, only beside them.

## Functions

| Function | Use it for |
|---|---|
| `solve_parametric_bvp` | Solving a `ParametricBvp` with `BvpOptions`. |
| `parameters` | Reading back the parameters. |
| `parameter_errors` | Reading back the estimated error of each parameter. |
| `error` | The largest change of an element of `y` at a mesh point between the two solutions. |
| `at` | The value of `y` at a point `t`. `y` is continuous at the inner points. |

## Limits

- The result depends on the guess. Other solutions may exist. An eigenvalue problem has one solution
  for each eigenvalue, and needs a condition that fixes the size of `y`.
- The errors are estimates, not bounds.
- `y` is continuous at the inner points. Jumps of `y` are not supported.
- For problems without parameters and inner points, use `solve_bvp_collocation` in
  [`odesolve`](odesolve.md) directly.

## Errors

| Error | When |
|---|---|
| `domain_error` | Points not ascending or repeated, numbers not finite, an empty system, or `at` outside. |
| `not_converged` | As for the collocation solver, or the two solutions differ too much (below). |

The solve is `not_converged` when the two tolerances give solutions that differ by more than
1000 * tolerance * (1 + largest |y| or |parameter|). An error returned by `rhs` or by `conditions`
makes the solve fail too.

## Example

This is the eigenvalue test. It finds a_2(5) of the Mathieu equation y'' + (a - 10 cos 2x) y = 0,
with y' = 0 at 0 and pi and y(0) = 1. The value printed is 7.449109739529178.

```cpp
import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.parametric_bvp;

using namespace nimblecas;

auto main() -> int {
    ParametricBvp mathieu{
        .rhs = [](double x, std::span<const double> y, std::span<const double> a,
                  std::span<double> d) -> Result<void> {
            d[0] = y[1];
            d[1] = (10.0 * std::cos(2.0 * x) - a[0]) * y[0];
            return {};
        },
        .conditions = [](std::span<const double> y, std::span<const double>,
                         std::span<double> r) -> Result<void> {
            r[0] = y[0] - 1.0;
            r[1] = y[1];
            r[2] = y[3];
            return {};
        },
        .points = {0.0, std::numbers::pi},
        .guess = [](double x) { return std::vector{std::cos(2.0 * x), -2.0 * std::sin(2.0 * x)}; },
        .parameters = {7.0},
    };
    const auto solution = solve_parametric_bvp(mathieu, {});
    if (!solution) {
        std::println("refused");
        return 1;
    }
    std::println("a_2(5) = {} +- {}", solution->parameters()[0], solution->parameter_errors()[0]);
    return 0;
}
```

## Tests

`tests/parametric_bvp_tests.cpp` compares with closed forms. The eigenvalues of the Mathieu equation
are compared with values computed from a matrix of its Fourier coefficients with mpmath, at 25 digits.
The test also checks the refusals listed above.

`tests/fuzz/parametric_bvp_fuzz.cpp` recovers drawn rates and frequencies. It also solves a string with
a load that jumps from piece to piece.
