# `nimblecas.backward_sde` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/backward_sde/backward_sde.cppm`, `src/backward_sde/closed_forms.cpp`, `src/backward_sde/schemes.cpp`

Backward stochastic differential equations in one dimension: closed forms, the link with semilinear parabolic
equations, a scheme on a grid and least-squares Monte Carlo.

    dX = drift dt + noise dW,  X_0 = x0,      - dY = driver(t, X, Y, Z) dt - Z dW,  Y_T = terminal(X_T).

The unknowns are Y and Z. When u solves u_t + drift u_x + noise^2 u_xx / 2 + driver(t, x, u, noise u_x) = 0 with
u(T, x) = terminal(x), then Y = u(t, X) and Z = noise u_x(t, X). Existence, uniqueness and integrability are the
caller's. They hold for Lipschitz drivers, and for quadratic ones with a bounded terminal value.

## The model

`BackwardNames` gives the names of the time, of X, of Y and of Z in the expressions: `t`, `x`, `y` and `z` by default.

`BackwardEquation` holds `drift` and `noise` in the time and the state, `driver` in all four, and the names.

`LinearBackward` holds the drift and noise, the constants `a` and `b`, the `source`, the `terminal` value, the
`horizon` T, and the names. Its driver is a y + b z + source(x). Here a and b are free of the names.

`BackwardProblem` holds the functions `drift`, `noise`, `driver` and `terminal` as C++ functions, and the `start` and
`horizon`. `BackwardValue` holds `value` and `control` (Y_0 and Z_0), with their errors.

`BackwardGrid` holds the `steps` (16), `points` (201) and `width` (8) of the grid. `BackwardRegression` holds `paths`
(2048), `batches` (16), `steps` (20) and `degree` (3). `BackwardSample` holds the value, the control and their
standard errors.

## Functions

### Symbolic

| Function | Result |
|---|---|
| `semilinear_residual` | the left side of the equation for u; 0 for a solution |
| `backward_control` | Z = noise u_x |
| `solve_linear_backward` | u(t, x) for a linear driver, as a mean with an exponential weight |
| `solve_quadratic_backward` | the solution for driver = gamma z^2 / 2; for gamma < 0 it is minus the entropic risk measure |

### Numerical

| Function | Result |
|---|---|
| `solve_backward_grid` | Y_0 and Z_0 by the explicit Euler scheme on a grid, with error estimates |
| `solve_backward_regression` | Y_0 and Z_0 by least-squares Monte Carlo, with standard errors |

`solve_backward_grid` uses the conditional means by the rule of Gauss and Hermite with 8 points, and cubic
interpolation on a grid of x around the start. Runs with a half and a quarter of the step, twice the points and a wider grid give the
extrapolated value and the error estimates. Outside the grid the solution is continued by a line.

`solve_backward_regression` follows Gobet, Lemor and Warin: Euler paths, and conditional means by regression on
polynomials in X.

## Limits

- The standard errors of `solve_backward_regression` measure the noise of the simulation only. The bias of the time
  step, of order 1 / steps, and the bias of the regression are not in them.
- `BackwardGrid` takes `steps` from 1 to 10000, `points` from 5 to 100000, and `width` from 1 to 100.
- `BackwardRegression` takes `paths` from 50 to 10^6, `batches` from 2 to 1000, `steps` from 1 to 1000, and `degree`
  from 0 to 10.
- `solve_backward_grid` returns `not_implemented` for steps * points above 10^7.
- `solve_backward_regression` returns `not_implemented` for paths * steps * batches above 10^8.
- `solve_linear_backward` takes a rate of growth in the time that is not proved to be 0 as different from 0.
- `solve_quadratic_backward` needs `a`, `b` and `source` to be 0.
- The errors of `solve_backward_grid` are estimates from the runs that were combined. They are not bounds.

## Errors

| Error | When |
|---|---|
| `domain_error` | names that are empty or equal |
| `domain_error` | a source or terminal value of another form |
| `domain_error` | a constant that depends on the time or the state |
| `domain_error` | a horizon that is not positive; an option out of range; an empty function |
| `domain_error` | `solve_quadratic_backward` with `a`, `b` or `source` not 0 |
| `undefined_value` | `gamma` = 0 in `solve_quadratic_backward` |
| `undefined_value` | a function or the solution that is not finite in the numerical solvers |
| `not_implemented` | see Limits |

## Example

From the `linear` test in `tests/backward_sde_tests.cpp`: a square of a Brownian motion, with interest at the rate a.

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

// E W_T^2 = x^2 + T - t, discounted at rate a: the value is exp(a(T - t)) times that. No running payment (source 0).
const LinearBackward square{.drift = e("0"), .noise = e("1"), .a = e("a"), .b = e("0"), .source = e("0"), .terminal = e("x^2"), .horizon = e("T")};
expect_values(t, solve_linear_backward(square), "exp(a*(T - t))*(x^2 + T - t)", "a square");
```

The solution comes out as exp(a (T - t)) (x^2 + T - t).
