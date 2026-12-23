# nimblecas.implicit

**Author:** Olumuyiwa Oluwasanmi

Source: `src/implicit/implicit.cppm` with `implicit.cpp`

Functions defined by an equation: the derivatives of y(x) from F(x, y) = 0, the power series of
y(x) through a point, the same for two equations in two unknowns, and Lagrange inversion. Namespace
`nimblecas`. Series coefficients are exact. Each solution is substituted back before it is returned.

```cpp
import nimblecas.implicit;
```

## Limits

- Series functions need F to be a polynomial in x and y with exact coefficients, of total degree at most 64. Anything else is `not_implemented`.
- `implicit_series`: order 1 to 128.
- Series limit: (digits of the common denominator of the data + digits of the longest numerator) * order^2 must be at most 12000. For a system (`implicit_series_system`) the limit is 2000.
- `implicit_derivative`: derivative order 1 to 8, and an expression of at most 1500 nodes. It accepts any function that [`diff`](diff.md) differentiates. Its result holds where F_y is not zero.
- `lagrange_inversion`: the result has order at most 128.
- Singular points (F_y = 0, or a singular Jacobian) are refused. Puiseux expansions are not implemented.

## Types

| Name | Meaning |
| :--- | :--- |
| `SeriesPair` | Two series, `u` and `v`, for a system. |
| `ImplicitSystem` | Two expressions `f` and `g` in the unknowns, the names of the independent variable `x` (default "x") and of the unknowns `u` and `v`. |
| `ImplicitPoint` | A point with exact `x`, `u` and `v`. |
| `BigPowerSeries` | A power series with exact rational coefficients, from [`bigpowerseries`](bigpowerseries.md). |

## API

| Function | Parameters and result |
| :--- | :--- |
| `implicit_derivative(f, x, y, order)` | The derivative of order `order` of y with respect to x, for F(x, y) = 0, as an expression in x and y that holds where F_y is not zero. |
| `implicit_series(f, x, y, x0, y0, order)` | The series of y in powers of x - x0 through the point (x0, y0): the coefficient k is that of (x - x0)^k, for k below `order`. Before it is returned, F(x(t), y(t)) = 0 modulo t^order is checked. |
| `implicit_series_system(system, at, order)` | The series u(x) and v(x) of f = g = 0 through the point `at`. The errors are those of `implicit_series`, with the Jacobian determinant of (f, g) by (u, v) in place of F_y. |
| `lagrange_inversion(phi, h)` | With w(x) the series that solves w = x phi(w), for phi(0) not 0, the series H(w(x)). Its order is the smaller of the order of `h` and the order of `phi` plus 1. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The point is not on the curve; the point is singular; order 0; equal variable names; phi(0) = 0 in `lagrange_inversion`; f(0) not 0 or f'(0) = 0 in the Lagrange form. |
| `not_implemented` | F is not a polynomial with exact coefficients for the series functions; order above the limit; the expression above 1500 nodes; a result order above 128. |
| `overflow` | A constant of an `Expr` does not fit in 64 bits. |

## Example

The Catalan numbers, from the test in `tests/implicit_tests.cpp`. The equation y = 1 + x y^2
through (0, 1) gives the series 1, 1, 2, 5, 14, 42, 132, 429.

```cpp
const auto x = Expr::symbol("x");
const auto y = Expr::symbol("y");
const auto f = Expr::sum({y, Expr::integer(-1), Expr::integer(-1).mul(x.mul(y.pow(Expr::integer(2))))});
const auto s = implicit_series(f, "x", "y", BigRational::from_int(0), BigRational::from_int(1), 8);
```

## See also

- [`bigpowerseries`](bigpowerseries.md): the series type.
- [`diff`](diff.md): the derivatives that `implicit_derivative` uses.
- [`rsolve`](rsolve.md): recurrences, which solve many of the same counting problems.
- [Documentation hub](../Index.md)
