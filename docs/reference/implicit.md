# nimblecas.implicit

Functions defined by an equation: derivatives of `y(x)` from `F(x, y) = 0`, the power series of
`y(x)` through a rational point, the same for two equations in two unknowns, and Lagrange
inversion. Series coefficients are exact; each solution is substituted back before it is returned.

## Limits

- Series functions need polynomials with exact coefficients (total degree at most 64).
- Series order at most 128, and `(digits of the common denominator of the data + digits of the
  longest numerator) * order^2` at most 12000 (4000 for a system).
- Derivative order 1 to 8, and an expression of at most 1500 nodes. `implicit_derivative` accepts
  any function `nimblecas.diff` differentiates; its result holds where `F_y != 0`.
- Singular points (`F_y = 0`, or a singular Jacobian) are refused; Puiseux expansions are not
  implemented.

## API

| Name | Purpose |
| :--- | :--- |
| `implicit_derivative` | `d^n y / dx^n` as an expression in `x` and `y`. |
| `implicit_series` | The series of `y` in powers of `x - x0`. |
| `implicit_series_system` | The series of `u` and `v` from `f = g = 0`. |
| `lagrange_inversion` | `H(w(x))` where `w = x phi(w)`. |
| `series_reversion` | The compositional inverse of a series. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The point is not on the curve, the point is singular, order 0, equal variable names, `phi(0) = 0`, `f(0) != 0` or `f'(0) = 0`. |
| `not_implemented` | Not a polynomial (series functions), or a limit above. |
| `overflow` | A constant of an `Expr` does not fit int64. |

## Example

The Catalan numbers from `y = 1 + x y^2` (from `tests/implicit_tests.cpp`):

```cpp
const auto f = Expr::sum({y, Expr::integer(-1), Expr::integer(-1).mul(x.mul(y.pow(Expr::integer(2))))});
const auto s = implicit_series(f, "x", "y", BigRational::from_int(0), BigRational::from_int(1), 8);
// 1, 1, 2, 5, 14, 42, 132, 429
```

## See also

- [`nimblecas.bigpowerseries`](bigpowerseries.md)
- [Documentation hub](../Index.md)
