# nimblecas.operator_method

Linear ODEs with constant rational coefficients, `P(D) y = f`, by the inverse operator, and
Cauchy-Euler equations. The particular solution is found with the exponential shift and the series
of `1/T(D)`, resonance included, and substituted back exactly before it is returned.

## Right-hand sides

A finite sum of `e^(ax) (C(x) cos bx + S(x) sin bx)` with rational `a`, `b` and polynomials over
Q: sums, products and non-negative powers of the variable, `exp`, `sin`, `cos`, `sinh`, `cosh` of
`k x`. Phases, symbolic parameters and floating-point constants are `not_implemented`. For
Cauchy-Euler equations (on `x > 0`) the class is sums of products of `x^a`, `log(x)` and `cos` or
`sin` of `b log(x)`.

## Limits

- Degree of `P` at most 32; 64 terms and polynomial degree 64 in `f`.
- The complementary solution needs factors of degree 1 or 2
  (see [`spectral_factors`](rsolve.md)).
- `particular_solution` refuses large numbers: `(digits of all coefficients of P, of a and of b) *
  (order + polynomial degree)` above 200, or a coefficient of `f` above 60 digits. `annihilator` refuses a degree above 128 or large `a`, `b`.
- No initial or boundary value problems.

## API

| Name | Purpose |
| :--- | :--- |
| `to_exp_polynomial`, `exp_polynomial_expr` | Between `Expr` and `ExpPolynomial`. |
| `apply_operator` | `P(D) y`. |
| `annihilator` | The operator of least degree that sends `f` to zero. |
| `particular_solution` | A solution of `P(D) y = f`. |
| `complementary_basis` | A basis of the solutions of `P(D) y = 0`. |
| `solve_linear_ode` | Both, as expressions. |
| `solve_cauchy_euler` | `sum c_k x^k y^(k) = f`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `P = 0`, or a zero leading coefficient of a Cauchy-Euler equation. |
| `not_implemented` | `f` outside the class, a factor of degree 3 or more, or a limit above. |
| `overflow` | A constant of an `Expr` does not fit int64. |

## Example

`y'' + y = x^2` has the particular solution `x^2 - 2` (from `tests/operator_method_tests.cpp`):

```cpp
const auto p = BigRationalPoly::from_coeffs(
    {BigRational::from_int(1), BigRational::from_int(0), BigRational::from_int(1)});
const auto s = solve_linear_ode(p, Expr::symbol("x").pow(Expr::integer(2)));
// s->particular is x^2 - 2; s->basis is cos x, sin x.
```

## See also

- [`nimblecas.rsolve`](rsolve.md)
- [Documentation hub](../Index.md)
