# `nimblecas.mvpoly` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mvpoly/mvpoly.cppm` · Tests: `tests/mvpoly_tests.cpp`

Exact sparse multivariate polynomials over $\mathbb{Q}[x_1, \dots, x_n]$ in graded
reverse lexicographic (`grevlex`) order, with exact division and recursive Primitive
PRS multivariate GCD (`mvgcd`).

```cpp
import nimblecas.mvpoly;
```

Depends on [`core`](core.md), [`bigint`](bigint.md), and [`bigrational`](bigrational.md).

## Honesty boundary

All ring operations, exact division, and `mvgcd` are **exact** over $\mathbb{Q}[x_1,\dots,x_n]$
using arbitrary-precision `BigRational` coefficients. `exact_divide` returns
`MathError::division_by_zero` on zero divisor and `MathError::domain_error` when the
divisor does not divide evenly. `mvgcd` verifies exact divisibility of both inputs before
returning.

## API

| Symbol | Role |
| :--- | :--- |
| `Monomial` | Sorted `(var, exp)` monomial with `grevlex` ordering, `multiply`, `divide_exact`. |
| `MvPoly` | Sparse multivariate polynomial (`zero`, `one`, `constant`, `variable`, `+`, `-`, `*`, `pow`, `monic`, `evaluate`, `partial_derivative`). |
| `exact_divide(a, b)` / `divides(a, b)` | Exact multivariate polynomial division over $\mathbb{Q}[x_1,\dots,x_n]$. |
| `mvgcd(a, b)` | Exact monic multivariate GCD via recursive Primitive PRS. |

## See also

- [Documentation hub](../Index.md)
