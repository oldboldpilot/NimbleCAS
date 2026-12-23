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

## Limits

| Constant | Value | Applies to |
| :--- | :--- | :--- |
| `kMaxMvExponent` | `100'000` | `MvPoly::evaluate`: an exponent above this is `not_implemented`. A variable missing from the environment is `domain_error`. |
| `kMaxMvGcdDegree` | `128` | `mvgcd`: a total degree above this in either input is `not_implemented`. |
| `kMaxMvDivisionWork` | `4'000'000` | `exact_divide`: more than this many terms touched is `not_implemented`. `divides` returns `false` in that case. |
| `kMaxMvGcdWork` | `4'000'000` | `mvgcd`: more than this many term products is `not_implemented`. |

Degrees are saturated at the largest `std::size_t` instead of wrapping, so a
degree that large is refused by any function with a limit.

## API

| Symbol | Role |
| :--- | :--- |
| `Monomial` | Sorted `(var, exp)` monomial with `grevlex` ordering, `multiply`, `divide_exact`. |
| `MvPoly` | Sparse multivariate polynomial (`zero`, `one`, `constant`, `variable`, `+`, `-`, `*`, `pow`, `monic`, `evaluate`, `partial_derivative`). |
| `exact_divide(a, b)` / `divides(a, b)` | Exact multivariate polynomial division over $\mathbb{Q}[x_1,\dots,x_n]$. |
| `mvgcd(a, b)` | Exact monic multivariate GCD via recursive Primitive PRS. |

## See also

- [Documentation hub](../Index.md)
