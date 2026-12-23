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
| `kMaxMvProductWork` | `100'000` | `checked_multiply` and `checked_pow`: the budget of term pairs multiplied, counted over the whole power for `checked_pow`. Past it, `not_implemented`. |
| `kMaxMvCoefficientBits` | `20'000` | `checked_multiply` and `checked_pow`: a factor with a coefficient numerator or denominator longer than this many bits (estimated from its decimal length) is `not_implemented`. |

Degrees are saturated at the largest `std::size_t` instead of wrapping, so a
degree that large is refused by any function with a limit.

## Checked products

`MvPoly::operator*` and `MvPoly::pow` have no budget and cannot report a refusal.
Where the sizes of the operands or the exponent come from outside the program,
use the checked forms:

- `checked_multiply(a, b)` returns `a * b`, or `MathError::not_implemented` when
  the pairs of terms multiplied exceed `kMaxMvProductWork`, or when a factor has a
  coefficient longer than `kMaxMvCoefficientBits`.
- `checked_pow(base, n)` returns `base^n` by repeated squaring. Its budget is
  `kMaxMvProductWork` for the whole power: every product in the squaring chain
  draws on the same count. The same `not_implemented` refusals apply, and the
  coefficient limit is checked on each product's factors.

`+` and `-` cost the sizes of their operands and are not budgeted.

## API

| Symbol | Role |
| :--- | :--- |
| `Monomial` | Sorted `(var, exp)` monomial with `grevlex` ordering, `multiply`, `divide_exact`. |
| `MvPoly` | Sparse multivariate polynomial (`zero`, `one`, `constant`, `variable`, `+`, `-`, `*`, `pow`, `monic`, `evaluate`, `partial_derivative`). |
| `exact_divide(a, b)` / `divides(a, b)` | Exact multivariate polynomial division over $\mathbb{Q}[x_1,\dots,x_n]$. |
| `mvgcd(a, b)` | Exact monic multivariate GCD via recursive Primitive PRS. |
| `checked_multiply(a, b)` / `checked_pow(base, n)` | `*` and `pow` under the `kMaxMvProductWork` and `kMaxMvCoefficientBits` budgets; return `Result<MvPoly>`. |

## See also

- [Documentation hub](../Index.md)
