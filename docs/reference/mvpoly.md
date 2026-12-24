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
| `kMaxMvGcdDegree` | `128` | `mvgcd`: when the heuristic gcd (numbers of at most 20000 bits) and the modular one of Zippel fail, a total degree above this in either input is `not_implemented`. It is counted after a monomial is taken out of each input and x^s replaced by x where only powers of x^s are left in both, so that gcd(x^300 - 1, x^200 - 1) has degree 3. |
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

## Terms and accessors

| Name | Meaning |
| :--- | :--- |
| `MvTerm` | One term: `mon` (a `Monomial`) and `coeff` (a `BigRational`). |
| `MvPoly::from_terms(terms)` | The polynomial with the given terms, normalised: equal monomials are combined and zero terms removed. |
| `MvPoly::is_zero()`, `MvPoly::is_constant()`, `MvPoly::is_one()` | Whether it is 0, has no variables, or is the constant 1. |
| `MvPoly::constant_value()` | The coefficient of the constant monomial, or 0 if there is none. |
| `MvPoly::variables()` | The names of the variables that occur. |
| `MvPoly::total_degree()`, `MvPoly::degree_in(var)` | The largest total degree of a term; the largest exponent of `var`. |
| `MvPoly::leading_coeff()`, `MvPoly::leading_monomial()` | The coefficient and monomial of the first term in grevlex order. Zero and the constant monomial for the zero polynomial. |
| `MvPoly::scalar_mul(s)` | The polynomial multiplied by the rational `s`. |
| `Monomial::is_one()` | Whether the monomial is the constant 1. |
| `Monomial::total_degree()`, `Monomial::degree_in(var)` | The sum of the exponents; the exponent of `var`. |
| `Monomial::divisible_by(other)` | Whether every exponent of `other` is at most the matching exponent here. |
| `Monomial::without_var(var)` | The monomial with the variable `var` removed. |
| `Monomial::grevlex_greater(a, b)` | Graded reverse lexicographic order, descending: larger total degree first; ties are broken by the smallest exponent in the last variable where they differ. |

## See also

- [Documentation hub](../Index.md)
