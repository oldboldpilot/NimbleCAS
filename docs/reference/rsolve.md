# nimblecas.rsolve

Recurrences and summation beyond the rational-root homogeneous case of
[`nimblecas.recurrence`](recurrence.md): exact terms, closed forms with quadratic irrational and
complex roots, inhomogeneous right-hand sides, first-order and matrix recurrences, the master
theorem and Gosper's algorithm. All arithmetic is exact.

A closed form is returned only after it has been compared with direct iteration on enough terms to
determine the sequence. Gosper's telescoping identity is checked as a polynomial identity.

## Limits

- Order plus the size of the forcing (degree + 1 for each term) is at most 24.
- A closed form needs every characteristic root in a factor of degree 1 or 2. Anything else is
  `not_implemented`; `linear_nth_term` still gives the terms.
- Factorization: degree at most 24, coefficients (denominators cleared) at most 10^12, at most
  2*10^6 candidate factors.
- Results of more than about 100000 bits (integers) or 20000 bits (fractions) are
  `not_implemented`.
- A closed form holds from `valid_from`, which is positive only when 0 is a characteristic root.
- `gosper` refuses a shift between factors above 100, root bounds adding to more than 10^5 and
  degrees above 100.
- Zeilberger's algorithm is not implemented.

## API

| Name | Purpose |
| :--- | :--- |
| `LinearRecurrence`, `ForcingTerm` | `a_n = sum c_i a_(n-i) + sum p(n) r^n` with its initial terms. |
| `linear_iterate` | The first terms by iteration. |
| `linear_nth_term` | `a_n` by polynomial powering. |
| `solve_linear_recurrence` | A `ClosedForm`, with `value(n)` and `to_expr(name)`. |
| `spectral_factors` | The rational and quadratic roots of a polynomial. |
| `solve_first_order` | `a_(n+1) = p(n) a_n + q(n)`, as a sum of products and by `term(n)`. |
| `linear_system_term` | `a_n` of `a_(n+1) = A a_n + b`. |
| `master_theorem` | The order of `T(n) = a T(n/b) + Theta(n^c log^k n)`. |
| `gosper` | A hypergeometric antidifference, or a proof that there is none. |
| `rational_expr` | A `BigRational` as an `Expr` constant. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Order 0, sizes that do not match, a negative index, a pole of `p` or `q` at an index, `a < 1`, `b <= 1`, `c < 0`, a zero term ratio. |
| `not_implemented` | A factor of degree 3 or more, the limits above, `k < 0` in the balanced case of the master theorem. |
| `overflow` | A constant of an `Expr` does not fit int64. |

## Example

Fibonacci numbers (from `tests/rsolve_tests.cpp`):

```cpp
LinearRecurrence r{{BigRational::from_int(1), BigRational::from_int(1)},
                   {BigRational::from_int(0), BigRational::from_int(1)},
                   {}};
const auto f100 = linear_nth_term(r, 100);        // 354224848179261915075
const auto closed = solve_linear_recurrence(r);   // one term: alpha = 1/2 + sqrt(5)/2, c = sqrt(5)/5
const auto binet = closed->to_expr("n");
```

## See also

- [`nimblecas.recurrence`](recurrence.md)
- [`nimblecas.operator_method`](operator_method.md)
- [Documentation hub](../Index.md)
