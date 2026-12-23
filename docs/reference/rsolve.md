# nimblecas.rsolve

**Author:** Olumuyiwa Oluwasanmi

Source: `src/rsolve/rsolve.cppm` with `rsolve.cpp`

Recurrences and summation beyond the rational-root homogeneous case of
[`recurrence`](recurrence.md): exact terms, closed forms with quadratic irrational and complex roots,
inhomogeneous right-hand sides, first-order and matrix recurrences, the master theorem, and Gosper's
algorithm. Namespace `nimblecas`. All arithmetic is exact.

```cpp
import nimblecas.rsolve;
```

A closed form is returned only after it has been compared with direct iteration on enough terms to
determine the sequence. Gosper's telescoping identity is checked as a polynomial identity.

## Limits

- A linear recurrence: the order plus the size of the forcing (degree + 1 for each term) is at most 24.
- A closed form needs every characteristic root in a factor of degree 1 or 2. Any other is `not_implemented`. `linear_nth_term` still gives the terms.
- `spectral_factors`: degree at most 24; coefficients, with denominators cleared, at most 10^12; at most 2 * 10^6 candidate factors.
- `linear_iterate`: at most 100001 terms, and at most about 10^7 bits in all.
- `ClosedForm::value`, `linear_nth_term` and `linear_system_term`: index n up to 100000 (`linear_system_term`: up to 10000). An integer of more than about 100000 bits, or a fraction of more than about 20000 bits, is `not_implemented`.
- `solve_first_order`: `FirstOrderSolution::term` gives the exact terms for start <= n <= start + 10000.
- `linear_system_term`: the matrix is square, of size 1 to 16.
- `master_theorem`: c has denominator at most 64 and numerator at most 1024.
- `gosper`: a shift between factors above 100, root bounds adding to more than 10^5, or a polynomial degree above 100, is `not_implemented`.
- A closed form holds from `valid_from`, which is positive only when 0 is a characteristic root.
- Zeilberger's algorithm is not implemented.

## Types

| Name | Meaning |
| :--- | :--- |
| `ForcingTerm` | `polynomial` p(n) and `base` r: the right-hand side p(n) r^n. |
| `LinearRecurrence` | `coefficients` (c_1 ... c_k, so that a_n = sum c_i a_(n-i) + forcing), `initial` (a_0 ... a_(k-1)) and `forcing` (a list of `ForcingTerm`). |
| `ClosedTerm` | One part of a closed form: `power`, `radicand`, `u`, `v`, `s` and `t`. If the radicand is 0 the term is n^power s u^n. Otherwise, with alpha = u + v sqrt(radicand), it is n^power ((s + t sqrt(radicand)) alpha^n + its conjugate). A negative radicand is a complex pair. |
| `ClosedForm` | `valid_from` and the `terms`. The formula equals a_n for every n >= `valid_from`. |
| `SpectralFactor` | An irreducible factor over the rationals of degree 1 or 2: `radicand` (0 for a rational root), `u`, `v` and `multiplicity`. |
| `FirstOrderRecurrence` | a_(n+1) = p(n) a_n + q(n) for n >= `start`, with a_start = `initial`, where p = p_num / p_den and q = q_num / q_den. |
| `FirstOrderSolution` | The `recurrence`, the `closed` form as an expression in n, and `term(n)`. |
| `MasterCase` | `leaves`, `balanced` or `root`: the case of the master theorem. |
| `MasterBound` | `which` (the case) and `theta` (the bound as an expression in n). |
| `GosperResult` | `summable` (false is a proof that no hypergeometric antidifference exists), and when summable, `y_num` and `y_den` (the rational y(n), in lowest terms, with monic denominator), so that T(n) = y(n) t(n). |

## API

### Linear recurrences

| Function | Parameters and result |
| :--- | :--- |
| `linear_iterate(recurrence, count)` | The first `count` terms, by direct iteration. |
| `linear_nth_term(recurrence, n)` | a_n, by polynomial powering modulo the characteristic polynomial. |
| `solve_linear_recurrence(recurrence)` | The `ClosedForm`, when every characteristic root, and every forcing base, is rational, a quadratic irrational or a complex quadratic. Checked against iteration before it is returned. |
| `ClosedForm::value(n)` | The exact value of the formula at `n`. Domain error for n below `valid_from`. |
| `ClosedForm::to_expr(variable)` | The formula as an expression in the symbol `variable` (default "n"). A complex pair is written with cos, sin and acos. |
| `spectral_factors(p)` | The roots of the polynomial `p` as rational and quadratic factors, each with its multiplicity. |
| `rational_expr(value)` | A `BigRational` as an `Expr` constant. |

### First-order and matrix recurrences

| Function | Parameters and result |
| :--- | :--- |
| `solve_first_order(recurrence)` | The `FirstOrderSolution`: a closed sum of products, written with `Product` and `Sum` in n, and `term(n)`. An empty product is 1 and an empty sum is 0. Domain error when a denominator is zero, or vanishes at an integer n >= `start`. |
| `linear_system_term(a, b, initial, n)` | a_n of a_(n+1) = A a_n + b, with a_0 = `initial`, exact, by binary powering. |

### Master theorem and Gosper's algorithm

| Function | Parameters and result |
| :--- | :--- |
| `master_theorem(a, b, c, k)` | The `MasterBound` of T(n) = a T(n/b) + Theta(n^c (log n)^k), with a >= 1, b > 1, c >= 0. The three cases: if c < log_b a, Theta(n^(log_b a)); if c > log_b a, Theta(n^c (log n)^k); if c = log_b a, Theta(n^c (log n)^(k+1)) for k >= 0. For k < 0 in the last case, the gap of the theorem: `not_implemented`. |
| `gosper(num, den)` | The `GosperResult` for a term t(n) with t(n+1) / t(n) = num(n) / den(n): a hypergeometric antidifference if one exists, or a proof that none does. Domain error if `num` or `den` is zero. |

### Helpers

| Function | Parameters and result |
| :--- | :--- |
| `ForcingTerm`, `LinearRecurrence`, `ClosedTerm` | Data types, described above. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Order 0; sizes that do not match; a negative index; a zero denominator, or a pole of `p` or `q` at an index; `a < 1`, `b <= 1`, or `c < 0` in the master theorem; a zero term ratio; `value(n)` with n below `valid_from`. |
| `not_implemented` | A factor of degree 3 or more; the limits above; `k < 0` in the balanced case of the master theorem. |
| `overflow` | A constant of an `Expr` does not fit in 64 bits (`to_expr`, `rational_expr`). |

## Example

The Fibonacci numbers, from the test `fibonacci` in `tests/rsolve_tests.cpp`. The recurrence has
coefficients {1, 1}, initial terms {0, 1} and no forcing.

```cpp
const auto r = recurrence({1, 1}, {0, 1});     // a_n = a_(n-1) + a_(n-2), a_0 = 0, a_1 = 1
const auto f100 = linear_nth_term(r, 100);    // "354224848179261915075"
const auto closed = solve_linear_recurrence(r);
const auto binet = closed->to_expr("n");     // the closed form, with the square root of 5
```

## See also

- [`recurrence`](recurrence.md): rational-root homogeneous recurrences.
- [`operator_method`](operator_method.md): the same recurrences as operator identities.
- [Documentation hub](../Index.md)
