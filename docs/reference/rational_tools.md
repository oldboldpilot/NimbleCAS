# `nimblecas.rational_tools` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/rational_tools/rational_tools.cppm`, `src/rational_tools/rational_tools.cpp`

Small exact computations with rational numbers, their polynomials and matrices that many modules need. Every result is exact, or the error is overflow. Depends on [`core`](core.md), [`ratpoly`](ratpoly.md), and [`matrix`](matrix.md).

```cpp
import nimblecas.rational_tools;
```

## API

| Name | Meaning |
| :--- | :--- |
| `evaluate_at(p, x)` | Evaluate the polynomial `p` at the rational point `x` |
| `rational_sum(values)` | The sum of a range of `Rational` |
| `rational_dot(a, b)` | The sum of the products of two ranges of `Rational`, as far as the shorter one goes |
| `sum_over_pairs(a, b, f)` | The sum of `f(x, y)`, a `Result<Rational>`, for the pairs of two ranges, as far as the shorter one goes |
| `squared_distance(a, b)` | The sum of the squares of the differences of two ranges, as far as the shorter one goes. With `std::views::repeat(c)` as the second it is the sum of the squares about `c` |
| `exact_power(base, unit, e)` | `base^e` by repeated squaring, for a type `T` with a member `multiply` that returns `Result<T>`; `unit` is `base^0` |
| `rational_power(base, e)` | `base^e` for a `Rational` and exponent `std::size_t` |
| `exact_square_root(r)` | The square root of `r` when it is rational, or none |
| `RationalPole` | The term `residue / (x - at)` of a partial fraction |
| `simple_poles(numerator, quadratic)` | The two terms of `numerator / quadratic`, the one with the larger pole first |
| `matrix_of(rows, cols, f)` | The matrix with entries `f(i, j)`, which is a `Rational` or `Result<Rational>` |
| `row_of(m, i)` | Row `i` of matrix `m`; empty when there is no such row |
| `column_of(m, j)` | Column `j` of matrix `m` |
| `solve_vector(a, b)` | Solution `x` with `a x = b` |

## Errors

| Error | When |
| :--- | :--- |
| `overflow` | An `int64` numerator or denominator overflows during exact arithmetic |
| `division_by_zero` | Division by zero (e.g., in `matrix_of` or `solve_vector`) |
| `domain_error` | `solve_vector` given a singular matrix or a right-hand side of another length, or `simple_poles` when the numerator degree is above 1 or the quadratic degree is not 2 |
| `not_implemented` | `simple_poles` when the poles are not rational or not different |

## Example

```cpp
import nimblecas.ratpoly.rational;
import nimblecas.ratpoly;
import nimblecas.matrix;

const auto r = [](std::int64_t v) { return Rational::from_int(v); };

// evaluate_at: p(x) = 1 - 3x + 2x^2 at x = 1 gives 0
const auto p = RationalPoly::from_coeffs({r(1), r(-3), r(2)});
evaluate_at(p, r(1));  // 0

// rational_sum: sum of {1, 2, 4} is 7
const std::vector<Rational> v{r(1), r(2), r(4)};
rational_sum(v);  // 7

// rational_dot: dot product is 1*1 + 2*2 + 4*4 = 21
rational_dot(v, v);  // 21

// rational_power: (1/3)^4
Rational::make(1, 3).and_then([](const Rational& x) { return rational_power(x, 4); });  // 1/81

// matrix_of: 2x3 matrix with entries 10*i + j
const auto made = matrix_of(2, 3, [&](std::size_t i, std::size_t j) { 
    return r(static_cast<std::int64_t>(10 * i + j)); 
});

// row_of and column_of: extract row 1 and column 2
made.and_then([&](const Matrix& m) {
    row_of(m, 1);     // [10, 11, 12]
    column_of(m, 2);  // [2, 12]
});

// solve_vector: 2x + y = 4, x + 3y = 7 -> [1, 2]
Matrix::from_rows({{r(2), r(1)}, {r(1), r(3)}})
    .and_then([&](const Matrix& a) { 
        return solve_vector(a, std::span{std::vector<Rational>{r(4), r(7)}}); 
    });  // [1, 2]
```
