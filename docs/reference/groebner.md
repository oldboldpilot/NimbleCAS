# `nimblecas.groebner` — Reference

Source: `src/groebner/groebner.cppm`, `src/groebner/groebner.cpp`

Groebner bases and ideal operations in $\mathbb{Q}[x_1,\dots,x_n]$, exact over `BigRational`, on
the `MvPoly` type of [mvpoly](mvpoly.md). The basis is computed by Buchberger's algorithm with the
normal selection strategy and the coprime and chain criteria, and is returned reduced.

```cpp
import nimblecas.groebner;
```

## Conventions

- An ideal is a list of generators. The empty list is the zero ideal; `{1}` is the whole ring.
- A *ring* is the list of variable names, the largest first. It matters: the ideal $(x)$ has
  dimension 0 in $\mathbb{Q}[x]$ and 1 in $\mathbb{Q}[x,y]$.
- `MonomialOrder` offers `lex`, `grlex`, `grevlex` and the block order `elimination`.

## Limits

- Every computation has a work budget, `Limits::max_work`, counted in polynomial terms handled.
  A spent budget is `not_converged`; a partial basis is never returned.
- The budget does not count the size of the coefficients. Over $\mathbb{Q}$ they can grow very
  large, above all in lex order, and one step then takes long.
- `solve_system` lists only the solutions whose coordinates are all rational. The others are
  counted (`distinct`, `with_multiplicity`) and described by `eliminants`: each coordinate of each
  solution is a root of the eliminant of its variable, but not every combination of roots is a
  solution. Irrational coordinates are not returned as numbers.
- `ideal_dimension` takes at most 20 variables.
- `eliminate` and `implicitize` give the ideal of the smallest variety containing the projection
  or the image. The image itself can miss points of it.

## API

| Function | Result |
| :--- | :--- |
| `leading_term`, `s_polynomial` | The leading term; the S-polynomial. |
| `divide` | `Division`: quotients and remainder. |
| `groebner_basis` | The reduced basis, sorted by decreasing leading monomial. |
| `ideal_member`, `membership_certificate` | Membership; cofactors $h_i$ with $f = \sum h_i g_i$, or no value. |
| `ideal_equal`, `radical_member` | Equality of ideals; membership in the radical. |
| `eliminate` | The reduced grevlex basis of $I \cap \mathbb{Q}[\text{kept}]$. |
| `ideal_sum`, `ideal_product`, `ideal_intersection` | Reduced bases of $I+J$, $IJ$, $I \cap J$. |
| `ideal_quotient`, `saturation` | Reduced bases of $I : J$ and $I : J^\infty$. |
| `ideal_dimension` | Krull dimension; $-1$ for the whole ring. |
| `quotient_basis`, `multiplication_matrix` | The standard monomials of a zero-dimensional ideal and the matrix of a variable on them. |
| `solve_system` | `ZeroDimensionalSolutions`. |
| `implicitize` | Equations of a rationally parametrized variety. |

## Solutions of a zero-dimensional system

| Name | Meaning |
| :--- | :--- |
| `ZeroDimensionalSolutions` | `distinct` (the number of distinct solutions over the algebraic closure), `rational_points` (every solution with all coordinates rational, in the order of the ring, sorted), and `eliminants` (for each coordinate, a monic polynomial whose roots include that coordinate of every solution). |
| `ZeroDimensionalSolutions::all_rational()` | True when every solution is rational, that is, when `rational_points` has `distinct` entries. |

## Errors

| `MathError` | When |
| :--- | :--- |
| `domain_error` | A variable outside the ring, a repeated or empty name, a zero polynomial where a leading term is needed, or positive dimension where finitely many solutions are needed. |
| `division_by_zero` | A zero divisor or denominator. |
| `overflow` | An input exponent above 1 000 000. |
| `not_converged` | The work budget is spent. |
| `not_implemented` | `ideal_dimension` with more than 20 variables. |

## Example

From `tests/groebner_tests.cpp`:

```cpp
import nimblecas.mvpoly;
import nimblecas.bigrational;
import nimblecas.bigint;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}

auto k(std::int64_t n, std::int64_t d = 1) -> MvPoly { return MvPoly::constant(q(n, d)); }

const auto x = MvPoly::variable("x");
const auto y = MvPoly::variable("y");
// (Cox, Little and O'Shea, section 2.7)  ->  {x^2, x y, y^2 - x/2}
const auto basis = groebner_basis({x.pow(3) - k(2) * x * y,
                                   x.pow(2) * y - k(2) * y.pow(2) + x},
                                  MonomialOrder::grlex({"x", "y"}));
```

Here `k(n)` is `MvPoly::constant` of the rational `n`.

## See also

- [`nimblecas.algebraic_geometry`](algebraic_geometry.md)
- [Documentation hub](../Index.md)
