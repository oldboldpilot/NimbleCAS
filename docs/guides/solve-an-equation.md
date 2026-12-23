# Solve an equation

**Author:** Olumuyiwa Oluwasanmi

Use the exact modules first. A numerical root is used only where no exact root is available, and
it is labelled as numerical.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Roots of a polynomial over Q: exact radicals up to degree 4, numerical roots above that | `solve` | `solve_poly` |
| Rational roots of a polynomial, with multiplicity | `roots` | `rational_roots` |
| Factor a polynomial over Q into irreducible factors | `bigfactor` | `factor_over_Q`; with 64-bit coefficients: `factor` |
| All roots of a numerical polynomial, from its companion matrix | `numeigen` | `companion_eigenvalues` |
| One real root in an interval where the sign changes | `numeric` | `bisection` |
| One real root from a starting point | `numeric` | `newton` |
| All roots, real and complex, of a numerical polynomial | `numeric` | `durand_kerner` |
| A system of equations F(x) = 0 in several unknowns | `nlsolve` | `newton` |

## Examples

Exact roots. From `tests/solve_tests.cpp`, test `quadratic_rational_exact`. The helper `ipoly`
is defined in that file: it builds a polynomial from integer coefficients, lowest degree first.

```cpp
auto roots = solve_poly(ipoly({6, -5, 1})).value();   // x^2 - 5x + 6
// Two roots, 2 and 3. Both are exact, and each has multiplicity 1.
```

A numerical root. From `tests/numeric_tests.cpp`, test `newton_sqrt2`.

```cpp
const std::array<double, 3> sq_minus_two{-2.0, 0.0, 1.0};   // x^2 - 2, lowest degree first
auto r = nimblecas::numeric::newton(sq_minus_two, 1.5, 1e-12, 100);
// The test checks that *r is sqrt(2) to its tolerance, and that |p(*r)| < 1e-6.
```

## Limits

- `solve_poly` gives exact radicals for each factor of degree 4 or less. A factor of degree 5 or
  more that cannot be solved by radicals gives numerical roots. Each such root has `exact` set to
  false. The zero polynomial is `domain_error`. A nonzero constant has no roots.
- `rational_roots` finds only rational roots. The zero polynomial is `domain_error`.
- The numerical roots of `numeigen` are double precision approximations. Their accuracy falls on
  defective or badly conditioned matrices.
- `bisection` needs a sign change on the interval.
- `newton` returns `not_implemented` when the derivative is flat or when the iterations run out.
- `durand_kerner` returns `not_implemented` when it does not converge.
