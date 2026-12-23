# `nimblecas.convex_gauge` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/convex_gauge/convex_gauge.cppm`

The Minkowski gauge of a convex set, its support function and its polar set. The values are exact.

```cpp
import nimblecas.convex_gauge;
```

Imports `core`, `symbolic`, `ratpoly` and `matrix`.

## Conventions

Every set K is closed, convex and contains 0. Its gauge at x is min {t >= 0 : x in t K}.
Its support function at y is max {x . y : x in K}. The polar set of K is
{y : x . y <= 1 for all x in K}. The support function of K is the gauge of its polar set.

The gauge is a norm when K is bounded, symmetric and has 0 in its interior.

Nothing stands for infinity. An empty `std::optional` means that x is in no multiple of K,
or that x . y has no bound on K.

## Types

- `RationalVector` is `std::vector<Rational>`.
- `HalfSpaces` holds `rows` and `bounds`. It is the set {x : rows[i] . x <= bounds[i]}.
  Every bound is 0 or more. The set may be unbounded.
- `PointHull` holds `points`. It is the convex hull of 0 and the points.
- `QuadricBody` holds `form`, a `Matrix`. It is {x : x^T form x <= 1}. The form is symmetric
  and positive definite, so the set is an ellipsoid.
- `NormBall` holds `dimension` and `exponent`. It is the unit ball {x : ||x||_p <= 1}.
  The exponent p is 1 or more. An empty `exponent` gives the maximum norm.
- `ConvexBody` is a `std::variant` of `HalfSpaces`, `PointHull`, `QuadricBody` and `NormBall`.
- `GaugeBounds` holds `lower` and `upper`, both `double`.

## Gauges and support values

- `minkowski_gauge(body, x)` returns `Result<std::optional<Expr>>`: the gauge of x.
- `support_value(body, y)` returns `Result<std::optional<Expr>>`: the support function at y.
- `is_norm_gauge(body)` returns `Result<bool>`. It is true when the gauge is a norm.

`minkowski_gauge` and `support_value` return an empty `std::optional` for infinity, as described above.

## Polar sets, corners and facets

- `polar_body(body)` returns `Result<ConvexBody>`: the polar set of the body.
  It fails with `not_implemented` for `HalfSpaces` with a bound of 0. The polar set of such
  a set is unbounded, and this module has no form for it.
- `polytope_corners(body)` returns `Result<std::vector<RationalVector>>`: the corners of a
  bounded polytope, in ascending order. It fails with `domain_error` when the polytope is
  unbounded. It fails with `not_implemented` when more than 20000 choices of rows have to be
  tried.
- `hull_facets(body)` returns `Result<HalfSpaces>`: the facets of the hull, each as
  normal . x <= 1. It fails with `domain_error` unless 0 is an interior point of the hull.

## Membership

`gauge_from_membership(contains, x)` returns `Result<GaugeBounds>`. The gauge is given by a
test for membership, `contains`, and the search is by bisection. The result satisfies
`lower <= gauge <= upper` and `upper - lower <= 1e-12 * upper`, as far as the test is right.

If 1e12 x is in the set, the result is `lower = 0` and `upper = 1e-12`.

It fails with these errors:

- `domain_error`: 0 is not in the set, or x is empty or not finite.
- `not_converged`: 1e-12 x is not in the set.

## Errors

The interface gives these errors for its functions:

- `domain_error`: an empty or ragged list of vectors; a dimension of 0 or one that does not
  match the others; a bound below 0; an exponent below 1; a form that is not symmetric
  positive definite.
- `overflow`: a number does not fit.
- `not_implemented`: the work passes the budget of `nimblecas.lp`.

## Limits

- Values are exact, apart from the bounds in `gauge_from_membership`.
- `polytope_corners` tries at most 20000 choices of rows.
- `gauge_from_membership` stops at a relative width of 1e-12.

## Example

```cpp
import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.convex_gauge;

auto v = [](std::initializer_list<std::int64_t> n) {
    return n | std::views::transform(Rational::from_int) | std::ranges::to<RationalVector>();
};

minkowski_gauge(NormBall{2, std::nullopt}, v({3, -4}));  // 4, the maximum norm
support_value(NormBall{2, std::nullopt}, v({3, -4}));    // 7, the sum of the absolute values
minkowski_gauge(NormBall{3, Rational::make(3, 1).value()}, v({3, -4, 5}));  // 6
```

## Tests

`tests/convex_gauge_tests.cpp` has four groups: `polytopes`, `round bodies`, `norms` and
`membership`.

The cube and the cross polytope are polar to each other. The tests check that the gauge of
one is the support value of the other. The 3-norm of (3, 4, 5) is 6, since 27 + 64 + 125 = 216.

The tests also check the refused inputs. An unbounded polar set gives `not_implemented`.
A ragged point list, an indefinite form and an exponent of 1/2 give `domain_error`.
