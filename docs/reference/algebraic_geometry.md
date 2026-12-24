# `nimblecas.algebraic_geometry` — Reference

Source: `src/algebraic_geometry/algebraic_geometry.cppm`, `src/algebraic_geometry/algebraic_geometry.cpp`

Plane curves over $\mathbb{Q}$ and elliptic curves over $\mathbb{Q}$ and $\mathbb{F}_p$, exact.

```cpp
import nimblecas.algebraic_geometry;
```

## Limits

- Only points with rational coordinates are listed. Singular points are also counted over the
  algebraic closure (`SingularPoints::distinct`); for intersections, the multiplicities of the
  listed points add up to `Intersections::bezout` exactly when every intersection is rational.
- The genus is given only for curves whose projective closure is smooth. A singular curve is
  `not_implemented`.
- `parametrize_conic` needs a rational point from the caller; it does not search for one.
- A multiple of a point of infinite order with $|n| > 128$ over $\mathbb{Q}$ is `overflow`.
- `FiniteEllipticCurve` takes $p \le 10^6$; `points` takes $p \le 10^4$. Points are counted by
  running through every $x$, not by Schoof's algorithm.

## API

| Name | Result |
| :--- | :--- |
| `homogenize`, `dehomogenize` | Between affine and projective equations. |
| `singular_points`, `projective_singular_points` | `SingularPoints`: the ideal, the count and the rational points. |
| `local_data`, `tangent_line` | Multiplicity and tangent cone at a point; the tangent at a smooth point. |
| `intersection_multiplicity` | Fulton's algorithm at a rational point. |
| `bezout_number`, `rational_intersections` | $\deg f \cdot \deg g$; the rational intersection points with multiplicities. |
| `genus_of_smooth_curve` | $(d-1)(d-2)/2$. |
| `parametrize_conic` | `ConicParametrization` of a non-degenerate conic. |
| `EllipticCurve` | General and short Weierstrass form: `discriminant`, `j_invariant`, `contains`, `negate`, `add`, `multiply`, `torsion_order`, `to_short_form`, `to_short_point`, `from_short_point`. |
| `FiniteEllipticCurve` | Over $\mathbb{F}_p$: `contains`, `negate`, `add`, `multiply`, `count`, `points`. |

## Types

| Name | Meaning |
| :--- | :--- |
| `PlanePoint` | A point (`x`, `y`) with rational coordinates. |
| `ProjectivePoint` | A point (`x` : `y` : `z`), scaled so that the last nonzero coordinate is 1. |
| `SingularPoints<Point>` | Over the point type `Point` (`PlanePoint` or `ProjectivePoint`). `ideal` (the equation with its partial derivatives, as given to the solver), `finite` (false when a component repeats, so there are infinitely many singular points), `distinct` (the number of distinct singular points over the algebraic closure, when finite) and `rational` (every rational one, when finite). Returned by `singular_points` and `projective_singular_points`. |
| `LocalCurveData` | `multiplicity` (0 when the point is not on the curve) and `tangent_cone` (the lowest nonzero homogeneous part of f at the point, in x and y; its zeros are the tangent lines). |
| `Intersection` | A rational `point` (a `ProjectivePoint`) and its `multiplicity`. |
| `FpPoint` | A point of a curve over F_p: `infinity` (true for the point at infinity), and otherwise `x` and `y`. `FpPoint::at(x, y)` builds an affine point. |
| `EllipticCurve::make(a1, a2, a3, a4, a6)` | A curve over Q in general Weierstrass form. A zero discriminant is a domain error. `coefficients()` returns a1, a2, a3, a4, a6. |
| `FiniteEllipticCurve::make(p, a1, a2, a3, a4, a6)` | A curve over F_p; the coefficients are reduced modulo p. A composite p, or p below 2, and a curve singular modulo p, are domain errors. `prime()` returns p. |

## Errors

| `MathError` | When |
| :--- | :--- |
| `domain_error` | A foreign or repeated variable, the zero polynomial, a point off the curve, a singular point where a smooth one is needed, a degenerate conic, a singular elliptic curve, a composite `p`, or a common component in `bezout_number`. |
| `undefined_value` | `intersection_multiplicity` when a common component passes through the point. |
| `not_implemented` | The genus of a singular curve; `p` above the limits. |
| `overflow` | A multiple too large to write down (see Limits). |
| `not_converged` | A work budget is spent. |

## Example

From `tests/algebraic_geometry_tests.cpp`:

```cpp
import nimblecas.bigrational;
import nimblecas.bigint;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto point(std::int64_t a, std::int64_t b) -> EllipticPoint {
    return EllipticPoint::at(q(a), q(b));
}

// y^2 = x^3 - 2: twice (3, 5) is (129/100, -383/1000).
const auto bachet = EllipticCurve::short_weierstrass(q(0), q(-2));
const auto twice = bachet->multiply(point(3, 5), 2);
```

Here `q(n)` is the rational `n` and `point(x, y)` an `EllipticPoint`.

## See also

- [`nimblecas.groebner`](groebner.md)
- [Documentation hub](../Index.md)
