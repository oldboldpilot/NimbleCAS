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
// y^2 = x^3 - 2: twice (3, 5) is (129/100, -383/1000).
const auto bachet = EllipticCurve::short_weierstrass(q(0), q(-2));
const auto twice = bachet->multiply(point(3, 5), 2);
```

Here `q(n)` is the rational `n` and `point(x, y)` an `EllipticPoint`.

## See also

- [`nimblecas.groebner`](groebner.md)
- [Documentation hub](../Index.md)
