# `nimblecas.diffgeom`

Curves in the plane and in space, and surfaces r(u, v), with components as expressions. Predicates
answer `Proof` from [`nimblecas.tensor_algebra`](tensor_algebra.md).

## Regularity and limits

- A symbolic result holds at regular points. A curve or surface whose speed or area element is
  proved to vanish identically is refused.
- `curve_at` and `surface_at` evaluate at one point and refuse a point that cannot be told from a
  singular one within rounding, such as a cusp or the pole of a sphere's parametrization.
- The sign of the second form, of the mean curvature and of the principal curvatures follows the
  normal r_u × r_v.
- Roots are kept as written: the area element of a sphere is a square root, not a² sin u, because
  the sign of sin u is not known.
- Symbolic work is limited by `nimblecas.simplify` and `nimblecas.diff`.

## API

| Function | Result |
| :--- | :--- |
| `speed`, `arc_length` | The arc length integrand, and its integral (`QuadratureResult`) |
| `unit_tangent`, `principal_normal`, `binormal` | The frame |
| `curvature`, `signed_curvature`, `torsion` | `signed_curvature` is for plane curves, `torsion` for space curves |
| `osculating_circle`, `evolute` | `OsculatingCircle`; the evolute is for plane curves |
| `curve_at` | `CurvePoint` |
| `first_form`, `second_form`, `induced_metric` | `FirstForm`, `SecondForm`, `Metric` |
| `unit_normal`, `area_element`, `shape_operator` | |
| `gaussian_curvature`, `mean_curvature`, `principal_curvatures` | |
| `theorema_egregium` | K against half the scalar curvature of the metric alone |
| `codazzi_residuals` | The two Codazzi equations, each as a difference |
| `is_minimal` | Whether H = 0 |
| `geodesic_equations`, `geodesic_curvature` | For a `SurfaceCurve` (u(t), v(t)) |
| `surface_of_revolution` | (f cos v, f sin v, h) |
| `surface_at` | `SurfacePoint` |

## Parametric inputs

| Name | Meaning |
| :--- | :--- |
| `ParametricCurve` | `parameter` (the name of the variable, such as `t`) and `components` (one `Expr` per coordinate). The input to the curve functions. |
| `ParametricSurface` | `u` and `v` (the names of the two parameters) and `components` (one `Expr` per coordinate). Input to the surface functions, such as `unit_normal`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Wrong number of components; a curve or surface regular nowhere; a frame, torsion or osculating circle where the curvature is proved 0; a clash of parameter names; a point that is not certainly regular or outside the domain |
| `overflow`, `not_implemented` | From the exact arithmetic and `nimblecas.tensor` |

`arc_length` also returns the errors of `integrate_adaptive`.

## Example

From the tests: the circular helix (a cos t, a sin t, b t) with a = 3 and b = 4.

```cpp
import nimblecas.symbolic;

const Expr t_ = sym("t");
const Expr u = sym("u");

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }

auto helix() -> ParametricCurve {
    return {"t", {mul({sym("a"), fn("cos", t_)}), mul({sym("a"), fn("sin", t_)}),
                  mul({sym("b"), t_})}};
}
auto catenoid() -> ParametricSurface {
    return surface_of_revolution(fn("cosh", u), u, "u", "v").value_or(ParametricSurface{});
}

const auto p = curve_at(helix(), 0.7, {{"a", 3.0}, {"b", 4.0}});
// p->speed 5, p->curvature 0.12, *p->torsion 0.16
const auto length = arc_length(helix(), 0.0, 2.0, {{"a", 3.0}, {"b", 4.0}});  // 10
const auto minimal = is_minimal(catenoid());                                  // Proof::yes
```
