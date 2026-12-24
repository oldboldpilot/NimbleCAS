# nimblecas.planar_systems

**Author:** Olumuyiwa Oluwasanmi

Source: `src/planar_systems/planar_systems.cppm` and its `.cpp` files

Planar autonomous systems x' = P(x, y), y' = Q(x, y): equilibria and their types, indices, the
criteria of Bendixson and Dulac, the Poincare-Bendixson and Lienard theorems, behaviour at infinity,
first integrals, and numerical orbits. Namespace `nimblecas`.

```cpp
import nimblecas.planar_systems;
```

For polynomial fields with rational coefficients the answers are computed in exact arithmetic. A
`DynamicsVerdict` of `proved` or `refuted` is a proof. `undecided` says nothing either way. Functions
marked *numerical* are double precision and prove nothing.

## Limits

- `max_planar_degree`: the polynomials of a field have degree at most 8.
- `regular_polygon`: 3 to 512 sides, and a radius above zero.
- Equilibria must be isolated. A degenerate equilibrium with irrational coordinates may not be settled and is `not_converged`.
- `centre_or_focus` and `degenerate` are not decided. Focal values (`lyapunov_quantities`) are computed only at equilibria with rational coordinates, and the order is from 1 to 6.
- `dulac_global` recognises one kind of sum of squares only. There is no search for a Dulac function.
- Trapping regions are polygons with the flux strictly one way through every edge.
- Exact arithmetic on fields of higher degree, or on polygons of many sides, is slow.

## Types

| Name | Meaning |
| :--- | :--- |
| `DynamicsVerdict` | `proved`, `refuted` or `undecided`. |
| `PlanarField` | Two polynomials `p` and `q` in the variables x and y: x' = p, y' = q. |
| `PlanarPoint` | A point with rational `x` and `y`. |
| `PlanarSample` | A point with floating-point `x` and `y`. |
| `EquilibriumType` | `saddle`, `stable_node`, `unstable_node`, `stable_focus`, `unstable_focus`, `center`, `saddle_node`, `centre_or_focus` (a purely imaginary linear part, not settled) and `degenerate` (not settled). `to_string` gives its name. |
| `PlanarEquilibrium` | `x` and `y` (`RootInterval`s: each coordinate is the only root of its eliminant in its interval), the values `x_value` and `y_value`, the `type` and whether the type is `proved`. |
| `FocalValues` | `values` (the focal values, the first nonzero one having an invariant sign) and `asymptotically_stable`. |
| `PlanarRectangle` | `x_low`, `x_high`, `y_low` and `y_high`. |
| `DulacCertificate` | `no_periodic_orbit` (`proved` or `undecided`), the `sign` of the divergence of weight times F, and the `boxes` of the subdivision on which the Bernstein coefficients have that sign. |
| `TrappingResult` | `periodic_orbit` (`proved` or `undecided`), `backward` (the field points out, so the region traps backward time) and a `reason`. |
| `LienardResult` | `unique_limit_cycle` (`proved` or `undecided`, and then the cycle is stable) and a `reason`. |
| `InfinitePoint` | A point at infinity: `chart`, `u` (the direction (1, u) in chart 1, or (0, 1) in chart 2), its type, the type of its `antipode` and whether it is `proved`. |
| `InfinityAnalysis` | `all_points` (the whole equator is equilibria) and the `points`. |
| `Nullclines` | `p_zero` (points of p = 0) and `q_zero` (points of q = 0). |
| `Separatrix` | `unstable` (true when followed forward) and its `points`. |
| `PoincareReturn` | `s` (the parameter of the return point on the segment) and `time`. |
| `SmoothEquilibrium` | `point`, `type` (`centre_or_focus` or `degenerate` when rounding cannot separate), `trace` and `determinant`. |

## API

### Equilibria and their types

| Function | Takes and returns |
| :--- | :--- |
| `planar_equilibria(field)` | Every real equilibrium, each proved to exist and to be alone in its box, with its type. Not converged when a candidate cannot be settled. |
| `lyapunov_quantities(field, point, order)` | At an equilibrium with rational coordinates, trace 0 and positive determinant, the `FocalValues` up to `order` (1 to 6, 4 by default). Domain error otherwise. |
| `winding_number(field, polygon)` | The winding number of the field round a closed polygon, counted exactly. It is the sum of the indices of the equilibria inside, if the polygon is simple and counter-clockwise. Domain error for fewer than 3 vertices, or an equilibrium on the polygon. |
| `equilibrium_index(field, which)` | The index of the equilibrium with that number in `planar_equilibria`. |

### Absence of periodic orbits

| Function | Takes and returns |
| :--- | :--- |
| `dulac_test(field, weight, region)` | Tests a rectangle with the Bendixson criterion (weight 1) or Dulac's, with weight a polynomial. If the divergence of weight times F is not identically zero and does not change sign on the rectangle, no periodic orbit lies inside it. Returns the `DulacCertificate`. |
| `dulac_global(field, weight)` | The same on the whole plane, by the one sum of squares that needs no search: every monomial of the divergence has even exponents, and all coefficients have the same sign. |

### Existence of periodic orbits

| Function | Takes and returns |
| :--- | :--- |
| `poincare_bendixson(field, outer, inner)` | Whether a periodic orbit must lie in the region between the simple polygons `outer` and `inner` (which must be inside `outer`; if `inner` is empty, the region is the disc inside `outer`). Proved when the flux through every edge points strictly inward (or strictly outward on every edge) and the region holds no equilibrium, or the region is a disc whose only equilibrium repels in that direction of time. Returns the `TrappingResult`. |
| `regular_polygon(centre, radius, sides)` | A polygon with rational vertices close to the regular one. |
| `lienard_theorem(f, g)` | Lienard's theorem for x' = y - F(x), y' = -g(x), with F and g polynomials. Requires F and g odd, x g(x) > 0 for x not 0, and F with exactly one positive zero a, negative before it and increasing to infinity after it. Proves a unique limit cycle, which is stable. |

### Infinity

| Function | Takes and returns |
| :--- | :--- |
| `equilibria_at_infinity(field)` | The equilibria on the equator of the Poincare compactification, as an `InfinityAnalysis`. |

### First integrals

| Function | Takes and returns |
| :--- | :--- |
| `hamiltonian_of(field)` | H with p = dH/dy and q = -dH/dx, if the divergence vanishes. Otherwise nothing. |
| `potential_of(field)` | V with (p, q) = grad V, if the curl vanishes. Otherwise nothing. |
| `first_integrals(field, max_degree)` | A basis of polynomials H of degree 1 to `max_degree` (at most 8) with no constant term, such that p dH/dx + q dH/dy = 0. Empty when there is none of that degree. |

### Numerical

These are double precision and prove nothing.

| Function | Takes and returns |
| :--- | :--- |
| `planar_rhs(field)` | The field in double precision, for [`odesolve`](odesolve.md). |
| `planar_orbit(field, start, t, samples)` | `samples` + 1 points of the orbit from `start` at equal times from 0 to `t`. `t` may be negative. |
| `nullclines(field, region, lines)` | The points of the nullclines p = 0 and q = 0 on `lines` vertical lines across the rectangle. |
| `separatrices(field, which, duration, radius)` | The four branches of the invariant manifolds of saddle number `which`: two unstable (followed forward) and two stable (followed backward), each for `duration` or until it leaves the disc of `radius`. |
| `poincare_return(field, from, to, s, max_time)` | The first return to the line through `from` and `to`, in the same direction, from the point `from + s (to - from)`. |
| `find_limit_cycle(field, start, transient)` | A limit cycle reached from `start`: integrates for `transient` time (negative values follow backward time, which finds repelling cycles), takes a return time, and refines by Newton's method. The multiplier is that of the Poincare map in forward time. Returns a `PeriodicOrbit` from [`floquet`](floquet.md). |
| `smooth_equilibrium(f, guess)` | An equilibrium of a smooth field near `guess`, by Newton's method with difference quotients. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Variables other than x and y; a degenerate polygon or rectangle; a curve through an equilibrium; a point where focal values are not defined. |
| `not_implemented` | Equilibria that are not isolated; a degree above `max_planar_degree`. |
| `not_converged` | An exact decision, or a numerical iteration, did not finish within its budget. |

## Example

The circle field of the test `trapping` in `tests/planar_systems_tests.cpp`:
x' = x - y - x (x^2 + y^2), y' = x + y - y (x^2 + y^2). Its orbits approach the circle of radius 1.

```cpp
import nimblecas.mvpoly;

auto x(std::size_t n = 1) -> MvPoly { return MvPoly::variable("x", n); }
auto y(std::size_t n = 1) -> MvPoly { return MvPoly::variable("y", n); }

auto circle_field() -> PlanarField {
    const MvPoly r2 = x(2) + y(2);
    return {x() - y() - x() * r2, x() + y() - y() * r2};
}

// circle_field: p = x - y - x r2, q = x + y - y r2, where r2 = x^2 + y^2.
const auto outer = regular_polygon(origin, radius_2, 16);
const auto inner = regular_polygon(origin, radius_half, 16);
const auto ring = poincare_bendixson(circle_field, *outer, *inner);
ring->periodic_orbit == DynamicsVerdict::proved;   // true; the annulus traps a periodic orbit
```

## See also

- [`odesolve`](odesolve.md): the integrator for the numerical functions.
- [`floquet`](floquet.md): the multipliers of periodic orbits.
- [`roots`](roots.md): the roots of the polynomials that give equilibria.
- [Documentation hub](../Index.md)
