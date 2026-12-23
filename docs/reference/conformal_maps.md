# `nimblecas.conformal_maps` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/conformal_maps/conformal_maps.cppm`, `src/conformal_maps/conformal_maps.cpp`

Moebius maps and the Riemann sphere in exact arithmetic over Q(i). Also the maps of Joukowski and
of Schwarz and Christoffel, in double precision.

```cpp
import nimblecas.conformal_maps;
```

Depends on [`core`](core.md), [`ratpoly`](ratpoly.md), [`complex`](complex.md) and
[`symbolic`](symbolic.md).

## The Riemann sphere

A `SpherePoint` is a `std::optional<Complex>`, where nothing stands for infinity.

- `to_sphere(p)` returns `Result<SphereCoordinates>`: the point `(x, y, z)` of the unit sphere from
  which the line through `(0, 0, 1)` meets the plane at `p`. Infinity goes to `(0, 0, 1)`.
- `from_sphere(p)` returns `Result<SpherePoint>`: the inverse. `domain_error` unless
  `x^2 + y^2 + z^2 = 1`.
- `chordal_distance_squared(p, q)` returns `Result<Rational>`: the square of the straight distance
  on the sphere, from 0 to 4.
- `cross_ratio(z1, z2, z3, z4)` returns `Result<SpherePoint>`:
  `(z1 - z3)(z2 - z4) / ((z2 - z3)(z1 - z4))`, the image of `z1` under the map that takes `z2`,
  `z3` and `z4` to 1, 0 and infinity.

`SphereCoordinates` holds the `Rational` fields `x`, `y` and `z`. `CircleOrLine` holds `a`, `b`, `c`:
the points with `a |z|^2 + 2 Re(conj(b) z) + c = 0`, a circle, or a line when `a = 0`.

## Moebius maps

`MoebiusKind` is `identity`, `parabolic`, `elliptic`, `hyperbolic` or `loxodromic`, and
`to_string` gives its name. A `MoebiusMap` is `z -> (a z + b) / (c z + d)`.

- `MoebiusMap::make(a, b, c, d)` returns `Result<MoebiusMap>`, for `a d - b c` not 0.
- `MoebiusMap::through(from, to)` returns `Result<MoebiusMap>`: the only map that takes `from[k]`
  to `to[k]` for each `k`.
- `coefficients()` returns `std::array<Complex, 4>`: `a`, `b`, `c` and `d`.
- `apply(z)` returns `Result<SpherePoint>`: the image of a point.
- `compose(inner)` returns `Result<MoebiusMap>`: this map after `inner`.
- `inverse()` returns `Result<MoebiusMap>`.
- `same_map(other)` returns `Result<bool>`: whether the coefficients are proportional.
- `kind()` returns `Result<MoebiusKind>`, decided from `(a + d)^2 / (a d - b c)`.
- `fixed_points()` returns `Result<std::vector<std::optional<Expr>>>`: one or two exact fixed
  points, with `i` for the unit and nothing for infinity. The list is empty for the identity.
- `multiplier()` returns `Result<std::complex<double>>`: the derivative at the first fixed point.
  It is 1 for a parabolic map and for the identity.
- `image(circle)` returns `Result<CircleOrLine>`: the image of a circle or line.

## Double precision maps

- `joukowski(z, c = 1)` returns `Result<std::complex<double>>`: `z + c^2 / z`.
- `joukowski_inverse(w, c = 1)` returns `Result<std::complex<double>>`: the `z` with `|z| >= |c|`
  and `joukowski(z, c) = w`.
- `joukowski_profile(centre, c, n)` returns `Result<std::vector<std::complex<double>>>`: `n` points
  of the image of the circle through `c` round `centre`, from the trailing edge `2c` on.
- `SchwarzChristoffel::make(vertices)` returns `Result<SchwarzChristoffel>`: the conformal map of
  the unit disc onto the inside of a simple polygon. It takes 3 to 12 counter-clockwise vertices,
  with no angle of 0 or 2 pi. The last three vertices are the images of three fixed points of the
  circle.
- `prevertices()` returns the points on the circle for the vertices. `accuracy()` returns `double`:
  the largest distance of a vertex from its image.
- `map(z)` returns `Result<std::complex<double>>`, for `|z| <= 1`.
- `derivative(z)` returns `Result<std::complex<double>>`, for `|z| < 1`.
- `inverse(w)` returns `Result<std::complex<double>>`: the `z` with `|z| < 1` and `map(z) = w`.

## Errors

- `domain_error`: `MoebiusMap::make` with `a d - b c = 0`; `through` with two equal points in a
  triple; `from_sphere` off the sphere; `cross_ratio` with three equal points; `image` when the
  circle has no point; `joukowski` at 0 or at a value that is not finite; `joukowski_profile` for
  `n < 3` or above 1000000, `c <= 0`, a value that is not finite, or a circle that does not hold
  `-c`; `SchwarzChristoffel::make` for a polygon not of the kind described, or a vertex that is not
  finite or has `|w|` of 1e100 or more; `map` outside the disc; `derivative` on the circle.
- `not_converged`: `SchwarzChristoffel::make` when the points are not found, as for long thin
  polygons, or when the map is not within 1e-8 of the size of the polygon; `inverse` when no point
  is found, as for every `w` outside the polygon.

## Limits

- The exact functions use 64-bit fractions, and return `overflow` when a number leaves them. The
  Schwarz-Christoffel map is in double precision, with an error of about `accuracy()`.
- `inverse` is defined only inside the polygon. Long thin polygons are refused, since their points
  on the circle crowd together.

## Example

```cpp
import nimblecas.ratpoly;
import nimblecas.complex;
import nimblecas.conformal_maps;

auto q = [](std::int64_t n) { return Rational::make(n, 1).value(); };
auto c = [&](std::int64_t re, std::int64_t im) { return Complex::make(q(re), q(im)); };

MoebiusMap::make(c(2, 0), c(1, 0), c(1, 0), c(1, 0)).value().kind();  // hyperbolic
to_sphere(c(1, 2));                                                    // (1/3, 2/3, 2/3)
joukowski_inverse(2.5);                                                // 2.0
```

## Tests

`tests/conformal_maps_tests.cpp` checks the sphere functions, the classification of maps, the
Joukowski map and profile, and the Schwarz-Christoffel map. Polygon values come from integrals and
elliptic integrals, computed with mpmath.

`tests/fuzz/conformal_maps_fuzz.cpp` checks the projection, the map through three points, and
compositions, inverses and same-map tests. It also checks fixed points, multipliers, the images of
circles, the Joukowski pair and profile, and star-shaped polygons: arcs go to sides, the map and its
inverse agree, and the derivative is the slope.
