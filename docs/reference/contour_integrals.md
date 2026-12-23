# `nimblecas.contour_integrals` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/contour_integrals/contour_integrals.cppm`, `src/contour_integrals/contour_integrals.cpp`

Integrals along paths in the complex plane, by sampling and by the residue theorem, with the winding
numbers, zero counts and Rouche's theorem that go with them. It also gives real integrals in closed
form.

```cpp
import nimblecas.contour_integrals;
```

Depends on [`core`](core.md), [`symbolic`](symbolic.md), [`bigrational`](bigrational.md),
[`bigratpoly`](bigratpoly.md) and [`quadrature`](quadrature.md).

## Paths

A `Contour` is a chain of straight and circular pieces, built by constructors that return `Result`.

- `Contour::line(from, to)`: a straight piece.
- `Contour::arc(centre, radius, start, sweep)`: the arc `centre + radius exp(i t)` for `t` from
  `start` to `start + sweep`.
- `Contour::circle(centre, radius)`: the circle, counter-clockwise from `centre + radius`.
- `Contour::polygon(vertices)`: a closed polygon through the vertices in their order. At least 3.
- `Contour::upper_semicircle(radius)`: from -radius to radius and back over the upper half plane.
- `Contour::keyhole(inner, outer, gap)`: out above the positive axis at the angle `gap`, round the
  circle of radius `outer`, back below it, and clockwise round the circle of radius `inner`. Here
  `0 < inner < outer` and `0 < gap < pi`.

`then(next)` joins contours that meet within 1e-9 of their size. `reversed()`, `pieces()`,
`is_closed()` and `length()` follow. A `Piece` has `at(s)` and `derivative(s)` for `0 <= s <= 1`.

## Functions

- `winding_about(contour, point)` returns `Result<int>`: how often a closed contour turns round
  `point`, counter-clockwise.
- `integrate_along(f, contour, options)` returns `Result<ContourIntegral>`: the integral of
  `f(z) dz`, piece by piece, with `integrate_adaptive`. `ContourIntegral` has `value` and `error`.
- `numerical_laurent(f, centre, radius, from, to)` returns `Result<NumericalLaurent>`: the
  coefficients and their errors for `f` near a circle. `c_(-1)` is the residue at the one singular
  point inside.
- `zeros_minus_poles(f, contour)` returns `Result<int>`: zeros less poles inside a closed contour,
  from the turns of `f` along it.
- `rouche_test(f, g, contour)` returns `Result<RoucheTest>`: the least sampled
  `(|f| - |g|) / |f|` on the contour, and the zeros less poles of `f` and of `f + g`.
- `dominated_zero_count(p, radius)` returns `Result<std::optional<std::size_t>>`: the number of
  zeros of `p` in `|z| < radius`, exactly, when one term dominates.
- `residue_theorem(f, z, contour)` returns `Result<Expr>`: `2 pi i` times the sum of the residues
  inside, with winding numbers.
- `real_line_integral(f, x, poles)` returns `Result<Expr>`: the integral over the whole real line
  of a rational `f`.
- `fourier_integral(f, x, frequency, poles)` returns `Result<Expr>`: the integral of
  `f(x) exp(i frequency x)` over the real line, by Jordan's lemma.
- `half_line_integral(f, x)` returns `Result<Expr>`: the integral from 0 to infinity.
- `half_line_log_integral(f, x)` returns `Result<Expr>`: the integral of `f(x) ln(x)` from 0 to
  infinity.
- `mellin_integral(f, x, s)` returns `Result<Expr>`: the integral of `x^(s - 1) f(x)` from 0 to
  infinity, for a rational `s`.
- `full_period_integral(f, x)` returns `Result<Expr>`: the integral from 0 to 2 pi of a rational
  function of `sin(k x)` and `cos(k x)`, for whole `k`.

`RealPoles` is `refuse` (the default) or `principal_value`, which takes a simple pole on the way.
The `fourier_integral` frequency is a nonzero real, or a symbol for a positive number.

## Errors

- `domain_error`: an open contour, or a singular point on the contour; coordinates that are not
  finite, or a radius below 1e-300; `zeros_minus_poles` with a value that is 0 or not finite on the
  contour; `numerical_laurent` with `from` or `to` outside -512 to 512, `from > to`, or a centre or
  radius that is not finite or a radius that is not positive; `rouche_test` with a missing function
  or a margin that is not finite; `dominated_zero_count` with `p` 0 or a radius that is not positive;
  a real integral whose `f` is not rational, that diverges, or has a pole on the way without
  `principal_value`.
- `not_converged`: `numerical_laurent` when the change does not fall below 1e-11 of the largest
  `|f|` within 8192 points; `zeros_minus_poles` when its two samplings disagree, or beyond 200000
  evaluations in one of them; `rouche_test` when the margin is positive but the counts differ.
- `not_implemented`: the errors of `singularities`, which `residue_theorem` passes on.

`integrate_along` passes on the errors of `integrate_adaptive`; an arc of over 100 turns is refused.

## Limits

- The functions that take a C++ function sample it. Their error estimates and counts are evidence,
  not proofs. The functions that take an expression give exact results.
- `mellin_integral` refuses values of `s` for which the integral diverges. For `1/(1 + x)`, the
  values 3/2 and -1/2 are refused.
- `fourier_integral` needs `f` to fall at least like `1/x`. `real_line_integral` needs it to fall
  at least like `1/x^2`.

## Example

```cpp
import nimblecas.reader;
import nimblecas.contour_integrals;

auto read = [](std::string_view s) { return parse(s).value(); };
auto unit = [](std::complex<double> z) { return 1.0 / z; };
real_line_integral(read("1/(1 + x^2)"), "x");                                            // pi
residue_theorem(read("(5*z - 2)/(z*(z - 1))"), "z", Contour::circle(0.0, 2.0).value());  // 10 pi i
integrate_along(unit, Contour::circle(0.0, 2.0).value());  // 2 pi i, error below 1e-8
```

## Tests

`tests/contour_integrals_tests.cpp` checks shapes, winding numbers, sampled integrals, zero counts,
the residue theorem and the real integrals. The integrals are those of Brown and Churchill, Complex
Variables, chapter 7, and Ahlfors, Complex Analysis, section 5.3, each with a closed form by hand.

`tests/fuzz/contour_integrals_fuzz.cpp` checks winding numbers against random polygons, arcs and
chains, polynomial integrals against antiderivatives, and zero counts against known roots and
poles. It checks `dominated_zero_count` exactly, the real, Fourier, half-line, Mellin and period
integrals against rational integrands with known closed forms, and the residue theorem on a square.
