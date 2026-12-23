# `nimblecas.region_quadrature` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/region_quadrature/region_quadrature.cppm`, `src/region_quadrature/region_quadrature.cpp`

Integrals over simplices of any dimension, over balls and spheres, and over boxes with infinite limits.
Each integral returns a value and an error estimate, or it refuses.

```cpp
import nimblecas.region_quadrature;
```

Depends on [`core`](core.md) and [`quadrature`](quadrature.md) in the interface. For a finite box use
`integrate_box`, and for one variable use `integrate_adaptive`, both in [`quadrature`](quadrature.md).
A polygon or a mesh is integrated as a list of triangles.

## Functions

| Function | Use it for |
|---|---|
| `simplex_rule` | The quadrature rule for a simplex of a given dimension and order. |
| `simplex_volume` | The length, area or volume of one simplex. |
| `integrate_simplices` | The integral over a list of simplices with the same number of points. |
| `integrate_ball` | The integral over a ball. |
| `integrate_sphere` | The integral over the surface of a ball, from 2 dimensions on. |
| `integrate_unbounded_box` | The integral over a box whose limits may be infinite, in 1 to 15 dimensions. |

## Types and layout

| Name | Meaning |
|---|---|
| `RegionPoint` | `std::vector<double>`. One point in space. |
| `IntegrationSimplex` | `std::vector<RegionPoint>`. A simplex given by its `k + 1` vertices in `n >= k` dimensions. |
| `SimplexRule` | `coordinates`: barycentric points, each with positive numbers that sum to 1. `weights`: they sum to 1. `magnification`: the sum of the absolute values of the weights. |
| `Ball` | `centre` and `radius`. |

The rule for a simplex is exact for polynomials of degree up to `2 order + 1`. Some weights are negative.
Their absolute values add up to `magnification`, which says how much rounding can grow.

## Errors

| Error | When |
|---|---|
| `domain_error` | `simplex_rule` with a dimension outside 1 to 20 or an order outside 0 to 10. No simplex, unequal numbers of points, or more than 10 dimensions for `integrate_simplices`. Breakpoints. A radius that is not positive. A lower limit that is not below its upper one. |
| `overflow` | `simplex_rule` above 2^20 points. |
| `not_converged` | The tolerance was not met. A divergent integral often gives this. |

The integrators also refuse the shared cases listed for [`quadrature`](quadrature.md).

## Limits

- The errors are estimates, not proofs. A feature between the sample points can be missed.
- Integrands on simplices should be smooth inside. A singular point should be made a vertex.
  The integrand is never evaluated on a boundary, so a singularity on the boundary is allowed.
- Balls use rules over directions that grow in number. They are very accurate only for functions that are
  smooth on each sphere, and in few dimensions. Where the function jumps or has a kink, a tolerance below about
  1e-3 is often refused.
- The `integrate_ball` error may be up to twice the tolerance.
- The cost grows fast with the dimension.
- There are no breakpoints.
- `integrate_unbounded_box` can miss a peak far from the finite limits, or far from 0 where there are none.

## Example

A triangle with vertices (0, 0), (2, 0) and (1, 3), and the function exp(x) cos(y):

```cpp
import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.region_quadrature;

using namespace nimblecas;

auto main() -> int {
    const auto wave = [](std::span<const double> x) { return std::exp(x[0]) * std::cos(x[1]); };
    const std::vector<IntegrationSimplex> triangle{{{0.0, 0.0}, {2.0, 0.0}, {1.0, 3.0}}};
    const QuadratureOptions options{.absolute = 0.0, .relative = 1e-9};
    const auto r = integrate_simplices(wave, triangle, options);
    if (r) {
        std::println("{} +- {}", r->value, r->error);  // expected value 4.13136399797107147
    }
}
```

A disc of radius 2 centred at (1, 0.5), and the function exp(x + 2y):

```cpp
import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.region_quadrature;

using namespace nimblecas;

auto main() -> int {
    const auto slope = [](std::span<const double> x) { return std::exp(x[0] + 2.0 * x[1]); };
    const Ball disc{.centre = {1.0, 0.5}, .radius = 2.0};
    const QuadratureOptions options{.absolute = 0.0, .relative = 1e-9};
    const auto r = integrate_ball(slope, disc, options);
    if (r) {
        std::println("{} +- {}", r->value, r->error);  // expected value 622.981873878485654
    }
}
```

## Tests

`tests/region_quadrature_tests.cpp` compares with closed forms and with mpmath at 25 digits. It checks the
rules, simplices, balls, unbounded boxes and the refusals listed above.

`tests/fuzz/region_quadrature_fuzz.cpp` draws simplices, balls and boxes. It checks that the error returned
covers the difference from closed forms: exponentials on simplices, and monomials on balls and spheres.
