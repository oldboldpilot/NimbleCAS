# nimblecas.planar_green

Green functions of the Laplacian in the plane by conformal maps onto the unit disc. The functions are in `nimblecas::green`.

## Convention

-Delta G(x, s) = delta(x - s), with points as complex numbers. With w = f(x) and w' = f(s) in the disc:

- u = 0 on the boundary: G = -log|(w - w') / (1 - conj(w') w)| / (2 pi).
- No source of flux: N = -(log|w - w'| + log|1 - conj(w') w|) / (2 pi), with dN/dn = -|f'| / (2 pi) on the boundary, since the flux of the source has to leave somewhere. N gives the
  solution of a problem with du/dn = g up to a constant.

Only the Laplacian keeps its form under such maps; for other operators see `product_green`, `round_green` and `layer_potentials`.

### Maps

| Name | Purpose |
| :--- | :--- |
| `DiscMap` | A conformal map to the unit disc: `to_disc`, `slope` (derivative), and `from_disc` (inverse). |
| `disc_map` | A map of a disc of given centre and radius. |
| `half_plane_map` | A map of Im z > 0. |
| `strip_map` | A map of 0 < Im z < width. |
| `half_strip_map` | A map of 0 < Re z < width, Im z > 0. |
| `wedge_map` | A map of 0 < arg z < opening. |
| `sector_map` | A map of 0 < arg z < opening and \|z\| < radius. |
| `disc_outside_map` | A map of the outside of a disc with centre and radius. |
| `ellipse_outside_map` | A map of the outside of an ellipse with half axes a and b. For b = 0 a slit. Infinity goes to 0 so that G stays bounded there. |
| `polygon_map` | A map of the inside of a polygon by Schwarz and Christoffel. The accuracy of the map is that of the kernels. |

### Green's functions and potentials

| Name | Purpose |
| :--- | :--- |
| `conformal_green` | G with u = 0 on the boundary. |
| `conformal_neumann_green` | G with no source of flux on the boundary. |
| `conformal_radius` | The conformal radius (1 - \|w\|^2) / \|f'\| at s: G(x, s) + log\|x - s\| / (2 pi) tends to log(radius) / (2 pi) at the source. |
| `conformal_poisson_kernel` | -dG/dn at a point y of the boundary that is no corner. |
| `conformal_harmonic` | The harmonic function with the values g on the boundary: the mean of g over the circle after a turn that brings x to the middle, by adaptive quadrature. |
| `harmonic_measure` | The probability that a Brownian motion from x leaves through the part of the boundary from a counterclockwise to b: the harmonic function that is 1 there. |

## Signatures

The declarations from `src/planar_green/planar_green.cppm`, in the namespace `nimblecas::green`. The types are in the tables above.

```cpp declaration
struct DiscMap {
    PlaneMap to_disc;
    PlaneMap slope;
    PlaneMap from_disc;
};
[[nodiscard]] auto disc_map(PlanePoint centre, double radius) -> Result<DiscMap>;
[[nodiscard]] auto half_plane_map() -> DiscMap;
[[nodiscard]] auto strip_map(double width) -> Result<DiscMap>;
[[nodiscard]] auto half_strip_map(double width) -> Result<DiscMap>;
[[nodiscard]] auto wedge_map(double opening) -> Result<DiscMap>;
[[nodiscard]] auto sector_map(double opening, double radius) -> Result<DiscMap>;
[[nodiscard]] auto disc_outside_map(PlanePoint centre, double radius) -> Result<DiscMap>;
[[nodiscard]] auto ellipse_outside_map(double a, double b) -> Result<DiscMap>;
[[nodiscard]] auto polygon_map(std::span<const PlanePoint> vertices) -> Result<DiscMap>;
[[nodiscard]] auto conformal_green(const DiscMap& map, PlanePoint x, PlanePoint s) -> Result<double>;
[[nodiscard]] auto conformal_neumann_green(const DiscMap& map, PlanePoint x, PlanePoint s) -> Result<double>;
[[nodiscard]] auto conformal_radius(const DiscMap& map, PlanePoint s) -> Result<double>;
[[nodiscard]] auto conformal_poisson_kernel(const DiscMap& map, PlanePoint x, PlanePoint y) -> Result<double>;
[[nodiscard]] auto conformal_harmonic(const DiscMap& map, const std::function<double(PlanePoint)>& g, PlanePoint x, std::span<const PlanePoint> breaks = {}, double tolerance = 1e-10) -> Result<double>;
[[nodiscard]] auto harmonic_measure(const DiscMap& map, PlanePoint x, PlanePoint a, PlanePoint b) -> Result<double>;
```

## Limits

- Only the Laplacian keeps its form under conformal maps.
- Far out in a strip or a half strip digits are lost like exp(pi \|x\| / width).
- The accuracy for a polygon is that of its map; polygons have 3 to 12 vertices, and long thin ones may not converge.
- The outsides are for kernels that stay bounded at infinity.
- `conformal_harmonic` takes at most 50 breaks.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Points outside of the domain or equal ones, a point y that is not on the boundary, sizes that are not positive, openings above 2 pi. |
| `not_converged` | `conformal_harmonic`: the tolerance is not reached. `polygon_map`: the map is not found. |

## Example

The lines below are from the `maps` test in `tests/planar_green_tests.cpp`. They show construction of a map and evaluation of the Green's function.

```cpp
using Z = PlanePoint;
constexpr double kPi = std::numbers::pi;

const Z x{0.4, 0.7};
const Z s{1.1, 0.3};
t.expect(near(green(half_plane_map(), x, s), std::log(std::abs((x - std::conj(s)) / (x - s))) / (2 * kPi)), "half plane");
```

## See also

- [conformal_maps.md](conformal_maps.md)
- [layer_potentials.md](layer_potentials.md)
- [product_green.md](product_green.md)
- [round_green.md](round_green.md)
- [Documentation hub](../Index.md)
