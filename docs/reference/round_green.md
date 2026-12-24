# nimblecas.round_green

Green functions on round domains: disc, ball, their outsides, annulus and shell, wedge, cylinder, the surface of a sphere, clamped plates. The functions are in
`nimblecas::green`. G = 0 at infinity; waves are outgoing for exp(-i w t), with sigma = -k^2.

## Convention

(-Delta + sigma) G(x, s) = delta(x - s) with the conditions of the domain in x. For the clamped plates Delta^2 G = delta.

## Method

The kernel in all of space plus the reflection at the boundary as a series over angular numbers (nimblecas.singular_green), whose terms fall like (|x| |s| / R^2)^l, or like the inverse outside; next to the boundary it takes many terms. For sigma = 0 there are closed forms for the ball and its outside.

### Balls and shells

| Name | Purpose |
| :--- | :--- |
| `RoundDomain` | Inner and outer radii (inner = 0 is a ball, outer = infinity the outside) in 2 to 20 dimensions, with boundary conditions at each. |
| `round_green` | The Green function for (-Delta + sigma) on a ball, shell, annulus, or outside. |
| `round_poisson_kernel` | The kernel that carries boundary data at y to x: -dG/dn for the kind value, G for the others. |
| `round_heat_kernel` | The heat kernel for d/dt - Delta from round_green for 24 values of sigma on a parabola in the complex plane. |

### Clamped plates

| Name | Purpose |
| :--- | :--- |
| `clamped_ball_green` | Green function for Delta^2 with u = du/dn = 0 for \|x\| < radius. |
| `clamped_half_space_green` | Green function for Delta^2 with u = du/dn = 0 for the half space where the last coordinate is above 0. |

### Wedge

| Name | Purpose |
| :--- | :--- |
| `Wedge` | Opening angle in (0, 2 pi], with end conditions (value or slope) at angle 0 and at the opening. |
| `WedgePoint` | Polar coordinates r > 0 and 0 < angle < opening. |
| `wedge_green` | Green function for (-Delta + sigma) on a wedge, optionally times a line for a point with a height. |
| `wedge_heat_kernel` | Heat kernel for d/dt - Delta on a wedge. |

### Cylinder and sphere

| Name | Purpose |
| :--- | :--- |
| `cylinder_green` | Green function for (-Delta + sigma) on a disc, annulus or the outside of a disc times a factor for the third coordinate: a line, a half line, an interval or a circle. |
| `sphere_surface_green` | Green function for -Laplace-Beltrami + sigma on the sphere of a radius, for two points at an angle. |

## Signatures

The declarations from `src/round_green/round_green.cppm`, in the namespace `nimblecas::green`. The types are in the tables above.

```cpp declaration
auto round_green(const RoundDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;
auto round_poisson_kernel(const RoundDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;
auto round_heat_kernel(const RoundDomain& domain, double t, std::span<const double> x, std::span<const double> s) -> Result<double>;
auto clamped_ball_green(double radius, std::span<const double> x, std::span<const double> s) -> Result<double>;
auto clamped_half_space_green(std::span<const double> x, std::span<const double> s) -> Result<double>;
auto wedge_green(const Wedge& wedge, std::complex<double> sigma, const WedgePoint& x, const WedgePoint& s, std::optional<double> height = std::nullopt) -> Result<std::complex<double>>;
auto wedge_heat_kernel(const Wedge& wedge, double t, const WedgePoint& x, const WedgePoint& s) -> Result<double>;
auto cylinder_green(const RoundDomain& section, const DomainFactor& height, std::complex<double> sigma, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;
auto sphere_surface_green(double radius, std::complex<double> sigma, double angle) -> Result<std::complex<double>>;
```

## Limits

- 2 to 20 dimensions for balls, shells and clamped domains.
- The series takes at most 3000 angular numbers, whose terms fall like (\|x\| \|s\| / R^2)^l or like the inverse outside: two points close to the boundary and to each other are out of reach, except for sigma = 0 in a ball or outside of it with u = 0, and with du/dn = 0 in a disc or a ball of three dimensions.
- For sigma = 0 with du/dn = 0 on all of the boundary the kernel is the generalized one with the mean 0; outside of a disc with du/dn = 0 there is none.
- `round_heat_kernel` has an absolute error of about 1e-10 of the kernel in all of space at its maximum.
- Wedges have an opening up to 2 pi and no films; for sigma = 0 in the plane with du/dn = 0 on both sides a constant is left open.
- `cylinder_green` has no films on the third coordinate, and for an unbounded one it needs Re sigma >= 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Sizes that do not agree, points outside, x = s, sigma at an eigenvalue, and `round_poisson_kernel` for a point y that is not on the boundary. |
| `not_converged` | More than 3000 angular numbers. `cylinder_green` with a bounded third coordinate: more than about a million terms, so waves with k^2 length radius / pi in the order of 1e6. |
| `not_implemented` | `cylinder_green`: an unbounded third coordinate with Re sigma < 0. \|sigma\|^(1/2) times the size of the domain above 100000, and where the functions of Bessel lose their digits. |
| `overflow` | A value beyond `double`. |

## Example

The line below is from `balls` in `tests/round_green_tests.cpp`. It checks that the Green function in a 3D ball of radius 2 near the axis matches the formula with images.

```cpp
using Z = std::complex<double>;

auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }

using Point = std::vector<double>;
constexpr double kPi = std::numbers::pi;

t.expect(near(round_green({.dimension = 3, .outer = 2}, 0, Point{0.5, 0, 0}, Point{-1.5, 0, 0}), (0.5 - 2 / 4.75) / (4 * kPi)) && near(round_green({.dimension = 3, .inner = 2}, 0, Point{4, 0, 0}, Point{3, 0, 0}), (1 - 2.0 / 8) / (4 * kPi)) && near(round_green({.dimension = 2, .inner = 2}, 0, Point{4, 0}, Point{3, 0}), std::log(8.0 / 2) / (2 * kPi)), "images in circles and spheres");
```

## See also

- [free_green.md](free_green.md)
- [singular_green.md](singular_green.md)
- [product_green.md](product_green.md)
- [planar_green.md](planar_green.md)
- [layer_potentials.md](layer_potentials.md)
- [Documentation hub](../Index.md)
