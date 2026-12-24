# nimblecas.product_green

Green functions on products of lines, half lines, intervals and circles. The functions are in
`nimblecas::green`. Waves are outgoing for exp(-i w t): sigma = -k^2 without a further sign.

## Convention

(-Delta + sigma) G(x, s) = delta(x - s) and (d/dt - Delta) K = 0 with K = delta(x - s) at t = 0, both with the conditions of the domain in x.

## Method

K is the product of the kernels of the factors, each by images for short times and by eigenfunctions for long ones. G is the integral of exp(-sigma t) K over the time, by Gauss rules in log t; for other sigma than those with |Im| <= Re, the times above some T are taken as the sum over the eigenfunctions instead (Ewald's method), which continues the integral. So the values keep about 12 digits for x next to s as well as far away.

### Domains

| Name | Purpose |
| :--- | :--- |
| `EndCondition` | u = 0 (value), du/dn = 0 (slope), or du/dn + film u = 0 (film) with film > 0 and the normal outward. |
| `DomainEnd` | An end condition and optionally a film coefficient. |
| `WholeLine` | The domain is the entire line. |
| `HalfLine` | The domain is x > 0. |
| `Interval` | The domain is 0 < x < length. |
| `PeriodicLine` | The domain is a circle of given length. |
| `DomainFactor` | A variant holding one of the above four domain types for one coordinate. |
| `ProductDomain` | 1 to 6 factors, one for each coordinate. |
| `has_zero_mode` | Whether constants are eigenfunctions for 0: every factor has only ends of the kind slope, or is periodic. |
| `ImageSource` | A point, weight, and distance of an image of the source. |

### Kernels

| Name | Purpose |
| :--- | :--- |
| `SourceAxis` | A coordinate of s in which the derivative is taken; none by default. |
| `product_heat_kernel` | The kernel of d/dt - Delta for t > 0; for a diffusivity D take D t. |
| `KernelBounds` | Lower and upper bounds on the heat kernel. |
| `dirichlet_heat_bounds` | Bounds for conditions u = 0 in any domain in n dimensions: 0 <= K <= upper and K >= lower (the kernel in all of space less the most that it reaches at the boundary up to the time t by the principle of the maximum). |
| `product_green` | The Green function for -Delta + sigma with any complex sigma. |
| `product_green_power` | The Green function for (-Delta + sigma)^power where sigma >= 0 and 0 < power <= 100. |
| `product_wave` | The field of a source q(t) at s for the medium of wave_free in 1 to 3 dimensions, by the images that can have reached x. |
| `product_schroedinger` | The kernel for d/dt - i a Delta on lines and half lines. |

### Solutions

| Name | Purpose |
| :--- | :--- |
| `DomainFace` | The part of the boundary where the coordinate axis is 0, or its length. |
| `BoundaryData` | A function that gives u for the kind value, du/dn for slope, or du/dn + film u for film on a face. |
| `DomainFunction` | A function on the domain. |
| `product_poisson_kernel` | The kernel that carries boundary data at y inside: -dG/dn for the kind value, G for the others. |
| `DomainSolution` | A solution value and a defect (the integral of the source and of the boundary data when there is a zero mode). |
| `solve_on_product` | The solution to -Delta u + sigma u = f with boundary data, sigma >= 0, in 1 to 3 dimensions. |
| `HeatData` | An initial state, source, and boundary data for the heat equation. |
| `heat_on_product` | The solution to du/dt - diffusivity Delta u = source with an initial state and boundary data (Duhamel's principle). |

## Signatures

The declarations from `src/product_green/product_green.cppm`, in the namespace `nimblecas::green`. The types are in the tables above.

```cpp declaration
auto has_zero_mode(const ProductDomain& domain) -> bool;
auto image_sources(const ProductDomain& domain, std::span<const double> x, std::span<const double> s, double radius) -> Result<std::vector<ImageSource>>;
auto product_heat_kernel(const ProductDomain& domain, double t, std::span<const double> x, std::span<const double> s, SourceAxis axis = std::nullopt) -> Result<double>;
auto dirichlet_heat_bounds(int dimension, double t, double distance, double depth) -> Result<KernelBounds>;
auto product_green(const ProductDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> s, SourceAxis axis = std::nullopt) -> Result<std::complex<double>>;
auto product_green_power(const ProductDomain& domain, double power, double sigma, std::span<const double> x, std::span<const double> s) -> Result<double>;
auto product_wave(const ProductDomain& domain, const WaveMedium& medium, const std::function<double(double)>& q, double t, std::span<const double> x, std::span<const double> s) -> Result<double>;
auto product_schroedinger(const ProductDomain& domain, double a, double t, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;
auto product_poisson_kernel(const ProductDomain& domain, std::complex<double> sigma, std::span<const double> x, const DomainFace& face, std::span<const double> y) -> Result<std::complex<double>>;
auto solve_on_product(const ProductDomain& domain, double sigma, const DomainFunction& f, const BoundaryData& g, std::span<const double> x) -> Result<DomainSolution>;
auto heat_on_product(const ProductDomain& domain, double diffusivity, const HeatData& data, double t, std::span<const double> x) -> Result<double>;
```

## Limits

- 1 to 6 factors; `product_wave` and the solutions 1 to 3.
- For sigma = 0 where nothing decays (the line, the plane, a half plane or a slab with du/dn = 0) a constant is left open; it is the one for which all of space has -r / 2 and -log(r) / (2 pi), and each image counts with these.
- On a bounded domain with a zero mode and sigma = 0 the kernel is the generalized one with the mean 0: -Delta G = delta(x - s) - 1 / volume.
- Images exist for ends of the kinds value and slope and for periodic factors, not for films; waves with a film on a half line are not implemented.
- On an interval the kernel of Schroedinger is no function: `product_schroedinger` is for lines and half lines.
- The solutions use 40 points for each coordinate at each time: for functions that are smooth on the scale of the domain.
- Up to 200000 eigenfunctions and a million images.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Sizes that do not agree, points outside, x = s where the kernel is infinite, sigma at an eigenvalue or at the lower end of a continuous spectrum, an integral over the time that does not end, a solution where nothing decays. |
| `not_implemented` | Waves with a film condition on a half line. |
| `not_converged` | An integral that does not end, or more than 200000 eigenfunctions. |
| `overflow` | A value beyond `double`, or more than a million images. |

## Example

The line below is from `bounded` in `tests/product_green_tests.cpp`. It checks the value in the middle of the solution of -Delta u = 1 on a square with u = 0 on its boundary.

```cpp
using Z = std::complex<double>;

constexpr DomainEnd kValue{};
auto near(const Result<Z>& got, Z want, double error = 1e-13) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }
auto near(const Result<double>& got, double want, double error = 1e-13) -> bool { return near(got.transform([](double v) { return Z{v}; }), Z{want}, error); }

const ProductDomain square{Interval{1.0, kValue, kValue}, Interval{1.0, kValue, kValue}};

using Point = std::vector<double>;

t.expect(near(solve_on_product(square, 0, [](std::span<const double>) { return 1.0; }, {}, Point{0.5, 0.5}).transform([](const DomainSolution& v) { return v.value; }), 0.07367135328, 1e-8), "a loaded membrane");
```

## See also

- [free_green.md](free_green.md)
- [round_green.md](round_green.md)
- [planar_green.md](planar_green.md)
- [layer_potentials.md](layer_potentials.md)
- [pde_separation.md](pde_separation.md)
- [Documentation hub](../Index.md)
