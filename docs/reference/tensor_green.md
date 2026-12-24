# nimblecas.tensor_green

Green tensors of elasticity and of slow flow: Kelvin, Stokes, Brinkman, Oseen, elastic waves, and two half spaces. The functions are in `nimblecas::green`.

## Convention

G_ij(x) is the component i of the displacement or velocity at x for a unit force in the direction j at the origin (or at the source), so that L G = delta I with the operator L that is written at each function. The dimension is the size of x: 2 to 98 where nothing else is said. In the plane the tensors grow like log(r) at infinity, and a constant times I may be added.

### Elastic media

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `ElasticSolid` | A solid with `shear` modulus m > 0 and `poisson` ratio (1/2: incompressible). In two dimensions plane strain; plane stress has poisson / (1 + poisson) instead. | n/a |
| `kelvin_tensor` | Green tensor for -m Laplacian(u) - (lambda + m) grad div u. | -m Laplacian(u) - (lambda + m) grad div u |
| `traction_tensor` | The traction on a surface with unit normal at x for force j at the origin. Over a closed surface around the origin with outward normal, its integral is -I. In 2 and 3 dimensions. For poisson = 1/2 this is the stress of the flow of Stokes. | From elastic media |
| `elastic_wave_tensor` | Green tensor for the same solid with density in time-harmonic motion: L u - density frequency^2 u, outgoing for exp(-i w t). | -m Laplacian(u) - (lambda + m) grad div u - density frequency^2 u |

### Incompressible flow (Stokes, Brinkman, Oseen)

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `stokes_tensor` | Green tensor for -viscosity Laplacian(u) + grad p with div u = 0. | -viscosity Laplacian(u) + grad p |
| `stokes_pressure` | The pressure field p_j = x_j / (area of the unit sphere r^n) for the Stokes flow. | n/a |
| `brinkman_tensor` | Green tensor for -viscosity Laplacian(u) + drag u + grad p with div u = 0, a porous medium or oscillating flow. For small drag the difference of two kernels loses digits like viscosity / (\|drag\| r^2). | -viscosity Laplacian(u) + drag u + grad p |
| `oseen_tensor` | Green tensor for -viscosity Laplacian(u) + density (stream . grad) u + grad p in 2 and 3 dimensions. For a slow stream the digits lost are like viscosity / (density \|stream\| r). | -viscosity Laplacian(u) + density (stream . grad) u + grad p |

### Half spaces

| Name | Purpose |
| :--- | :--- |
| `wall_stokes_tensor` | The flow of Stokes over the wall x_3 = 0 with u = 0 there, for x and source above it (three dimensions). |
| `surface_load_tensor` | The solid x_3 > 0 whose surface is free but for a force at the origin on it: Boussinesq for j = 3 (normal), Cerruti for j = 1, 2 (tangential). |

## Signatures

The declarations from `src/tensor_green/tensor_green.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
using Vector = std::span<const double>;
struct ElasticSolid {
    double shear = 1.0;
    double poisson = 0.25;
};
auto kelvin_tensor(const ElasticSolid& solid, Vector x) -> Result<lti::RealMatrix>;
auto traction_tensor(double poisson, Vector x, Vector normal) -> Result<lti::RealMatrix>;
auto elastic_wave_tensor(const ElasticSolid& solid, double density, double frequency, Vector x) -> Result<ZMatrix>;
auto stokes_tensor(double viscosity, Vector x) -> Result<lti::RealMatrix>;
auto stokes_pressure(Vector x) -> Result<std::vector<double>>;
auto brinkman_tensor(double viscosity, std::complex<double> drag, Vector x) -> Result<ZMatrix>;
auto oseen_tensor(double viscosity, double density, Vector stream, Vector x) -> Result<lti::RealMatrix>;
auto wall_stokes_tensor(double viscosity, Vector x, Vector source) -> Result<lti::RealMatrix>;
auto surface_load_tensor(const ElasticSolid& solid, Vector x) -> Result<lti::RealMatrix>;
```

## Limits

- The dimension is the size of x: 2 to 98; 2 or 3 for `traction_tensor` and `oseen_tensor`, 3 for `wall_stokes_tensor` and `surface_load_tensor`.
- Two dimensions are plane strain; plane stress has poisson / (1 + poisson) instead.
- In the plane the tensors grow like log(r) at infinity, and a constant times I may be added.
- For a small drag `brinkman_tensor` loses digits like viscosity / (\|drag\| r^2), and in the plane `oseen_tensor` for a slow stream like viscosity / (density \|stream\| r).
- There is no tensor for a force inside of a half space with a free surface.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | x = 0, numbers that are not finite, moduli, viscosities or densities that are not positive, Poisson's ratio outside (-1, 1/2], a normal that is no unit vector, a stream or drag of 0, points below the wall or the surface, and other dimensions. |
| `overflow` | A value beyond `double`. |
| `not_implemented` | The functions of Bessel lose their digits. |

## Example

The line below is from `static tensors` in `tests/tensor_green_tests.cpp`. It checks the Stokes tensor in three dimensions on the axis of symmetry.

```cpp
import nimblecas.dense_matrix;

auto is(const Result<RealMatrix>& m, const std::vector<double>& want, double error = 1e-15) -> bool {
    return m.transform([&](const RealMatrix& a) { return a.entries().size() == want.size() && std::ranges::equal(a.entries(), want, [&](double x, double y) { return std::abs(x - y) < error; }); }) == true;
}

constexpr double kPi = std::numbers::pi;

t.expect(is(stokes_tensor(1, std::array{2.0, 0.0, 0.0}), {1 / (8 * kPi), 0, 0, 0, 1 / (16 * kPi), 0, 0, 0, 1 / (16 * kPi)}), "Stokes in space");
```

## See also

- [free_green.md](free_green.md)
- [finite_elements.md](finite_elements.md)
- [product_green.md](product_green.md)
- [Documentation hub](../Index.md)
