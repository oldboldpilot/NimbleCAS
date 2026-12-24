# nimblecas.point_interactions

Green functions, transition matrices and bound states of point interactions. The functions are in `nimblecas::green`.

Units with hbar = 1, H = -Delta / (2 m) + centers, and (E - H) G = delta as in nimblecas.particle_kernels: outgoing (retarded) for real E > 0. On the line a center is strength delta(x - a). In two and three dimensions such a product has no meaning, and a center is given by its scattering length a instead: near it psi is a multiple of log(r / a), or of 1 / r - 1 / a. The formula of Krein is exact: G = G0 + sum G0(x, a_i) T_ij G0(a_j, y). E = 0 in one and two dimensions, where G0 has no limit.

### Green functions

| Name | Purpose |
| :--- | :--- |
| `point_green` | (E - H) G = delta for the given centers and energy. |
| `delta_kernel` | Kernel <x\| exp(-tau H) \|y> on the line for one center strength delta(x), for Re tau >= 0 and tau != 0; tau = i t is the propagator. |

### Transition matrices

| Name | Purpose |
| :--- | :--- |
| `point_t_matrix` | T_ij, in the order of the centers; symmetric, not Hermitian. |
| `point_transition` | <out\| T \|in> = the sum of exp(-i out a_i) T_ij exp(i in a_j) for two wave vectors of the same length k > 0, E = k^2 / (2 m). On the line the transmitted amplitude is 1 - i m / k <in\| T \|in>, the reflected one -i m / k <-in\| T \|in>. In space the scattering amplitude is -m / (2 pi) <out\| T \|in>. |

### Bound states

| Name | Purpose |
| :--- | :--- |
| `point_levels` | The levels below 0 in increasing order, with their multiplicity: by the number of negative eigenvalues of T^-1, so that none is missed whose decay length is below about 1e60 times that of the strongest center. |
| `PointInteractions` | Structure with mass and centers with their strengths. |
| `PointInteractions::mass` | Mass > 0. |
| `PointInteractions::centers` | 1 to kMostCenters different points of the same dimension 1, 2 or 3. |
| `PointInteractions::strengths` | One for each center. On the line the strength, attractive below 0. In space the scattering length, of any sign, with a bound state 1 / (2 m a^2) below 0 for a > 0. In the plane it is > 0, and there is always a bound state. A center with the strength 0, or the length 0 in space, does nothing. |
| `kMostCenters` | Constant 64. |

## Signatures

The declarations from `src/point_interactions/point_interactions.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
inline constexpr std::size_t kMostCenters = 64;

struct PointInteractions {
    double mass = 1.0;
    std::vector<std::vector<double>> centers;
    std::vector<double> strengths;
};

auto point_green(const PointInteractions& p, std::complex<double> energy, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;

auto point_t_matrix(const PointInteractions& p, std::complex<double> energy) -> Result<DenseMatrix>;

auto point_levels(const PointInteractions& p) -> Result<std::vector<double>>;

auto point_transition(const PointInteractions& p, std::span<const double> out, std::span<const double> in) -> Result<std::complex<double>>;

auto delta_kernel(double mass, double strength, std::complex<double> tau, double x, double y) -> Result<std::complex<double>>;
```

## Limits

- `kMostCenters` is 64.
- `PointInteractions.mass` is > 0.
- `PointInteractions.centers` has 1 to 64 different points of the same dimension 1, 2 or 3.
- On the line a center is strength delta(x - a), attractive below 0. In space the scattering length a, of any sign, with a bound state 1 / (2 m a^2) below 0 for a > 0. In the plane it is > 0, and there is always a bound state. A center with the strength 0, or the length 0 in space, does nothing.
- `point_levels`: none is missed whose decay length is below about 1e60 times that of the strongest center.
- The arithmetic has 512 bits, so nearly equal centers and energies near 0 or near a level cost no digits.
- `point_transition`: domain_error when the lengths differ by more than 1e-12 of them.
- `delta_kernel`: Re tau >= 0 and tau != 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite. At a level. Where the kernel is infinite. E = 0 in one and two dimensions, where G0 has no limit. `point_transition`: the lengths differ by more than 1e-12 of them. `delta_kernel`: tau = 0 or Re tau < 0. |
| `overflow` | A value beyond double. |

## Example

The check below is from `levels` in `tests/point_interactions_tests.cpp`. It checks the bound states of two equal wells on the line.

```cpp
auto are(const Result<std::vector<double>>& got, const std::vector<double>& want, double error = 4e-15) -> bool {
    return got.transform([&](const std::vector<double>& v) { return std::ranges::equal(v, want, [&](double a, double b) { return std::abs(a - b) <= error * std::abs(b); }); }) == true;
}

    t.expect(are(point_levels({.centers = {{0}, {1.5}}, .strengths = {-2, -2}}), {-2.1785076640142476256, -1.7690044734579179504}), "two wells");
```

## See also

- [particle_kernels.md](particle_kernels.md)
- [free_green.md](free_green.md)
- [wave_mechanics.md](wave_mechanics.md)
- [Documentation hub](../Index.md)
