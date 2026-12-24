# nimblecas.particle_kernels

Green functions of one quantum particle in the potential of an oscillator and of Coulomb. The functions are in `nimblecas::green`.

Units with hbar = 1, H = -Delta / (2 m) + V. Kernels of time are <x| exp(-tau H) |y> for Re tau >= 0: tau = i t is the propagator for the time t of either sign, tau = beta the density matrix, not normalized. Green functions of energy are those of the physicists, (E - H) G = delta. For real E > 0 they are outgoing, the limit E + i 0 (retarded); the advanced one is the conjugate.

### Oscillator

| Name | Purpose |
| :--- | :--- |
| `mehler_kernel` | <x\| exp(-tau H) \|y> for V = m frequency^2 x^2 / 2 in 1 to 100 dimensions, also for complex tau. In real time the phase falls by pi / 2 for each dimension with every half period. |

### Coulomb

| Name | Purpose |
| :--- | :--- |
| `coulomb_green` | (E - H)^-1 for V = -charge / r in three dimensions, attractive for charge > 0, for all complex E, E = 0 too. |
| `coulomb_radial_green` | The part of `coulomb_green` with the angular number l, for the functions r psi: G is the sum over l of (2 l + 1) / (4 pi r s) g_l(r, s) P_l(cos angle). |

## Signatures

The declarations from `src/particle_kernels/particle_kernels.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
auto mehler_kernel(double mass, double frequency, std::complex<double> tau, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;

auto coulomb_green(double charge, double mass, std::complex<double> energy, const std::array<double, 3>& x, const std::array<double, 3>& y) -> Result<std::complex<double>>;

auto coulomb_radial_green(double charge, double mass, int l, std::complex<double> energy, double r, double s) -> Result<std::complex<double>>;
```

## Limits

- `mehler_kernel`: 1 to 100 dimensions, frequency >= 0; 0 is the free particle.
- `coulomb_radial_green`: angular numbers from 0 to 1000.
- E = 0 is no eigenvalue of the Coulomb potential, and is computed on its own.
- The functions of Whittaker have 512 bits, which are not enough for \|charge m / sqrt(2 m E)\| beyond some hundreds.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, where the kernel is infinite, and at an eigenvalue. `mehler_kernel`: tau = 0 and every half period of real time, where the kernel is a delta function. `coulomb_green`: x = y, and the levels E = -m charge^2 / (2 n^2). |
| `overflow` | A value beyond double. |
| `not_implemented` | `coulomb_green`, `coulomb_radial_green`: the functions of Whittaker lose their digits in 512 bits. |

## Example

The test below is from `oscillator` in `tests/particle_kernels_tests.cpp`. It checks the kernel for the oscillator in one dimension with complex time.

```cpp
using Z = std::complex<double>;

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

auto line(double m, double w, Z tau, double x, double y) -> Result<Z> { return mehler_kernel(m, w, tau, std::array{x}, std::array{y}); }

t.expect(near(line(1.5, 0.75, {0.5, 0.25}, 0.5, -1.25), {0.00026979894287963206104, 0.015104516376926979654}), "a complex time");
```

## See also

- [free_green.md](free_green.md)
- [singular_green.md](singular_green.md)
- [coulomb_functions.md](coulomb_functions.md)
- [wave_mechanics.md](wave_mechanics.md)
- [Documentation hub](../Index.md)
