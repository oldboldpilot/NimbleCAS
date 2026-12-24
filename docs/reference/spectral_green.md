# nimblecas.spectral_green

Green functions of many particles in equilibrium: spectral functions, densities of states, sums over the frequencies of Matsubara, and components in the Keldysh formalism. The functions are in `nimblecas::green`.

## Convention

Units with hbar = k_B = 1, energies measured from the chemical potential. For operators c with [c, c^dagger] = 1 (bose) or {c, c^dagger} = 1 (fermi):
- retarded(t) = -i theta(t) <[c(t), c^dagger]>, which is the integral of A(e) / (w + i 0 - e) de, with A the spectral function -Im retarded / pi and the integral over A equal to 1.
- greater(t) = -i <c(t) c^dagger>, lesser(t) = -i <c^dagger c(t)> for bosons and +i <c^dagger c(t)> for fermions.
- In imaginary time G(tau) = -<T c(tau) c^dagger> = T sum_{n} exp(-i w_n tau) G(i w_n), where w_n = (2 n + 1) pi T for fermions and 2 n pi T for bosons.

Transforms in time are integrals of exp(i w t) G(t) dt. Books with A = -2 Im retarded have 2 pi times this A. The fields of nimblecas.field_propagators have a different convention, using the operator d^2/dt^2 + E^2.

By the fluctuation-dissipation theorem, greater / lesser = -+exp(w / T) for fermions and bosons. keldysh = greater + lesser, feynman = retarded + lesser (ordered in time), and dyson = lesser - advanced (opposite order).

### Statistics and frequencies

| Name | Purpose |
| :--- | :--- |
| `Statistics` | Enumeration: fermi, bose. |
| `occupation` | The Fermi-Dirac or Bose-Einstein distribution 1 / (exp(energy / temperature) +- 1). |
| `matsubara_frequency` | The n-th Matsubara frequency (2 n + 1) pi T for fermions and 2 n pi T for bosons. |

### Poles and sums

| Name | Purpose |
| :--- | :--- |
| `GreenPole` | weight / (z - energy)^order. Members `energy`, `weight` (1 by default) and `order` (1 to 20, 1 by default). |
| `pole_green` | The Green function as a sum of poles evaluated at z. |
| `matsubara_sum` | T times the sum over all n of exp(i w_n 0+) R(i w_n), where R is the sum of the poles. The factor is relevant only when R falls like 1 / z, giving the occupation for fermions and -1 times it for bosons. |
| `matsubara_time` | T times the sum of exp(-i w_n tau) R(i w_n) for 0 < tau < 1 / T. |

### Spectral functions

| Name | Purpose |
| :--- | :--- |
| `Spectrum` | The function `density` on [`from`, `to`], which may be infinite. `breakpoints`: the points inside where it is not smooth, and each peak when the range is infinite. Singularities that can be integrated are allowed there and at the ends. |
| `green_of_spectrum` | The integral of A(e) / (z - e). For real z the retarded function: the principal value (the relation of Kramers and Kronig) and -i pi A(z). |
| `time_of_spectrum` | G(tau) = -integral of A(e) exp(-e tau) / (1 +- exp(-e / T)) for 0 < tau < 1 / T. |
| `free_density_of_states` | A free particle with E = k^2 / (2 m): states for each unit of energy and of volume in d dimensions (1 to 100), without spin; 0 below E = 0. |

### Components in equilibrium

| Name | Purpose |
| :--- | :--- |
| `EquilibriumComponents` | The members `retarded`, `advanced`, `greater`, `lesser`, `keldysh`, `feynman`, `dyson`, as defined above. |
| `equilibrium_components` | The seven components computed from the retarded function at real frequency w. |

## Signatures

The declarations from `src/spectral_green/spectral_green.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
enum class Statistics : std::uint8_t { fermi, bose };

auto occupation(Statistics kind, double energy, double temperature) -> Result<double>;
auto matsubara_frequency(Statistics kind, std::int64_t n, double temperature) -> Result<double>;

struct GreenPole {
    std::complex<double> energy;
    std::complex<double> weight = 1.0;
    int order = 1;
};
auto pole_green(std::span<const GreenPole> poles, std::complex<double> z) -> Result<std::complex<double>>;
auto matsubara_sum(std::span<const GreenPole> poles, Statistics kind, double temperature) -> Result<std::complex<double>>;
auto matsubara_time(std::span<const GreenPole> poles, Statistics kind, double temperature, double tau) -> Result<std::complex<double>>;

struct Spectrum {
    std::function<double(double)> density;
    double from = -1.0;
    double to = 1.0;
    std::vector<double> breakpoints = {};
};
auto green_of_spectrum(const Spectrum& a, std::complex<double> z) -> Result<std::complex<double>>;
auto time_of_spectrum(const Spectrum& a, Statistics kind, double temperature, double tau) -> Result<double>;

auto free_density_of_states(int dimension, double mass, double energy) -> Result<double>;

struct EquilibriumComponents {
    std::complex<double> retarded;
    std::complex<double> advanced;
    std::complex<double> greater;
    std::complex<double> lesser;
    std::complex<double> keldysh;
    std::complex<double> feynman;
    std::complex<double> dyson;
};
auto equilibrium_components(Statistics kind, std::complex<double> retarded, double w, double temperature) -> Result<EquilibriumComponents>;
```

## Limits

- `green_of_spectrum` has a relative error of about 1e-9 for any distance of z from the axis, but 1e-7 when the density is infinite at an end or a breakpoint other than 0.
- `time_of_spectrum`: for bosons the density has to vanish at e = 0.
- Orders of poles from 1 to 20; `free_density_of_states` in 1 to 100 dimensions.
- `occupation` and `equilibrium_components` take the temperature 0 as a limit; the sums over frequencies need a temperature > 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, and where the value is infinite. `occupation`: bosons at the energy 0. `matsubara_sum`, `matsubara_time`: a pole at one of the frequencies. `green_of_spectrum`: real z at an end or a breakpoint. `free_density_of_states`: energy 0 in one and two dimensions. `equilibrium_components`: bosons at w = 0. |
| `not_converged` | `green_of_spectrum`, `time_of_spectrum`: an integral does not reach its accuracy. |
| `overflow` | A value beyond double. |

## Example

The check below is from `sums` in `tests/spectral_green_tests.cpp`. It checks that the sum of poles at +-E with weights -+1 / (2 E) gives tanh(E / 2 T) / (2 E) for fermions and coth for bosons.

```cpp
const std::array pair{GreenPole{.energy = 2, .weight = -0.25}, GreenPole{.energy = -2, .weight = 0.25}};
t.expect(near(matsubara_sum(pair, bose, 0.5), 0.25 / std::tanh(2.0)) && near(matsubara_sum(pair, fermi, 0.5), 0.25 * std::tanh(2.0)), "coth and tanh");
```

## See also

- [matsubara_sums.md](matsubara_sums.md)
- [field_propagators.md](field_propagators.md)
- [quadrature.md](quadrature.md)
- [Documentation hub](../Index.md)
