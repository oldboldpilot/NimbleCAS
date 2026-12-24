# nimblecas.field_propagators

Propagators of a free real scalar field: retarded, advanced, of Feynman, Dyson, Wightman and Keldysh, in the vacuum and at a temperature. The functions are in `nimblecas::green`.

## Convention

Units with hbar = c = k_B = 1, the metric (+, -, ..), and all propagators for the same operator L = d^2/dt^2 - Delta + m^2, with phi the field at (t, x) and phi_0 at the origin:
- greater = i <phi phi_0>
- lesser = i <phi_0 phi>
- keldysh = greater + lesser, L G = 0
- retarded = theta(t) (greater - lesser), L G = delta
- advanced = -theta(-t) (greater - lesser), L G = delta
- feynman = theta(t) greater + theta(-t) lesser, L G = delta
- dyson = theta(-t) greater + theta(t) lesser, L G = -delta

So keldysh = feynman + dyson, and feynman - dyson = retarded + advanced. Books that write Delta_F or D_F = <T phi phi_0> have feynman / i, and those with the operator -L the other sign. `nimblecas.free_green` has the retarded one of media with damping.

Transforms: G(w) is the integral of exp(i w t) G(t) dt, and of exp(-i k x) in space.

### One-particle modes

| Name | Purpose |
| :--- | :--- |
| `Propagator` | Enumeration: retarded, advanced, feynman, dyson, greater, lesser, keldysh. |
| `mode_propagator` | For one wave number k with the energy E = sqrt(k^2 + m^2) > 0: greater is i ((1 + n) exp(-i E t) + n exp(i E t)) / (2 E) with the number n of Bose. |
| `PropagatorLines` | principal + at_energy delta(w - E) + at_minus_energy delta(w + E). |
| `PropagatorLines::principal` | 1 / (E^2 - w^2), -1 times that for dyson and 0 for greater, lesser and keldysh, to be integrated as a principal value. |
| `PropagatorLines::at_energy`, `PropagatorLines::at_minus_energy` | The factors of delta(w - E) and delta(w + E). |
| `propagator_lines` | The transform of `mode_propagator` at the frequency w. |

### Space and time

| Name | Purpose |
| :--- | :--- |
| `ConeValue` | value + shell delta(\|t\| - r). |
| `ConeValue::shell` | 0 but in three dimensions; for r = 0 it is left out. |
| `ConeValue::value` | The rest. In three dimensions its singularity at \|t\| = r is a principal value. |
| `field_propagator` | At the time t and the distance r in 1 to 3 dimensions of space. |

## Signatures

The declarations from `src/field_propagators/field_propagators.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
enum class Propagator : std::uint8_t { retarded, advanced, feynman, dyson, greater, lesser, keldysh };

auto mode_propagator(Propagator which, double energy, double t, double temperature = 0.0) -> Result<std::complex<double>>;

struct PropagatorLines {
    double principal = 0.0;
    std::complex<double> at_energy;
    std::complex<double> at_minus_energy;
};
auto propagator_lines(Propagator which, double energy, double w, double temperature = 0.0) -> Result<PropagatorLines>;

struct ConeValue {
    double shell = 0.0;
    std::complex<double> value;
};
auto field_propagator(Propagator which, int dimension, double mass, double t, double r, double temperature = 0.0) -> Result<ConeValue>;
```

## Limits

- 1 to 3 dimensions of space, r >= 0, temperature >= 0.
- Without mass all but retarded and advanced are infinite in one dimension, and at a temperature > 0 in two dimensions, because of the long waves.
- A temperature > 0 is a sum over images in imaginary time, at most 4000 of them: not enough when mass / temperature is below about 0.01. Without mass in three dimensions there is a closed form.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, and where the value is infinite. `propagator_lines`: w = +-E for retarded, advanced, feynman and dyson. `field_propagator`: \|t\| = r, and without mass the cases named in Limits. |
| `not_converged` | `field_propagator`: a temperature > 0 that needs more than 4000 images. |
| `overflow` | A value beyond double. |

## Example

The check "no mass" of the test `vacuum` in `tests/field_propagators_tests.cpp`: at t = 2, r = 1 and at t = 1, r = 2.

```cpp
using Z = std::complex<double>;

constexpr Z kI{0.0, 1.0};
constexpr double kPi = std::numbers::pi;

t.expect(near(value(field_propagator(feynman, 3, 0, 2, 1)), -kI / (12 * kPi * kPi)) && near(value(field_propagator(feynman, 2, 0, 1, 2)), kI / (4 * kPi * std::sqrt(3.0))) && near(value(field_propagator(retarded, 1, 0, 2, 1)), 0.5) && near(value(field_propagator(retarded, 2, 0, 2, 1)), 1 / (2 * kPi * std::sqrt(3.0))), "no mass");
```

## See also

- [free_green.md](free_green.md)
- [spectral_green.md](spectral_green.md)
- [particle_kernels.md](particle_kernels.md)
- [Documentation hub](../Index.md)
