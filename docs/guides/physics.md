# Physics

**Author:** Olumuyiwa Oluwasanmi

The physics modules work in exact symbolic form where a closed form exists, and in numbers with
stated units where it does not. Each reference page gives its units and its honesty boundary.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Clebsch-Gordan, Wigner 3j, 6j and 9j symbols, rotation matrices | `angular_momentum` | `clebsch_gordan`, `wigner_3j`, `wigner_6j` |
| Hamilton's equations, Poisson brackets, Legendre transform | `mechanics` | `hamilton_equations`, `poisson_bracket`, `legendre_transform` |
| Euler-Lagrange equations of a functional | `calcvar` | `euler_lagrange` |
| Orbits: orbital elements to a state vector | `celestial` | `elements_to_state` |
| Bound states and scattering of one particle | `wave_mechanics` | `bound_states` |
| Operator algebra: commutators, creation and annihilation operators | `quantum` | `commutator`, `dagger` |
| Binding energy of a nucleus | `nuclear` | `binding_energy` |
| Thermodynamics from a list of energy levels | `statistical_mechanics` | `canonical_ensemble` |
| Ising model on a square lattice | `statistical_mechanics` | `ising_square` |

## Examples

Clebsch-Gordan coefficient. From `tests/angular_momentum_tests.cpp`, test `coupling`. The helpers
`h(n)` and `i(n)` in that file are `Rational::make(n, 2)` and `Rational::from_int(n)`.

```cpp
import nimblecas.ratpoly.rational;
import nimblecas.angular_momentum;

auto cg = clebsch_gordan(Rational::make(3, 2).value(), Rational::make(1, 2).value(),
                         Rational::from_int(1), Rational::from_int(0),
                         Rational::make(5, 2).value(), Rational::make(1, 2).value());
// The coupling of j1 = 3/2 (m1 = 1/2) with j2 = 1 (m2 = 0) to J = 5/2, M = 1/2.
// The test compares the result with sqrt(3/5).
```

Canonical ensemble. From `tests/statistical_mechanics_tests.cpp`, test `ensembles`, first check.
The two levels have energies 0 and 1 and degeneracy 1, at temperature 1/2.

```cpp
import nimblecas.statistical_mechanics;

const auto two = canonical_ensemble(std::array{EnergyLevel{0, 1}, EnergyLevel{1, 1}}, 0.5).value();
// two.energy is 1 / (e^2 + 1), to the test's tolerance.
```

## Limits

- `angular_momentum`: the arguments are integers or half-integers, given as `Rational`. Phases
  follow Condon and Shortley. An argument that is not a multiple of 1/2, a negative j, or |m| > j is
  `domain_error`.
- `nuclear`: energies and masses are in MeV, lengths in fm, and the constants are those of CODATA
  2022. An argument that is not finite, or outside the stated range, is `domain_error`.
- `wave_mechanics`: units with hbar = 1. The numerical results come with an estimate of their
  error. A result that does not reach the requested accuracy with 2^18 steps is `not_converged`.
- `statistical_mechanics`: a temperature that is not positive and finite is `domain_error`.
  `ising_square` is Onsager's solution for the infinite lattice without a field. It returns
  `overflow` within a relative distance of 1e-12 of the critical temperature. `ising_state_counts`
  is limited to 6 columns and 60 sites. `mean_field_magnetization` is an approximation.
  `second_virial` samples the potential, so a jump has to be listed in `jumps`.
- `mechanics` and `calcvar` are symbolic. A result is an expression, and it is exact.
- `celestial` is symbolic, composed from the engine's own modules.
- `quantum` is an exact operator algebra.
