# `nimblecas.wave_mechanics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wave_mechanics/wave_mechanics.cppm`, `src/wave_mechanics/wave_mechanics.cpp`

The Schroedinger equation for one particle in one dimension or in a central potential. Units have hbar = 1 and
H = -1/(2 mass) d²/dx² + V. A potential is any function of a real number.

| Group | Functions |
|---|---|
| Bound states | `bound_states`, `radial_bound_states`, `wave_function`, `expectation_value` |
| Known spectra | `finite_well_levels`, `morse_levels`, `poschl_teller_levels`, `hydrogen_level`, `hydrogen_radial`, `oscillator_function` |
| Scattering | `scatter` (transmission and reflection), `phase_shift`, `total_cross_section`, `differential_cross_section` |
| Periodic potentials | `bloch_cosine` |
| Approximations | `wkb_action`, `wkb_level`, `perturbation_series` (any order, one level that is not degenerate) |
| Time | `evolve_wave` (Crank and Nicolson) |

## Method

The potential is replaced by a constant on each step, where the solution is exact. The angle of (psi, psi')
grows with the energy and counts the nodes, so level n is found as the level with n nodes, and near-degenerate
levels are not missed. The result for step sizes h, h/2, h/4, .. is extrapolated to h = 0; `error` is the
difference of the last two values of that table. It is an estimate and not a bound.

For the radial equation the variable is ln r, in which 1/r and the centrifugal term are not singular.

## Limits

- `bound_states` puts walls at a and b. For a particle on the whole line the error of the walls is not in `error`.
- A jump of the potential belongs in `breakpoints`. Otherwise the result converges slowly, and
  `not_converged` is returned after 2^18 steps.
- `phase_shift` needs a potential that is 0 beyond `radius`. It is not for the Coulomb potential.
- `wkb_level` assumes one well. Its error is that of the approximation, except for the oscillator, where it is exact.
- `wkb_action` finds the turning points first and integrates between them, so its error is below `accuracy`, absolute or relative. It samples V at
  256 even places between two breakpoints and closer at their ends, and looks for an extremum between samples. Two extrema closer together than that
  can hide a well: put a breakpoint there.
- `perturbation_series` often diverges as a series; the terms are exact up to rounding.
- One particle, no spin, no magnetic field.

## Types

| Name | Meaning |
|---|---|
| `WaveOptions` | `mass` (default 1), `accuracy` (for an energy, absolute or relative to |energy|, whichever is larger; default 1e-9) and `breakpoints` (points inside the interval where V jumps or has a kink). A breakpoint not listed only slows convergence; it shows up in the error. |
| `BoundState` | `energy` and `error` (an estimate). Returned by the bound-state solver. |
| `WaveFunction` | `x` and `psi`: the grid points and the wave function on them. Returned by `wave_function`. |

## Example

Copied from `tests/wave_mechanics_tests.cpp`, test `levels`, with the helpers `near` and `harmonic`:

```cpp
auto near(TestContext& t, double got, double want, double absolute, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= absolute, std::format("{}: {}, not {}", what, got, want));
}
auto harmonic(double x) -> double { return x * x / 2; }

const auto well = bound_states(harmonic, -10, 10, 6).value();
for (const auto& [n, s] : std::views::zip(std::views::iota(0), well)) {
    near(t, s.energy, n + 0.5, 2e-9, "oscillator");
}
```

The test checks the oscillator's first six levels against the exact values n + 1/2, each within 2e-9. The same test also checks a quartic well, a box, a finite well and a doublet.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument outside the range in the interface; a potential that is not finite in the interval; a degenerate level |
| `not_converged` | the accuracy is not reached |
| `overflow` | a result beyond the range of double, or a well with too many levels |

## Verification

`tests/wave_mechanics_tests.cpp` has closed forms, hand derivations and the published levels of the quartic
oscillator. `tests/fuzz/wave_mechanics_fuzz.cpp` checks changes of units and origin, closed forms, flux, the
optical theorem, the virial theorem and time reversal. Ten planted defects are each caught by it.
