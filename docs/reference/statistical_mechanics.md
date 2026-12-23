# `nimblecas.statistical_mechanics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/statistical_mechanics/statistical_mechanics.cppm`, `src/statistical_mechanics/statistical_mechanics.cpp`

Statistical mechanics in equilibrium. Temperatures are energies (k_B = 1); entropies and heat capacities are
pure numbers. `thermal_wavelength` alone takes SI units.

| Group | Functions |
|---|---|
| Ensembles | `canonical_ensemble` (any list of levels), `oscillator_ensemble`, `rotor_ensemble`, `symbolic_thermodynamics` (exact, from ln Z as an expression) |
| Gases | `thermal_wavelength`, `sackur_tetrode`, `fermi_gas`, `bose_gas`, `second_virial` (any potential), `lennard_jones_virial` |
| Solids | `einstein_heat_capacity`, `debye_heat_capacity` |
| Spins | `ising_chain`, `ising_ring_log_partition`, `ising_square`, `ising_critical_temperature`, `ising_state_counts` (exact), `mean_field_magnetization` |

## Limits

- `second_virial` samples the potential. A jump of the potential has to be listed in `jumps`: a narrow
  feature that is not listed can be missed without an error.
- `ising_square` is Onsager's solution for the infinite lattice without a field. It returns `overflow` within
  a relative distance of 1e-12 of the critical temperature, where the heat capacity diverges.
- `ising_state_counts` enumerates by rows: at most 6 columns and 60 sites. The partition function at any
  temperature is the sum of count(k) exp(-(2k - bonds) J / T).
- `mean_field_magnetization` is an approximation. For the square lattice (4 neighbours) its critical
  temperature is 4J, and the exact one is 2.269J.
- `fermi_gas` and `bose_gas` are ideal, in three dimensions, not relativistic. The Fermi gas has a lower limit
  of T / T_F = 1e-3.

## Errors

| Error | When |
|---|---|
| `domain_error` | a temperature that is not positive and finite; an argument outside the range in the interface |
| `overflow` | the critical point; a lattice that is too large; a result beyond the range of double |
| `not_implemented` | `rotor_ensemble` above T / B = 1e8 |
| `not_converged` | `second_virial` when the accuracy 1e-8 is not reached |

## Verification

`tests/statistical_mechanics_tests.cpp` compares with mpmath integrals of the definitions, the measured
entropy of helium and hand derivations. `tests/fuzz/statistical_mechanics_fuzz.cpp` checks each closed form
against a sum over states or levels, thermodynamic derivatives, and the duality of the square lattice.
