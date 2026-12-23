# `nimblecas.nuclear` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/nuclear/nuclear.cppm`, `src/nuclear/nuclear.cpp`

Nuclear physics as numerical functions. Energies and masses are in MeV, lengths in fm, cross sections in
fm^2 (1 fm^2 = 10 mb), angles in radians. Constants are those of CODATA 2022 (`nuclear_constants`).

| Group | Functions |
|---|---|
| Masses | `binding_energy`, `nuclear_mass`, `most_bound_charge`, `nuclear_radius` |
| Decay | `decay_network` for any network, `decay_chain` for a linear chain |
| Shell model | `shell_levels`, `is_magic`, `shell_model_ground_state` |
| Reactions | `q_value`, `threshold_energy`, `two_body_kinematics` (relativistic), `coulomb_barrier`, `gamow_factor` |
| Cross sections | `rutherford_cross_section`, `mott_cross_section`, `klein_nishina`, `klein_nishina_total`, `compton_energy`, `breit_wigner` |

## Models and their limits

- `binding_energy` is the liquid-drop formula with fitted coefficients (`MassFormula`). It is within 1 % of
  the measured value for Fe-56, Pb-208 and U-238. It has no shell effects.
- `shell_model_ground_state` is the extreme single-particle model. It fails for deformed nuclei.
- `mott_cross_section` is of first order in Z times the fine-structure constant, for a point charge.
- `breit_wigner` has constant widths and one level.

## Decay

The textbook solution of Bateman divides by differences of rates and fails when two are close. Here the
matrix exponential is a sum of positive terms, so equal rates, cycles and very different rates need no
special treatment, and small amounts are accurate relative to themselves. At most 500 nuclides; the work
grows with the cube of their number.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument that is not finite or outside the range in the interface; a reaction below its threshold |
| `not_implemented` | `shell_model_ground_state` for odd Z and odd N |
| `overflow` | more than 500 nuclides; a result beyond the range of double |

## Example

From `tests/nuclear_tests.cpp`: `decay_chain({1, 0, 0.5}, {1, 1.0000001, 3}, 2)` gives
0.13533528323661269, 0.27067053940617054 and 0.10336052834460317.
