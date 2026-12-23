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

## Types

| Name | Meaning |
| :--- | :--- |
| `DecayBranch` | One decay: `from` (the index of the nuclide), `to` (the index of its daughter, or empty when it leaves the network) and `rate`. Used by `decay_network`. |
| `ShellLevel` | `n`, `l` and `twice_j` (twice the total angular momentum). `name()` gives a label such as `1d5/2`. `shell_levels()` lists them in order of filling. |
| `SpinParity` | `twice_spin` (twice the spin) and `parity` (+1 or -1). Returned by `shell_model_ground_state`. |
| `TwoBodyFinal` | `energy_b`, `angle_b`, `energy_recoil` and `angle_recoil` after a two-body reaction. Angles are lab-frame. Returned by `two_body_kinematics`. |
| `Resonance` | `energy`, `width` (the total width G, above 0), `width_in` and `width_out` (each in [0, G]), and `spin_factor` ((2J+1) / ((2s1+1)(2s2+1))). Used by `breit_wigner`. |

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument that is not finite or outside the range in the interface; a reaction below its threshold |
| `not_implemented` | `shell_model_ground_state` for odd Z and odd N |
| `overflow` | more than 500 nuclides; a result beyond the range of double |

## Example

From `tests/nuclear_tests.cpp`: `decay_chain({1, 0, 0.5}, {1, 1.0000001, 3}, 2)` gives
0.13533528323661269, 0.27067053940617054 and 0.10336052834460317.

Copied from `tests/nuclear_tests.cpp`, test `masses`. The `near` helper checks a relative difference:

```cpp
auto near(TestContext& t, double got, double want, double relative, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= relative * std::abs(want), std::format("{}: {}, not {}", what, got, want));
}

near(t, binding_energy(56, 26).value(), 492.26, 0.01, "Fe-56");
near(t, binding_energy(208, 82).value(), 1636.43, 0.01, "Pb-208");
near(t, binding_energy(238, 92).value(), 1801.69, 0.01, "U-238");
t.expect(most_bound_charge(125).value() == 53, "the bottom of the valley at A = 125");
```

Each binding energy is within 1% of the measured value (492.26, 1636.43 and 1801.69 MeV), and the most bound charge at A = 125 is 53.

