# `nimblecas.mixtures` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mixtures/mixtures.cppm`

Mixtures: activity coefficients, vapour-liquid equilibrium at low pressure, fugacities from a cubic equation, and
chemical equilibrium of gases. The calculations are numerical, in double precision, for 1 to 50 components. The
parameters of a model are not checked against any substance.

References: Smith, Van Ness and Abbott, Introduction to Chemical Engineering Thermodynamics (7th edition); Poling,
Prausnitz and O'Connell, The Properties of Gases and Liquids (5th edition); Michelsen, Fluid Phase Equilibria 9
(1982) 1 and 21; Gordon and McBride, NASA RP-1311 (1994).

| Group | Name | What it is |
|---|---|---|
| Activity | `ValueTable` | A table of `double` values, with rows of equal length |
| Activity | `ActivityForm` | The forms `ideal`, `margules` (two components), `van_laar` (two components), `wilson`, `nrtl` and `uniquac` |
| Activity | `ActivityModel` | `form`, the `interaction` table (A, Lambda or tau), `nonrandomness` (0.3 by default), and the `volumes` and `surfaces` of `uniquac` |
| Activity | `ActivityFunction` | The type of a function from a composition to a `Result` of log activity coefficients, for `gibbs_duhem_defect` |
| Activity | `log_activity_coefficients` | log gamma_i for each component, with the pure liquid as the standard state |
| Activity | `mixing_gibbs` | The energy G / (R T) of mixing one mole: sum x_i log x_i + sum x_i log gamma_i |
| Activity | `excess_gibbs` | The second sum alone, sum x_i log gamma_i, which is 0 for an ideal liquid |
| Activity | `gibbs_duhem_defect` | sum x_i d(log gamma_i) for a step of `step` from component `from` to component `to`, by a central difference. It is 0, up to the error of the difference, for coefficients that obey the Gibbs-Duhem equation |
| Low-pressure equilibrium | `PhaseSplit` | `two_phases`, `pressure`, `vapour_fraction` (in moles), `liquid` and `vapour`. With one phase, the composition of the other is that of its first drop or bubble. `margin`, only for a cubic equation: how far another phase is from being as stable, in Gibbs energy / (R T) for one mole; near 0 the number of phases is in doubt |
| Low-pressure equilibrium | `bubble_pressure` | The pressure and vapour of liquid `x`, with the ideal vapour y_i P = x_i gamma_i P_i and the vapour pressures P_i in `saturation`. With gamma = 1 this is Raoult's law |
| Low-pressure equilibrium | `dew_pressure` | The pressure and liquid of vapour `y`, with the ideal vapour relation above |
| Low-pressure equilibrium | `vapour_fraction` | The part b in [0, 1] of vapour with sum z_i (K_i - 1) / (1 + b (K_i - 1)) = 0 (Rachford and Rice), or 0 or 1 when the zero is outside |
| Low-pressure equilibrium | `flash` (activity model) | The split of feed `z` at `pressure`, with the saturation pressures `saturation` and the ideal vapour above |
| Low-pressure equilibrium | `azeotropes` | The x_1 in (0, 1) of two components where liquid and vapour are equal, of those that a scan of 400 intervals sees |
| Cubic equations | `CubicMixture` | `components` (`CubicFluid`s) and `interaction`, the k_ij, symmetric with 0 on the diagonal and below 1; an empty table stands for 0. Of one model: a = sum x_i x_j sqrt(a_i a_j) (1 - k_ij), b = sum x_i b_i |
| Cubic equations | `MixtureProperties` | `volume`, `compressibility` and `log_fugacity`, the logs of the fugacity coefficients |
| Cubic equations | `mixture_properties` | The properties of composition `x` at a temperature and a pressure, in `phase` (`stable` by default) |
| Cubic equations | `flash` (cubic mixture) | The split of feed `z` at a temperature and a pressure, by Michelsen's iteration. The answer is tested by the plane that touches the Gibbs energy at its phases, against phases found from light, heavy and nearly pure ones and from many compositions; that is dense for two components, and strong evidence but not a proof for more. It takes about a millisecond for two components |
| Chemical equilibrium | `log_equilibrium_constant` | log K = -dG / (R T), for a Gibbs energy change `gibbs_energy` at `temperature` |
| Chemical equilibrium | `van_t_hoff` | log K at `temperature`, from `log_constant` at `temperature0`, by van 't Hoff's equation for a constant `reaction_heat` |
| Chemical equilibrium | `ReactionState` | The `extent` and the `moles` of each species |
| Chemical equilibrium | `reaction_equilibrium` | The state with the product over i of (n_i / N * pressure_ratio)^nu_i = K, for the stoichiometric numbers nu_i, negative for reactants, where N is the sum of the moles. The state is unique |
| Chemical equilibrium | `gibbs_equilibrium` | The amounts with the least Gibbs energy that have the elements of `moles`. `elements(e, i)`, at least 0, is the number of atoms e in species i. Potentials are g_i / (R T) at the standard pressure |

## Limits

- The calculations are numerical, in double precision, for 1 to 50 components.
- Amounts are in mol, temperatures in kelvin and energies in J/mol. The pressures of one call are in one unit, which
  is the pascal where a cubic equation is used.
- The parameters of a model are not checked against any substance.
- A composition has entries >= 0 with the sum 1 up to 1e-9.
- `ValueTable` has rows of equal length.
- The entries of `interaction` are from -1e3 to 1e3.
- `margules` and `van_laar` are for two components, and `van_laar` needs A12 A21 > 0.
- `wilson` needs Lambda_ij > 0, with 1 on the diagonal. `nrtl` has tau_ij with 0 on the diagonal, and
  `nonrandomness` from 0 to 1.
- `uniquac` needs tau_ij > 0, with 1 on the diagonal, and volumes r_i > 0 and surfaces q_i > 0.
- `azeotropes` is for two components.
- `gibbs_duhem_defect`: `x` has to be more than `step` from 0.
- `bubble_pressure` and `dew_pressure` need vapour pressures P_i > 0. That the liquid does not split into two phases
  is not checked.
- `vapour_fraction`: K_i from 1e-200 to 1e200.
- For `CubicMixture`, k_ij is symmetric, with 0 on the diagonal and below 1.
- A feed found to be one phase by `flash` is strong evidence, not a proof. Then both compositions are z, and
  `vapour_fraction` is 1 for v > 3.5 b and otherwise 0. Above the critical point that is a convention.
  The fugacities of two phases agree to about 1e-9 of their size.
- `reaction_equilibrium` has amounts with an error of about 1e-15 of the largest, so an amount that is smaller is
  not resolved.
- `gibbs_equilibrium`: the potentials are g_i / (R T) at the standard pressure, up to 1e4 in size. The balances hold
  to 1e-10. A species with an element that is absent stays at 0.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | Malformed parameters, or an argument outside its range. Examples: `log_activity_coefficients` when `x` and the model have different sizes; `reaction_equilibrium` when nothing can react, or there is no reactant or no product |
| `not_converged` | An iteration that failed: near a critical point, or for a very non-ideal liquid. `gibbs_equilibrium` also returns it when nearly all of the amount is one species |
| `inexact` | `flash` with a cubic equation: a phase with less energy was found, and no split into two phases has less, as for three phases |

## Example

The tests use the helper `near` and the alias `Values`, defined at the top of `tests/mixtures_tests.cpp`. `near`
checks that the sizes agree and that each entry is within the tolerance. The lines below are copied from the `low pressure` test:

```cpp
using Values = std::vector<double>;

auto near(TestContext& t, const Values& got, const Values& want, double tolerance, std::string_view what) -> void {
    const bool good = got.size() == want.size() && std::ranges::equal(got, want, [&](double a, double b) { return std::abs(a - b) <= tolerance; });
    t.expect(good, std::format("{}: {}", what, got));
}

// Smith, Van Ness and Abbott, example 10.1: acetonitrile and nitromethane at 75 C, 83.21 and 41.98 kPa.
const Values saturation{83.21, 41.98};
const auto bubble = bubble_pressure({}, Values{0.6, 0.4}, saturation).value();
near(t, {bubble.pressure, bubble.vapour.front()}, {66.72, 0.7483}, 5e-3, "bubble");
```

The check passes when the bubble pressure is 66.72 kPa and the first vapour fraction is 0.7483, each to within 5e-3.

## Verification

`tests/mixtures_tests.cpp` checks known answers. Its header says that they were computed with mpmath at 30 digits,
by other ways than those of the module. The activity and fugacity coefficients were computed by differentiating the
total excess and residual energies. The flash and the equilibria were computed by Newton's method on the equations
of equal potentials. The tests cover these cases:

- Activity: the Wilson, NRTL and UNIQUAC coefficients at a fixed composition. At infinite dilution, log gamma_1 is
  A12 for Margules and van Laar. The mixing energy of an ideal mixture of two equal halves is -ln 2. A set of
  coefficients that are not the derivatives of one energy gives a nonzero `gibbs_duhem_defect`. A composition of the
  wrong size is a `domain_error`.
- Low pressure: bubble and dew pressures and compositions for acetonitrile and nitromethane, and a three-component
  flash. These are examples 10.1 and 10.5 of Smith, Van Ness and Abbott. An azeotrope of methanol and methyl acetate
  is found at the composition and pressure of their example 10.3.
- Cubic equation: the volume and log fugacity coefficients of a binary mixture, and a two-phase flash of that
  mixture. At 400 K the feed is one vapour at 3e6 Pa, and at 200 K it is one liquid at 2e7 Pa.
- Reactions: the extent of ammonia synthesis at a given log K and pressure ratio. The equilibrium of steam reforming
  from the least Gibbs energy, and the same with no carbon. The van 't Hoff equation against its closed form. With
  nothing to react, the result is a `domain_error`.

`tests/fuzz/mixtures_fuzz.cpp` compares each function with another computation of the same quantity, on random
inputs from a seed.

- `log_activity_coefficients`, `excess_gibbs`, `mixing_gibbs` and `gibbs_duhem_defect`: the mixing energy is the
  excess energy plus the ideal part. The difference of log gamma of the first and the last component equals the
  slope of the excess energy along the composition, by central differences. The Gibbs-Duhem defect is small.
- `bubble_pressure`, `dew_pressure` and `flash`: the dew pressure is not above the bubble pressure. The bubble point
  of the dew liquid gives back the dew pressure and the feed. The phase count of `flash` follows the pressure
  between the two. A two-phase split satisfies the balances, and y_i P equals the partial pressure of each
  component.
- `vapour_fraction`: the returned part is in [0, 1]. The Rachford and Rice sum is zero there, relative to the sum of
  the sizes of its terms, or its sign is right at 0 and 1.
- `azeotropes`: at each returned composition the liquid and the vapour agree. The number found is even when the two
  ends have the same sign, and odd otherwise.
- `mixture_properties`: the compressibility is P v / (R T). With one component it equals `residual_properties`.
  Along the composition, sum x_i d(log phi_i) is zero, by central differences in the same phase. The check is
  skipped when the volumes on the two sides of the step differ.
- `flash` of a cubic mixture: with one phase, no trial composition near a pure component has a lower energy. With
  two phases, the vapour is not denser than the liquid, the balances hold, and log(x_i / y_i) + log phi_i(x) - log
  phi_i(y) is zero.
- `reaction_equilibrium` and `gibbs_equilibrium`: the balance of each species holds with the extent, and the
  constant is reproduced from the amounts. The least Gibbs energy with elements that the reaction conserves gives
  the same amounts.
- `log_equilibrium_constant` and `van_t_hoff`: with dG = dH - T dS, the van 't Hoff value from one temperature
  matches the value computed directly at the other.
- Any argument: the values that are returned are finite. Empty inputs are rejected.
