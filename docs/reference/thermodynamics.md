# `nimblecas.thermodynamics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/thermodynamics/thermodynamics.cppm`

Thermodynamics of a pure substance: relations between the state variables, equations of state, and phase equilibrium.
The relations are exact and symbolic. The equations of state are numerical, in double precision and per mole, in SI
units: kelvin, pascal, m^3/mol and J/mol. They are models. How well one describes a real fluid is not checked.

References: Callen, Thermodynamics (2nd edition); Smith, Van Ness and Abbott, Introduction to Chemical Engineering
Thermodynamics (7th edition), whose generic cubic equation is used; Poling, Prausnitz and O'Connell, The Properties of
Gases and Liquids (5th edition).

| Group | Name | What it is |
|---|---|---|
| Relations | `StateVariable` | The state variables `pressure`, `volume`, `temperature`, `entropy`, `internal_energy`, `enthalpy`, `helmholtz` and `gibbs` |
| Relations | `thermodynamic_derivative` | (d of / d by) at constant `fixed`, for a closed simple system. The result is in the symbols P, V, T, S, `C_P`, `alpha` and `kappa`, where alpha = (dV/dT)_P / V and kappa = -(dV/dP)_T / V. Jacobians with respect to T and P, as in Bridgman's table |
| Relations | `ConjugatePair` | A term of dU: +force d(displacement), or the negative of that when `negative` is set. Examples are {S, T}, {V, P, true} and {N, mu} |
| Relations | `ThermodynamicPotential` | A potential with `definition`, `natural` and `slopes`. `definition` is in U, displacements and forces, such as U - T S for F. `natural` lists the natural variables, one for each pair. `slopes` give d(potential) = sum of slopes_i d(natural_i) |
| Relations | `legendre_potential` | The Legendre transform of U in the pairs with the indices `exchanged` |
| Relations | `MaxwellRelation` | A relation with `first`, `second`, `sign`, `third` and `fourth`: (d first / d second) = sign (d third / d fourth), where the derivatives keep the other natural variables constant |
| Relations | `maxwell_relations` | The Maxwell relations from the equality of the mixed derivatives of the potential. One for each two pairs |
| Relations | `HelmholtzProperties` | Everything that follows from F(T, V): `pressure`, `entropy`, `internal_energy`, `enthalpy`, `gibbs`, `heat_capacity_volume` (T (dS/dT)_V), `heat_capacity_pressure` (T (dS/dT)_P), `expansion` (alpha), `compressibility` (kappa) and `joule_thomson` ((dT/dP)_H) |
| Relations | `helmholtz_properties` | The `HelmholtzProperties` of the free energy `free_energy`, which is F(T, V) |
| Equations of state | `kGasConstant` | The gas constant, 8.31446261815324 J/(mol K), exact in the SI |
| Equations of state | `CubicModel` | The models `van_der_waals`, `redlich_kwong`, `soave` and `peng_robinson`, each of the form P = R T / (v - b) - a(T) / ((v + epsilon b) (v + sigma b)) |
| Equations of state | `CubicFluid` | A fluid of one of the models, with `critical_temperature`, `critical_pressure` and `acentric`. The default model is `peng_robinson` |
| Equations of state | `CubicParameters` | The parameters `a`, `a_slope` (da/dT), `b`, `epsilon` and `sigma` |
| Equations of state | `cubic_parameters` | The parameters of the fluid at a temperature between 0.2 and 100 times the critical one |
| Equations of state | `cubic_pressure` | The pressure at a temperature and a volume v > b |
| Equations of state | `cubic_virial` | B and C in P v / (R T) = 1 + B / v + C / v^2 + .., as an array of two |
| Equations of state | `cubic_volumes` | The volumes greater than b at a pressure, in increasing order. There is one, or three below the critical temperature, where the middle one is not stable |
| Equations of state | `FluidPhase` | `liquid` is the phase with the smallest volume, `vapour` the largest, and `stable` the one with the smaller Gibbs energy |
| Equations of state | `ResidualProperties` | Residual properties at the same temperature and pressure: `volume` (v itself), `compressibility` (Z = P v / (R T), not a difference), `log_fugacity` (of the fugacity coefficient), `enthalpy` and `entropy` (differences from the ideal gas) |
| Equations of state | `residual_properties` | The `ResidualProperties` of a `CubicFluid` in a phase. The phase is `stable` by default |
| Equations of state | `residual_properties` | The same for a `CubicParameters`, for any equation of the form above, such as that of a mixture |
| Equations of state | `virial_factor` | Z = 1 + sum of coefficients_k / v^(k+1), at a volume |
| Equations of state | `virial_pressure_series` | Z as a series in P, from the coefficients B, C and D, as an array of three: B' = B / (R T), C' = (C - B^2) / (R T)^2 and D' = (D - 3 B C + 2 B^3) / (R T)^3 |
| Phase equilibrium | `Saturation` | The saturation state: `temperature`, `pressure`, `liquid_volume`, `vapour_volume` and `latent_heat` |
| Phase equilibrium | `saturation_at` | The saturation state at a temperature, from the pressure at which liquid and vapour have the same fugacity. This is Maxwell's rule of equal areas. Temperatures are from 0.2 to 0.9999 times the critical one |
| Phase equilibrium | `saturation_at_pressure` | The same for a pressure between those at 0.2 and 0.9999 times the critical temperature |
| Phase equilibrium | `clapeyron_slope` | dP/dT = L / (T dv), for a latent heat L, a temperature T and a volume change dv |
| Phase equilibrium | `clausius_clapeyron` | The pressure at a temperature for an ideal vapour and a constant latent heat: log(P / P0) = -(L / R) (1 / T - 1 / T0) |
| Phase equilibrium | `latent_heat_between` | The L of that equation from two points of the vapour pressure curve |
| A real fluid | `RealFluid` | A `CubicFluid` in `equation`, and `heat_capacity`: the coefficients of 1, T, T^2, .. for the ideal gas at constant pressure, in J/(mol K) |
| A real fluid | `FluidState` | The `temperature`, `pressure`, `volume`, `enthalpy` (0 for the ideal gas at 298.15 K) and `entropy` (0 for the ideal gas at 298.15 K and 101325 Pa) |
| A real fluid | `fluid_state` | The `FluidState` of a `RealFluid` at a temperature and a pressure, in a phase. The phase is `stable` by default |

## Limits

- The relations are exact and symbolic. The equations of state are numerical, in double precision, per mole and in SI
  units.
- The models are not checked against real fluids.
- `thermodynamic_derivative` needs `by` and `fixed` to be different.
- `legendre_potential` and `maxwell_relations` return `domain_error` when the names of the pairs are not distinct or
  one of them is U, and when an index of `exchanged` is not there or comes twice.
- `helmholtz_properties` returns `domain_error` when the pressure -dF/dV does not depend on V, or C_P is 0.
- `CubicFluid::critical_temperature` is from 1e-3 to 1e6. `critical_pressure` is from 1 to 1e12. `acentric` is from
  -0.2 to 2, and it is used by Soave and by Peng and Robinson.
- Temperatures are between 0.2 and 100 times the critical one in every function of a `CubicFluid` that states no other
  range.
- `cubic_pressure` needs v > b.
- `cubic_volumes` needs a pressure above 0, and it takes pressures up to 1e4 times the critical one.
- `residual_properties` for `CubicParameters` needs a > 0 and b > 0, with -0.9 <= epsilon <= sigma <= 100 and
  a / (b R T) <= 1e4. It is for P b / (R T) from 1e-250 to 1e6.
- `saturation_at` takes temperatures from 0.2 to 0.9999 times the critical one.
- `RealFluid::heat_capacity` has at most 10 coefficients.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside the range that is stated, or a phase that does not exist there. Examples: `thermodynamic_derivative` when `by` and `fixed` are the same; `helmholtz_properties` when F does not depend on V; `residual_properties` for `FluidPhase::vapour` where there is none |
| `not_implemented` | `helmholtz_properties`: an expression that the symbolic modules cannot differentiate |
| `not_converged` | An iteration for a volume or a pressure that failed |

## Example

The tests use the helpers `e` and `same`, defined at the top of `tests/thermodynamics_tests.cpp`. `same` proves,
symbolically, that two expressions are equal. The calls below are copied from the `potentials` test:

```cpp
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.tensor_algebra.zero;

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }

auto same(const Expr& a, std::string_view b) -> bool {
    return prove_zero(Expr::sum({a, Expr::product({Expr::integer(-1), e(b)})})).value_or(Proof::undecided) == Proof::yes;
}

const auto w = helmholtz_properties(e("-R*T*log(V - b) - a/V - 3*R*T*log(T)/2")).value();
t.expect(same(w.pressure, "R*T/(V - b) - a/V^2"), "P");
t.expect(same(w.internal_energy, "3*R*T/2 - a/V"), "U");
t.expect(same(w.heat_capacity_volume, "3*R/2"), "C_V");
```

The checks pass: the van der Waals gas has the pressure, internal energy and constant-volume heat capacity of its
closed forms.

## Verification

`tests/thermodynamics_tests.cpp` checks known answers. The relations are checked symbolically against Callen's chapter
7. The potentials and the Maxwell relations are checked for a simple system, and for van der Waals' equation with a
constant heat capacity. The equations of state are checked at the critical point, where the isotherm is level, and
against the pressure values in the tests. The residual properties are checked against the integral of P - R T / v,
which the test header describes as another way than that of the module. The saturation states were computed with
mpmath at 30 digits from the rule of equal areas, by quadrature, and the tests compare with those values. A nearly
ideal gas is checked against its closed-form enthalpy and entropy.

`tests/fuzz/thermodynamics_fuzz.cpp` compares each function with another computation of the same quantity.

- `thermodynamic_derivative`: for random choices of the variables, the reciprocal, cyclic and chain rules hold at
  numerical values. A derivative with `by` and `fixed` the same is rejected.
- `legendre_potential` and `maxwell_relations`: for a quadratic U with a random set of pairs and exchanged indices,
  the potential and the relations exist, in the expected number. With no pairs both are rejected. Each Maxwell
  relation is checked by solving the linear equations for a small change of the natural variables.
- `helmholtz_properties`: each property is compared with central differences of the others.
- `cubic_parameters`, `cubic_pressure`, `cubic_volumes` and `residual_properties`: the volumes are sorted, and the
  pressure at each one reproduces the given pressure. The residual Gibbs energy identity holds, and the slopes of the
  fugacity match central differences. The slope check of the fugacity is skipped near the critical temperature.
- `cubic_virial`, `virial_factor` and `virial_pressure_series`: the density series agrees with the compressibility
  from the cubic at a large volume, and the two pressure series agree.
- `saturation_at`, `saturation_at_pressure` and `clapeyron_slope`: the liquid and vapour have equal fugacity. The
  slope of the saturation curve agrees with Clapeyron's equation, and the temperature is recovered from the pressure.
  The stable phase changes across the saturation pressure.
- `clausius_clapeyron` and `latent_heat_between`: the latent heat is recovered from the two pressures.
- `fluid_state`: dh = T ds + v dp along each direction, by central differences.
- Any argument: a value that is returned is finite, and invalid inputs are not accepted.
