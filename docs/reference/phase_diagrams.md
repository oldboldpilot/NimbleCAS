# nimblecas.phase_diagrams

Phase diagrams: pressure and temperature of a pure substance, and temperature and composition of a mixture of two. Models use SI units: kelvin, pascal and joule per mole. Boundaries are mathematical models with exact endpoints, not tables of measured values. For mixtures, stable phases at a temperature are the lower convex hull of regular solution energy curves.

## Guarantees and limits

| Property | Details |
| :--- | :--- |
| Pure substance | Boiling curve: `ln p = a + b / T + c ln T` through the triple point, critical point and normal boiling point (c = 0 if boiling point not given). Sublimation: Clausius-Clapeyron with constant heat. Melting: straight line. Each is a model with exact endpoints. |
| Mixture | Each phase is a regular solution with molar Gibbs energy `g(x, T) = (1 - x) h_A (1 - T / T_A) + x h_B (1 - T / T_B) + R T (x ln x + (1 - x) ln(1 - x)) + w x (1 - x)`. Stable phases follow from the lower convex hull. |
| Units | Kelvin for temperature, pascal for pressure, joule per mole for heats and energies. `kGasConstant` is 8.31446261815324 J / (mol K), exact in SI since 2019. |
| Accuracy | The ends of a field of two phases are where the chemical potentials agree, by Newton's method. Near a point where both phases have one composition they are accurate to 0.003. |
| Limits | `kMaxPhases` is 6. Two invariant temperatures that are nearer than 1/400 of the range can be missed. |
| Where the curves run | Sublimation up to the triple point, boiling from the triple to the critical point, melting from the triple point to the side to which `melting_slope` points. |

## API

| Name | Purpose |
| :--- | :--- |
| `kGasConstant` | Constant; universal gas constant (8.31446261815324 J / (mol K)). |
| `kMaxPhases` | The most phases of a mixture: 6. |
| `Substance` | Input struct for a pure substance. Contains: `name` (string), `triple_temperature`, `triple_pressure`, `critical_temperature`, `critical_pressure`, `sublimation_heat`, `melting_slope` (dp/dT), `boiling_temperature` (at 101325 Pa; 0 if unknown or absent). |
| `Boundary` | Enum for phase curves: `sublimation`, `boiling`, `melting`. |
| `boundary_pressure(substance, boundary, temperature)` | The pressure at which the two phases are in balance. |
| `Phase` | Enum for regions: `solid`, `liquid`, `gas`, `supercritical`. Supercritical is above both critical temperature and pressure, not solid. |
| `phase_at(substance, temperature, pressure)` | The stable `Phase`. On a boundary it is one of the two. |
| `substance_diagram` | Render a pure substance as `graphics::Scene` with pressure on logarithmic axis, showing triple and critical points. Takes `Substance` and optional `plot::Options`; returns `Result<graphics::Scene>`. |
| `SolutionPhase` | Input struct for a phase in a mixture. Contains: `name` (string), `temperature` (array of two, for pure components A and B), `heat` (array of two, from reference into this phase), `interaction` (w; above 2 R T the phase separates). |
| `TwoPhase` | Output struct for a two-phase region. Contains: `from` and `to` (composition range), `first` and `second` (indices of the phases). |
| `equilibria(phases, temperature)` | The fields of two phases, by rising composition. Outside them one phase is stable. |
| `stable_phase` | Which phase is stable at a composition and temperature. Takes phases, composition and temperature; returns `Result<std::optional<std::size_t>>`. Returns nothing where two are. |
| `Invariant` | Output struct for an invariant point (three phases in balance). Contains: `temperature`, `phases` (array of three indices), `composition` (array of three, rising). |
| `invariants` | Invariant temperatures in a range. Takes phases and low and high temperatures; returns `Result<std::vector<Invariant>>`. Invariants nearer than 1/400 of the range can be missed. |
| `mixture_diagram` | Render a mixture as `graphics::Scene` with temperature over mole fraction. Takes phases, component names and optional `plot::Options`; returns `Result<graphics::Scene>`. |

## From text: phase_diagrams.substance_diagram, phase_diagrams.mixture_diagram

The command `phase_diagrams.substance_diagram` accepts a substance record and optional plot options:

```text
phase_diagrams.substance_diagram({name: "water", triple_temperature: 273.16, triple_pressure: 611.657, critical_temperature: 647.096, critical_pressure: 22064000, sublimation_heat: 51059, melting_slope: -13500000, boiling_temperature: 373.124})
```

The command `phase_diagrams.mixture_diagram` accepts phases, component names and optional plot options:

```text
phase_diagrams.mixture_diagram([{name: "solid", interaction: 15000}, {name: "liquid", temperature: [600.6, 505.1], heat: [4770, 7030]}], ["Pb", "Sn"], title = "a eutectic system")
```

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Numbers that make no such system, such as a critical point below the triple point, or a boiling point that does not lie between them; a temperature at which a boundary does not run; an empty range; no phases. |
| `not_implemented` | More than `kMaxPhases` phases. |

The errors of [`plot`](plot.md) for its options are passed on.

## Example

From the test `lens`: the melting lens of germanium and silicon, compared with the closed formula for ideal solutions.

```cpp
const std::vector<SolutionPhase> phases{{.name = "solid"}, {.name = "liquid", .temperature = {1211.4, 1687.0}, .heat = {36940.0, 50210.0}}};
const double temperature = 1450.0;
const double a = std::exp(-36940.0 / kGasConstant * (1.0 / temperature - 1.0 / 1211.4));
const double b = std::exp(-50210.0 / kGasConstant * (1.0 / temperature - 1.0 / 1687.0));
const double solid = (1.0 - a) / (b - a);
t.with(equilibria(phases, temperature), "germanium and silicon", [&](const std::vector<TwoPhase>& fields) {
    t.expect(fields.size() == 1 && fields.front().first == 1 && fields.front().second == 0, "liquid on the side of germanium, solid on that of silicon");
    t.expect(!fields.empty() && std::abs(fields.front().to - solid) < 1e-9 && std::abs(fields.front().from - b * solid) < 1e-9, "both compositions");
});
```

## Tests

Tests are in `tests/phase_diagrams_tests.cpp`, laws in `tests/fuzz/phase_diagrams_fuzz.cpp`.

| Test | What it checks |
| :--- | :--- |
| `substances` | Boundary pressures for water and dry ice at key temperatures (boiling, sublimation). Phase identification at various temperatures and pressures. Pressure effects on melting. Supercritical conditions. Domain errors for invalid parameters. |
| `lens` | Ideal melting lens of germanium and silicon. Compositions satisfy the closed formula. Solid below, liquid above. No three phases. |
| `eutectic` | Eutectic of bismuth and cadmium (solids hardly mix, w = 60 kJ/mol). Eutectic temperature and composition found by iteration. Phases are solid, liquid, solid. |
| `gap` | Miscibility gap in one phase with w = 20 kJ/mol. Separates below w / (2 R), is symmetric, and satisfies the balance condition. |
| `golden` | Rendered diagrams (water, dry ice, melting lens, eutectic, peritectic, azeotrope) as SVG and PNG match golden references. |
| laws `equilibria`, `stable_phase` | At random compositions no phase, alone or as one of any two, has a lower energy than the answer. |
| law `invariants` | At an invariant temperature the energies of the three phases lie on one line. |
| laws `phase_at`, `boundary_pressure` | On the two sides of a boundary there are its two phases. |
| law `draws` | The pictures are sound as SVG and PNG, with every label on the page. |

## See also

- [`nimblecas.plot`](plot.md)
- [`nimblecas.graphics`](graphics.md)
- [`nimblecas.thermodynamics`](thermodynamics.md)
- [Knots, phases and models](../guides/gallery.md#knots-phases-and-models)
- [Documentation hub](../Index.md)
