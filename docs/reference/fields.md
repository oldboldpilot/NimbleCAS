# nimblecas.fields

**Author:** Olumuyiwa Oluwasanmi

Source: `src/fields/fields.cppm`

Components with a distribution in space, for use in [`simulation`](simulation.md). Each one is
discretised in space and joins lumped parts through its pins. The module uses one-dimensional
finite elements (heat rod, cantilever, liquid line), finite differences (reaction-diffusion) and
Chebyshev collocation (spectral rod). Namespace `nimblecas::sim`.

```cpp
import nimblecas.fields;
```

Each function returns a `Component` (or a `Result<Component>`), whose variables are the nodal
values. A nodal value that a source holds must start at the source's value. Otherwise the
simulation reports inconsistent initial values.

## Limits

- Uniform meshes, except the Chebyshev points of `spectral_rod`.
- `heat_rod`, `electrothermal_rod`, `thermoelastic_bar`, `reaction_diffusion` and `fluid_line`: 1 to `max_elements` (200) elements or sections.
- `cantilever`: 1 to 20 elements.
- `spectral_rod`: degree from 2 to 40, which is 3 to 41 collocation points.
- Length, area, and every material constant must be positive.

## Types

| Name | Meaning |
| :--- | :--- |
| `Rod` | `elements` (10), `length` (1), `area` (1), `conductivity` (1), `capacity` (heat capacity per volume, 1), and `temperature` (uniform at the start, 0). |
| `Beam` | `elements` (4, at most 20), `length` (1), `rigidity` (the product E I, 1), and `line_density` (mass per length, 1). |
| `Line` | `sections` (10), `length` (1), `area` (1), `density` (1000), `bulk_modulus` (2.2e9), `resistance` (pressure drop per volume flow and per length, 0), and `pressure` (uniform at the start, 0). |
| `max_elements` | The constant 200. |

## API

| Function | Takes and returns |
| :--- | :--- |
| `heat_rod(name, rod)` | Linear elements with the consistent mass matrix. Thermal pins `a` (at x = 0) and `b`; the temperatures T0 to Tn are the variables. An open end is insulated. `stored` is the heat held, linear in the temperatures. |
| `electrothermal_rod(name, rod, resistivity, coefficient, reference)` | A heat rod that carries a current from pin `p` to pin `n`. The resistivity at a node is `resistivity (1 + coefficient (T - reference))`. Half of each element's Joule heat goes to each of its nodes. |
| `thermoelastic_bar(name, rod, expansion, young)` | A heat rod that lengthens with its temperature, with translational pins `left` and `right`. Quasi-static and one way: the strain does not change the temperature, so the work of expansion is booked as supplied. |
| `cantilever(name, beam)` | An Euler-Bernoulli cantilever clamped at x = 0, with cubic Hermite elements and consistent mass. The translational pin `tip` gives its deflection and the force there. The variables are w1 to wn (deflections), s1 to sn (slopes), and their speeds. |
| `reaction_diffusion(name, elements, length, area, diffusivity, reaction, initial)` | u_t = diffusivity u_xx + reaction(u) on (0, length). The nodes u0 to un are lumped; `reaction` is an expression in `u`; `initial` gives the start value at each position. The chemical pins `a` and `b` at the ends carry no flux when open. |
| `spectral_rod(name, degree, length, diffusivity, conductance, initial)` | u_t = diffusivity u_xx on (0, length), by collocation at degree + 1 Chebyshev points. The thermal pins `a` and `b` hold the end values, which must be driven. Their through variables are the heat flows `conductance du/dx` at the ends. It has no energy account. |
| `fluid_line(name, line)` | Waves in a compressible liquid: a ladder of inertances and compliances, with half a compliance at each end. Fluid pins `a` and `b`. |

## Errors

Each function returns `domain_error` for a size outside its limit, or for a length, area or material
constant that is not positive. A `null` initial function in `spectral_rod` is also a `domain_error`.

## Example

From the test `heat conduction` in `tests/fields_tests.cpp`. Four elements of length 2 and area 0.5,
with conductivity 8. The ends are held at 300 and 400 (the second with a ramp). The steady profile is
linear, and the flow is k A dT / L = 200.

```cpp
using namespace nimblecas::sim;
const auto rod = heat_rod("r", {.elements = 4, .length = 2, .area = 0.5,
                                .conductivity = 8, .capacity = 1, .temperature = 300});
// Simulated to time 10: r.T1 is 325 and r.b_f (the flow at b) is 200.
```

## See also

- [`simulation`](simulation.md): the model and simulator these components join.
- [`multiphysics`](multiphysics.md): lumped couplings.
- [`blocks`](blocks.md): lookup tables, quantisers and state machines.
- [Documentation hub](../Index.md)
