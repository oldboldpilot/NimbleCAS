# nimblecas.fields

Spatially distributed components for [`nimblecas.simulation`](simulation.md). Each one is
discretised in space and coupled to lumped parts through pins: one-dimensional finite elements
(heat rod, cantilever, liquid line), finite differences (reaction-diffusion) and Chebyshev
collocation (spectral rod). Each function returns a `Component` whose variables are the nodal
values, so it joins a `Model` like any lumped component. Namespace `nimblecas::sim`.

Each pin `p` of a component has two variables: `p_x` (across) and `p_f` (through). For a thermal
pin, `p_x` is the temperature and `p_f` the heat flow.

## Honesty boundary

- One space dimension. The element, finite-difference and reaction-diffusion meshes are uniform.
  `spectral_rod` uses Chebyshev points, which are not uniform.
- The discretisation is fixed. There is no error estimate and no adaptivity: the number of
  elements, or the degree, is the caller's choice.
- A nodal value that a source holds must start at the source's value. Otherwise the simulation
  reports inconsistent initial values.
- `thermoelastic_bar` is quasi-static and one way. The strain does not change the temperature, and
  the work of expansion is booked as supplied energy.
- `spectral_rod` has no energy account. It sets no stored energy, loss or supply.
- `cantilever` is clamped at one end and free at the other, with a point load at the tip only. It
  is Euler-Bernoulli with small deflection.
- `fluid_line` is linear acoustics. Its resistance is linear in the volume flow, as in laminar
  flow, and it has no convective terms.
- No plates, no two- or three-dimensional parts, and no free surfaces.
- Fluid-structure coupling is only through the pins of a line, `a` and `b`.

## API

`Rod` has the fields `elements` (10), `length` (1), `area` (1), `conductivity` (1), `capacity` (1,
heat capacity per volume) and `temperature` (0, uniform at the start). `Beam` has `elements` (4,
at most 20), `length` (1), `rigidity` (1, E I) and `line_density` (1). `Line` has `sections` (10),
`length` (1), `area` (1), `density` (1000), `bulk_modulus` (2.2e9), `resistance` (0, pressure drop
per volume flow and per length) and `pressure` (0, uniform at the start). The constant
`max_elements` is 200.

| Function | Pins | Variables and parameters |
|---|---|---|
| `heat_rod(name, rod)` | thermal `a` (x = 0), `b` | `T0` ... `Tn`; parameters `k`, `m` |
| `electrothermal_rod(name, rod, resistivity, coefficient, reference)` | thermal `a`, `b`; electrical `p`, `n` | `T0` ... `Tn`; parameters `k`, `m`, `r`, `alpha`, `reference` |
| `thermoelastic_bar(name, rod, expansion, young)` | thermal `a`, `b`; translational `left`, `right` | `T0` ... `Tn`, `growth`; parameters `k`, `m`, `expansion`, `compliance`, `start` |
| `cantilever(name, beam)` | translational `tip` | `w1` ... `wn` (deflection), `s1` ... `sn` (slope), `dw1` ... `dwn`, `ds1` ... `dsn` (speeds) |
| `reaction_diffusion(name, elements, length, area, diffusivity, reaction, initial)` | chemical `a`, `b` | `u0` ... `un`; parameters `k`, `volume` |
| `spectral_rod(name, degree, length, diffusivity, conductance, initial)` | thermal `a`, `b` | `u0` ... `uN`, N = degree; parameters `d`, `g` |
| `fluid_line(name, line)` | fluid `a`, `b` | `p0` ... `pn`, `q0` ... `q(n-1)`; parameters `inertance`, `compliance`, `r` |

`initial` is a function of position `x` in `[0, length]`. `reaction_diffusion` calls it at the
nodes, and `spectral_rod` at the Chebyshev points. The `reaction` argument is an expression in the
symbol `u`.

## Errors

Every function returns `Result<Component>`. The only error these functions produce is
`MathError::domain_error`, for a value outside the range below. Errors from simulating or
linearizing a model with these components are those described in
[simulation.md](simulation.md).

| Function | Requires |
|---|---|
| `heat_rod` | 1 to 200 elements; `length`, `area`, `conductivity`, `capacity` positive and finite; `temperature` finite |
| `electrothermal_rod` | as `heat_rod`; `resistivity` positive; `coefficient + reference` finite |
| `thermoelastic_bar` | as `heat_rod`; `young` positive; `expansion` finite |
| `cantilever` | 1 to 20 elements; `length`, `rigidity`, `line_density` positive |
| `reaction_diffusion` | 1 to 200 elements; `length`, `area`, `diffusivity` positive; `initial` not null |
| `spectral_rod` | degree 2 to 40; `length`, `diffusivity`, `conductance` positive; `initial` not null |
| `fluid_line` | 1 to 200 sections; `length`, `area`, `density`, `bulk_modulus` positive; `resistance` not negative; `resistance + pressure` finite |

## Example

From the heat conduction test: a rod with its ends held at 300 and 400, the right end following a
ramp.

```cpp
using namespace nimblecas;
using namespace nimblecas::sim;
auto num = [](double v) { return Expr::real(v); };
const auto rod = heat_rod("r", {.elements = 4, .length = 2, .area = 0.5,
                                .conductivity = 8, .capacity = 1, .temperature = 300});
const auto ramp = num(400).add(num(-100).mul(Expr::apply("exp", {num(-20).mul(time_symbol())})));
const Model m{.components = {temperature_source("a", num(300)), *rod,
                             temperature_source("b", ramp)},
              .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
const auto run = simulate(m, 10);
const auto t1 = series(*run, "r.T1");  // at t = 10, T1 is 325: the profile is linear
```

Author: Olumuyiwa Oluwasanmi
