# `nimblecas.thermo_elasticity` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/thermo_elasticity/thermo_elasticity.cppm`, `thermo_elasticity.cpp`

Linear thermo-elasticity in two and three dimensions, coupled both ways: heat strains the body, and strain heats it. The displacement and temperature change are small. In the plane the strain is plane. Finite elements of the space given for both fields, double precision. What is returned solves the discrete equations.

```cpp
import nimblecas.thermo_elasticity;   // namespace nimblecas
```

Depends on [`core`](core.md) and [`finite_elements`](finite_elements.md).

| Group | Name | What it is |
|---|---|---|
| Materials | `ThermoElasticMaterial` | `lame_lambda`, `lame_mu` (positive, and dimension times lambda plus 2 mu positive); `expansion`, linear per degree; `conductivity` (positive or 0); `capacity` (per volume, at constant strain, positive); `reference`, the absolute temperature T0 (positive); `density` (0: without inertia, in equilibrium) |
| Problems | `TimedScalar` | A function from a point and a time to a number |
| Problems | `TimedVector` | A function from a point and a time to a point |
| Problems | `ThermoElasticProblem` | `material`; `force` (body force); `heat` (heat source); `displacement` (held values, optionally); `traction` (on the boundary); `change` (held temperature change, optionally); `flux` (heat flux into the body); `first_displacement`, `first_velocity`, `first_change` (initial conditions) |
| States | `ThermoElasticState` | `displacement` (at the nodes); `velocity` (empty without density); `change` (temperature change); `energy` (elastic and kinetic and thermal); `supplied` (from start: work and heat); `dissipated` (from start: by conductivity) |
| Solving | `solve_thermo_elasticity` | The states from `start` to `end`, by the theta method in time. `theta = 1/2` is second order; `theta = 1` is first order but more damping. Returns `domain_error` if the space is empty, the material is not valid, the displacement does not hold enough nodes, or theta is outside [1/2, 1]. Returns `division_by_zero` if the matrix is singular. Returns `not_implemented` if more than 60,000 unknowns |
| Stresses | `thermo_elastic_stress` | The stress tensor in a cell, at its centroid, by rows. Returns `domain_error` if the cell does not exist |

## Equations

For the displacement `u` and the change of temperature `w` from a uniform reference T0, with the strain `e = (grad u + grad u^T) / 2`:

- `density u_tt = div s + force`, where `s = 2 mu e + lambda tr(e) 1 - beta w 1`
- `capacity w_t = div(conductivity grad w) + heat - T0 beta div u_t`
- `beta = (3 lambda + 2 mu) expansion`

## Limits

- Times must increase.
- The inertia matrix (without temperature effects) must be symmetric and positive definite.
- `lame_mu` must be positive.
- In dimension `d`, `d * lame_lambda + 2 * lame_mu` must be positive.
- `conductivity` must be non-negative and `capacity` positive.
- `reference` must be positive.
- `theta` must be in [1/2, 1].
- The fixed displacement nodes must hold the body (do not leave only a rotation).
- Without density, displacement follows from temperature; the velocity fields are not used.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A malformed space; a constant out of range; data that are not finite; too few held nodes; or `theta` outside [1/2, 1] |
| `division_by_zero` | A singular discrete system |
| `not_implemented` | More than 60,000 unknowns |

## Example

A body pressed together evenly: the held displacement is `-0.01 t x` in the plane, so `div u = -0.02 t`. With `lame_lambda = 1`, `lame_mu = 2`, `expansion = 0.1`, the coupling is `beta = (3 + 4) * 0.1 = 0.7`. The temperature change is `w = -T0 beta (div u) / 2 = 300 * 0.7 * 0.02 t / 2 = 2.1 t`. Linear fields are held exactly:

```cpp
const ThermoElasticMaterial m{.lame_lambda = 1, .lame_mu = 2, .expansion = 0.1, .conductivity = 5, .capacity = 2, .reference = 300};
const FeSpace space = make_space(rectangle_mesh(2, 1, 3, 2).value(), 1).value();
const auto pressed = [](const FePoint& x, double time) { return FePoint{-0.01 * time * x[0], -0.01 * time * x[1], 0.0}; };
const auto states = solve_thermo_elasticity(space, {.material = m, .displacement = [&](const FePoint& x, double time) { return std::optional{pressed(x, time)}; }}, {.end = 3.0, .steps = 7}).value();
// At the end, the temperature change is 6.3 and the displacement is held as given.
```

## See also

[`finite_elements`](finite_elements.md), [`simulation`](simulation.md)
