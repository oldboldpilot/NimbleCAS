# `nimblecas.fluid_structure` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/fluid_structure/fluid_structure.cppm`, `fluid_structure.cpp`

A viscous fluid and an elastic body that touch, solved as one: each carries the other along. The flow is slow (without convection), and the displacements are small (the mesh stays where it is). One velocity and one traction condition at the interface. In the plane the strain is plane. Finite elements of degree 2 for velocity and degree 1 for pressure, double precision. What is returned solves the discrete equations.

```cpp
import nimblecas.fluid_structure;   // namespace nimblecas
```

Depends on [`core`](core.md) and [`finite_elements`](finite_elements.md).

| Group | Name | What it is |
|---|---|---|
| Problems | `FluidStructureProblem` | `fluid_density` (positive); `viscosity` (positive); `body_density` (positive); `lame_lambda`, `lame_mu` (positive, and dimension times lambda plus 2 mu positive); `body` (a function true in the body region); `force` (body force per area or volume); `velocity` (held values, optionally); `traction` (on the boundary); `first_velocity` (must be divergence-free in the fluid); `first_displacement` |
| States | `FluidStructureState` | `time`; `velocity` (at the nodes); `displacement` (at the same nodes, 0 in the fluid); `pressure` (at the vertices, 0 in the body); `energy` (kinetic and elastic); `supplied` (from start: work of forces and tractions and what holds the velocity); `dissipated` (from start: by viscosity) |
| Flows | `FluidStructureFlow` | `space` (of velocity, degree 2); `states` (start, then after each step) |
| Solving | `solve_fluid_structure` | The flow from time 0 to `end`, by the theta method. `theta = 1/2` is second order; `theta = 1` is first order but more damping. Returns `domain_error` if the mesh is malformed, constants are out of range, data are not finite, or the fluid is free on all boundaries (which leaves the pressure undetermined). Returns `division_by_zero` if the matrix is singular. Returns `not_implemented` if more than 60,000 unknowns |

## Equations

In the fluid: `density v_t = div(2 viscosity e(v)) - grad p + force`, `div v = 0`

In the body: `density u_tt = div(2 mu e(u) + lambda div(u) 1) + force`, `v = u_t`

With `e(v) = (grad v + grad v^T) / 2`, and one velocity and opposite tractions where they touch. The flow is Stokes (no convection term), and the body is small-displacement.

## Limits

- The mesh must be valid: faces shared by at most two cells, no flat cells.
- `fluid_density`, `viscosity`, `body_density` must be positive.
- `lame_mu` must be positive.
- In dimension `d`, `d * lame_lambda + 2 * lame_mu` must be positive.
- `theta` must be in [1/2, 1].
- If the fluid has no held boundary (free all round), the pressure is not determined. A body held fixes the pressure locally.
- The initial velocity in the fluid must be divergence-free.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A malformed mesh; a constant out of range; data that are not finite; or a free fluid |
| `division_by_zero` | A singular discrete system (for example a mesh that does not determine the pressure) |
| `not_implemented` | More than 60,000 unknowns |

## Example

A shear wave in a layered domain: a fluid layer 1 < y < 2 on top of an elastic body 0 < y < 1 with a fixed base. The velocity is `exp(s t) sinh(q y)` in the body and `exp(s t) B cosh(r (2 - y))` in the fluid. With `body_density = 2`, `lame_mu = 4`, `fluid_density = 1`, `viscosity = 0.3`:

```cpp
const FluidStructureProblem m{.fluid_density = 1, .viscosity = 0.3, .body_density = 2, .lame_lambda = 1, .lame_mu = 4, .body = [](const FePoint& x) { return x[1] < 1.0; }};
const SimplexMesh mesh = rectangle_mesh(1, 2, 2, 4).value();
const auto flow = solve_fluid_structure(mesh, m, {.end = 1.5, .steps = 30}).value();
// The flow has states, one at the start and one after each step.
```

## See also

[`finite_elements`](finite_elements.md), [`simulation`](simulation.md)
