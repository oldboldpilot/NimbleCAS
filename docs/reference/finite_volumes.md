# `nimblecas.finite_volumes` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/finite_volumes/finite_volumes.cppm`

Finite volumes for hyperbolic systems q_t + f(q)_x + g(q)_y = s on uniform grids in one and two dimensions. The
module has exact solutions of Riemann problems, approximate Riemann solvers, limited and WENO reconstructions, and
strong-stability-preserving Runge-Kutta steps. Everything is in double precision. The schemes conserve the integral
of q up to rounding, and the flux through the boundary. Their errors are those of the theory, which the tests
observe. No error bound is returned.

| Group | Name | What it is |
|---|---|---|
| Exact Riemann problems | `GasState` | The state of an ideal gas on one side of a jump: `density`, `velocity` and `pressure`, all finite, with density and pressure above 0 |
| Exact Riemann problems | `GasRiemann` | The states between the two outer waves: `pressure`, `velocity`, `density_left` and `density_right`, where the density jumps at the contact that moves with `velocity`; and `left_shock` and `right_shock`, which are false for a rarefaction |
| Exact Riemann problems | `gas_riemann` | The states between the waves of the Riemann problem from `left` to `right`, for an ideal gas with ratio `gamma` |
| Exact Riemann problems | `sample_gas_riemann` | The gas state on the ray x / t = `speed` |
| Exact Riemann problems | `WaterState` | The state of shallow water over a flat bottom: `depth`, above 0, and `velocity` |
| Exact Riemann problems | `water_riemann` | The state between the waves, for `gravity` above 0 |
| Exact Riemann problems | `sample_water_riemann` | The water state on the ray x / t = `speed`, for `gravity` |
| Systems | `FvState` | An array of four conserved quantities. Those that a system does not use are zero |
| Systems | `FvFlux` | A numerical flux: a function of a left state, a right state and an axis |
| Systems | `FluxSystem` | `size`, the number of quantities; `flux`, the physical flux along an axis; `bounds`, bounds of the wave speeds between two states, the least first; `admissible`, the states that the functions are called with; `hllc`, `roe` and `godunov`, the fluxes at x / t = 0 of the Riemann problem, empty when the system has none; and `momentum`, the index of the momentum along x, which that along y follows. A reflecting wall changes the sign of one of them |
| Systems | `advection_system` | q_t + v . grad q = 0 for a constant velocity `velocity` |
| Systems | `convex_system` | q_t + f(q)_x + f(q)_y = 0 for a convex `f` with derivative `df`. `sonic` is the point where `df` vanishes, if there is one. Burgers' equation is q^2 / 2, q, 0 |
| Systems | `shallow_water_system` | The conserved quantities (h, h u, h v), with the pressure g h^2 / 2, for `gravity` |
| Systems | `euler_system` | The conserved quantities (rho, rho u, rho v, E), with E = p / (gamma - 1) + rho (u^2 + v^2) / 2 |
| Systems | `RiemannFlux` | The kinds of flux: `rusanov`, central with the greatest speed as viscosity; `hll`, with two waves; `hllc`, which adds the contact, for Euler and shallow water; `roe`, linearized with Harten's entropy fix; and `godunov`, the exact solution |
| Systems | `riemann_flux` | The flux through a face between `left` and `right`, along `axis` 0 or 1. It is consistent: F(q, q) = f(q) |
| Reconstruction | `CellReconstruction` | The reconstructions: `constant`, first order; `central`, the mean slope without a limiter, second order, which oscillates at jumps; `minmod`; `superbee`; `van_leer`; `monotonized`, van Leer's MC; `van_albada`; and `weno5`, of Jiang and Shu, fifth order in one dimension |
| Reconstruction | `limited_slope` | The slope as a difference across the cell, from the differences to the backward and forward neighbours |
| Reconstruction | `weno5_edge` | The value at the right end of the middle one of five cells, from their averages |
| Solution | `FvGrid` | `cells`, at most 4 000 000 in all; `lower`; and `upper`. Cell (i, j) is entry i + j * cells[0] of a list |
| Solution | `FvBoundary` | `periodic`, at both ends of an axis or at neither; `outflow`, where the last state is continued; and `reflecting`, a wall, for systems with a momentum |
| Solution | `FvOptions` | `flux`, `reconstruction`, `boundary` for each end of each axis, `cfl`, `max_step`, `order` of the Runge-Kutta method, `max_steps` and `source`, the source s as a function of the state, position and time |
| Solution | `FvSolution` | `averages`, one state for each cell; `time`; and `steps` |
| Solution | `cell_center` | The centre of cell (i, j), where j is 0 in one dimension |
| Solution | `cell_averages` | The averages of a function over the cells, by Gauss's rule with three points for each axis |
| Solution | `total_content` | The integral of q over the grid, from the averages |
| Solution | `solve_finite_volumes` | The solution from `initial` at time `end`, with `options`. An edge value that is not admissible is replaced by the average of its cell |

## Limits

- `gas_riemann` and `sample_gas_riemann` take gamma greater than 1. Each state has finite values, with density and
  pressure above 0.
- `water_riemann` and `sample_water_riemann` take gravity greater than 0. Each depth is above 0.
- A state has at most four quantities, and those that a system does not use are zero.
- The functions of a system are called with admissible states only. When `admissible` is empty, every finite state
  is admissible.
- `convex_system` takes the convexity of f on trust.
- The `bounds` of water and gas are Einfeldt's estimate, exact for one shock but no strict bound for two.
- `FvGrid` has at most 4 000 000 cells in all.
- `FvOptions::cfl` is in (0, 1]. Up to 1/2 the total variation of a scalar in one dimension does not grow with
  limited slopes.
- `FvOptions::max_step` is above 0.
- `FvOptions::order` is 1, 2 or 3.
- `FvBoundary::periodic` applies at both ends of an axis, or at neither. `reflecting` is for systems with a
  momentum.
- `solve_finite_volumes` takes `end` >= 0.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside the stated range, or a state that is not admissible. Examples: `gas_riemann`, when a vacuum opens between the waves; `water_riemann`, when the bed falls dry between them; `limited_slope`, for `weno5`; `cell_center`, for a cell that is not there |
| `not_implemented` | A Riemann solver that the system does not have. Example: `riemann_flux` with `hllc` for a scalar law. |
| `not_converged` | The solution left the admissible states, or `max_steps` were not enough. Example: `solve_finite_volumes` |

## Example

The tests use the helper `near`, which checks that two values agree to a stated absolute tolerance, and `t.expect`,
which records a check. Both are defined in `tests/finite_volumes_tests.cpp`. The calls below are copied from the
tests:

```cpp
auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

const auto sod = gas_riemann({1, 0, 1}, {0.125, 0, 0.1}, 1.4).value();
t.expect(!sod.left_shock && sod.right_shock, "a rarefaction and a shock");
near(t, sod.density_left, 0.42632, 5e-6, "Toro, table 4.3");
```

The checks pass: Sod's problem gives a rarefaction on the left and a shock on the right, with a density of 0.42632 on the left of the contact, to within 5e-6.

## Verification

`tests/finite_volumes_tests.cpp` checks known answers. Its header names Toro's test problems and a dam break. It
says that the star states were computed with mpmath to 25 digits from the jump conditions. It also says that smooth
solutions are checked by translation, for the observed orders. The suites are `exact Riemann problems`, `numerical
fluxes`, `reconstruction`, `orders`, `shocks` and `upwinding`.

They check the star states of the Riemann problems, the sampled fan and the vacuum case, and the dam-break depth and
velocity. They check the fluxes of Burgers' equation, a contact at rest in Euler's equations, and a single shock for
each solver. They check the slope limiters and the WENO edge value. They check the orders of convergence for
advection, with the helper `near` for the Runge-Kutta orders, and for an isentropic vortex in two dimensions. They
also check Sod's tube against the exact solution by every solver, the dam break along y, the place of a Burgers
shock, and a closed basin. Roe's flux of a transonic rarefaction must not keep the jump, and the momentum along a face
must come from the side of the contact.
