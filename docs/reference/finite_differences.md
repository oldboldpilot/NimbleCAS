# `nimblecas.finite_differences` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/finite_differences/finite_differences.cppm`

Finite differences: exact stencils of any order, exact analysis of one-step schemes (von Neumann stability, modified
equation, order), and solvers on rectangles for Poisson's equation, heat, waves and reaction-diffusion. The stencils
and the analysis are exact over the rationals. A scheme called stable has been proved so. The solvers are in double
precision. Their errors are those of the theory, which the tests observe, and none is returned. Exact solutions of
the discrete equations in one dimension are in `nimblecas.pdenum`, whose schemes are fixed.

| Group | Name | What it is |
|---|---|---|
| Stencils | `stencil_weights` | The weights w for a derivative of the given `order` at the given offsets, exact rationals. The sum of w_i u(x + offset_i h) is h^order u^(order)(x) up to O(h^n) for n offsets. The formula is exact for all polynomials of degree below n |
| Stencils | `differentiate_samples` | The derivative at every node of values at equal distances `h`, from the nearest nodes: `order` + `accuracy` of them, or one more where that number is even. The error is O(h^accuracy). The defaults are `order` 1 and `accuracy` 4 |
| One-step schemes | `SchemeTerm` | One term of a scheme: `offset`, in nodes, and `weight`, an exact rational |
| One-step schemes | `OneStepScheme` | Two lists of terms, `next` and `known`. The scheme is the sum of next.weight u^(n+1)(j + offset) equal to the sum of known.weight u^n(j + offset) |
| One-step schemes | `AdvectionScheme` | The schemes for u_t + c u_x = 0: `central`, `upwind`, `lax_friedrichs`, `lax_wendroff`, `beam_warming`, `fromm`, `backward_euler` and `crank_nicolson` |
| One-step schemes | `advection_scheme` | The advection scheme of a kind, at `ratio` = c dt / h |
| One-step schemes | `DiffusionScheme` | The schemes for u_t = D u_xx: `forward_euler`, `backward_euler`, `crank_nicolson`, and `crandall`, of order 4 in h with theta = 1/2 - 1/(12 ratio) |
| One-step schemes | `diffusion_scheme` | The diffusion scheme of a kind, at `ratio` = D dt / h^2, which is above 0 |
| One-step schemes | `amplification_factor` | The factor g(theta) by which one step multiplies exp(i j theta) |
| One-step schemes | `VonNeumann` | `stable`, true when \|g\| <= 1 for all theta, which is equivalent to a stable l2 norm; and `cos_theta`, when the scheme is unstable, the cosine of a wave that grows |
| One-step schemes | `von_neumann` | The stability of a scheme, exactly, by the signs of a polynomial in cos(theta) between its roots |
| One-step schemes | `modified_equation` | The coefficients c_0 to c_count with log g = sum c_m (i theta)^m. The scheme solves dt u_t = sum c_m h^m d^m u / dx^m to all orders |
| One-step schemes | `scheme_order` | The order p, with an error O(h^p), for dt u_t = `coefficient` h^`derivative` d^`derivative` u at a fixed ratio. Orders above 20 - `derivative` are not told apart from that number |
| One-step schemes | `march_scheme` | `steps` steps of a scheme on the values `u`, periodic, or with the first and last values fixed |
| Rectangles | `PlaneGrid` | `intervals`, each at least 2, for each axis; `lower` and `upper`. Node (i, j) is entry i + j * (intervals[0] + 1) of a list |
| Rectangles | `PlaneFunction` | A function f(x, y) of two coordinates |
| Rectangles | `PlaneEvolution` | A function of x, y and t |
| Rectangles | `sample_plane` | The values of a function at the nodes of a grid |
| Rectangles | `solve_poisson_grid` | The solution of -Laplacian(u) = f, with u = `boundary` at the border. `order` 2 uses five points; `order` 4 uses nine points with a corrected f, which is also evaluated at the border. Solved by conjugate gradients with algebraic multigrid |
| Rectangles | `PlaneProblem` | `coefficient`, D for heat or the speed c for waves; `source`; and `boundary`, the values at the border |
| Rectangles | `solve_heat_grid` | The solution of u_t = D Laplacian(u) + source from time 0 to `end`, by the alternating directions of Peaceman and Rachford in `steps` steps. It is stable for every step, and of order 2 in the step and the widths |
| Rectangles | `solve_wave_grid` | The solution of u_tt = c^2 Laplacian(u) + source, from `displacement` and `velocity`, by central differences, of order 2 |
| Rectangles | `solve_reaction_diffusion` | The solutions u_k of u_t = D_k Laplacian(u_k) + R_k(u), without flux through the border, from values at the nodes. Strang splitting of order 2: Crank-Nicolson steps along each axis around a Heun step of the reaction |

## Limits

- `stencil_weights` takes distinct offsets, at most 30 of them, and more offsets than `order`.
- `differentiate_samples` takes `h` above 0, `order` at most 4 and `accuracy` from 1 to 8.
- A `SchemeTerm` has an `offset` from -20 to 20. Each list of a `OneStepScheme` has 1 to 41 terms, with
  distinct offsets.
- `diffusion_scheme` takes a ratio above 0.
- `modified_equation` takes `count` at most 20.
- `scheme_order` takes `derivative` from 1 to 4.
- `march_scheme` takes at least as many values as the scheme is wide, and at most 1 000 000. A scheme with fixed
  ends needs offsets of -1, 0 and 1 only.
- A `PlaneGrid` has at most 1 000 000 nodes in all.
- `solve_heat_grid` takes D above 0 and an `end` above 0.
- `solve_wave_grid` takes c above 0. The step must satisfy c dt sqrt(1/hx^2 + 1/hy^2) <= 1.
- `solve_reaction_diffusion` takes at most 20 components, each with D_k >= 0.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An argument outside the stated range, or data that are not finite at a node. Examples: `stencil_weights`, for offsets that are not distinct; `von_neumann`, when the left side annihilates a wave; `modified_equation`, when constants do not stay constant; `scheme_order`, when the scheme is not consistent with the equation; `solve_wave_grid`, when the step breaks its condition |
| `not_converged` | A linear system whose residual stays large |

## Example

The tests use the helpers `q`, which turns a string into a `BigRational`, and `t.expect`, which records a check. `q`
is defined at the top of `tests/finite_differences_tests.cpp`. The `upwind` in the first line is the enumerator of
`AdvectionScheme`, brought in by `using enum AdvectionScheme;` in the same test. The calls below are copied from the
tests:

```cpp
import nimblecas.bigrational;

auto q(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational::from_int(-987654321)); }

const auto shifted = march_scheme(advection_scheme(upwind, q("1")).value(), {1, 2, 3, 4}, 3, true).value();
t.expect(shifted == std::vector<double>{2, 3, 4, 1}, "a shift");
```

The check passes when the output is `{2, 3, 4, 1}`: the four periodic values moved three nodes along the grid.

## Verification

`tests/finite_differences_tests.cpp` checks known answers. Its header names the classical stencils of Fornberg,
Math. Comp. 51 (1988), and the stability limits and orders of LeVeque's book on finite difference methods. It also
names manufactured solutions, for the observed orders. The suites are `stencils`, `stability`, `modified equations`,
`rectangles` and `reaction and diffusion`.

They check the stencils for the first and second derivatives, a one-sided stencil and a mean against the classical
weights. They check the order of a derivative by `differentiate_samples`, with the helper `order`, which compares
the observed order of two errors with the expected one to within 0.25. They check the stability limits of the
advection and diffusion schemes, and the modified equations of upwind and Lax-Wendroff. They check the orders of the
schemes, and a decay rate of a sine under Crandall's scheme. For rectangles they check the orders of Poisson's
equation, of the alternating directions and of the wave solver, and the step condition of the wave solver. The
reaction-diffusion test checks the order of Strang's splitting.
