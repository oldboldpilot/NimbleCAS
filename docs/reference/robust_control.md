# `nimblecas.robust_control` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/robust_control/robust_control.cppm`

H2 and H-infinity synthesis for continuous and discrete-time plants with any direct terms, and the structured singular value (mu) at one matrix and over a range of frequencies. Namespace `nimblecas::design`.

```cpp
import nimblecas.robust_control;
```

Depends on [`dense_matrix`](dense_matrix.md) and [`linear_systems`](linear_systems.md) in the interface.

## Honesty boundary

- Synthesis is in double precision. A controller is returned only after its closed loop is formed and checked for stability, with the norm that is stated.
- `mu` over a range gives upper and lower bounds. The upper bound is proven by scalings to about 1e-6. The lower bound comes from a search and can be far too small with real blocks.
- `hinf_controller` uses bisection to tolerance (1e-10 to 1) and finds the smallest achievable level.
- Assumptions: the plant is stabilizable from u and detectable from y, D12 has full column rank and D21 full row rank, and the transfer functions from u to z and from w to y have no zeros on the boundary of stability. In discrete time H-infinity synthesis needs the ranks for the values of these transfer functions at z = -1 instead, and no pole there.

## Types

| Name | Meaning |
|---|---|
| `ControlledPlant` | `system` (a state-space model), `controls` (number of control inputs u, the last of the system's inputs), and `measurements` (number of measurement outputs y, the last of the system's outputs). |
| `ControllerDesign` | `controller` (a state-space model, u = K y), `closed_loop` (from w to z), `norm` (H2 or H-infinity), and `level` (the design level for H-infinity). |
| `Uncertainty` | An enum: `real_repeated` (a real scalar times the identity), `complex_repeated` (a complex scalar times the identity), or `full` (any complex matrix). |
| `UncertaintyBlock` | `kind` and `size`. Blocks are on the diagonal of the perturbation. |
| `MuResult` | `lower` and `upper` bounds (1 over the smallest perturbation size that makes 1 - m delta singular), a `perturbation` matrix proving the lower bound (empty if none was found), and 0 for `lower` when no perturbation was found. |
| `MuPeak` | `lower` and `upper` bounds of mu over the range, the `frequency` where the lower was found, the `perturbation` there, and the number of `intervals` the range was divided into for the upper bound. |

## API

| Group | Functions |
|---|---|
| Closing the loop | `close_loop` |
| H2 synthesis | `h2_controller` |
| H-infinity synthesis | `hinf_controller_at`, `hinf_controller` |
| Structured singular value | `mu`, `mu_over_range` |

## Errors

| Error | When |
|---|---|
| `domain_error` | bad shapes or values, no solution of the problem as posed (for example, D12 without full column rank, D21 without full row rank), or a plant with no controller of the kind asked for |
| `not_converged` | an iteration did not converge, or its result failed the check; for `mu_over_range`, the range was divided more than 5000 times |
| `not_implemented` | `mu` of more than 20 rows, or `mu_over_range` with more than 20 states and rows together |

## Limits

- `mu` works with matrices up to 20 rows (not_implemented beyond).
- `mu_over_range` can handle at most 20 total rows (states plus blocks combined).
- In H2, the continuous-time synthesis requires some feedback to remove the direct term from w to z (domain_error if none works); discrete time allows any direct term.

## Example

From `tests/robust_control_tests.cpp`. Design an H-infinity controller for a system with continuous-time state dynamics:

```cpp
using namespace nimblecas::design;
using nimblecas::lti::from_rows;
const auto a = from_rows({{-1, 2, 0}, {0.5, 1, -1}, {0, 1, -2}}).value();
const auto b = from_rows({{1, 0, 0}, {0, 0.5, 1}, {1, 0, 0.5}}).value();
const auto c = from_rows({{1, 0, 0}, {0, 0, 0}, {0, 1, 1}}).value();
const auto d = from_rows({{0.2, 0.1, 0}, {0.3, 0.4, 1}, {0.1, 1, 0.3}}).value();
const auto sys = lti::make_state_space(a, b, c, d).value();
const ControlledPlant plant{.system = sys, .controls = 1, .measurements = 1};
const auto design = hinf_controller(plant, 1e-7).value();
// design.level is 2.36502, the least level; design.norm is the norm of the closed loop
```

## See also

[`nimblecas.control_design`](control_design.md) has synthesis for plants without direct terms. [`nimblecas.linear_systems`](linear_systems.md) covers state-space models and their analysis.
