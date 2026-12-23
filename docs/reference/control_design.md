# nimblecas.control_design

Controller and observer design on the models of `nimblecas.linear_systems`. Namespace
`nimblecas::design`.

## Honesty boundary

- Numerical parts are double precision. `circle_criterion` and `popov_criterion` decide exactly for
  the doubles given; the nonlinear design functions are symbolic.
- A Riccati solution is returned only if it stabilizes and its relative residual is at most 1e-7.
  A quadratic program is returned only if the optimality conditions hold to 1e-7.
- `ackermann` is ill-conditioned beyond a few states. `place` does not promise the best
  conditioning; it reports the one it reached.
- `h2_synthesis`, `hinf_central` and `hinf_synthesis`: continuous time, D11 = 0 and D22 = 0.
  `gamma` of `hinf_synthesis` is optimal to the tolerance and to the accuracy of the Riccati
  solutions.
- `solve_qp` does not tell infeasible from unbounded: both are `not_converged`.
- `describing_function` is a quadrature; `limit_cycles` is a prediction of the method, only for a
  real describing function, and sees only the crossovers that `margins` sees.
- A `false` from the circle or Popov criterion proves nothing. The Popov multiplier is searched on
  a grid.
- `mu_bounds` handles full complex blocks only: no repeated scalar or real uncertainty. At most 20
  rows. The bounds can differ.
- `armax` finds a local minimum. `subspace_identify` returns a model up to a change of state
  coordinates, and its choice of order is the caller's.
- `feedback_linearization` and `sliding_mode` do not examine the zero dynamics. The laws hold where
  the decoupling term is not zero.

## API

| Group | Functions |
|---|---|
| Riccati | `care`, `dare`, `riccati` |
| Placement and observers | `ackermann`, `place`, `observer_gain`, `observer_controller` |
| Linear quadratic | `lqr`, `kalman_gain`, `lqi`, `lqg` |
| Robust synthesis | `h2_synthesis`, `hinf_central`, `hinf_synthesis`, `mu_bounds` |
| PID and compensators | `pid_transfer`, `fit_fopdt`, `tune_step`, `tune_ultimate`, `design_pid`, `lead_lag`, `smith_predictor` |
| Predictive control | `solve_qp`, `mpc` |
| Nonlinear | `lie_derivative`, `relative_degree`, `feedback_linearization`, `sliding_mode`, `backstepping`, `simulate_mrac` |
| Describing functions | `describing_function`, `df_saturation`, `df_dead_zone`, `df_relay`, `df_hysteresis_relay`, `limit_cycles` |
| Absolute stability | `circle_criterion`, `popov_criterion` |
| Scheduling | `schedule_lqr`, `scheduled_gain` |
| Identification | `arx`, `armax`, `subspace_identify`, `fit_frequency_response` |

## Errors

| Error | When |
|---|---|
| `domain_error` | bad shapes or values, or no solution of the problem as posed |
| `not_converged` | an iteration did not converge, or its result failed the check |
| `undefined_value` | a value that is not finite |
| `not_implemented` | a case or size outside what is computed |

## Example

```cpp
using namespace nimblecas::design;
using nimblecas::lti::from_rows;
const auto a = from_rows({{0, 1}, {0, 0}}).value();
const auto b = from_rows({{0}, {1}}).value();
const std::vector<Complex> poles{{-2, 1}, {-2, -1}};
const auto k = ackermann(a, b, poles).value();   // {5, 4}
```
