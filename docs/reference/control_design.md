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

## Limits from the code

- `solve_qp` and `mpc`: at most 600 variables plus equality constraints and 2000 inequality constraints. `mpc` takes a horizon of at most 200 steps, and at most 500 inputs over the horizon.
- `arx`, `armax`: at most 20 numerator and denominator terms (10 noise terms for `armax`), and a delay of at most 1000.
- `subspace_identify`: at most 20000 samples.
- `mu_bounds`: at most 20 rows.

## Types

| Name | Meaning |
|---|---|
| `RiccatiSolution` | `x` (the solution), `gain` (u = -gain x stabilizes), `closed_loop_poles` and `residual` (relative). |
| `Placement` | `gain` and `eigenvector_condition` (smaller is less sensitive). |
| `KalmanGain` | `gain` and the error `covariance`. |
| `GeneralizedPlant` | The matrices `a`, `b1`, `b2`, `c1`, `c2`, `d12` and `d21` of x' = A x + B1 w + B2 u, z = C1 x + D12 u, y = C2 x + D21 w. |
| `Synthesis` | The `controller` (u = K y), the `closed_loop` (from w to z), the `norm` and the level `gamma`. |
| `Pid` | `kp`, `ki`, `kd` and the derivative filter time constant `tf`. |
| `Fopdt` | First order plus dead time: `gain`, `time` and `delay`. |
| `TuningRule`, `PidKind`, `UltimateRule` | The tuning rules and controller shapes (`p`, `pi`, `pid`). |
| `SmithPredictor` | The `controller` and the `nominal` response. |
| `QuadraticProgram` | `h`, `f`, `g`, `bound`, `e` and `value`: minimize x'hx/2 + f'x with g x <= bound and e x = value. |
| `QpSolution` | `x`, the multipliers, `objective` and `kkt_residual`. |
| `Limits` | `lower` and `upper` bounds (infinite entries mean no bound). |
| `MpcProblem`, `MpcStep` | The predictive control problem (`model`, weights `q` and `r`, `terminal`, `horizon`, input, state and rate limits) and its first move, with the predicted `inputs`, `states` and `cost`. |
| `AffineSystem`, `RelativeDegree`, `SlidingMode`, `StrictFeedback`, `Backstepping` | Symbolic nonlinear models and their designs. |
| `Mrac`, `MracResult` | The adaptive design (`a`, `b`, `am`, `bm`, `q`, and the adaptation rates) and its simulation. |
| `LimitCycle` | `amplitude` and `frequency`. |
| `Popov` | `satisfied` and the multiplier `multiplier`. |
| `MuBounds` | `lower` and `upper`. |
| `GainSchedule` | `points` (increasing) and `gains`. |
| `PolynomialModel` | The ARX or ARMAX model: `a`, `b`, `c` and `residual_variance`. |
| `SubspaceModel` | `system` (discrete, up to a change of coordinates) and the `singular_values`. |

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
import nimblecas.linear_systems;

using namespace nimblecas::design;
using nimblecas::lti::from_rows;
const auto a = from_rows({{0, 1}, {0, 0}}).value();
const auto b = from_rows({{0}, {1}}).value();
const std::vector<Complex> poles{{-2, 1}, {-2, -1}};
const auto k = ackermann(a, b, poles).value();   // {5, 4}
```
