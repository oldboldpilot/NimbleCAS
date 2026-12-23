# `nimblecas.kalman` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/kalman/kalman.cppm` · Tests: `tests/kalman_tests.cpp`

Standalone numerical state estimation: Linear Kalman Filter (with Joseph-form covariance
update), Extended Kalman Filter (EKF), and Unscented Kalman Filter (UKF, Merwe scaled
sigma points).

```cpp
import nimblecas.kalman;
```

Depends on [`core`](core.md).

## Honesty boundary

All routines are **numerical (`double`)**. Dimension mismatches, non-finite inputs, or
singular / non-positive-definite covariances return `MathError::domain_error` cleanly on
`Result<T>`. A step whose result state, covariance, innovation or log likelihood does not fit in a double
returns `MathError::overflow`. Every result is checked on the way out, so finite inputs can still
overflow in a product.

## API

| Symbol | Role |
| :--- | :--- |
| `kalman_predict` / `kalman_update` | Linear Kalman filter predict & Joseph-form update + log-likelihood. |
| `ekf_predict` / `ekf_update` | Extended Kalman filter for nonlinear `f`, `h` with Jacobians. |
| `ukf_predict` / `ukf_update` | Unscented Kalman filter using Cholesky sigma points (`UkfParams`). |

## Types

| Name | Meaning |
| :--- | :--- |
| `KalmanState` | `x` (the state estimate, length n), `P` (the covariance, n by n, row by row) and `dim` (n). Used by the predict and update functions. |
| `KalmanUpdateResult` | `state` (the updated estimate), `innovation` (length m), `S` (the m by m innovation covariance) and `log_likelihood`. Returned by `kalman_update`. |

## See also

- [Documentation hub](../Index.md) · [`smc`](smc.md)
