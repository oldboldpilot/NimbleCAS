// NimbleCAS Kalman, Extended Kalman (EKF), and Unscented Kalman (UKF) Filters.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: State estimation is NUMERICAL (double precision). Dimension mismatches,
// non-finite inputs, or singular/non-SPD innovation or state covariances return
// MathError::domain_error cleanly on the Result<T> railway (Rule 32). A step whose state,
// covariance, innovation or log likelihood does not fit in a double gives MathError::overflow.

export module nimblecas.kalman;

import std;
import nimblecas.core;

export namespace nimblecas::kalman {

struct KalmanState {
    std::vector<double> x;  // n
    std::vector<double> P;  // n x n row-major
    std::size_t dim{0};
};

struct KalmanUpdateResult {
    KalmanState state;
    std::vector<double> innovation;  // m
    std::vector<double> S;           // m x m innovation covariance
    double log_likelihood{0.0};
};

struct UkfParams {
    double alpha{1e-3};
    double beta{2.0};
    double kappa{0.0};
};

// Linear Kalman predict: x_{k|k-1} = F x + B u, P_{k|k-1} = F P F^T + Q.
[[nodiscard]] auto kalman_predict(
    const KalmanState& state,
    std::span<const double> F,
    std::span<const double> Q,
    std::span<const double> u = {},
    std::span<const double> B = {}) -> Result<KalmanState>;

// Linear Kalman update with Joseph-form covariance update for PSD stability.
[[nodiscard]] auto kalman_update(
    const KalmanState& state,
    std::span<const double> z,
    std::span<const double> H,
    std::span<const double> R) -> Result<KalmanUpdateResult>;

// Extended Kalman Filter (EKF) predict & update.
[[nodiscard]] auto ekf_predict(
    const KalmanState& state,
    const std::function<std::vector<double>(std::span<const double>)>& f,
    const std::function<std::vector<double>(std::span<const double>)>& F_jac,
    std::span<const double> Q) -> Result<KalmanState>;

[[nodiscard]] auto ekf_update(
    const KalmanState& state,
    std::span<const double> z,
    const std::function<std::vector<double>(std::span<const double>)>& h,
    const std::function<std::vector<double>(std::span<const double>)>& H_jac,
    std::span<const double> R) -> Result<KalmanUpdateResult>;

// Unscented Kalman Filter (UKF) predict & update (Merwe scaled sigma points).
[[nodiscard]] auto ukf_predict(
    const KalmanState& state,
    const std::function<std::vector<double>(std::span<const double>)>& f,
    std::span<const double> Q,
    UkfParams params = {}) -> Result<KalmanState>;

[[nodiscard]] auto ukf_update(
    const KalmanState& state,
    std::span<const double> z,
    const std::function<std::vector<double>(std::span<const double>)>& h,
    std::span<const double> R,
    UkfParams params = {}) -> Result<KalmanUpdateResult>;

}  // namespace nimblecas::kalman
