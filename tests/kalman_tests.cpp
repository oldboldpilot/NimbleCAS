// Tests for nimblecas.kalman: Linear KF, EKF, and UKF.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.kalman;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::kalman::KalmanState;
using nimblecas::kalman::ekf_predict;
using nimblecas::kalman::ekf_update;
using nimblecas::kalman::kalman_predict;
using nimblecas::kalman::kalman_update;
using nimblecas::kalman::ukf_predict;
using nimblecas::kalman::ukf_update;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.kalman")
        .test("linear_kalman_1d_exact_closed_form",
              [](TestContext& t) {
                  // Scalar random walk: x_{k|k-1} = x_{k-1}, P = 1 + 0 = 1; z = 2, R = 1 -> K = 0.5, x = 1.0, P = 0.5
                  KalmanState s{.x = {0.0}, .P = {1.0}, .dim = 1};
                  const std::vector<double> F1{1.0}, Q1{0.0}, z1{2.0}, H1{1.0}, R1{1.0};
                  auto pred = kalman_predict(s, F1, Q1);
                  t.expect(pred.has_value(), "predict succeeds");
                  if (!pred) return;
                  auto upd = kalman_update(*pred, z1, H1, R1);
                  t.expect(upd.has_value(), "update succeeds");
                  if (upd) {
                      t.expect(std::abs(upd->state.x[0] - 1.0) < 1e-12, "posterior mean == 1.0");
                      t.expect(std::abs(upd->state.P[0] - 0.5) < 1e-12, "posterior var == 0.5");
                      t.expect(std::abs(upd->innovation[0] - 2.0) < 1e-12, "innovation == 2.0");
                  }
              })
        .test("ekf_and_ukf_agree_with_kf_on_linear_2d_model",
              [](TestContext& t) {
                  // 2D constant-velocity model: x = [pos, vel], dt = 1
                  const std::vector<double> F = {1.0, 1.0, 0.0, 1.0};
                  const std::vector<double> Q = {0.01, 0.0, 0.0, 0.01};
                  const std::vector<double> H = {1.0, 0.0};
                  const std::vector<double> R = {0.25};

                  KalmanState init{.x = {0.0, 1.0}, .P = {1.0, 0.0, 0.0, 1.0}, .dim = 2};

                  auto f_fn = [](std::span<const double> x) {
                      return std::vector<double>{x[0] + x[1], x[1]};
                  };
                  auto F_jac = [&](std::span<const double>) { return F; };
                  auto h_fn = [](std::span<const double> x) { return std::vector<double>{x[0]}; };
                  auto H_jac = [&](std::span<const double>) { return H; };

                  auto kf_p = kalman_predict(init, F, Q);
                  auto ekf_p = ekf_predict(init, f_fn, F_jac, Q);
                  auto ukf_p = ukf_predict(init, f_fn, Q);
                  t.expect(kf_p && ekf_p && ukf_p, "all 3 predicts succeed");
                  if (!kf_p || !ekf_p || !ukf_p) return;

                  const std::vector<double> z = {1.2};
                  auto kf_u = kalman_update(*kf_p, z, H, R);
                  auto ekf_u = ekf_update(*ekf_p, z, h_fn, H_jac, R);
                  auto ukf_u = ukf_update(*ukf_p, z, h_fn, R);
                  t.expect(kf_u && ekf_u && ukf_u, "all 3 updates succeed");
                  if (kf_u && ekf_u && ukf_u) {
                      t.expect(std::abs(kf_u->state.x[0] - ekf_u->state.x[0]) < 1e-12,
                               "EKF matches KF on linear model");
                      t.expect(std::abs(kf_u->state.x[0] - ukf_u->state.x[0]) < 1e-9,
                               "UKF matches KF on linear model");
                      t.expect(std::abs(kf_u->state.P[0] - ukf_u->state.P[0]) < 1e-9,
                               "UKF covariance matches KF");
                  }
              })
        .test("singular_R_rejected_with_domain_error",
              [](TestContext& t) {
                  KalmanState s{.x = {0.0}, .P = {0.0}, .dim = 1};
                  const std::vector<double> z1{1.0}, H1{1.0}, R0{0.0};
                  auto bad = kalman_update(s, z1, H1, R0);
                  t.expect(bad == std::unexpected(MathError::domain_error),
                           "singular S -> domain_error");
              })
        .test("results_that_do_not_fit_are_errors",
              [](TestContext& t) {
                  // Every input is finite; F x and F P F^T are not.
                  const KalmanState big{.x = {1e200}, .P = {1.0}, .dim = 1};
                  const std::vector<double> F{1e200}, Q{0.0}, H{1.0}, R{1.0}, z{-1.7e308};
                  const auto overflow = std::unexpected(MathError::overflow);
                  t.expect(kalman_predict(big, F, Q) == overflow, "linear predict");
                  const auto f = [](std::span<const double> x) { return std::vector<double>{x[0]}; };
                  const auto jacobian = [&](std::span<const double>) { return F; };
                  t.expect(ekf_predict(big, f, jacobian, Q) == overflow, "extended predict");
                  const auto far = [](std::span<const double> x) { return std::vector<double>{1e300 * x[0]}; };
                  t.expect(ukf_predict(KalmanState{.x = {1.0}, .P = {1.0}, .dim = 1}, far, Q,
                                       {.alpha = 1.0}) == overflow,
                           "unscented predict");
                  const KalmanState wide{.x = {1.7e308}, .P = {1.0}, .dim = 1};
                  t.expect(kalman_update(wide, z, H, R) == overflow, "innovation too large");
                  const auto unit = [](std::span<const double>) { return std::vector<double>{1.0}; };
                  t.expect(ekf_update(wide, z, f, unit, R) == overflow, "extended update");
              })
        .run();
}
