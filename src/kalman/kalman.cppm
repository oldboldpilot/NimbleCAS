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

namespace nimblecas::kalman {
namespace {

[[nodiscard]] auto all_finite(std::span<const double> v) noexcept -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

[[nodiscard]] auto validate_state(const KalmanState& s) noexcept -> bool {
    return s.dim > 0 && s.x.size() == s.dim && s.P.size() == s.dim * s.dim &&
           all_finite(s.x) && all_finite(s.P);
}

[[nodiscard]] auto matmul(std::span<const double> A, std::size_t r, std::size_t k,
                          std::span<const double> B, std::size_t c) -> std::vector<double> {
    std::vector<double> C(r * c, 0.0);
    for (std::size_t i = 0; i < r; ++i) {
        for (std::size_t t = 0; t < k; ++t) {
            const double a = A[i * k + t];
            for (std::size_t j = 0; j < c; ++j) {
                C[i * c + j] += a * B[t * c + j];
            }
        }
    }
    return C;
}

[[nodiscard]] auto transpose(std::span<const double> A, std::size_t r, std::size_t c)
    -> std::vector<double> {
    std::vector<double> T(c * r, 0.0);
    for (std::size_t i = 0; i < r; ++i) {
        for (std::size_t j = 0; j < c; ++j) {
            T[j * r + i] = A[i * c + j];
        }
    }
    return T;
}

auto symmetrize(std::vector<double>& M, std::size_t n) noexcept -> void {
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double avg = 0.5 * (M[i * n + j] + M[j * n + i]);
            M[i * n + j] = avg;
            M[j * n + i] = avg;
        }
    }
}

// Finite input can still overflow in a product, so every result is checked on the way out.
[[nodiscard]] auto finite_result(KalmanState s) -> Result<KalmanState> {
    if (!all_finite(s.x) || !all_finite(s.P)) {
        return make_error<KalmanState>(MathError::overflow);
    }
    return s;
}

[[nodiscard]] auto finite_result(KalmanUpdateResult u) -> Result<KalmanUpdateResult> {
    if (!all_finite(u.state.x) || !all_finite(u.state.P) || !all_finite(u.innovation) || !all_finite(u.S) ||
        !std::isfinite(u.log_likelihood)) {
        return make_error<KalmanUpdateResult>(MathError::overflow);
    }
    return u;
}

// Lower-triangular Cholesky L such that L * L^T == A (symmetric positive definite).
[[nodiscard]] auto cholesky(std::span<const double> A, std::size_t n) -> Result<std::vector<double>> {
    if (A.size() != n * n || !all_finite(A)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> L(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double sum = 0.5 * (A[i * n + j] + A[j * n + i]);
            for (std::size_t k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (sum <= 0.0 || !std::isfinite(sum)) {
                    return make_error<std::vector<double>>(MathError::domain_error);
                }
                L[i * n + j] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return L;
}

// Solve (L * L^T) * x = b for a single RHS vector b of length m.
[[nodiscard]] auto cholesky_solve_vec(std::span<const double> L, std::size_t m,
                                      std::span<const double> b) -> std::vector<double> {
    std::vector<double> y(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        double s = b[i];
        for (std::size_t k = 0; k < i; ++k) s -= L[i * m + k] * y[k];
        y[i] = s / L[i * m + i];
    }
    std::vector<double> x(m, 0.0);
    for (std::size_t i = m; i-- > 0;) {
        double s = y[i];
        for (std::size_t k = i + 1; k < m; ++k) s -= L[k * m + i] * x[k];
        x[i] = s / L[i * m + i];
    }
    return x;
}

// Compute K = P_xz * S^{-1} where P_xz is n x m and S = L * L^T is m x m.
[[nodiscard]] auto solve_gain(std::span<const double> P_xz, std::size_t n, std::size_t m,
                              std::span<const double> L) -> std::vector<double> {
    // K^T = S^{-1} * P_xz^T
    std::vector<double> K(n * m, 0.0);
    std::vector<double> row(m, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < m; ++j) row[j] = P_xz[i * m + j];
        auto sol = cholesky_solve_vec(L, m, row);
        for (std::size_t j = 0; j < m; ++j) K[i * m + j] = sol[j];
    }
    return K;
}

}  // namespace

auto kalman_predict(
    const KalmanState& state,
    std::span<const double> F,
    std::span<const double> Q,
    std::span<const double> u,
    std::span<const double> B) -> Result<KalmanState> {
    const std::size_t n = state.dim;
    if (!validate_state(state) || F.size() != n * n || Q.size() != n * n ||
        !all_finite(F) || !all_finite(Q)) {
        return make_error<KalmanState>(MathError::domain_error);
    }

    auto x_next = matmul(F, n, n, state.x, 1);
    if (!u.empty()) {
        const std::size_t k_u = u.size();
        if (B.size() != n * k_u || !all_finite(u) || !all_finite(B)) {
            return make_error<KalmanState>(MathError::domain_error);
        }
        auto bu = matmul(B, n, k_u, u, 1);
        for (std::size_t i = 0; i < n; ++i) x_next[i] += bu[i];
    } else if (!B.empty()) {
        return make_error<KalmanState>(MathError::domain_error);
    }

    auto FP = matmul(F, n, n, state.P, n);
    auto FT = transpose(F, n, n);
    auto P_next = matmul(FP, n, n, FT, n);
    for (std::size_t i = 0; i < n * n; ++i) P_next[i] += Q[i];
    symmetrize(P_next, n);

    return finite_result(KalmanState{std::move(x_next), std::move(P_next), n});
}

auto kalman_update(
    const KalmanState& state,
    std::span<const double> z,
    std::span<const double> H,
    std::span<const double> R) -> Result<KalmanUpdateResult> {
    const std::size_t n = state.dim;
    const std::size_t m = z.size();
    if (!validate_state(state) || m == 0 || H.size() != m * n || R.size() != m * m ||
        !all_finite(z) || !all_finite(H) || !all_finite(R)) {
        return make_error<KalmanUpdateResult>(MathError::domain_error);
    }

    auto Hx = matmul(H, m, n, state.x, 1);
    std::vector<double> innov(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) innov[i] = z[i] - Hx[i];

    auto HT = transpose(H, m, n);
    auto PHT = matmul(state.P, n, n, HT, m);       // n x m
    auto S = matmul(H, m, n, PHT, m);              // m x m
    for (std::size_t i = 0; i < m * m; ++i) S[i] += R[i];
    symmetrize(S, m);

    auto L = cholesky(S, m);
    if (!L) return make_error<KalmanUpdateResult>(L.error());

    auto K = solve_gain(PHT, n, m, *L);           // n x m
    auto Ky = matmul(K, n, m, innov, 1);
    std::vector<double> x_post = state.x;
    for (std::size_t i = 0; i < n; ++i) x_post[i] += Ky[i];

    // Joseph form: P_post = (I - K H) P (I - K H)^T + K R K^T
    auto I_KH = matmul(K, n, m, H, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            I_KH[i * n + j] = (i == j ? 1.0 : 0.0) - I_KH[i * n + j];
        }
    }
    auto I_KH_T = transpose(I_KH, n, n);
    auto tmp1 = matmul(I_KH, n, n, state.P, n);
    auto P_post = matmul(tmp1, n, n, I_KH_T, n);

    auto KT = transpose(K, n, m);
    auto KR = matmul(K, n, m, R, m);
    auto KRKT = matmul(KR, n, m, KT, n);
    for (std::size_t i = 0; i < n * n; ++i) P_post[i] += KRKT[i];
    symmetrize(P_post, n);

    auto Sinv_y = cholesky_solve_vec(*L, m, innov);
    double quad = 0.0;
    double log_det = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        quad += innov[i] * Sinv_y[i];
        log_det += 2.0 * std::log((*L)[i * m + i]);
    }
    const double ll = -0.5 * (static_cast<double>(m) * std::log(2.0 * std::numbers::pi) + log_det + quad);

    return finite_result(KalmanUpdateResult{
        .state = KalmanState{std::move(x_post), std::move(P_post), n},
        .innovation = std::move(innov),
        .S = std::move(S),
        .log_likelihood = ll,
    });
}

auto ekf_predict(
    const KalmanState& state,
    const std::function<std::vector<double>(std::span<const double>)>& f,
    const std::function<std::vector<double>(std::span<const double>)>& F_jac,
    std::span<const double> Q) -> Result<KalmanState> {
    const std::size_t n = state.dim;
    if (!validate_state(state) || !f || !F_jac || Q.size() != n * n || !all_finite(Q)) {
        return make_error<KalmanState>(MathError::domain_error);
    }
    auto x_next = f(state.x);
    auto F = F_jac(state.x);
    if (x_next.size() != n || F.size() != n * n || !all_finite(x_next) || !all_finite(F)) {
        return make_error<KalmanState>(MathError::domain_error);
    }
    auto FP = matmul(F, n, n, state.P, n);
    auto FT = transpose(F, n, n);
    auto P_next = matmul(FP, n, n, FT, n);
    for (std::size_t i = 0; i < n * n; ++i) P_next[i] += Q[i];
    symmetrize(P_next, n);
    return finite_result(KalmanState{std::move(x_next), std::move(P_next), n});
}

auto ekf_update(
    const KalmanState& state,
    std::span<const double> z,
    const std::function<std::vector<double>(std::span<const double>)>& h,
    const std::function<std::vector<double>(std::span<const double>)>& H_jac,
    std::span<const double> R) -> Result<KalmanUpdateResult> {
    const std::size_t n = state.dim;
    const std::size_t m = z.size();
    if (!validate_state(state) || m == 0 || !h || !H_jac || R.size() != m * m ||
        !all_finite(z) || !all_finite(R)) {
        return make_error<KalmanUpdateResult>(MathError::domain_error);
    }
    auto z_pred = h(state.x);
    auto H = H_jac(state.x);
    if (z_pred.size() != m || H.size() != m * n || !all_finite(z_pred) || !all_finite(H)) {
        return make_error<KalmanUpdateResult>(MathError::domain_error);
    }

    std::vector<double> innov(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) innov[i] = z[i] - z_pred[i];

    auto HT = transpose(H, m, n);
    auto PHT = matmul(state.P, n, n, HT, m);
    auto S = matmul(H, m, n, PHT, m);
    for (std::size_t i = 0; i < m * m; ++i) S[i] += R[i];
    symmetrize(S, m);

    auto L = cholesky(S, m);
    if (!L) return make_error<KalmanUpdateResult>(L.error());

    auto K = solve_gain(PHT, n, m, *L);
    auto Ky = matmul(K, n, m, innov, 1);
    std::vector<double> x_post = state.x;
    for (std::size_t i = 0; i < n; ++i) x_post[i] += Ky[i];

    auto I_KH = matmul(K, n, m, H, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            I_KH[i * n + j] = (i == j ? 1.0 : 0.0) - I_KH[i * n + j];
        }
    }
    auto I_KH_T = transpose(I_KH, n, n);
    auto P_post = matmul(matmul(I_KH, n, n, state.P, n), n, n, I_KH_T, n);
    auto KRKT = matmul(matmul(K, n, m, R, m), n, m, transpose(K, n, m), n);
    for (std::size_t i = 0; i < n * n; ++i) P_post[i] += KRKT[i];
    symmetrize(P_post, n);

    auto Sinv_y = cholesky_solve_vec(*L, m, innov);
    double quad = 0.0;
    double log_det = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        quad += innov[i] * Sinv_y[i];
        log_det += 2.0 * std::log((*L)[i * m + i]);
    }
    const double ll = -0.5 * (static_cast<double>(m) * std::log(2.0 * std::numbers::pi) + log_det + quad);

    return finite_result(KalmanUpdateResult{
        .state = KalmanState{std::move(x_post), std::move(P_post), n},
        .innovation = std::move(innov),
        .S = std::move(S),
        .log_likelihood = ll,
    });
}

namespace {

struct SigmaPoints {
    std::vector<std::vector<double>> pts;
    std::vector<double> wm;
    std::vector<double> wc;
};

[[nodiscard]] auto generate_sigma_points(const KalmanState& state, UkfParams params)
    -> Result<SigmaPoints> {
    if (!validate_state(state) || params.alpha <= 0.0) {
        return make_error<SigmaPoints>(MathError::domain_error);
    }
    const std::size_t n = state.dim;
    const double nf = static_cast<double>(n);
    const double lambda = params.alpha * params.alpha * (nf + params.kappa) - nf;
    const double gamma_sq = nf + lambda;
    if (gamma_sq <= 0.0) {
        return make_error<SigmaPoints>(MathError::domain_error);
    }

    std::vector<double> scaled_P(n * n, 0.0);
    for (std::size_t i = 0; i < n * n; ++i) scaled_P[i] = gamma_sq * state.P[i];
    auto L = cholesky(scaled_P, n);
    if (!L) return make_error<SigmaPoints>(L.error());

    const std::size_t count = 2 * n + 1;
    SigmaPoints sp;
    sp.pts.resize(count, state.x);
    for (std::size_t col = 0; col < n; ++col) {
        for (std::size_t row = 0; row < n; ++row) {
            const double delta = (*L)[row * n + col];
            sp.pts[1 + col][row] += delta;
            sp.pts[1 + n + col][row] -= delta;
        }
    }

    sp.wm.assign(count, 0.5 / gamma_sq);
    sp.wc.assign(count, 0.5 / gamma_sq);
    sp.wm[0] = lambda / gamma_sq;
    sp.wc[0] = lambda / gamma_sq + (1.0 - params.alpha * params.alpha + params.beta);
    return sp;
}

}  // namespace

auto ukf_predict(
    const KalmanState& state,
    const std::function<std::vector<double>(std::span<const double>)>& f,
    std::span<const double> Q,
    UkfParams params) -> Result<KalmanState> {
    const std::size_t n = state.dim;
    if (!f || Q.size() != n * n || !all_finite(Q)) {
        return make_error<KalmanState>(MathError::domain_error);
    }
    auto sp = generate_sigma_points(state, params);
    if (!sp) return make_error<KalmanState>(sp.error());

    std::vector<std::vector<double>> y_pts;
    y_pts.reserve(sp->pts.size());
    std::vector<double> x_mean(n, 0.0);
    for (std::size_t k = 0; k < sp->pts.size(); ++k) {
        auto y = f(sp->pts[k]);
        if (y.size() != n || !all_finite(y)) {
            return make_error<KalmanState>(MathError::domain_error);
        }
        for (std::size_t i = 0; i < n; ++i) x_mean[i] += sp->wm[k] * y[i];
        y_pts.push_back(std::move(y));
    }

    std::vector<double> P_next(Q.begin(), Q.end());
    for (std::size_t k = 0; k < y_pts.size(); ++k) {
        const double w = sp->wc[k];
        for (std::size_t i = 0; i < n; ++i) {
            const double di = y_pts[k][i] - x_mean[i];
            for (std::size_t j = 0; j < n; ++j) {
                P_next[i * n + j] += w * di * (y_pts[k][j] - x_mean[j]);
            }
        }
    }
    symmetrize(P_next, n);
    return finite_result(KalmanState{std::move(x_mean), std::move(P_next), n});
}

auto ukf_update(
    const KalmanState& state,
    std::span<const double> z,
    const std::function<std::vector<double>(std::span<const double>)>& h,
    std::span<const double> R,
    UkfParams params) -> Result<KalmanUpdateResult> {
    const std::size_t n = state.dim;
    const std::size_t m = z.size();
    if (m == 0 || !h || R.size() != m * m || !all_finite(z) || !all_finite(R)) {
        return make_error<KalmanUpdateResult>(MathError::domain_error);
    }
    auto sp = generate_sigma_points(state, params);
    if (!sp) return make_error<KalmanUpdateResult>(sp.error());

    std::vector<std::vector<double>> z_pts;
    z_pts.reserve(sp->pts.size());
    std::vector<double> z_mean(m, 0.0);
    for (std::size_t k = 0; k < sp->pts.size(); ++k) {
        auto zp = h(sp->pts[k]);
        if (zp.size() != m || !all_finite(zp)) {
            return make_error<KalmanUpdateResult>(MathError::domain_error);
        }
        for (std::size_t i = 0; i < m; ++i) z_mean[i] += sp->wm[k] * zp[i];
        z_pts.push_back(std::move(zp));
    }

    std::vector<double> S(R.begin(), R.end());
    std::vector<double> P_xz(n * m, 0.0);
    for (std::size_t k = 0; k < z_pts.size(); ++k) {
        const double w = sp->wc[k];
        for (std::size_t i = 0; i < m; ++i) {
            const double dzi = z_pts[k][i] - z_mean[i];
            for (std::size_t j = 0; j < m; ++j) {
                S[i * m + j] += w * dzi * (z_pts[k][j] - z_mean[j]);
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            const double dxi = sp->pts[k][i] - state.x[i];
            for (std::size_t j = 0; j < m; ++j) {
                P_xz[i * m + j] += w * dxi * (z_pts[k][j] - z_mean[j]);
            }
        }
    }
    symmetrize(S, m);

    auto L = cholesky(S, m);
    if (!L) return make_error<KalmanUpdateResult>(L.error());

    std::vector<double> innov(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) innov[i] = z[i] - z_mean[i];

    auto K = solve_gain(P_xz, n, m, *L);
    auto Ky = matmul(K, n, m, innov, 1);
    std::vector<double> x_post = state.x;
    for (std::size_t i = 0; i < n; ++i) x_post[i] += Ky[i];

    auto KS = matmul(K, n, m, S, m);
    auto KSKT = matmul(KS, n, m, transpose(K, n, m), n);
    std::vector<double> P_post = state.P;
    for (std::size_t i = 0; i < n * n; ++i) P_post[i] -= KSKT[i];
    symmetrize(P_post, n);

    auto Sinv_y = cholesky_solve_vec(*L, m, innov);
    double quad = 0.0;
    double log_det = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        quad += innov[i] * Sinv_y[i];
        log_det += 2.0 * std::log((*L)[i * m + i]);
    }
    const double ll = -0.5 * (static_cast<double>(m) * std::log(2.0 * std::numbers::pi) + log_det + quad);

    return finite_result(KalmanUpdateResult{
        .state = KalmanState{std::move(x_post), std::move(P_post), n},
        .innovation = std::move(innov),
        .S = std::move(S),
        .log_likelihood = ll,
    });
}

}  // namespace nimblecas::kalman
