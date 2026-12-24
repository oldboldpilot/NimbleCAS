// Adaptive filters, Wiener filters and the Kalman smoother of nimblecas.adaptive.
// @author Olumuyiwa Oluwasanmi

module nimblecas.adaptive;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.kalman;

namespace nimblecas::adaptive {
namespace {

using RVector = std::vector<double>;
using Matrix = std::vector<RVector>;

constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;
constexpr std::size_t kMaxWork = std::size_t{1} << 26U;

template <class Range>
[[nodiscard]] auto all_finite(const Range& values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
[[nodiscard]] auto admit(std::span<const double> x) -> std::optional<MathError> {
    if (x.size() > kMaxSamples) {
        return MathError::not_implemented;
    }
    if (x.empty() || !all_finite(x)) {
        return MathError::domain_error;
    }
    return std::nullopt;
}
[[nodiscard]] auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }

[[nodiscard]] auto admit_pair(std::span<const double> x, std::span<const double> d,
                              std::size_t taps, std::size_t limit) -> std::optional<MathError> {
    for (auto part : {x, d}) {
        if (auto bad = admit(part)) {
            return bad;
        }
    }
    if (x.size() != d.size() || taps == 0) {
        return MathError::domain_error;
    }
    if (taps > limit || x.size() > kMaxWork / taps) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

[[nodiscard]] auto dot(const RVector& a, const RVector& b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}
// Moves the delay line on by one sample.
auto push(RVector& u, double sample) -> void {
    std::ranges::rotate(u, u.end() - 1);
    u.front() = sample;
}
[[nodiscard]] auto finish(Adaptation out) -> Result<Adaptation> {
    if (!all_finite(out.output) || !all_finite(out.error) || !all_finite(out.weights)) {
        return make_error<Adaptation>(MathError::overflow);
    }
    return out;
}

// Solves the symmetric positive definite system; nothing when a pivot is not clearly positive.
[[nodiscard]] auto cholesky_solve(Matrix a, RVector b) -> std::optional<RVector> {
    const std::size_t n = a.size();
    for (std::size_t j = 0; j < n; ++j) {
        const double original = a[j][j];
        double pivot = original;
        for (std::size_t k = 0; k < j; ++k) {
            pivot -= a[j][k] * a[j][k];
        }
        if (!(pivot > 1e-13 * original) || !std::isfinite(pivot)) {
            return std::nullopt;
        }
        a[j][j] = std::sqrt(pivot);
        for (std::size_t i = j + 1; i < n; ++i) {
            double v = a[i][j];
            for (std::size_t k = 0; k < j; ++k) {
                v -= a[i][k] * a[j][k];
            }
            a[i][j] = v / a[j][j];
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < i; ++k) {
            b[i] -= a[i][k] * b[k];
        }
        b[i] /= a[i][i];
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t k = i + 1; k < n; ++k) {
            b[i] -= a[k][i] * b[k];
        }
        b[i] /= a[i][i];
    }
    return b;
}

// --- Small dense matrices for the smoother ----------------------------------------

[[nodiscard]] auto square(std::span<const double> flat, std::size_t n) -> Matrix {
    Matrix out;
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = flat.subspan(i * n, n);
        out.emplace_back(row.begin(), row.end());
    }
    return out;
}
[[nodiscard]] auto product(const Matrix& a, const Matrix& b) -> Matrix {
    Matrix out(a.size(), RVector(b.front().size(), 0.0));
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t k = 0; k < b.size(); ++k) {
            for (std::size_t j = 0; j < b.front().size(); ++j) {
                out[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    return out;
}
[[nodiscard]] auto transposed(const Matrix& a) -> Matrix {
    Matrix out(a.front().size(), RVector(a.size()));
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < a.front().size(); ++j) {
            out[j][i] = a[i][j];
        }
    }
    return out;
}

}  // namespace

auto lms(std::span<const double> x, std::span<const double> d, std::size_t taps, double step)
    -> Result<Adaptation> {
    if (auto bad = admit_pair(x, d, taps, 1024)) {
        return make_error<Adaptation>(*bad);
    }
    if (!positive(step)) {
        return make_error<Adaptation>(MathError::domain_error);
    }
    Adaptation out{.output = {}, .error = {}, .weights = RVector(taps, 0.0)};
    RVector u(taps, 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        push(u, x[n]);
        const double y = dot(out.weights, u);
        const double e = d[n] - y;
        out.output.push_back(y);
        out.error.push_back(e);
        for (std::size_t i = 0; i < taps; ++i) {
            out.weights[i] += step * e * u[i];
        }
    }
    return finish(std::move(out));
}

auto nlms(std::span<const double> x, std::span<const double> d, std::size_t taps, double step,
          double regularization) -> Result<Adaptation> {
    return affine_projection(x, d, taps, 1, step, regularization);
}

auto affine_projection(std::span<const double> x, std::span<const double> d, std::size_t taps,
                       std::size_t order, double step, double regularization)
    -> Result<Adaptation> {
    if (auto bad = admit_pair(x, d, taps, 1024)) {
        return make_error<Adaptation>(*bad);
    }
    if (order == 0 || !(step > 0.0 && step < 2.0) || !positive(regularization)) {
        return make_error<Adaptation>(MathError::domain_error);
    }
    if (order > 32 || x.size() > kMaxWork / (taps * order * order)) {
        return make_error<Adaptation>(MathError::not_implemented);
    }
    Adaptation out{.output = {}, .error = {}, .weights = RVector(taps, 0.0)};
    RVector u(taps, 0.0);
    std::deque<std::pair<RVector, double>> recent;  // newest first
    for (std::size_t n = 0; n < x.size(); ++n) {
        push(u, x[n]);
        recent.emplace_front(u, d[n]);
        if (recent.size() > order) {
            recent.pop_back();
        }
        const std::size_t k = recent.size();
        const double y = dot(out.weights, u);
        out.output.push_back(y);
        out.error.push_back(d[n] - y);
        Matrix gram(k, RVector(k, 0.0));
        RVector residual(k);
        for (std::size_t i = 0; i < k; ++i) {
            residual[i] = recent[i].second - dot(out.weights, recent[i].first);
            for (std::size_t j = 0; j < k; ++j) {
                gram[i][j] = dot(recent[i].first, recent[j].first);
            }
            gram[i][i] += regularization;
        }
        const auto solved = cholesky_solve(std::move(gram), std::move(residual));
        if (!solved) {
            return make_error<Adaptation>(MathError::not_converged);
        }
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t t = 0; t < taps; ++t) {
                out.weights[t] += step * (*solved)[i] * recent[i].first[t];
            }
        }
    }
    return finish(std::move(out));
}

auto rls(std::span<const double> x, std::span<const double> d, std::size_t taps, double forgetting,
         double delta) -> Result<Adaptation> {
    if (auto bad = admit_pair(x, d, taps, 256)) {
        return make_error<Adaptation>(*bad);
    }
    if (!(forgetting > 0.0 && forgetting <= 1.0) || !positive(delta)) {
        return make_error<Adaptation>(MathError::domain_error);
    }
    if (x.size() > kMaxWork / (taps * taps)) {
        return make_error<Adaptation>(MathError::not_implemented);
    }
    // P = S S^T with S held by columns.
    Matrix s(taps, RVector(taps, 0.0));
    for (std::size_t i = 0; i < taps; ++i) {
        s[i][i] = 1.0 / std::sqrt(delta);
    }
    const double root = 1.0 / std::sqrt(forgetting);
    Adaptation out{.output = {}, .error = {}, .weights = RVector(taps, 0.0)};
    RVector u(taps, 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        push(u, x[n]);
        const double y = dot(out.weights, u);
        const double e = d[n] - y;
        out.output.push_back(y);
        out.error.push_back(e);
        // Givens rotations reduce the first row (1, u^T S / sqrt(l)) of the pre-array to
        // (g, 0); the first column then holds the gain times g.
        double head = 1.0;
        RVector gain(taps, 0.0);
        for (std::size_t j = 0; j < taps; ++j) {
            for (double& v : s[j]) {
                v *= root;
            }
            const double top = dot(u, s[j]);
            const double length = std::hypot(head, top);
            const double c = head / length;
            const double sine = top / length;
            head = length;
            for (std::size_t i = 0; i < taps; ++i) {
                const double a = gain[i];
                const double b = s[j][i];
                gain[i] = c * a + sine * b;
                s[j][i] = c * b - sine * a;
            }
        }
        for (std::size_t i = 0; i < taps; ++i) {
            out.weights[i] += gain[i] / head * e;
        }
    }
    return finish(std::move(out));
}

auto wiener_fir(std::span<const double> x, std::span<const double> d, std::size_t taps)
    -> Result<RVector> {
    if (auto bad = admit_pair(x, d, taps, 512)) {
        return make_error<RVector>(*bad);
    }
    if (taps > x.size()) {
        return make_error<RVector>(MathError::domain_error);
    }
    double size = 0.0;
    for (double v : x) {
        size = std::max(size, std::abs(v));
    }
    if (size == 0.0) {
        return make_error<RVector>(MathError::not_converged);
    }
    RVector auto_term(taps, 0.0);
    RVector cross(taps, 0.0);
    for (std::size_t k = 0; k < taps; ++k) {
        for (std::size_t n = k; n < x.size(); ++n) {
            const double earlier = x.subspan(n - k, 1).front() / size;
            auto_term[k] += x[n] / size * earlier;
            cross[k] += d[n] / size * earlier;
        }
    }
    Matrix r(taps, RVector(taps));
    for (std::size_t i = 0; i < taps; ++i) {
        for (std::size_t j = 0; j < taps; ++j) {
            r[i][j] = auto_term.at(i > j ? i - j : j - i);
        }
    }
    auto w = cholesky_solve(std::move(r), std::move(cross));
    if (!w) {
        return make_error<RVector>(MathError::not_converged);
    }
    if (!all_finite(*w)) {
        return make_error<RVector>(MathError::overflow);
    }
    return std::move(*w);
}

auto wiener_gain(std::span<const double> signal_power, std::span<const double> noise_power)
    -> Result<RVector> {
    for (auto part : {signal_power, noise_power}) {
        if (auto bad = admit(part)) {
            return make_error<RVector>(*bad);
        }
        if (!std::ranges::all_of(part, [](double v) { return v >= 0.0; })) {
            return make_error<RVector>(MathError::domain_error);
        }
    }
    if (signal_power.size() != noise_power.size()) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (std::size_t i = 0; i < signal_power.size(); ++i) {
        const double s = signal_power[i];
        const double n = noise_power[i];
        const double top = std::max(s, n);
        out.push_back(top == 0.0 ? 0.0 : (s / top) / (s / top + n / top));
    }
    return out;
}

auto kalman_smoother(const kalman::KalmanState& initial,
                     const std::vector<std::vector<double>>& measurements,
                     std::span<const double> f, std::span<const double> h,
                     std::span<const double> q, std::span<const double> r)
    -> Result<std::vector<kalman::KalmanState>> {
    using States = std::vector<kalman::KalmanState>;
    const std::size_t n = initial.dim;
    if (measurements.empty() || n == 0) {
        return make_error<States>(MathError::domain_error);
    }
    if (n > 16 || measurements.size() > 65536 || measurements.front().size() > 16) {
        return make_error<States>(MathError::not_implemented);
    }
    States predicted;
    States filtered;
    kalman::KalmanState state = initial;
    return try_for_each(measurements, [&](const RVector& z) -> Result<void> {
        return kalman::kalman_predict(state, f, q).and_then([&](auto next) -> Result<void> {
            return kalman::kalman_update(next, z, h, r).transform([&](auto updated) {
                predicted.push_back(std::move(next));
                filtered.push_back(updated.state);
                state = std::move(updated.state);
            });
        });
    }).and_then([&]() -> Result<States> {
        const Matrix transition = square(f, n);
        const Matrix noise = square(q, n);
        States out = filtered;
        for (std::size_t k = out.size() - 1; k-- > 0;) {
            const kalman::KalmanState& ahead = predicted.at(k + 1);
            const Matrix p = square(filtered[k].P, n);
            // C^T = P_pred^-1 F P, one column of F P at a time.
            const Matrix fp = transposed(product(transition, p));
            const Matrix later = square(ahead.P, n);
            Matrix gain;
            for (const RVector& column : fp) {
                auto solved = cholesky_solve(later, column);
                if (!solved) {
                    return make_error<States>(MathError::not_converged);
                }
                gain.push_back(std::move(*solved));
            }
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    out[k].x[i] += gain[i][j] * (out.at(k + 1).x[j] - ahead.x[j]);
                }
            }
            Matrix keep = product(gain, transition);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    keep[i][j] = (i == j ? 1.0 : 0.0) - keep[i][j];
                }
            }
            Matrix inner = square(out.at(k + 1).P, n);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    inner[i][j] += noise[i][j];
                }
            }
            const Matrix first = product(product(keep, p), transposed(keep));
            const Matrix second = product(product(gain, inner), transposed(gain));
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    out[k].P.at(i * n + j) =
                        0.5 * (first[i][j] + first[j][i] + second[i][j] + second[j][i]);
                }
            }
            if (!all_finite(out[k].x) || !all_finite(out[k].P)) {
                return make_error<States>(MathError::overflow);
            }
        }
        return std::move(out);
    });
}

}  // namespace nimblecas::adaptive
