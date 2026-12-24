// Spectral estimators of nimblecas.spectra.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spectra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.transforms;
import nimblecas.filters;
import nimblecas.timeseries;
import nimblecas.numeigen;

namespace nimblecas::spectra {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;
using Matrix = std::vector<RVector>;

constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;
constexpr double kTau = 2.0 * std::numbers::pi;
constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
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
[[nodiscard]] auto positive(double v) -> bool { return finite(v) && v > 0.0; }
[[nodiscard]] auto checked(RVector v) -> Result<RVector> {
    if (!all_finite(v)) {
        return make_error<RVector>(MathError::overflow);
    }
    return v;
}

[[nodiscard]] auto bins(std::size_t length, double rate) -> RVector {
    RVector f(length / 2 + 1);
    for (std::size_t k = 0; k < f.size(); ++k) {
        f[k] = static_cast<double>(k) / static_cast<double>(length) * rate;
    }
    return f;
}

// The factor that turns conj(X_k) Y_k into a one-sided density.
[[nodiscard]] auto sidedness(std::size_t k, std::size_t length) -> double {
    return k == 0 || 2 * k == length ? 1.0 : 2.0;
}

[[nodiscard]] auto windowed(std::span<const double> x, std::span<const double> window)
    -> Result<CVector> {
    RVector product(x.size());
    std::ranges::transform(x, window, product.begin(), std::multiplies{});
    return transforms::real_dft(product);
}

[[nodiscard]] auto average_cross(std::span<const double> x, std::span<const double> y,
                                 std::span<const double> window, std::size_t overlap, double rate)
    -> Result<CrossSpectrum> {
    for (auto part : {x, y, window}) {
        if (auto bad = admit(part)) {
            return make_error<CrossSpectrum>(*bad);
        }
    }
    const std::size_t n = window.size();
    if (x.size() != y.size() || n > x.size() || overlap >= n || !positive(rate)) {
        return make_error<CrossSpectrum>(MathError::domain_error);
    }
    double power = 0.0;
    for (double w : window) {
        power += w * w;
    }
    if (!(power > 0.0) || !finite(power)) {
        return make_error<CrossSpectrum>(power > 0.0 ? MathError::overflow : MathError::domain_error);
    }
    const std::size_t step = n - overlap;
    const std::size_t segments = (x.size() - n) / step + 1;
    if (segments > (std::size_t{1} << 26U) / n) {
        return make_error<CrossSpectrum>(MathError::not_implemented);
    }
    CrossSpectrum out{.frequencies = bins(n, rate), .power = CVector(n / 2 + 1)};
    for (std::size_t s = 0; s < segments; ++s) {
        const auto a = windowed(x.subspan(s * step, n), window);
        const auto b = windowed(y.subspan(s * step, n), window);
        if (!a || !b) {
            return make_error<CrossSpectrum>(MathError::overflow);
        }
        for (std::size_t k = 0; k < out.power.size(); ++k) {
            out.power[k] += std::conj((*a)[k]) * (*b)[k];
        }
    }
    // Divided in turn: rate * power can overflow where the quotient does not.
    const double total = power * static_cast<double>(segments);
    for (std::size_t k = 0; k < out.power.size(); ++k) {
        out.power[k] = out.power[k] / total * sidedness(k, n) / rate;
        if (!finite(out.power[k].real()) || !finite(out.power[k].imag())) {
            return make_error<CrossSpectrum>(MathError::overflow);
        }
    }
    return out;
}

// --- Least squares and eigenvectors -------------------------------------------------

// Householder QR for min |m x - rhs|; nothing when the columns are dependent.
[[nodiscard]] auto least_squares(Matrix m, RVector rhs) -> std::optional<RVector> {
    const std::size_t rows = m.size();
    const std::size_t cols = rows == 0 ? 0 : m.front().size();
    if (rows < cols || cols == 0) {
        return std::nullopt;
    }
    double size = 0.0;
    for (const RVector& row : m) {
        for (double v : row) {
            size = std::max(size, std::abs(v));
        }
    }
    for (std::size_t k = 0; k < cols; ++k) {
        double norm = 0.0;
        for (std::size_t i = k; i < rows; ++i) {
            norm = std::hypot(norm, m[i][k]);
        }
        if (!(norm > 1e-11 * size * std::sqrt(static_cast<double>(rows)))) {
            return std::nullopt;
        }
        const double alpha = m[k][k] > 0.0 ? -norm : norm;
        RVector v(rows - k);
        for (std::size_t i = k; i < rows; ++i) {
            v.at(i - k) = m[i][k];
        }
        v.front() -= alpha;
        double length = 0.0;
        for (double e : v) {
            length += e * e;
        }
        const auto reflect = [&](auto element) {
            double dot = 0.0;
            for (std::size_t i = k; i < rows; ++i) {
                dot += v.at(i - k) * element(i);
            }
            const double factor = 2.0 * dot / length;
            for (std::size_t i = k; i < rows; ++i) {
                element(i) -= factor * v.at(i - k);
            }
        };
        for (std::size_t j = k; j < cols; ++j) {
            reflect([&m, j](std::size_t i) -> double& { return m[i][j]; });
        }
        reflect([&rhs](std::size_t i) -> double& { return rhs[i]; });
    }
    RVector x(cols);
    for (std::size_t i = cols; i-- > 0;) {
        double v = rhs[i];
        for (std::size_t j = i + 1; j < cols; ++j) {
            v -= m[i][j] * x[j];
        }
        x[i] = v / m[i][i];
    }
    return x;
}

struct Eigen {
    RVector values;  // descending
    Matrix vectors;  // vectors[i] belongs to values[i]
};

// Cyclic Jacobi for a symmetric matrix.
[[nodiscard]] auto symmetric_eigen(Matrix a) -> Eigen {
    const std::size_t n = a.size();
    Matrix v(n, RVector(n, 0.0));
    double size = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        v[i][i] = 1.0;
        size = std::max(size, std::abs(a[i][i]));
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
        bool rotated = false;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double off = a[p][q];
                if (std::abs(off) <= kEps * size) {
                    continue;
                }
                rotated = true;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * off);
                const double t = std::copysign(1.0, theta) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1.0 / std::hypot(t, 1.0);
                const double s = t * c;
                const auto rotate = [c, s](double& x, double& y) {
                    const double u = x;
                    const double w = y;
                    x = c * u - s * w;
                    y = s * u + c * w;
                };
                for (std::size_t k = 0; k < n; ++k) {
                    rotate(a[k][p], a[k][q]);
                }
                for (std::size_t k = 0; k < n; ++k) {
                    rotate(a[p][k], a[q][k]);
                    rotate(v[p][k], v[q][k]);
                }
            }
        }
        if (!rotated) {
            break;
        }
    }
    std::vector<std::size_t> order(n);
    std::ranges::iota(order, std::size_t{0});
    std::ranges::sort(order, std::greater{}, [&a](std::size_t i) { return a[i][i]; });
    Eigen out;
    for (std::size_t i : order) {
        out.values.push_back(a[i][i]);
        out.vectors.push_back(v[i]);
    }
    return out;
}

// The forward-backward covariance matrix, after scaling the data to unit size.
[[nodiscard]] auto covariance(std::span<const double> x, std::size_t order) -> std::optional<Matrix> {
    double size = 0.0;
    for (double v : x) {
        size = std::max(size, std::abs(v));
    }
    if (size == 0.0) {
        return std::nullopt;
    }
    Matrix r(order, RVector(order, 0.0));
    const std::size_t count = x.size() - order + 1;
    for (std::size_t t = 0; t < count; ++t) {
        const auto part = x.subspan(t, order);
        for (std::size_t i = 0; i < order; ++i) {
            for (std::size_t j = 0; j < order; ++j) {
                r[i][j] += (part[i] / size) * (part[j] / size);
            }
        }
    }
    Matrix out(order, RVector(order, 0.0));
    for (std::size_t i = 0; i < order; ++i) {
        for (std::size_t j = 0; j < order; ++j) {
            out[i][j] = (r[i][j] + r.at(order - 1 - i).at(order - 1 - j)) /
                        (2.0 * static_cast<double>(count));
        }
    }
    return out;
}

[[nodiscard]] auto subspaces(std::span<const double> x, std::size_t order, std::size_t sinusoids)
    -> Result<Eigen> {
    if (auto bad = admit(x)) {
        return make_error<Eigen>(*bad);
    }
    if (sinusoids == 0 || order > 64 || x.size() > (std::size_t{1} << 16U)) {
        return make_error<Eigen>(sinusoids == 0 ? MathError::domain_error
                                                : MathError::not_implemented);
    }
    if (order <= 2 * sinusoids || x.size() <= order) {
        return make_error<Eigen>(MathError::domain_error);
    }
    auto r = covariance(x, order);
    if (!r) {
        return make_error<Eigen>(MathError::not_converged);
    }
    Eigen e = symmetric_eigen(std::move(*r));
    // Without a gap below the 2 p'th eigenvalue the split is arbitrary.
    const std::size_t p = 2 * sinusoids;
    if (!(e.values.at(p - 1) - e.values.at(p) > 1e-9 * e.values.front())) {
        return make_error<Eigen>(MathError::not_converged);
    }
    return e;
}

[[nodiscard]] auto steering(std::size_t order, double cycles) -> CVector {
    CVector a(order);
    for (std::size_t i = 0; i < order; ++i) {
        a[i] = std::polar(1.0, kTau * std::fmod(cycles * static_cast<double>(i), 1.0));
    }
    return a;
}

// One frequency per conjugate pair: the positive angles, ascending, in units of the rate.
[[nodiscard]] auto positive_angles(CVector roots, std::size_t sinusoids, double rate)
    -> Result<RVector> {
    RVector out;
    for (const Complex& z : roots) {
        const double angle = std::arg(z);
        if (angle >= 0.0) {
            out.push_back(angle / kTau * rate);
        }
    }
    std::ranges::sort(out);
    if (out.size() != sinusoids) {
        return make_error<RVector>(MathError::not_converged);
    }
    return out;
}

[[nodiscard]] auto model_order(std::span<const double> x, std::size_t order) -> std::optional<MathError> {
    if (auto bad = admit(x)) {
        return bad;
    }
    if (order == 0 || order >= x.size()) {
        return MathError::domain_error;
    }
    if (order > 512) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

[[nodiscard]] auto finite_model(const ArModel& m) -> bool {
    return all_finite(m.coefficients) && all_finite(m.reflection) && finite(m.variance);
}

// The prediction-error fit: rows x[t] ~ -sum a_k x[t-k], and reversed in time when asked.
[[nodiscard]] auto fit_errors(std::span<const double> x, std::size_t order, bool both)
    -> Result<ArModel> {
    if (auto bad = model_order(x, order)) {
        return make_error<ArModel>(*bad);
    }
    if (order > 64 || x.size() > (std::size_t{1} << 16U)) {
        return make_error<ArModel>(MathError::not_implemented);
    }
    Matrix m;
    RVector rhs;
    for (std::size_t t = order; t < x.size(); ++t) {
        RVector row(order);
        for (std::size_t k = 1; k <= order; ++k) {
            row.at(k - 1) = -x.subspan(t - k, 1).front();
        }
        m.push_back(std::move(row));
        rhs.push_back(x[t]);
        if (both) {
            RVector back(order);
            for (std::size_t k = 1; k <= order; ++k) {
                back.at(k - 1) = -x.subspan(t - order + k, 1).front();
            }
            m.push_back(std::move(back));
            rhs.push_back(x.subspan(t - order, 1).front());
        }
    }
    const Matrix system = m;
    const RVector target = rhs;
    const auto a = least_squares(std::move(m), std::move(rhs));
    if (!a) {
        return make_error<ArModel>(MathError::not_converged);
    }
    double error = 0.0;
    for (std::size_t i = 0; i < system.size(); ++i) {
        const double fitted = std::inner_product(a->begin(), a->end(), system[i].begin(), 0.0);
        error += (target[i] - fitted) * (target[i] - fitted);
    }
    ArModel out{.coefficients = {1.0}, .variance = error / static_cast<double>(system.size()),
                .reflection = {}};
    out.coefficients.insert(out.coefficients.end(), a->begin(), a->end());
    if (!finite_model(out)) {
        return make_error<ArModel>(MathError::overflow);
    }
    return out;
}

}  // namespace

auto periodogram(std::span<const double> x, std::span<const double> window, double rate)
    -> Result<Spectrum> {
    if (x.size() != window.size()) {
        return make_error<Spectrum>(MathError::domain_error);
    }
    return welch(x, window, 0, rate);
}

auto welch(std::span<const double> x, std::span<const double> window, std::size_t overlap,
           double rate) -> Result<Spectrum> {
    return average_cross(x, x, window, overlap, rate).and_then([&](auto cross) -> Result<Spectrum> {
        Spectrum out{.frequencies = std::move(cross.frequencies), .power = {}};
        for (const Complex& v : cross.power) {
            out.power.push_back(v.real());
        }
        return std::move(out);
    });
}

auto bartlett(std::span<const double> x, std::size_t segment, double rate) -> Result<Spectrum> {
    if (segment == 0 || segment > x.size()) {
        return make_error<Spectrum>(MathError::domain_error);
    }
    const RVector window(segment, 1.0);
    return welch(x, window, 0, rate);
}

auto multitaper(std::span<const double> x, double half_bandwidth, std::size_t tapers, double rate)
    -> Result<Multitaper> {
    if (auto bad = admit(x)) {
        return make_error<Multitaper>(*bad);
    }
    if (!positive(rate) || tapers == 0 || x.size() < 2) {
        return make_error<Multitaper>(MathError::domain_error);
    }
    if (x.size() > 4096 || tapers > 64) {
        return make_error<Multitaper>(MathError::not_implemented);
    }
    return filters::dpss_windows(x.size(), half_bandwidth, tapers).and_then([&](const auto& sequences) -> Result<Multitaper> {
        std::vector<RVector> eigenspectra;
        return try_for_each(sequences.tapers, [&](const RVector& taper) -> Result<void> {
            return windowed(x, taper).transform([&](const auto& s) {
                RVector power;
                for (const Complex& v : s) {
                    power.push_back(std::norm(v));
                }
                eigenspectra.push_back(std::move(power));
            });
        }).and_then([&]() -> Result<Multitaper> {
            double variance = 0.0;
            for (double v : x) {
                variance += v * v;
            }
            variance /= static_cast<double>(x.size());
            Multitaper out{.spectrum = {bins(x.size(), rate), {}}, .degrees_of_freedom = {}};
            for (std::size_t k = 0; k <= x.size() / 2; ++k) {
                double estimate = 0.5 * (eigenspectra.front()[k] +
                                         eigenspectra.at(std::min<std::size_t>(1, tapers - 1))[k]);
                RVector weight(tapers, 1.0);
                // Thomson's fixed point: b_j = S / (l_j S + (1 - l_j) var), weights l_j b_j^2.
                for (int iteration = 0; iteration < 100 && variance > 0.0; ++iteration) {
                    double top = 0.0;
                    double bottom = 0.0;
                    for (std::size_t j = 0; j < tapers; ++j) {
                        const double l = std::clamp(sequences.concentrations[j], 0.0, 1.0);
                        const double den = l * estimate + (1.0 - l) * variance;
                        const double b = den > 0.0 ? estimate / den : 0.0;
                        weight[j] = l * b * b;
                        top += weight[j] * eigenspectra[j][k];
                        bottom += weight[j];
                    }
                    const double next = bottom > 0.0 ? top / bottom : 0.0;
                    const bool settled = std::abs(next - estimate) <= 1e-12 * estimate;
                    estimate = next;
                    if (settled) {
                        break;
                    }
                }
                double total = 0.0;
                double squares = 0.0;
                for (double w : weight) {
                    total += w;
                    squares += w * w;
                }
                out.spectrum.power.push_back(estimate * sidedness(k, x.size()) / rate);
                out.degrees_of_freedom.push_back(squares > 0.0 ? 2.0 * total * total / squares : 0.0);
            }
            if (!all_finite(out.spectrum.power) || !all_finite(out.degrees_of_freedom)) {
                return make_error<Multitaper>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

auto lomb_scargle(std::span<const double> times, std::span<const double> values,
                  std::span<const double> angular_frequencies) -> Result<RVector> {
    for (auto part : {times, values, angular_frequencies}) {
        if (auto bad = admit(part)) {
            return make_error<RVector>(*bad);
        }
    }
    if (times.size() != values.size() ||
        !std::ranges::all_of(angular_frequencies, [](double w) { return w > 0.0; })) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (angular_frequencies.size() > (std::size_t{1} << 24U) / times.size()) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector out;
    for (double w : angular_frequencies) {
        double s2 = 0.0;
        double c2 = 0.0;
        for (double t : times) {
            s2 += std::sin(2.0 * w * t);
            c2 += std::cos(2.0 * w * t);
        }
        const double tau = 0.5 * std::atan2(s2, c2) / w;
        double xc = 0.0;
        double xs = 0.0;
        double cc = 0.0;
        double ss = 0.0;
        for (std::size_t j = 0; j < times.size(); ++j) {
            const double c = std::cos(w * (times[j] - tau));
            const double s = std::sin(w * (times[j] - tau));
            xc += values[j] * c;
            xs += values[j] * s;
            cc += c * c;
            ss += s * s;
        }
        // A basis function that vanishes at every time carries no term.
        const double tiny = 1e-20 * static_cast<double>(times.size());
        const double first = cc > tiny ? xc * xc / cc : 0.0;
        const double second = ss > tiny ? xs * xs / ss : 0.0;
        out.push_back(0.5 * (first + second));
    }
    return checked(std::move(out));
}

auto cross_spectrum(std::span<const double> x, std::span<const double> y,
                    std::span<const double> window, std::size_t overlap, double rate)
    -> Result<CrossSpectrum> {
    return average_cross(x, y, window, overlap, rate);
}

auto coherence(std::span<const double> x, std::span<const double> y, std::span<const double> window,
               std::size_t overlap, double rate) -> Result<Spectrum> {
    return zip_results(average_cross(x, y, window, overlap, rate), average_cross(x, x, window, overlap, rate), average_cross(y, y, window, overlap, rate)).and_then(unpacked([&](const auto& xy, const auto& xx, const auto& yy) -> Result<Spectrum> {
        // With one segment the ratio is 1 whatever the signals.
        if (x.size() < 2 * window.size() - overlap) {
            return make_error<Spectrum>(MathError::domain_error);
        }
        Spectrum out{.frequencies = xy.frequencies, .power = {}};
        double xpeak = 0.0;
        double ypeak = 0.0;
        for (std::size_t k = 0; k < out.frequencies.size(); ++k) {
            xpeak = std::max(xpeak, xx.power[k].real());
            ypeak = std::max(ypeak, yy.power[k].real());
        }
        for (std::size_t k = 0; k < out.frequencies.size(); ++k) {
            const double a = xx.power[k].real();
            const double b = yy.power[k].real();
            if (!(a > 1e-24 * xpeak && b > 1e-24 * ypeak)) {
                return make_error<Spectrum>(MathError::undefined_value);
            }
            const double ratio = std::abs(xy.power[k]) / std::sqrt(a) / std::sqrt(b);
            out.power.push_back(std::min(1.0, ratio * ratio));
        }
        if (!all_finite(out.power)) {
            return make_error<Spectrum>(MathError::overflow);
        }
        return std::move(out);
    }));
}

auto autocorrelation(std::span<const double> x, std::size_t lags) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    if (lags >= x.size()) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (lags + 1 > (std::size_t{1} << 26U) / x.size()) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector r(lags + 1, 0.0);
    for (std::size_t k = 0; k <= lags; ++k) {
        for (std::size_t n = 0; n + k < x.size(); ++n) {
            r[k] += x[n] * x.subspan(n + k, 1).front();
        }
        r[k] /= static_cast<double>(x.size());
    }
    return checked(std::move(r));
}

auto levinson_durbin(std::span<const double> r) -> Result<ArModel> {
    if (auto bad = admit(r)) {
        return make_error<ArModel>(*bad);
    }
    if (r.size() > 513) {
        return make_error<ArModel>(MathError::not_implemented);
    }
    // There the model predicts x_t from the values before it; here all terms are on one side.
    return nimblecas::levinson_durbin(r).and_then([](const LevinsonDurbin& found) {
        ArModel out{.coefficients = {1.0}, .variance = found.error_variances.back(), .reflection = {}};
        std::ranges::transform(found.coefficients, std::back_inserter(out.coefficients), std::negate{});
        std::ranges::transform(found.reflection, std::back_inserter(out.reflection), std::negate{});
        return out.variance > 0.0 ? Result<ArModel>{std::move(out)} : make_error<ArModel>(MathError::domain_error);
    });
}

auto yule_walker(std::span<const double> x, std::size_t order) -> Result<ArModel> {
    if (auto bad = model_order(x, order)) {
        return make_error<ArModel>(*bad);
    }
    return autocorrelation(x, order).and_then([&](const auto& r) -> Result<ArModel> { return levinson_durbin(r); });
}

auto burg(std::span<const double> x, std::size_t order) -> Result<ArModel> {
    if (auto bad = model_order(x, order)) {
        return make_error<ArModel>(*bad);
    }
    if (order > (std::size_t{1} << 26U) / x.size()) {
        return make_error<ArModel>(MathError::not_implemented);
    }
    RVector forward(x.begin(), x.end());
    RVector backward = forward;
    double energy = 0.0;
    for (double v : x) {
        energy += v * v;
    }
    ArModel out{.coefficients = {1.0}, .variance = energy / static_cast<double>(x.size()),
                .reflection = {}};
    for (std::size_t m = 1; m <= order; ++m) {
        double top = 0.0;
        double bottom = 0.0;
        for (std::size_t n = m; n < x.size(); ++n) {
            top += forward[n] * backward.at(n - 1);
            bottom += forward[n] * forward[n] + backward.at(n - 1) * backward.at(n - 1);
        }
        if (!(bottom > 0.0) || !finite(bottom)) {
            return make_error<ArModel>(bottom > 0.0 ? MathError::overflow : MathError::domain_error);
        }
        const double k = -2.0 * top / bottom;
        for (std::size_t n = x.size(); n-- > m;) {
            const double f = forward[n];
            const double b = backward.at(n - 1);
            forward[n] = f + k * b;
            backward[n] = b + k * f;
        }
        RVector next = out.coefficients;
        next.push_back(0.0);
        for (std::size_t i = 1; i <= m; ++i) {
            next[i] += k * out.coefficients.at(m - i);
        }
        out.coefficients = std::move(next);
        out.reflection.push_back(k);
        out.variance *= std::max(0.0, (1.0 - k) * (1.0 + k));
    }
    if (!finite_model(out)) {
        return make_error<ArModel>(MathError::overflow);
    }
    return out;
}

auto covariance_method(std::span<const double> x, std::size_t order) -> Result<ArModel> {
    return fit_errors(x, order, false);
}
auto modified_covariance(std::span<const double> x, std::size_t order) -> Result<ArModel> {
    return fit_errors(x, order, true);
}

auto ar_spectrum(const ArModel& model, std::span<const double> frequencies, double rate)
    -> Result<RVector> {
    if (auto bad = admit(frequencies)) {
        return make_error<RVector>(*bad);
    }
    if (model.coefficients.empty() || model.coefficients.size() > 513 ||
        !all_finite(model.coefficients) || !(model.variance >= 0.0) || !finite(model.variance) ||
        !positive(rate)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (double f : frequencies) {
        const Complex step = std::polar(1.0, -kTau * std::fmod(f / rate, 1.0));
        Complex power{1.0, 0.0};
        Complex a{};
        for (double c : model.coefficients) {
            a += c * power;
            power *= step;
        }
        if (a == Complex{}) {
            return make_error<RVector>(MathError::undefined_value);
        }
        const double edge = f == 0.0 || f == 0.5 * rate ? 1.0 : 2.0;
        out.push_back(edge * model.variance / rate / std::norm(a));
    }
    return checked(std::move(out));
}

auto music(std::span<const double> x, std::size_t order, std::size_t sinusoids,
           std::span<const double> frequencies, double rate) -> Result<RVector> {
    return subspaces(x, order, sinusoids).and_then([&](const auto& e) -> Result<RVector> {
        if (auto bad = admit(frequencies)) {
            return make_error<RVector>(*bad);
        }
        if (!positive(rate)) {
            return make_error<RVector>(MathError::domain_error);
        }
        RVector out;
        for (double f : frequencies) {
            const CVector a = steering(order, f / rate);
            double projection = 0.0;
            for (std::size_t v = 2 * sinusoids; v < order; ++v) {
                Complex dot{};
                for (std::size_t i = 0; i < order; ++i) {
                    dot += e.vectors[v][i] * a[i];
                }
                projection += std::norm(dot);
            }
            out.push_back(1.0 / std::max(projection, kEps * kEps * static_cast<double>(order)));
        }
        return checked(std::move(out));
    });
}

auto root_music(std::span<const double> x, std::size_t order, std::size_t sinusoids, double rate)
    -> Result<RVector> {
    return subspaces(x, order, sinusoids).and_then([&](const auto& e) -> Result<RVector> {
        if (!positive(rate)) {
            return make_error<RVector>(MathError::domain_error);
        }
        // c[l] = sum of the l'th diagonal of the noise projector, l = -(order-1) .. order-1.
        RVector c(2 * order - 1, 0.0);
        for (std::size_t v = 2 * sinusoids; v < order; ++v) {
            for (std::size_t i = 0; i < order; ++i) {
                for (std::size_t j = 0; j < order; ++j) {
                    c.at(order - 1 + i - j) += e.vectors[v][i] * e.vectors[v][j];
                }
            }
        }
        // Negligible end coefficients would be roots at zero and infinity.
        double largest = 0.0;
        for (double v : c) {
            largest = std::max(largest, std::abs(v));
        }
        std::size_t skip = 0;
        while (skip < order && std::abs(c[skip]) <= 1e-12 * largest) {
            ++skip;
        }
        const std::size_t degree = c.size() - 1 - 2 * skip;
        if (degree < 4 * sinusoids) {
            return make_error<RVector>(MathError::not_converged);
        }
        std::vector<double> companion(degree * degree, 0.0);
        for (std::size_t j = 0; j < degree; ++j) {
            companion[j] = -c.at(skip + j + 1) / c[skip];
        }
        for (std::size_t i = 1; i < degree; ++i) {
            companion.at(i * degree + i - 1) = 1.0;
        }
        auto roots = eigenvalues_qr(companion, degree, 1e-15, 2000);
        if (!roots) {
            return make_error<RVector>(MathError::not_converged);
        }
        // Roots come in pairs z, 1/conj z; take those inside, the nearest the circle first.
        std::erase_if(*roots, [](Complex z) { return std::abs(z) > 1.0 + 1e-6; });
        std::ranges::sort(*roots, {}, [](Complex z) { return std::abs(1.0 - std::abs(z)); });
        CVector chosen;
        for (const Complex& z : *roots) {
            const bool twin = std::ranges::any_of(chosen, [&z](Complex w) { return std::abs(w - z) < 1e-4; });
            if (!twin && chosen.size() < 2 * sinusoids) {
                chosen.push_back(z);
            }
        }
        return positive_angles(std::move(chosen), sinusoids, rate);
    });
}

auto esprit(std::span<const double> x, std::size_t order, std::size_t sinusoids, double rate)
    -> Result<RVector> {
    return subspaces(x, order, sinusoids).and_then([&](const auto& e) -> Result<RVector> {
        if (!positive(rate)) {
            return make_error<RVector>(MathError::domain_error);
        }
        const std::size_t p = 2 * sinusoids;
        Matrix up(order - 1, RVector(p));
        for (std::size_t i = 0; i + 1 < order; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                up[i][j] = e.vectors[j][i];
            }
        }
        // Es_down = Es_up Phi, column by column.
        std::vector<double> phi(p * p, 0.0);
        for (std::size_t j = 0; j < p; ++j) {
            const std::span<const double> column{e.vectors[j]};
            const auto down = column.last(order - 1);
            const auto solved = least_squares(up, RVector(down.begin(), down.end()));
            if (!solved) {
                return make_error<RVector>(MathError::not_converged);
            }
            for (std::size_t i = 0; i < p; ++i) {
                phi.at(i * p + j) = (*solved)[i];
            }
        }
        auto roots = eigenvalues_qr(phi, p, 1e-15, 2000);
        if (!roots) {
            return make_error<RVector>(MathError::not_converged);
        }
        return positive_angles(std::move(*roots), sinusoids, rate);
    });
}

auto capon(std::span<const double> x, std::size_t order, std::span<const double> frequencies,
           double rate) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    if (auto bad = admit(frequencies)) {
        return make_error<RVector>(*bad);
    }
    if (order > 64 || x.size() > (std::size_t{1} << 16U)) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (order == 0 || x.size() < order || !positive(rate)) {
        return make_error<RVector>(MathError::domain_error);
    }
    double size = 0.0;
    for (double v : x) {
        size = std::max(size, std::abs(v));
    }
    auto r = covariance(x, order);
    if (!r) {
        return make_error<RVector>(MathError::undefined_value);
    }
    const Eigen e = symmetric_eigen(std::move(*r));
    if (!(e.values.back() > 1e-12 * e.values.front())) {
        return make_error<RVector>(MathError::undefined_value);
    }
    RVector out;
    for (double f : frequencies) {
        const CVector a = steering(order, f / rate);
        double form = 0.0;
        for (std::size_t v = 0; v < order; ++v) {
            Complex dot{};
            for (std::size_t i = 0; i < order; ++i) {
                dot += e.vectors[v][i] * a[i];
            }
            form += std::norm(dot) / e.values[v];
        }
        out.push_back(size * size * static_cast<double>(order) / form / rate);
    }
    return checked(std::move(out));
}

}  // namespace nimblecas::spectra
