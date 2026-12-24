// FIR design, smoothing, multirate processing and filter banks of nimblecas.filters.
// @author Olumuyiwa Oluwasanmi

module nimblecas.filters;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.transforms;

namespace nimblecas::filters {
namespace {

using Complex = std::complex<double>;
using RVector = std::vector<double>;

constexpr double kPi = std::numbers::pi;
constexpr std::size_t kMaxSamples = std::size_t{1} << 24U;

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
template <class Range>
[[nodiscard]] auto all_finite(const Range& values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
[[nodiscard]] auto signal(std::span<const double> x) -> bool { return !x.empty() && all_finite(x); }

[[nodiscard]] auto checked(RVector v) -> Result<RVector> {
    if (!all_finite(v)) {
        return make_error<RVector>(MathError::overflow);
    }
    return v;
}

// --- Bands ---------------------------------------------------------------------

struct Piece {
    double low;  // fractions of Nyquist
    double high;
    double at_low;
    double at_high;
    double weight;
};

[[nodiscard]] auto pieces(std::span<const double> edges, std::span<const double> desired,
                          std::span<const double> weights, bool constant)
    -> std::optional<std::vector<Piece>> {
    const std::size_t count = edges.size() / 2;
    const std::size_t values = constant ? count : edges.size();
    if (count == 0 || count > 32 || edges.size() % 2 != 0 || desired.size() != values ||
        weights.size() != count || !all_finite(edges) || !all_finite(desired) ||
        !all_finite(weights)) {
        return std::nullopt;
    }
    std::vector<Piece> out;
    double previous = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto pair = edges.subspan(2 * i, 2);
        if (!(pair[0] >= previous && pair[1] > pair[0] && pair[1] <= 1.0 && weights[i] > 0.0)) {
            return std::nullopt;
        }
        previous = pair[1];
        out.push_back({pair[0], pair[1], constant ? desired[i] : desired.subspan(2 * i, 1).front(),
                       constant ? desired[i] : desired.subspan(2 * i + 1, 1).front(), weights[i]});
    }
    return out;
}

// --- Parks-McClellan --------------------------------------------------------------

// Type II filters are cos(w/2) times a cosine polynomial: `factor` is that cosine or 1.
struct Point {
    double omega;
    double x;       // cos omega
    double target;  // desired / factor
    double weight;  // weight * factor
    std::size_t band;
};

[[nodiscard]] auto point(double omega, const Piece& p, std::size_t band, bool even) -> Point {
    const double factor = even ? std::cos(0.5 * omega) : 1.0;
    return {omega, std::cos(omega), p.at_low / factor, p.weight * factor, band};
}

// The interpolant through the values at the nodes, in barycentric form.
struct Interpolant {
    RVector nodes;
    RVector values;
    RVector weights;
    double deviation;

    [[nodiscard]] auto at(double x) const -> double {
        double top = 0.0;
        double bottom = 0.0;
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            const double gap = x - nodes[i];
            if (std::abs(gap) < 1e-15) {
                return values[i];
            }
            const double term = weights[i] / gap;
            top += term * values[i];
            bottom += term;
        }
        return top / bottom;
    }
};

[[nodiscard]] auto barycentric(std::span<const double> nodes) -> RVector {
    RVector out;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        double product = 1.0;
        for (std::size_t j = 0; j < nodes.size(); ++j) {
            if (j != i) {
                // The factor 2 keeps the product near 1 on [-1, 1].
                product *= 2.0 * (nodes[i] - nodes[j]);
            }
        }
        out.push_back(1.0 / product);
    }
    return out;
}

// The best approximation on r+1 points: the error is (-1)^i deviation / weight.
[[nodiscard]] auto level(std::span<const Point> grid, std::span<const std::size_t> extrema)
    -> Interpolant {
    RVector nodes;
    for (std::size_t i : extrema) {
        nodes.push_back(grid[i].x);
    }
    const RVector gamma = barycentric(nodes);
    double top = 0.0;
    double bottom = 0.0;
    double sign = 1.0;
    for (std::size_t i = 0; i < extrema.size(); ++i) {
        const Point& p = grid[extrema[i]];
        top += gamma[i] * p.target;
        bottom += sign * gamma[i] / p.weight;
        sign = -sign;
    }
    Interpolant out{.nodes = std::move(nodes), .values = {}, .weights = {}, .deviation = top / bottom};
    out.nodes.pop_back();
    sign = 1.0;
    for (std::size_t i = 0; i + 1 < extrema.size(); ++i) {
        const Point& p = grid[extrema[i]];
        out.values.push_back(p.target - sign * out.deviation / p.weight);
        sign = -sign;
    }
    out.weights = barycentric(out.nodes);
    return out;
}

// The next r+1 extrema: local peaks of the error, alternating in sign.
[[nodiscard]] auto exchange(std::span<const Point> grid, const RVector& error, std::size_t count)
    -> std::optional<std::vector<std::size_t>> {
    std::vector<std::size_t> peaks;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const double e = error[i];
        const bool left = i > 0 && grid.subspan(i - 1, 1).front().band == grid[i].band;
        const bool right = i + 1 < grid.size() && grid.subspan(i + 1, 1).front().band == grid[i].band;
        const bool above = e > 0.0 && (!left || e >= error.at(i - 1)) && (!right || e > error.at(i + 1));
        const bool below = e < 0.0 && (!left || e <= error.at(i - 1)) && (!right || e < error.at(i + 1));
        if (!above && !below) {
            continue;
        }
        if (!peaks.empty() && (error[peaks.back()] > 0.0) == (e > 0.0)) {
            if (std::abs(e) > std::abs(error[peaks.back()])) {
                peaks.back() = i;
            }
        } else {
            peaks.push_back(i);
        }
    }
    if (peaks.size() < count) {
        return std::nullopt;
    }
    const auto size = [&](std::size_t k) { return std::abs(error[peaks[k]]); };
    while (peaks.size() > count) {
        std::size_t least = 0;
        for (std::size_t k = 1; k < peaks.size(); ++k) {
            if (size(k) < size(least)) {
                least = k;
            }
        }
        const std::size_t last = peaks.size() - 1;
        if (peaks.size() == count + 1) {
            least = size(0) < size(last) ? 0 : last;
            peaks.erase(peaks.begin() + static_cast<std::ptrdiff_t>(least));
        } else if (least == 0 || least == last) {
            peaks.erase(peaks.begin() + static_cast<std::ptrdiff_t>(least));
        } else {
            // Removing two neighbours keeps the alternation.
            const std::size_t other = size(least - 1) < size(least + 1) ? least - 1 : least + 1;
            const std::size_t start = std::min(least, other);
            peaks.erase(peaks.begin() + static_cast<std::ptrdiff_t>(start),
                        peaks.begin() + static_cast<std::ptrdiff_t>(start) + 2);
        }
    }
    return peaks;
}

// A(omega) of symmetric taps.
[[nodiscard]] auto amplitude(std::span<const double> taps, double omega) -> double {
    const double middle = 0.5 * static_cast<double>(taps.size() - 1);
    double sum = 0.0;
    for (std::size_t n = 0; n < taps.size(); ++n) {
        sum += taps[n] * std::cos(omega * (static_cast<double>(n) - middle));
    }
    return sum;
}

[[nodiscard]] auto weighted_error(std::span<const double> taps, const Piece& p, double omega)
    -> double {
    return p.weight * (p.at_low - amplitude(taps, omega));
}

// The largest weighted error over a band: dense samples, each peak refined by bisection.
[[nodiscard]] auto band_maximum(std::span<const double> taps, const Piece& p) -> double {
    const std::size_t samples = 32 * taps.size() + 64;
    const double step = (p.high - p.low) * kPi / static_cast<double>(samples);
    const auto size = [&](double w) { return std::abs(weighted_error(taps, p, w)); };
    double largest = 0.0;
    for (std::size_t i = 0; i <= samples; ++i) {
        double w = p.low * kPi + step * static_cast<double>(i);
        double best = size(w);
        for (double h = 0.5 * step; h > 1e-3 * step; h *= 0.5) {
            for (double candidate : {w - h, w + h}) {
                if (candidate >= p.low * kPi && candidate <= p.high * kPi && size(candidate) > best) {
                    best = size(candidate);
                    w = candidate;
                }
            }
        }
        largest = std::max(largest, best);
    }
    return largest;
}

// --- Dense solve ---------------------------------------------------------------

[[nodiscard]] auto solve(std::vector<RVector> m, RVector rhs) -> std::optional<RVector> {
    const std::size_t n = rhs.size();
    double scale = 0.0;
    for (const RVector& row : m) {
        for (double v : row) {
            scale = std::max(scale, std::abs(v));
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(m[i][k]) > std::abs(m[pivot][k])) {
                pivot = i;
            }
        }
        std::swap(m[pivot], m[k]);
        std::swap(rhs[pivot], rhs[k]);
        if (!(std::abs(m[k][k]) > 1e-14 * scale)) {
            return std::nullopt;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = m[i][k] / m[k][k];
            for (std::size_t j = k; j < n; ++j) {
                m[i][j] -= factor * m[k][j];
            }
            rhs[i] -= factor * rhs[k];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) {
            rhs[i] -= m[i][j] * rhs[j];
        }
        rhs[i] /= m[i][i];
    }
    return rhs;
}

// --- Savitzky-Golay --------------------------------------------------------------

// The values of the orthonormal polynomials of degree 0..degree on the window, on [-1, 1],
// and their derivative'th derivative at `where`.
struct PolynomialBasis {
    std::vector<RVector> samples;  // one row per degree
    RVector derivatives;
};

[[nodiscard]] auto basis(std::size_t window, std::size_t degree, std::size_t derivative,
                         double where) -> std::optional<PolynomialBasis> {
    const double half = 0.5 * static_cast<double>(window - 1);
    RVector t(window);
    for (std::size_t i = 0; i < window; ++i) {
        t[i] = window == 1 ? 0.0 : (static_cast<double>(i) - half) / half;
    }
    PolynomialBasis out;
    // jets[k][d] is the d'th derivative of p_k at `where`; Arnoldi on multiplication by t.
    std::vector<RVector> jets;
    RVector first(window, 1.0 / std::sqrt(static_cast<double>(window)));
    RVector jet(derivative + 1, 0.0);
    jet.front() = first.front();
    out.samples.push_back(std::move(first));
    jets.push_back(std::move(jet));
    for (std::size_t k = 1; k <= degree; ++k) {
        RVector v = out.samples.back();
        RVector d(derivative + 1, 0.0);
        for (std::size_t i = 0; i < window; ++i) {
            v[i] *= t[i];
        }
        for (std::size_t order = 0; order <= derivative; ++order) {
            d[order] = where * jets.back()[order] +
                       (order > 0 ? static_cast<double>(order) * jets.back().at(order - 1) : 0.0);
        }
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t j = 0; j < out.samples.size(); ++j) {
                const double dot =
                    std::inner_product(v.begin(), v.end(), out.samples[j].begin(), 0.0);
                for (std::size_t i = 0; i < window; ++i) {
                    v[i] -= dot * out.samples[j][i];
                }
                for (std::size_t order = 0; order <= derivative; ++order) {
                    d[order] -= dot * jets[j][order];
                }
            }
        }
        const double norm = std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0));
        if (!(norm > 1e-10)) {
            return std::nullopt;
        }
        std::ranges::for_each(v, [norm](double& e) { e /= norm; });
        std::ranges::for_each(d, [norm](double& e) { e /= norm; });
        out.samples.push_back(std::move(v));
        jets.push_back(std::move(d));
    }
    // Back from t = x / half to unit sample spacing.
    const double scale = half == 0.0 ? 1.0 : std::pow(half, -static_cast<double>(derivative));
    for (const RVector& j : jets) {
        out.derivatives.push_back(j.back() * scale);
    }
    return out;
}

// Weights on the window samples giving the derivative at `where`.
[[nodiscard]] auto fit_weights(const PolynomialBasis& b) -> RVector {
    RVector out(b.samples.front().size(), 0.0);
    for (std::size_t k = 0; k < b.samples.size(); ++k) {
        for (std::size_t i = 0; i < out.size(); ++i) {
            out[i] += b.derivatives[k] * b.samples[k][i];
        }
    }
    return out;
}

[[nodiscard]] auto savgol_shape(std::size_t window, std::size_t degree) -> std::optional<MathError> {
    if (window % 2 == 0 || degree >= window) {
        return MathError::domain_error;
    }
    if (window > 1001 || degree > 24) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

// --- Multirate -----------------------------------------------------------------

[[nodiscard]] auto upfirdn_length(std::size_t taps, std::size_t samples, std::size_t up,
                                  std::size_t down) -> std::size_t {
    return ((samples - 1) * up + taps - 1) / down + 1;
}

// Only the taps that meet a sample contribute, which is the polyphase form.
[[nodiscard]] auto upfirdn(std::span<const double> h, std::span<const double> x, std::size_t up,
                           std::size_t down, std::size_t begin, std::size_t count) -> RVector {
    RVector out(count, 0.0);
    for (std::size_t i = 0; i < count; ++i) {
        const std::size_t position = (begin + i) * down;  // in the upsampled signal
        const std::size_t newest = std::min(position / up, x.size() - 1);
        double sum = 0.0;
        for (std::size_t j = newest + 1; j-- > 0;) {
            const std::size_t lag = position - j * up;
            if (lag >= h.size()) {
                break;
            }
            sum += h[lag] * x[j];
        }
        out[i] = sum;
    }
    return out;
}

[[nodiscard]] auto alternate(std::span<const double> h) -> RVector {
    RVector out(h.begin(), h.end());
    for (std::size_t i = 1; i < out.size(); i += 2) {
        out[i] = -out[i];
    }
    return out;
}

auto add_product(RVector& into, std::span<const double> a, std::span<const double> b) -> void {
    into.resize(std::max(into.size(), a.size() + b.size() - 1), 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            into.at(i + j) += 0.5 * a[i] * b[j];
        }
    }
}

[[nodiscard]] auto bank_shape(const FilterBank& b) -> bool {
    const auto fits = [](const RVector& h) { return signal(h) && h.size() <= 4096; };
    return fits(b.analysis_low) && fits(b.analysis_high) && fits(b.synthesis_low) &&
           fits(b.synthesis_high);
}

}  // namespace

auto fir_from_window(std::span<const double> window, std::span<const double> cutoffs,
                     bool pass_zero) -> Result<RVector> {
    if (!signal(window) || !signal(cutoffs) || cutoffs.size() > 64) {
        return make_error<RVector>(MathError::domain_error);
    }
    double previous = 0.0;
    for (double c : cutoffs) {
        if (!(c > previous && c < 1.0)) {
            return make_error<RVector>(MathError::domain_error);
        }
        previous = c;
    }
    const std::size_t taps = window.size();
    if (taps > 8192) {
        return make_error<RVector>(MathError::not_implemented);
    }
    const bool pass_nyquist = pass_zero == (cutoffs.size() % 2 == 0);
    if (pass_nyquist && taps % 2 == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector edges;
    if (pass_zero) {
        edges.push_back(0.0);
    }
    edges.insert(edges.end(), cutoffs.begin(), cutoffs.end());
    if (pass_nyquist) {
        edges.push_back(1.0);
    }
    const double middle = 0.5 * static_cast<double>(taps - 1);
    const auto sinc = [](double v) { return v == 0.0 ? 1.0 : std::sin(kPi * v) / (kPi * v); };
    RVector h(taps);
    for (std::size_t n = 0; n < taps; ++n) {
        const double m = static_cast<double>(n) - middle;
        for (std::size_t i = 0; i + 1 < edges.size(); i += 2) {
            const double right = edges.at(i + 1);
            h[n] += right * sinc(right * m) - edges[i] * sinc(edges[i] * m);
        }
        h[n] *= window[n];
    }
    const double left = edges[0];
    const double right = edges[1];
    const double centre = left == 0.0 ? 0.0 : right == 1.0 ? 1.0 : 0.5 * (left + right);
    const double gain = amplitude(h, kPi * centre);
    if (!(std::abs(gain) > 1e-10)) {
        return make_error<RVector>(MathError::undefined_value);
    }
    std::ranges::for_each(h, [gain](double& v) { v /= gain; });
    return checked(std::move(h));
}

auto fir_frequency_sampling(std::size_t taps, std::span<const double> frequencies,
                            std::span<const double> gains) -> Result<RVector> {
    if (taps == 0 || frequencies.size() < 2 || frequencies.size() != gains.size() ||
        !all_finite(frequencies) || !all_finite(gains) || frequencies.front() != 0.0 ||
        frequencies.back() != 1.0 || !std::ranges::is_sorted(frequencies) ||
        (taps % 2 == 0 && gains.back() != 0.0)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (taps > 8192) {
        return make_error<RVector>(MathError::not_implemented);
    }
    const std::size_t half = std::bit_ceil(taps);
    const double shift = 0.5 * static_cast<double>(taps - 1);
    std::vector<Complex> spectrum(half + 1);
    std::size_t segment = 0;
    for (std::size_t i = 0; i <= half; ++i) {
        const double f = static_cast<double>(i) / static_cast<double>(half);
        while (segment + 2 < frequencies.size() && f > frequencies.subspan(segment + 1, 1).front()) {
            ++segment;
        }
        const auto span = frequencies.subspan(segment, 2);
        const auto values = gains.subspan(segment, 2);
        const double t = span[1] > span[0] ? (f - span[0]) / (span[1] - span[0]) : 1.0;
        const double gain = values[0] + std::clamp(t, 0.0, 1.0) * (values[1] - values[0]);
        spectrum[i] = gain * std::polar(1.0, -shift * kPi * f);
    }
    spectrum.front() = spectrum.front().real();
    spectrum.back() = spectrum.back().real();
    return zip_results(transforms::inverse_real_dft(spectrum, 2 * half), hamming_window(taps)).and_then(unpacked([&](const auto& response, const auto& window) -> Result<RVector> {
        RVector h(taps);
        for (std::size_t n = 0; n < taps; ++n) {
            h[n] = response[n] * window[n];
        }
        return checked(std::move(h));
    }));
}

auto fir_least_squares(std::size_t taps, std::span<const double> edges,
                       std::span<const double> desired, std::span<const double> weights)
    -> Result<RVector> {
    const auto bands = pieces(edges, desired, weights, false);
    if (!bands || taps % 2 == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (taps > 513) {
        return make_error<RVector>(MathError::not_implemented);
    }
    const std::size_t half = taps / 2;
    // The integrals of cos(m w) and w cos(m w) over a band.
    const auto moment = [](std::size_t m, double a, double b) {
        const auto k = static_cast<double>(m);
        return m == 0 ? b - a : (std::sin(k * b) - std::sin(k * a)) / k;
    };
    const auto ramp = [](std::size_t m, double a, double b) {
        const auto k = static_cast<double>(m);
        if (m == 0) {
            return 0.5 * (b - a) * (b + a);
        }
        return (b * std::sin(k * b) - a * std::sin(k * a)) / k +
               (std::cos(k * b) - std::cos(k * a)) / (k * k);
    };
    std::vector<RVector> q(half + 1, RVector(half + 1, 0.0));
    RVector rhs(half + 1, 0.0);
    double largest = 0.0;
    for (const Piece& p : *bands) {
        const double a = p.low * kPi;
        const double b = p.high * kPi;
        const double slope = (p.at_high - p.at_low) / (b - a);
        const double offset = p.at_low - slope * a;
        largest = std::max({largest, std::abs(p.at_low), std::abs(p.at_high)});
        for (std::size_t i = 0; i <= half; ++i) {
            for (std::size_t j = 0; j <= half; ++j) {
                q[i][j] += 0.5 * p.weight * (moment(i > j ? i - j : j - i, a, b) + moment(i + j, a, b));
            }
            rhs[i] += p.weight * (offset * moment(i, a, b) + slope * ramp(i, a, b));
        }
    }
    const auto solution = solve(std::move(q), std::move(rhs));
    if (!solution || !std::ranges::all_of(*solution, [largest](double v) {
            return std::abs(v) <= 1e6 * (largest + 1.0);
        })) {
        return make_error<RVector>(MathError::not_converged);
    }
    RVector h(taps, 0.0);
    h.at(half) = solution->front();
    for (std::size_t k = 1; k <= half; ++k) {
        h.at(half - k) = 0.5 * (*solution)[k];
        h.at(half + k) = 0.5 * (*solution)[k];
    }
    return checked(std::move(h));
}

auto fir_minimax(std::size_t taps, std::span<const double> edges, std::span<const double> desired,
                 std::span<const double> weights) -> Result<MinimaxFir> {
    const auto bands = pieces(edges, desired, weights, true);
    if (!bands || taps < 2) {
        return make_error<MinimaxFir>(MathError::domain_error);
    }
    if (taps > 257) {
        return make_error<MinimaxFir>(MathError::not_implemented);
    }
    const bool even = taps % 2 == 0;
    if (even && bands->back().high == 1.0 && bands->back().at_low != 0.0) {
        return make_error<MinimaxFir>(MathError::domain_error);
    }
    const std::size_t free = even ? taps / 2 : taps / 2 + 1;
    double total = 0.0;
    for (const Piece& p : *bands) {
        total += p.high - p.low;
    }
    std::vector<Point> grid;
    for (std::size_t b = 0; b < bands->size(); ++b) {
        const Piece& p = (*bands)[b];
        // A type II filter vanishes at Nyquist whatever its taps.
        const double top = even && p.high == 1.0 ? 1.0 - 0.5 / static_cast<double>(32 * free) : p.high;
        const auto steps = static_cast<std::size_t>(
            std::max(16.0, std::ceil(32.0 * static_cast<double>(free) * (p.high - p.low) / total)));
        for (std::size_t i = 0; i <= steps; ++i) {
            const double f = p.low + (top - p.low) * static_cast<double>(i) / static_cast<double>(steps);
            grid.push_back(point(f * kPi, p, b, even));
        }
    }
    const std::size_t count = free + 1;
    if (grid.size() < count) {
        return make_error<MinimaxFir>(MathError::domain_error);
    }
    std::vector<std::size_t> extrema;
    for (std::size_t i = 0; i < count; ++i) {
        extrema.push_back(i * (grid.size() - 1) / (count - 1));
    }
    Interpolant best = level(grid, extrema);
    bool settled = false;
    for (int iteration = 0; iteration < 60 && !settled; ++iteration) {
        RVector error;
        double largest = 0.0;
        for (const Point& p : grid) {
            error.push_back(p.weight * (p.target - best.at(p.x)));
            largest = std::max(largest, std::abs(error.back()));
        }
        if (!finite(largest)) {
            break;
        }
        settled = largest <= std::abs(best.deviation) * (1.0 + 1e-7);
        auto next = exchange(grid, error, count);
        if (!next || *next == extrema) {
            break;
        }
        extrema = std::move(*next);
        best = level(grid, extrema);
    }
    // Sample the amplitude at the dft frequencies and invert.
    const auto size = static_cast<double>(taps);
    RVector samples;
    for (std::size_t k = 0; k <= (taps - 1) / 2; ++k) {
        const double w = 2.0 * kPi * static_cast<double>(k) / size;
        samples.push_back(best.at(std::cos(w)) * (even ? std::cos(0.5 * w) : 1.0));
    }
    MinimaxFir out{.taps = RVector(taps), .extrema = {}, .max_error = 0.0, .lower_bound = 0.0};
    const double middle = 0.5 * static_cast<double>(taps - 1);
    for (std::size_t n = 0; n < taps; ++n) {
        double sum = samples.front();
        for (std::size_t k = 1; k < samples.size(); ++k) {
            sum += 2.0 * samples[k] *
                   std::cos(2.0 * kPi * static_cast<double>(k) * (static_cast<double>(n) - middle) / size);
        }
        out.taps[n] = sum / size;
    }
    if (!all_finite(out.taps)) {
        return make_error<MinimaxFir>(MathError::not_converged);
    }
    // The certificate, from the taps as returned.
    double sign = 0.0;
    out.lower_bound = std::numeric_limits<double>::infinity();
    for (std::size_t i : extrema) {
        const Point& p = grid[i];
        const double e = weighted_error(out.taps, (*bands)[p.band], p.omega);
        if (e == 0.0 || (sign != 0.0 && (e > 0.0) == (sign > 0.0))) {
            return make_error<MinimaxFir>(MathError::not_converged);
        }
        sign = e;
        out.lower_bound = std::min(out.lower_bound, std::abs(e));
        out.extrema.push_back(p.omega / kPi);
    }
    for (const Piece& p : *bands) {
        out.max_error = std::max(out.max_error, band_maximum(out.taps, p));
    }
    if (!(out.max_error <= 1.01 * out.lower_bound)) {
        return make_error<MinimaxFir>(MathError::not_converged);
    }
    return out;
}

auto savitzky_golay_coefficients(std::size_t window, std::size_t degree, std::size_t derivative)
    -> Result<RVector> {
    if (auto bad = savgol_shape(window, degree)) {
        return make_error<RVector>(*bad);
    }
    if (derivative > degree) {
        return RVector(window, 0.0);
    }
    const auto b = basis(window, degree, derivative, 0.0);
    if (!b) {
        return make_error<RVector>(MathError::not_converged);
    }
    RVector out = fit_weights(*b);
    std::ranges::reverse(out);
    return checked(std::move(out));
}

auto savitzky_golay(std::span<const double> x, std::size_t window, std::size_t degree,
                    std::size_t derivative) -> Result<RVector> {
    if (auto bad = savgol_shape(window, degree)) {
        return make_error<RVector>(*bad);
    }
    if (!signal(x) || x.size() < window) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (x.size() > kMaxSamples / 64) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector out(x.size(), 0.0);
    if (derivative > degree) {
        return out;
    }
    const std::size_t half = window / 2;
    const auto apply = [&](std::size_t start, double where) -> std::optional<double> {
        const auto b = basis(window, degree, derivative, where);
        if (!b) {
            return std::nullopt;
        }
        const RVector weights = fit_weights(*b);
        const auto part = x.subspan(start, window);
        return std::inner_product(weights.begin(), weights.end(), part.begin(), 0.0);
    };
    const auto centre = basis(window, degree, derivative, 0.0);
    if (!centre) {
        return make_error<RVector>(MathError::not_converged);
    }
    const RVector weights = fit_weights(*centre);
    for (std::size_t i = half; i + half < x.size(); ++i) {
        const auto part = x.subspan(i - half, window);
        out[i] = std::inner_product(weights.begin(), weights.end(), part.begin(), 0.0);
    }
    const double scale = half == 0 ? 1.0 : static_cast<double>(half);
    for (std::size_t i = 0; i < half; ++i) {
        const double offset = (static_cast<double>(i) - static_cast<double>(half)) / scale;
        const auto head = apply(0, offset);
        const auto tail = apply(x.size() - window, -offset);
        if (!head || !tail) {
            return make_error<RVector>(MathError::not_converged);
        }
        out[i] = *head;
        out.at(x.size() - 1 - i) = *tail;
    }
    return checked(std::move(out));
}

auto upsample_filter_downsample(std::span<const double> h, std::span<const double> x, std::size_t up,
                                std::size_t down) -> Result<RVector> {
    if (!signal(h) || !signal(x) || up == 0 || down == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (h.size() > kMaxSamples || x.size() > kMaxSamples || up > kMaxSamples / x.size() ||
        down > kMaxSamples) {
        return make_error<RVector>(MathError::not_implemented);
    }
    const std::size_t count = upfirdn_length(h.size(), x.size(), up, down);
    if (count > kMaxSamples) {
        return make_error<RVector>(MathError::not_implemented);
    }
    return checked(upfirdn(h, x, up, down, 0, count));
}

auto polyphase_components(std::span<const double> taps, std::size_t count)
    -> Result<std::vector<RVector>> {
    using Parts = std::vector<RVector>;
    if (!signal(taps) || count == 0) {
        return make_error<Parts>(MathError::domain_error);
    }
    if (count > 4096 || taps.size() > kMaxSamples) {
        return make_error<Parts>(MathError::not_implemented);
    }
    Parts out(count);
    for (std::size_t i = 0; i < taps.size(); ++i) {
        out.at(i % count).push_back(taps[i]);
    }
    return out;
}

auto resample(std::span<const double> x, std::size_t up, std::size_t down) -> Result<RVector> {
    if (!signal(x) || up == 0 || down == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    const std::size_t common = std::gcd(up, down);
    up /= common;
    down /= common;
    if (up > 4096 || down > 4096 || x.size() > kMaxSamples / up) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (up == 1 && down == 1) {
        return RVector(x.begin(), x.end());
    }
    const std::size_t largest = std::max(up, down);
    const std::size_t half = 10 * largest;
    return kaiser_window(2 * half + 1, 5.0).and_then([&](const auto& window) -> Result<RVector> {
        const std::array<double, 1> cutoff{1.0 / static_cast<double>(largest)};
        return fir_from_window(window, cutoff, true).and_then([&](auto h) -> Result<RVector> {
            std::ranges::for_each(h, [up](double& v) { v *= static_cast<double>(up); });
            // Zeros in front make the group delay a whole number of output samples.
            const std::size_t front = down - half % down;
            RVector padded(front, 0.0);
            padded.insert(padded.end(), h.begin(), h.end());
            const std::size_t skip = (half + front) / down;
            const std::size_t count = (x.size() * up + down - 1) / down;
            return checked(upfirdn(padded, x, up, down, skip, count));
        });
    });
}

auto decimate(std::span<const double> x, std::size_t q) -> Result<RVector> {
    if (!signal(x) || q == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (q > 400 || x.size() > kMaxSamples) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (q == 1) {
        return RVector(x.begin(), x.end());
    }
    return hamming_window(20 * q + 1).and_then([&](const auto& window) -> Result<RVector> {
        const std::array<double, 1> cutoff{1.0 / static_cast<double>(q)};
        return fir_from_window(window, cutoff, true).and_then([&](const auto& h) -> Result<RVector> {
            const std::size_t half = 10 * q;
            const std::size_t count = (x.size() + q - 1) / q;
            // Output i is the filtered signal at i q, the delay of `half` samples removed.
            return checked(upfirdn(h, x, 1, q, half / q, count));
        });
    });
}

auto interpolate(std::span<const double> x, std::size_t factor) -> Result<RVector> {
    return resample(x, factor, 1);
}

auto orthogonal_bank(std::span<const double> h0) -> Result<FilterBank> {
    if (!signal(h0) || h0.size() > 4096) {
        return make_error<FilterBank>(MathError::domain_error);
    }
    const RVector low(h0.begin(), h0.end());
    const RVector reversed(h0.rbegin(), h0.rend());
    RVector high = alternate(low);
    std::ranges::for_each(high, [](double& v) { v = -v; });
    return FilterBank{low, alternate(reversed), reversed, std::move(high)};
}

auto check_bank(const FilterBank& bank) -> Result<BankCheck> {
    if (!bank_shape(bank)) {
        return make_error<BankCheck>(MathError::domain_error);
    }
    RVector through;
    add_product(through, bank.analysis_low, bank.synthesis_low);
    add_product(through, bank.analysis_high, bank.synthesis_high);
    RVector alias;
    add_product(alias, alternate(bank.analysis_low), bank.synthesis_low);
    add_product(alias, alternate(bank.analysis_high), bank.synthesis_high);
    if (!all_finite(through) || !all_finite(alias)) {
        return make_error<BankCheck>(MathError::overflow);
    }
    BankCheck out;
    const auto peak = std::ranges::max_element(through, {}, [](double v) { return std::abs(v); });
    out.delay = static_cast<std::size_t>(peak - through.begin());
    out.gain = *peak;
    for (std::size_t i = 0; i < through.size(); ++i) {
        if (i != out.delay) {
            out.distortion = std::max(out.distortion, std::abs(through[i]));
        }
    }
    for (double v : alias) {
        out.alias = std::max(out.alias, std::abs(v));
    }
    return out;
}

auto bank_analysis(const FilterBank& bank, std::span<const double> x) -> Result<Subbands> {
    if (!bank_shape(bank) || !signal(x)) {
        return make_error<Subbands>(MathError::domain_error);
    }
    if (x.size() > kMaxSamples / 16) {
        return make_error<Subbands>(MathError::not_implemented);
    }
    const auto branch = [x](const RVector& h) {
        return upfirdn(h, x, 1, 2, 0, upfirdn_length(h.size(), x.size(), 1, 2));
    };
    Subbands out{branch(bank.analysis_low), branch(bank.analysis_high)};
    if (!all_finite(out.low) || !all_finite(out.high)) {
        return make_error<Subbands>(MathError::overflow);
    }
    return out;
}

auto bank_synthesis(const FilterBank& bank, const Subbands& bands, std::size_t length)
    -> Result<RVector> {
    if (!bank_shape(bank) || !signal(bands.low) || !signal(bands.high) || length == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (length > kMaxSamples / 16 || bands.low.size() > kMaxSamples / 16 ||
        bands.high.size() > kMaxSamples / 16) {
        return make_error<RVector>(MathError::not_implemented);
    }
    return check_bank(bank).and_then([&](const auto& check) -> Result<RVector> {
        const double limit = 1e-9 * std::abs(check.gain);
        if (check.gain == 0.0 || check.distortion > limit || check.alias > limit) {
            return make_error<RVector>(MathError::inexact);
        }
        RVector out(length, 0.0);
        const auto add = [&](const RVector& g, const RVector& band) {
            const std::size_t total = upfirdn_length(g.size(), band.size(), 2, 1) + 1;
            const std::size_t available = total > check.delay ? total - check.delay : 0;
            const std::size_t count = std::min(length, available);
            const RVector part = upfirdn(g, band, 2, 1, check.delay, count);
            for (std::size_t i = 0; i < count; ++i) {
                out[i] += part[i] / check.gain;
            }
        };
        add(bank.synthesis_low, bands.low);
        add(bank.synthesis_high, bands.high);
        return checked(std::move(out));
    });
}

}  // namespace nimblecas::filters
