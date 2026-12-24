// Short-time transforms, distributions, cepstra and line spectra of nimblecas.spectra.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spectra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.transforms;
import nimblecas.filters;

namespace nimblecas::spectra {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;
using Table = std::vector<RVector>;

constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;
constexpr std::size_t kMaxCells = std::size_t{1} << 24U;
constexpr double kPi = std::numbers::pi;
constexpr double kTau = 2.0 * std::numbers::pi;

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
[[nodiscard]] auto checked(RVector v) -> Result<RVector> {
    if (!all_finite(v)) {
        return make_error<RVector>(MathError::overflow);
    }
    return v;
}

// --- Short-time transform -------------------------------------------------------

[[nodiscard]] auto frame_count(std::size_t samples, std::size_t length, std::size_t hop) -> std::size_t {
    // Every frame that touches the signal when its first one ends at sample 0.
    return (samples + length - 2) / hop + 1;
}

// sum over m of window(n - m hop) raised to `power`, for n in one period.
[[nodiscard]] auto period_sums(std::span<const double> window, std::size_t hop, int power)
    -> RVector {
    RVector sums(hop, 0.0);
    for (std::size_t n = 0; n < window.size(); ++n) {
        sums.at(n % hop) += power == 1 ? window[n] : window[n] * window[n];
    }
    return sums;
}

// --- Distributions -----------------------------------------------------------------

[[nodiscard]] auto distribution(std::span<const double> x, std::span<const double> time_window,
                                std::span<const double> lag_window) -> Result<Table> {
    if (auto bad = admit(x)) {
        return make_error<Table>(*bad);
    }
    const std::size_t n = x.size();
    if (n > 2048) {
        return make_error<Table>(MathError::not_implemented);
    }
    return transforms::analytic_signal(x).and_then([&](const auto& z) -> Result<Table> {
        const auto size = static_cast<std::int64_t>(n);
        const auto at = [&](std::int64_t i) {
            return i >= 0 && i < size ? z[static_cast<std::size_t>(i)] : Complex{};
        };
        // Windows are centred; an absent lag window passes every lag.
        const std::int64_t half_time =
            time_window.empty() ? 0 : static_cast<std::int64_t>(time_window.size() / 2);
        const std::int64_t half_lag =
            lag_window.empty() ? size - 1 : static_cast<std::int64_t>(lag_window.size() / 2);
        double weight = 0.0;
        for (double g : time_window) {
            weight += g;
        }
        if (!time_window.empty() && !(std::abs(weight) > 0.0)) {
            return make_error<Table>(MathError::domain_error);
        }
        if ((2 * half_time + 1) > static_cast<std::int64_t>(kMaxCells / (n * n) + 1)) {
            return make_error<Table>(MathError::not_implemented);
        }
        Table out;
        return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, size)), [&](std::int64_t t) -> Result<void> {
            CVector kernel(n);
            const std::int64_t reach = std::min(half_lag, size - 1);
            for (std::int64_t tau = -reach; tau <= reach; ++tau) {
                Complex value{};
                if (time_window.empty()) {
                    value = at(t + tau) * std::conj(at(t - tau));
                } else {
                    for (std::int64_t m = -half_time; m <= half_time; ++m) {
                        value += time_window.subspan(static_cast<std::size_t>(m + half_time), 1).front() *
                                 at(t + m + tau) * std::conj(at(t + m - tau));
                    }
                    value /= weight;
                }
                if (!lag_window.empty()) {
                    value *= lag_window.subspan(static_cast<std::size_t>(tau + half_lag), 1).front();
                }
                kernel.at(static_cast<std::size_t>((tau + size) % size)) += value;
            }
            return transforms::dft(kernel).transform([&](const auto& row) {
                RVector real;
                for (const Complex& v : row) {
                    real.push_back(v.real());
                }
                out.push_back(std::move(real));
            });
        }).and_then([&]() -> Result<Table> { return std::move(out); });
    });
}

// --- Line spectra ---------------------------------------------------------------

// A symmetric polynomial of even degree 2m on the circle: e^{imw} c(e^{-iw}) is real.
[[nodiscard]] auto on_circle(std::span<const double> c, double w) -> double {
    const std::size_t m = (c.size() - 1) / 2;
    double sum = c[m];
    for (std::size_t k = 1; k <= m; ++k) {
        sum += 2.0 * c.subspan(m - k, 1).front() * std::cos(static_cast<double>(k) * w);
    }
    return sum;
}

// Divides by 1 + s z^-1.
[[nodiscard]] auto deflate(const RVector& c, double s) -> RVector {
    RVector out(c.size() - 1);
    double carry = 0.0;
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = c[i] - s * carry;
        carry = out[i];
    }
    return out;
}

[[nodiscard]] auto circle_roots(std::span<const double> c, std::size_t expected) -> std::optional<RVector> {
    RVector roots;
    if (expected == 0) {
        return roots;
    }
    const std::size_t samples = 64 * (expected + 1);
    for (int refine = 0; refine < 4 && roots.size() != expected; ++refine) {
        roots.clear();
        const std::size_t steps = samples << (2U * static_cast<unsigned>(refine));
        double left = 0.0;
        double value = on_circle(c, left);
        for (std::size_t i = 1; i <= steps; ++i) {
            const double right = kPi * static_cast<double>(i) / static_cast<double>(steps);
            const double next = on_circle(c, right);
            if (value != 0.0 && (next == 0.0 || (next > 0.0) != (value > 0.0))) {
                double a = left;
                double b = right;
                for (int k = 0; k < 80; ++k) {
                    const double mid = 0.5 * (a + b);
                    ((on_circle(c, mid) > 0.0) == (value > 0.0) ? a : b) = mid;
                }
                roots.push_back(0.5 * (a + b));
            }
            left = right;
            value = next;
        }
    }
    if (roots.size() != expected) {
        return std::nullopt;
    }
    return roots;
}

[[nodiscard]] auto multiply(const RVector& a, std::span<const double> b) -> RVector {
    RVector out(a.size() + b.size() - 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            out.at(i + j) += a[i] * b[j];
        }
    }
    return out;
}

}  // namespace

auto stft(std::span<const double> x, std::span<const double> window, std::size_t hop)
    -> Result<Stft> {
    if (auto bad = admit(x)) {
        return make_error<Stft>(*bad);
    }
    if (auto bad = admit(window)) {
        return make_error<Stft>(*bad);
    }
    const std::size_t length = window.size();
    if (hop == 0 || hop > length) {
        return make_error<Stft>(MathError::domain_error);
    }
    if (length > 65536 || frame_count(x.size(), length, hop) > kMaxCells / length) {
        return make_error<Stft>(MathError::not_implemented);
    }
    Stft out{.frames = {}, .window_length = length, .hop = hop, .signal_length = x.size()};
    return try_for_each(std::views::iota(0UZ, frame_count(x.size(), length, hop)), [&](std::size_t m) -> Result<void> {
        RVector frame(length, 0.0);
        for (std::size_t n = 0; n < length; ++n) {
            const std::size_t position = n + m * hop;  // index into x, plus length - 1
            if (position >= length - 1 && position - (length - 1) < x.size()) {
                frame[n] = window[n] * x.subspan(position - (length - 1), 1).front();
            }
        }
        return transforms::real_dft(frame).transform([&](auto spectrum) { out.frames.push_back(std::move(spectrum)); });
    }).and_then([&]() -> Result<Stft> { return std::move(out); });
}

auto inverse_stft(const Stft& transform, std::span<const double> window) -> Result<RVector> {
    if (auto bad = admit(window)) {
        return make_error<RVector>(*bad);
    }
    const std::size_t length = transform.window_length;
    const std::size_t hop = transform.hop;
    const std::size_t samples = transform.signal_length;
    if (window.size() != length || hop == 0 || hop > length || samples == 0 ||
        samples > kMaxSamples || length > 65536 ||
        transform.frames.size() != frame_count(samples, length, hop)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (transform.frames.size() > kMaxCells / length) {
        return make_error<RVector>(MathError::not_implemented);
    }
    double peak = 0.0;
    for (double w : window) {
        peak = std::max(peak, std::abs(w));
    }
    RVector sum(samples, 0.0);
    RVector weight(samples, 0.0);
    return try_for_each(std::views::iota(0UZ, transform.frames.size()), [&](std::size_t m) -> Result<void> {
        return transforms::inverse_real_dft(transform.frames[m], length).transform([&](const auto& frame) {
            for (std::size_t n = 0; n < length; ++n) {
                const std::size_t position = n + m * hop;
                if (position >= length - 1 && position - (length - 1) < samples) {
                    sum.at(position - (length - 1)) += window[n] * frame[n];
                    weight.at(position - (length - 1)) += window[n] * window[n];
                }
            }
        });
    }).and_then([&]() -> Result<RVector> {
        for (std::size_t i = 0; i < samples; ++i) {
            if (!(weight[i] > 1e-20 * peak * peak)) {
                return make_error<RVector>(MathError::undefined_value);
            }
            sum[i] /= weight[i];
        }
        return checked(std::move(sum));
    });
}

auto overlap_add_sums(std::span<const double> window, std::size_t hop) -> Result<OverlapSum> {
    if (auto bad = admit(window)) {
        return make_error<OverlapSum>(*bad);
    }
    if (hop == 0 || hop > window.size()) {
        return make_error<OverlapSum>(MathError::domain_error);
    }
    const RVector plain = period_sums(window, hop, 1);
    const RVector squares = period_sums(window, hop, 2);
    OverlapSum out;
    for (double v : plain) {
        out.mean += v / static_cast<double>(hop);
    }
    for (double v : plain) {
        out.deviation = std::max(out.deviation, std::abs(v - out.mean));
    }
    out.smallest_square_sum = std::ranges::min(squares);
    if (!std::isfinite(out.mean) || !std::isfinite(out.deviation) ||
        !std::isfinite(out.smallest_square_sum)) {
        return make_error<OverlapSum>(MathError::overflow);
    }
    return out;
}

auto wigner_ville(std::span<const double> x) -> Result<Table> { return distribution(x, {}, {}); }

auto smoothed_wigner_ville(std::span<const double> x, std::span<const double> time_window,
                           std::span<const double> lag_window) -> Result<Table> {
    if (auto bad = admit(time_window)) {
        return make_error<Table>(*bad);
    }
    if (auto bad = admit(lag_window)) {
        return make_error<Table>(*bad);
    }
    if (time_window.size() % 2 == 0 || lag_window.size() % 2 == 0) {
        return make_error<Table>(MathError::domain_error);
    }
    return distribution(x, time_window, lag_window);
}

auto reassigned_spectrogram(std::span<const double> x, std::size_t length, double deviation,
                            std::size_t hop, double floor) -> Result<Reassigned> {
    if (auto bad = admit(x)) {
        return make_error<Reassigned>(*bad);
    }
    if (length % 2 == 0 || hop == 0 || !(deviation > 0.0) || !std::isfinite(deviation) ||
        !(floor >= 0.0 && floor < 1.0)) {
        return make_error<Reassigned>(MathError::domain_error);
    }
    if (length > 4096 || x.size() / hop + 1 > kMaxCells / length) {
        return make_error<Reassigned>(MathError::not_implemented);
    }
    const std::size_t half = length / 2;
    RVector g(length);
    RVector tg(length);
    RVector dg(length);
    for (std::size_t n = 0; n < length; ++n) {
        const double t = static_cast<double>(n) - static_cast<double>(half);
        g[n] = std::exp(-0.5 * (t / deviation) * (t / deviation));
        tg[n] = t * g[n];
        dg[n] = -t / (deviation * deviation) * g[n];
    }
    struct Cell {
        double time;
        double frequency;
        double power;
    };
    std::vector<Cell> cells;
    double largest = 0.0;
    for (std::size_t centre = 0; centre < x.size(); centre += hop) {
        CVector a(length);
        CVector b(length);
        CVector c(length);
        for (std::size_t n = 0; n < length; ++n) {
            if (centre + n >= half && centre + n - half < x.size()) {
                const double v = x.subspan(centre + n - half, 1).front();
                a[n] = v * g[n];
                b[n] = v * tg[n];
                c[n] = v * dg[n];
            }
        }
        const auto h = transforms::dft(a);
        const auto th = transforms::dft(b);
        const auto dh = transforms::dft(c);
        if (!h || !th || !dh) {
            return make_error<Reassigned>(MathError::overflow);
        }
        for (std::size_t k = 0; k <= half; ++k) {
            const Complex s = (*h)[k];
            const double power = std::norm(s);
            if (!(power > 0.0)) {
                continue;
            }
            largest = std::max(largest, power);
            const double shift = ((*th)[k] / s).real();
            const double detune = -((*dh)[k] / s).imag() / kTau;
            cells.push_back({static_cast<double>(centre) + shift,
                             static_cast<double>(k) / static_cast<double>(length) + detune, power});
        }
    }
    Reassigned out;
    for (const Cell& cell : cells) {
        if (cell.power > floor * largest) {
            out.times.push_back(cell.time);
            out.frequencies.push_back(cell.frequency);
            out.power.push_back(cell.power);
        }
    }
    if (!all_finite(out.times) || !all_finite(out.frequencies) || !all_finite(out.power)) {
        return make_error<Reassigned>(MathError::overflow);
    }
    return out;
}

auto real_cepstrum(std::span<const double> x) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    const CVector input(x.begin(), x.end());
    return transforms::dft(input).and_then([&](const auto& spectrum) -> Result<RVector> {
        double peak = 0.0;
        for (const Complex& v : spectrum) {
            peak = std::max(peak, std::abs(v));
        }
        CVector logs;
        for (const Complex& v : spectrum) {
            if (!(std::abs(v) > 1e-13 * peak)) {
                return make_error<RVector>(MathError::undefined_value);
            }
            logs.emplace_back(std::log(std::abs(v)), 0.0);
        }
        return transforms::inverse_dft(logs).and_then([&](const auto& back) -> Result<RVector> {
            RVector out;
            for (const Complex& v : back) {
                out.push_back(v.real());
            }
            return checked(std::move(out));
        });
    });
}

auto complex_cepstrum(std::span<const double> x) -> Result<Cepstrum> {
    if (auto bad = admit(x)) {
        return make_error<Cepstrum>(*bad);
    }
    const std::size_t n = x.size();
    const CVector input(x.begin(), x.end());
    return transforms::dft(input).and_then([&](const auto& spectrum) -> Result<Cepstrum> {
        double peak = 0.0;
        for (const Complex& v : spectrum) {
            peak = std::max(peak, std::abs(v));
        }
        if (!std::ranges::all_of(spectrum, [peak](Complex v) { return std::abs(v) > 1e-13 * peak; })) {
            return make_error<Cepstrum>(MathError::undefined_value);
        }
        if (!(spectrum.front().real() > 0.0)) {
            return make_error<Cepstrum>(MathError::domain_error);
        }
        // Unwrap over half the circle and use the odd symmetry of the phase of a real signal.
        const std::size_t half = n / 2;
        RVector phase(half + 1, 0.0);
        for (std::size_t k = 1; k <= half; ++k) {
            const double raw = std::arg(spectrum[k]);
            const double step = std::remainder(raw - phase.at(k - 1), kTau);
            if (std::abs(step) > 0.9 * kPi) {
                return make_error<Cepstrum>(MathError::not_converged);
            }
            phase[k] = phase.at(k - 1) + step;
        }
        Cepstrum out;
        if (n >= 2) {
            // The linear part, in whole samples, from the phase at (or next to) Nyquist.
            const double end = n % 2 == 0 ? phase.back()
                                          : phase.back() * static_cast<double>(n) / static_cast<double>(n - 1);
            out.delay = -std::llround(end / kPi);
        }
        CVector logs(n);
        for (std::size_t k = 0; k <= half; ++k) {
            const double linear = -kTau * static_cast<double>(out.delay) * static_cast<double>(k) /
                                  static_cast<double>(n);
            logs[k] = {std::log(std::abs(spectrum[k])), phase[k] - linear};
            if (k != 0 && 2 * k != n) {
                logs.at(n - k) = std::conj(logs[k]);
            } else {
                logs[k] = {logs[k].real(), 0.0};
            }
        }
        return transforms::inverse_dft(logs).and_then([&](const auto& back) -> Result<Cepstrum> {
            for (const Complex& v : back) {
                out.values.push_back(v.real());
            }
            if (!all_finite(out.values)) {
                return make_error<Cepstrum>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

auto inverse_complex_cepstrum(const Cepstrum& c) -> Result<RVector> {
    if (auto bad = admit(c.values)) {
        return make_error<RVector>(*bad);
    }
    const std::size_t n = c.values.size();
    const CVector input(c.values.begin(), c.values.end());
    return transforms::dft(input).and_then([&](auto logs) -> Result<RVector> {
        for (std::size_t k = 0; k < n; ++k) {
            const auto turns = static_cast<double>(c.delay % static_cast<std::int64_t>(n)) *
                               static_cast<double>(k) / static_cast<double>(n);
            logs[k] = std::exp(logs[k]) * std::polar(1.0, -kTau * turns);
        }
        const auto back = transforms::inverse_dft(logs);
        if (!back) {
            return make_error<RVector>(MathError::overflow);
        }
        RVector out;
        for (const Complex& v : *back) {
            out.push_back(v.real());
        }
        return checked(std::move(out));
    });
}

auto hertz_to_mel(double hertz) -> Result<double> {
    if (!(hertz >= 0.0) || !std::isfinite(hertz)) {
        return make_error<double>(MathError::domain_error);
    }
    return 2595.0 / std::numbers::ln10 * std::log1p(hertz / 700.0);
}

auto mel_to_hertz(double mel) -> Result<double> {
    if (!(mel >= 0.0) || !std::isfinite(mel)) {
        return make_error<double>(MathError::domain_error);
    }
    const double hertz = 700.0 * std::expm1(mel * std::numbers::ln10 / 2595.0);
    if (!std::isfinite(hertz)) {
        return make_error<double>(MathError::overflow);
    }
    return hertz;
}

auto mel_filterbank(std::size_t filters, std::size_t length, double rate, double low, double high)
    -> Result<Table> {
    if (filters == 0 || length < 2 || !std::isfinite(rate) || !(rate > 0.0) || !(low >= 0.0) ||
        !(high > low) || !(high <= 0.5 * rate)) {
        return make_error<Table>(MathError::domain_error);
    }
    if (filters > 512 || length > 65536) {
        return make_error<Table>(MathError::not_implemented);
    }
    const auto bottom = hertz_to_mel(low);
    const auto top = hertz_to_mel(high);
    if (!bottom || !top) {
        return make_error<Table>(MathError::overflow);
    }
    RVector centres;
    return try_for_each(std::views::iota(0UZ, filters + 2), [&](std::size_t i) -> Result<void> {
        return mel_to_hertz(*bottom + (*top - *bottom) * static_cast<double>(i) /
                                                  static_cast<double>(filters + 1)).transform([&](const auto& f) { centres.push_back(f); });
    }).and_then([&]() -> Result<Table> {
        Table out;
        for (std::size_t i = 0; i < filters; ++i) {
            const double left = centres[i];
            const double mid = centres.at(i + 1);
            const double right = centres.at(i + 2);
            if (!(left < mid && mid < right)) {
                return make_error<Table>(MathError::domain_error);
            }
            RVector row;
            for (std::size_t k = 0; k <= length / 2; ++k) {
                const double f = static_cast<double>(k) * (rate / static_cast<double>(length));
                row.push_back(std::max(0.0, std::min((f - left) / (mid - left), (right - f) / (right - mid))));
            }
            out.push_back(std::move(row));
        }
        return std::move(out);
    });
}

auto mel_cepstrum(std::span<const double> frame, std::size_t filters, std::size_t coefficients,
                  double rate) -> Result<RVector> {
    if (auto bad = admit(frame)) {
        return make_error<RVector>(*bad);
    }
    if (coefficients == 0 || coefficients > filters) {
        return make_error<RVector>(MathError::domain_error);
    }
    return zip_results(mel_filterbank(filters, frame.size(), rate, 0.0, 0.5 * rate), transforms::real_dft(frame)).and_then(unpacked([&](const auto& bank, const auto& spectrum) -> Result<RVector> {
        RVector logs;
        for (const RVector& row : bank) {
            double energy = 0.0;
            for (std::size_t k = 0; k < row.size(); ++k) {
                energy += row[k] * std::norm(spectrum[k]);
            }
            if (!(energy > 0.0) || !std::isfinite(energy)) {
                return make_error<RVector>(energy > 0.0 ? MathError::overflow : MathError::undefined_value);
            }
            logs.push_back(std::log(energy));
        }
        return transforms::dct(logs, transforms::TrigType::two).and_then([&](auto out) -> Result<RVector> {
            out.resize(coefficients);
            return out;
        });
    }));
}

auto line_spectral_frequencies(std::span<const double> a) -> Result<RVector> {
    if (auto bad = admit(a)) {
        return make_error<RVector>(*bad);
    }
    if (a.size() > 65) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (a.front() == 0.0) {
        return make_error<RVector>(MathError::domain_error);
    }
    // Jury is exact; beyond its size the reflection coefficients decide.
    bool minimum = false;
    if (a.size() <= 33) {
        const auto stable = filters::jury_stable(a);
        minimum = stable && *stable;
    } else {
        const auto k = filters::reflection_coefficients(a);
        minimum = k && std::ranges::all_of(*k, [](double v) { return std::abs(v) < 1.0; });
    }
    if (!minimum) {
        return make_error<RVector>(MathError::domain_error);
    }
    const std::size_t p = a.size() - 1;
    RVector extended(a.begin(), a.end());
    std::ranges::for_each(extended, [lead = a.front()](double& v) { v /= lead; });
    extended.push_back(0.0);
    RVector sum(p + 2);
    RVector difference(p + 2);
    for (std::size_t i = 0; i < p + 2; ++i) {
        sum[i] = extended[i] + extended.at(p + 1 - i);
        difference[i] = extended[i] - extended.at(p + 1 - i);
    }
    // Remove the roots at z = -1 and z = 1 that the construction adds.
    if (p % 2 == 0) {
        sum = deflate(sum, 1.0);
        difference = deflate(difference, -1.0);
    } else {
        difference = deflate(deflate(difference, -1.0), 1.0);
    }
    const auto first = circle_roots(sum, (sum.size() - 1) / 2);
    const auto second = circle_roots(difference, (difference.size() - 1) / 2);
    if (!first || !second) {
        return make_error<RVector>(MathError::not_converged);
    }
    RVector out = *first;
    out.insert(out.end(), second->begin(), second->end());
    std::ranges::sort(out);
    return out;
}

auto from_line_spectral_frequencies(std::span<const double> omega) -> Result<RVector> {
    if (omega.size() > 64) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (!all_finite(omega) || !std::ranges::all_of(omega, [](double w) { return w > 0.0 && w < kPi; }) ||
        !std::ranges::is_sorted(omega, std::less_equal{})) {
        return make_error<RVector>(MathError::domain_error);
    }
    const std::size_t p = omega.size();
    RVector sum{1.0};
    RVector difference{1.0};
    // Ascending angles alternate between the two polynomials, the sum taking the first.
    for (std::size_t i = 0; i < p; ++i) {
        const std::array<double, 3> factor{1.0, -2.0 * std::cos(omega[i]), 1.0};
        RVector& into = i % 2 == 0 ? sum : difference;
        into = multiply(into, factor);
    }
    if (p % 2 == 0) {
        sum = multiply(sum, std::array{1.0, 1.0});
        difference = multiply(difference, std::array{1.0, -1.0});
    } else {
        difference = multiply(difference, std::array{1.0, 0.0, -1.0});
    }
    RVector out;
    for (std::size_t i = 0; i <= p; ++i) {
        out.push_back(0.5 * (sum[i] + difference[i]));
    }
    return checked(std::move(out));
}

}  // namespace nimblecas::spectra
