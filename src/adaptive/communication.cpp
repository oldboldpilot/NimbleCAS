// Detection and modulation of nimblecas.adaptive.
// @author Olumuyiwa Oluwasanmi

module nimblecas.adaptive;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.transforms;

namespace nimblecas::adaptive {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;

constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;
constexpr double kPi = std::numbers::pi;
constexpr double kTau = 2.0 * std::numbers::pi;

[[nodiscard]] auto finite(Complex v) -> bool {
    return std::isfinite(v.real()) && std::isfinite(v.imag());
}
template <class Range>
[[nodiscard]] auto admit(const Range& values) -> std::optional<MathError> {
    if (values.size() > kMaxSamples) {
        return MathError::not_implemented;
    }
    if (values.empty() ||
        !std::ranges::all_of(values, [](auto v) { return finite(Complex{v}); })) {
        return MathError::domain_error;
    }
    return std::nullopt;
}
[[nodiscard]] auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }

// The Gaussian tail probability.
[[nodiscard]] auto tail(double x) -> double { return 0.5 * std::erfc(x / std::numbers::sqrt2); }

[[nodiscard]] auto gray(std::size_t i) -> std::size_t { return i ^ (i >> 1U); }

[[nodiscard]] auto bits_of(Scheme scheme, std::size_t m) -> std::optional<std::size_t> {
    if (m < 2 || !std::has_single_bit(m)) {
        return std::nullopt;
    }
    const auto bits = static_cast<std::size_t>(std::countr_zero(m));
    switch (scheme) {
        case Scheme::ask:
            return m <= 256 ? std::optional{bits} : std::nullopt;
        case Scheme::psk:
            return m <= 64 ? std::optional{bits} : std::nullopt;
        case Scheme::qam:
            return bits % 2 == 0 && m <= 1024 ? std::optional{bits} : std::nullopt;
    }
    return std::nullopt;
}

// Bit error rate of Gray labelled levels (2i - (L-1)) d with noise of deviation sigma per axis.
[[nodiscard]] auto level_errors(std::size_t levels, double spacing_over_sigma) -> double {
    double total = 0.0;
    for (std::size_t i = 0; i < levels; ++i) {
        for (std::size_t j = 0; j < levels; ++j) {
            const auto wrong = std::popcount(gray(i) ^ gray(j));
            if (wrong == 0) {
                continue;
            }
            const double apart = std::abs(static_cast<double>(j) - static_cast<double>(i));
            // The cell of level j lies between distances (2 apart - 1) d and (2 apart + 1) d.
            const double near = tail((2.0 * apart - 1.0) * spacing_over_sigma);
            const double far =
                j == 0 || j + 1 == levels ? 0.0 : tail((2.0 * apart + 1.0) * spacing_over_sigma);
            total += wrong * (near - far);
        }
    }
    return total / static_cast<double>(levels) / std::countr_zero(levels);
}

// Pr{psi < phase < pi} of 1 + noise at Es/N0 = snr, 0 <= psi <= pi (Pawula):
// (1 / 2 pi) int_0^{pi - psi} exp(-snr sin^2 psi / sin^2 phi) dphi, a positive integrand.
[[nodiscard]] auto phase_beyond(double psi, double snr) -> double {
    const double top = kPi - psi;
    if (!(top > 0.0)) {
        return 0.0;
    }
    constexpr int kSteps = 8192;
    const double step = top / kSteps;
    const double weight = snr * std::sin(psi) * std::sin(psi);
    const auto f = [weight](double phi) {
        const double s = std::sin(phi);
        return s == 0.0 ? 0.0 : std::exp(-weight / (s * s));
    };
    double sum = f(0.0) + f(top);
    for (int i = 1; i < kSteps; ++i) {
        sum += (i % 2 == 1 ? 4.0 : 2.0) * f(step * i);
    }
    return sum * step / 3.0 / kTau;
}

[[nodiscard]] auto psk_errors(std::size_t m, double snr) -> double {
    const double half = kPi / static_cast<double>(m);
    double total = 0.0;
    // By symmetry the sectors k and m - k are equally likely; the bit distances average.
    for (std::size_t k = 1; k < m; ++k) {
        const std::size_t folded = std::min(k, m - k);
        const double centre = 2.0 * half * static_cast<double>(folded);
        const double low = centre - half;
        const double high = std::min(kPi, centre + half);
        double sector = phase_beyond(low, snr) - phase_beyond(high, snr);
        if (2 * k == m) {
            sector *= 2.0;
        }
        double wrong = 0.0;
        for (std::size_t sent = 0; sent < m; ++sent) {
            wrong += std::popcount(gray(sent) ^ gray((sent + k) % m));
        }
        total += sector * wrong / static_cast<double>(m);
    }
    return total / std::countr_zero(m);
}

}  // namespace

auto matched_filter(std::span<const double> x, std::span<const double> pattern) -> Result<RVector> {
    return transforms::correlation(x, pattern);
}
auto neyman_pearson(double false_alarm, double signal_energy, double sigma) -> Result<Detector> {
    if (!(false_alarm > 0.0 && false_alarm < 1.0) || !positive(signal_energy) || !positive(sigma)) {
        return make_error<Detector>(MathError::domain_error);
    }
    return nimblecas::normal_quantile(false_alarm).and_then([&](const auto& quantile) -> Result<Detector> {
        const double root = std::sqrt(signal_energy);
        const Detector out{.threshold = -quantile * sigma * root,
                           .detection_probability = tail(-quantile - root / sigma)};
        if (!std::isfinite(out.threshold) || !std::isfinite(out.detection_probability)) {
            return make_error<Detector>(MathError::overflow);
        }
        return out;
    });
}

auto energy_detector(double false_alarm, std::size_t samples, double snr) -> Result<Detector> {
    if (!(false_alarm >= 1e-300 && false_alarm < 1.0) || samples == 0 || !(snr >= 0.0) ||
        !std::isfinite(snr)) {
        return make_error<Detector>(MathError::domain_error);
    }
    if (samples > 65536) {
        return make_error<Detector>(MathError::not_implemented);
    }
    const double a = 0.5 * static_cast<double>(samples);
    // Bisection on the upper tail, which keeps its relative accuracy for small probabilities.
    double low = 0.0;
    double high = a + 1.0;
    return try_find_first(std::views::iota(0, 64), [&](int i) -> Result<std::optional<bool>> {
        return nimblecas::gammainc_q(a, high).and_then([&](const auto& q) -> Result<std::optional<bool>> {
            if (q < false_alarm) {
                return true;
            }
            low = high;
            high *= 2.0;
            return {};
        });
    }).and_then([&](const auto&) -> Result<Detector> {
        int i = 0;
        return try_repeat([&] { return i < 200 && high - low > 1e-15 * high; }, [&]() -> Result<void> {
            const double mid = 0.5 * (low + high);
            return nimblecas::gammainc_q(a, mid).transform([&](const auto& q) {
                (q > false_alarm ? low : high) = mid;
                ++i;
            });
        }).and_then([&]() -> Result<Detector> {
            return zip_results(nimblecas::gammainc_q(a, high), nimblecas::gammainc_q(a, high / (1.0 + snr))).and_then(unpacked([&](const auto& check, const auto& detect) -> Result<Detector> {
                // gammainc_q must reproduce the request, or the threshold means nothing.
                if (!(std::abs(check - false_alarm) <= 1e-6 * false_alarm)) {
                    return make_error<Detector>(MathError::not_converged);
                }
                return Detector{.threshold = 2.0 * high, .detection_probability = detect};
            }));
        });
    });
}

auto am_modulate(std::span<const double> message, double carrier, double depth) -> Result<RVector> {
    if (auto bad = admit(message)) {
        return make_error<RVector>(*bad);
    }
    if (!(carrier >= 0.0 && carrier <= 0.5) || !positive(depth) ||
        !std::ranges::all_of(message, [depth](double m) { return std::abs(depth * m) <= 1.0; })) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (std::size_t n = 0; n < message.size(); ++n) {
        const double phase = std::fmod(carrier * static_cast<double>(n), 1.0);
        out.push_back((1.0 + depth * message[n]) * std::cos(kTau * phase));
    }
    return out;
}

auto am_demodulate(std::span<const double> signal, double depth) -> Result<RVector> {
    if (auto bad = admit(signal)) {
        return make_error<RVector>(*bad);
    }
    if (!positive(depth)) {
        return make_error<RVector>(MathError::domain_error);
    }
    return transforms::analytic_signal(signal).and_then([&](const auto& z) -> Result<RVector> {
        RVector out;
        for (const Complex& v : z) {
            const double m = (std::abs(v) - 1.0) / depth;
            if (!std::isfinite(m)) {
                return make_error<RVector>(MathError::overflow);
            }
            out.push_back(m);
        }
        return std::move(out);
    });
}

auto fm_modulate(std::span<const double> message, double deviation) -> Result<CVector> {
    if (auto bad = admit(message)) {
        return make_error<CVector>(*bad);
    }
    if (!positive(deviation) || !std::ranges::all_of(message, [deviation](double m) {
            return std::abs(deviation * m) < 0.5;
        })) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector out;
    double turns = 0.0;
    for (double m : message) {
        turns = std::fmod(turns + deviation * m, 1.0);
        out.push_back(std::polar(1.0, kTau * turns));
    }
    return out;
}

auto fm_demodulate(std::span<const Complex> signal, double deviation) -> Result<RVector> {
    if (auto bad = admit(signal)) {
        return make_error<RVector>(*bad);
    }
    if (!positive(deviation)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    Complex previous{1.0, 0.0};
    for (const Complex& v : signal) {
        const double size = std::abs(v);
        if (size == 0.0) {
            return make_error<RVector>(MathError::undefined_value);
        }
        const Complex unit = v / size;
        const double m = std::arg(unit * std::conj(previous)) / kTau / deviation;
        if (!std::isfinite(m)) {
            return make_error<RVector>(MathError::overflow);
        }
        out.push_back(m);
        previous = unit;
    }
    return out;
}

auto pm_modulate(std::span<const double> message, double index) -> Result<CVector> {
    if (auto bad = admit(message)) {
        return make_error<CVector>(*bad);
    }
    if (!positive(index) || !std::ranges::all_of(message, [index](double m) {
            return std::abs(index * m) < kPi;
        })) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector out;
    for (double m : message) {
        out.push_back(std::polar(1.0, index * m));
    }
    return out;
}

auto pm_demodulate(std::span<const Complex> signal, double index) -> Result<RVector> {
    if (auto bad = admit(signal)) {
        return make_error<RVector>(*bad);
    }
    if (!positive(index)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (const Complex& v : signal) {
        if (v == Complex{}) {
            return make_error<RVector>(MathError::undefined_value);
        }
        const double m = std::arg(v) / index;
        if (!std::isfinite(m)) {
            return make_error<RVector>(MathError::overflow);
        }
        out.push_back(m);
    }
    return out;
}

auto constellation(Scheme scheme, std::size_t m) -> Result<CVector> {
    const auto bits = bits_of(scheme, m);
    if (!bits) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector out(m);
    if (scheme == Scheme::psk) {
        for (std::size_t i = 0; i < m; ++i) {
            const double turns = static_cast<double>(i) / static_cast<double>(m);
            out.at(gray(i)) = std::polar(1.0, kTau * turns);
        }
        return out;
    }
    const std::size_t levels = scheme == Scheme::ask ? m : std::size_t{1} << (*bits / 2);
    const double square = static_cast<double>(levels) * static_cast<double>(levels) - 1.0;
    const double d = std::sqrt((scheme == Scheme::ask ? 3.0 : 1.5) / square);
    const auto level = [levels, d](std::size_t i) {
        return (2.0 * static_cast<double>(i) - static_cast<double>(levels - 1)) * d;
    };
    for (std::size_t i = 0; i < levels; ++i) {
        if (scheme == Scheme::ask) {
            out.at(gray(i)) = {level(i), 0.0};
            continue;
        }
        for (std::size_t q = 0; q < levels; ++q) {
            out.at(gray(i) * levels + gray(q)) = {level(i), level(q)};
        }
    }
    return out;
}

auto modulate(std::span<const std::uint8_t> bits, Scheme scheme, std::size_t m) -> Result<CVector> {
    return constellation(scheme, m).and_then([&](const auto& points) -> Result<CVector> {
        const auto width = static_cast<std::size_t>(std::countr_zero(m));
        if (bits.size() > kMaxSamples) {
            return make_error<CVector>(MathError::not_implemented);
        }
        if (bits.empty() || bits.size() % width != 0 ||
            !std::ranges::all_of(bits, [](std::uint8_t b) { return b <= 1; })) {
            return make_error<CVector>(MathError::domain_error);
        }
        CVector out;
        for (std::size_t i = 0; i < bits.size(); i += width) {
            std::size_t label = 0;
            for (std::uint8_t b : bits.subspan(i, width)) {
                label = (label << 1U) | b;
            }
            out.push_back(points.at(label));
        }
        return std::move(out);
    });
}

auto demodulate(std::span<const Complex> symbols, Scheme scheme, std::size_t m)
    -> Result<std::vector<std::uint8_t>> {
    using Bits = std::vector<std::uint8_t>;
    return constellation(scheme, m).and_then([&](const auto& points) -> Result<Bits> {
        if (auto bad = admit(symbols)) {
            return make_error<Bits>(*bad);
        }
        if (symbols.size() > (std::size_t{1} << 26U) / m) {
            return make_error<Bits>(MathError::not_implemented);
        }
        const auto width = static_cast<std::size_t>(std::countr_zero(m));
        Bits out;
        for (const Complex& y : symbols) {
            // Far outside the points every distance rounds alike, so compare in a bounded box.
            const Complex clipped{std::clamp(y.real(), -8.0, 8.0), std::clamp(y.imag(), -8.0, 8.0)};
            const Complex probe = scheme == Scheme::psk && y != Complex{}
                                      ? std::polar(1.0, std::arg(y))
                                      : clipped;
            const auto best = std::ranges::min_element(
                points, {}, [probe](Complex p) { return std::norm(p - probe); });
            const auto label = static_cast<std::size_t>(best - points.begin());
            for (std::size_t b = width; b-- > 0;) {
                out.push_back(static_cast<std::uint8_t>((label >> b) & 1U));
            }
        }
        return std::move(out);
    });
}

auto bit_error_rate(Scheme scheme, std::size_t m, double ebn0_db) -> Result<double> {
    const auto bits = bits_of(scheme, m);
    if (!bits || !(ebn0_db >= -30.0 && ebn0_db <= 40.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double snr = std::pow(10.0, ebn0_db / 10.0) * static_cast<double>(*bits);  // Es / N0
    if (scheme == Scheme::psk) {
        return psk_errors(m, snr);
    }
    const std::size_t levels = scheme == Scheme::ask ? m : std::size_t{1} << (*bits / 2);
    const double square = static_cast<double>(levels) * static_cast<double>(levels) - 1.0;
    const double d = std::sqrt((scheme == Scheme::ask ? 3.0 : 1.5) / square);
    return level_errors(levels, d * std::sqrt(2.0 * snr));
}

auto ofdm_modulate(std::span<const Complex> symbols, std::size_t carriers, std::size_t prefix)
    -> Result<CVector> {
    if (auto bad = admit(symbols)) {
        return make_error<CVector>(*bad);
    }
    if (carriers == 0 || prefix > carriers || symbols.size() % carriers != 0) {
        return make_error<CVector>(MathError::domain_error);
    }
    if (carriers > 4096) {
        return make_error<CVector>(MathError::not_implemented);
    }
    const double scale = std::sqrt(static_cast<double>(carriers));
    CVector out;
    std::size_t start = 0;
    return try_repeat([&] { return start < symbols.size(); }, [&]() -> Result<void> {
        return transforms::inverse_dft(symbols.subspan(start, carriers)).and_then([&](auto block) -> Result<void> {
            std::ranges::for_each(block, [scale](Complex& v) { v *= scale; });
            if (!std::ranges::all_of(block, [](Complex v) { return finite(v); })) {
                return make_error<void>(MathError::overflow);
            }
            out.insert(out.end(), block.end() - static_cast<std::ptrdiff_t>(prefix), block.end());
            out.insert(out.end(), block.begin(), block.end());
            start += carriers;
            return {};
        });
    }).and_then([&]() -> Result<CVector> { return std::move(out); });
}

auto ofdm_demodulate(std::span<const Complex> signal, std::size_t carriers, std::size_t prefix,
                     std::span<const Complex> channel) -> Result<CVector> {
    if (auto bad = admit(signal)) {
        return make_error<CVector>(*bad);
    }
    if (auto bad = admit(channel)) {
        return make_error<CVector>(*bad);
    }
    if (carriers == 0 || prefix > carriers || carriers > 4096) {
        return make_error<CVector>(carriers > 4096 ? MathError::not_implemented
                                                   : MathError::domain_error);
    }
    const std::size_t block = carriers + prefix;
    if (signal.size() % block != 0 || channel.size() > prefix + 1 || channel.size() > carriers) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector padded(channel.begin(), channel.end());
    padded.resize(carriers);
    return transforms::dft(padded).and_then([&](const auto& response) -> Result<CVector> {
        double peak = 0.0;
        for (const Complex& v : response) {
            peak = std::max(peak, std::abs(v));
        }
        const double scale = 1.0 / std::sqrt(static_cast<double>(carriers));
        CVector out;
        std::size_t start = 0;
        return try_repeat([&] { return start < signal.size(); }, [&]() -> Result<void> {
            return transforms::dft(signal.subspan(start + prefix, carriers)).and_then([&](const auto& spectrum) -> Result<void> {
                for (std::size_t k = 0; k < carriers; ++k) {
                    if (!(std::abs(response[k]) > 1e-12 * peak)) {
                        return make_error<void>(MathError::undefined_value);
                    }
                    const Complex v = spectrum[k] * scale / response[k];
                    if (!finite(v)) {
                        return make_error<void>(MathError::overflow);
                    }
                    out.push_back(v);
                }
                start += block;
                return {};
            });
        }).and_then([&]() -> Result<CVector> { return std::move(out); });
    });
}

}  // namespace nimblecas::adaptive
