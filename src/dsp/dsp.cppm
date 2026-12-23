// NimbleCAS DSP Primitives: Windowed FIR, Bilinear Butterworth/Chebyshev-I IIR,
// Biquad Filtering, and Frequency Response.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: All filter design and filtering operations here are NUMERICAL (double
// precision). Invalid filter orders, out-of-range normalised frequencies (not in
// (0, 1)), non-positive ripple, or empty/non-finite inputs return
// MathError::domain_error on Result<T>.

export module nimblecas.dsp;

import std;
import nimblecas.core;

export namespace nimblecas::dsp {

enum class WindowType : std::uint8_t {
    rectangular,
    hann,
    hamming,
    blackman,
};

struct BiquadSection {
    double b0{1.0};
    double b1{0.0};
    double b2{0.0};
    double a1{0.0};
    double a2{0.0};
};

// Every function refuses NaN and infinite inputs (domain_error), reports a result that leaves
// the range of a double as overflow, and answers not_implemented beyond 2^22 taps or window
// points, order 1000, or 2^30 multiply-adds in a filter or response.
[[nodiscard]] auto fir_window(std::size_t length, WindowType type)
    -> Result<std::vector<double>>;

// Normalised cutoff frequencies are in (0, 1), where 1.0 corresponds to Nyquist.
[[nodiscard]] auto fir_lowpass(std::size_t num_taps, double cutoff_norm,
                               WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

[[nodiscard]] auto fir_highpass(std::size_t num_taps, double cutoff_norm,
                                WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

[[nodiscard]] auto fir_bandpass(std::size_t num_taps, double low_norm, double high_norm,
                                WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

// Bilinear-transformed IIR lowpass cascades (second-order sections, Direct Form II).
// domain_error also when the cutoff or ripple is so extreme that a section has no gain left in
// double precision.
[[nodiscard]] auto butterworth_lowpass(std::size_t order, double cutoff_norm)
    -> Result<std::vector<BiquadSection>>;

[[nodiscard]] auto chebyshev1_lowpass(std::size_t order, double ripple_db, double cutoff_norm)
    -> Result<std::vector<BiquadSection>>;

[[nodiscard]] auto fir_filter(std::span<const double> taps, std::span<const double> x)
    -> Result<std::vector<double>>;

[[nodiscard]] auto biquad_filter(std::span<const BiquadSection> sos, std::span<const double> x)
    -> Result<std::vector<double>>;

// Frequency response H(e^{j*omega}) evaluated at angular frequencies omega in [0, pi].
[[nodiscard]] auto freqz(std::span<const double> b, std::span<const double> a,
                         std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>>;

[[nodiscard]] auto freqz_sos(std::span<const BiquadSection> sos,
                             std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas::dsp

namespace nimblecas::dsp {
namespace {

constexpr std::size_t kMaxTaps = std::size_t{1} << 22;
constexpr std::size_t kMaxOrder = 1000;
constexpr std::size_t kMaxWork = std::size_t{1} << 30;

[[nodiscard]] auto finite_values(std::span<const double> v) noexcept -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

[[nodiscard]] auto finite_sections(std::span<const BiquadSection> sos) noexcept -> bool {
    return std::ranges::all_of(sos, [](const BiquadSection& s) {
        return std::isfinite(s.b0) && std::isfinite(s.b1) && std::isfinite(s.b2) &&
               std::isfinite(s.a1) && std::isfinite(s.a2);
    });
}

// items * each multiply-adds, divided so that no size wraps.
[[nodiscard]] auto too_much(std::size_t items, std::size_t each) noexcept -> bool {
    return each != 0 && items > kMaxWork / each;
}

// A designed cascade is returned only if every section is finite and still passes something.
[[nodiscard]] auto designed(std::vector<BiquadSection> sos) -> Result<std::vector<BiquadSection>> {
    const bool silent =
        std::ranges::any_of(sos, [](const BiquadSection& s) { return s.b0 == 0.0; });
    if (silent || !finite_sections(sos)) {
        return make_error<std::vector<BiquadSection>>(MathError::domain_error);
    }
    return sos;
}

[[nodiscard]] auto sinc_pi(double x) noexcept -> double {
    if (std::abs(x) < 1e-12) return 1.0;
    const double px = std::numbers::pi * x;
    return std::sin(px) / px;
}

// Convert a real-coefficient conjugate pole pair (s - p)(s - conj(p)) = s^2 - 2*Re(p)*s + |p|^2
// with numerator gain K (zero at infinity -> (1 + z^-1)^2 in z-domain) via bilinear transform
// s = (1 - z^-1) / (1 + z^-1) with pre-warped analog cutoff Omega.
[[nodiscard]] auto bilinear_2nd_order_lp(std::complex<double> pole_norm, double omega_p)
    -> BiquadSection {
    const std::complex<double> p = pole_norm * omega_p;
    const double a_s1 = -2.0 * p.real();
    const double a_s0 = std::norm(p);  // |p|^2

    // Substitute s = (1 - z^-1)/(1 + z^-1) and multiply by (1 + z^-1)^2:
    // Num: a_s0 * (1 + z^-1)^2
    // Den: (1 - z^-1)^2 + a_s1 * (1 - z^-2) + a_s0 * (1 + z^-1)^2
    const double d0 = 1.0 + a_s1 + a_s0;
    const double d1 = 2.0 * a_s0 - 2.0;
    const double d2 = 1.0 - a_s1 + a_s0;

    return BiquadSection{
        .b0 = a_s0 / d0,
        .b1 = (2.0 * a_s0) / d0,
        .b2 = a_s0 / d0,
        .a1 = d1 / d0,
        .a2 = d2 / d0,
    };
}

// First-order analog lowpass pole p_norm (real, < 0) -> 1st-order biquad (a2 = b2 = 0).
[[nodiscard]] auto bilinear_1st_order_lp(double real_pole_norm, double omega_p) -> BiquadSection {
    const double p = real_pole_norm * omega_p;
    const double a_s0 = -p;
    // Num: a_s0 * (1 + z^-1), Den: (1 - z^-1) + a_s0 * (1 + z^-1)
    const double d0 = 1.0 + a_s0;
    const double d1 = a_s0 - 1.0;
    return BiquadSection{
        .b0 = a_s0 / d0,
        .b1 = a_s0 / d0,
        .b2 = 0.0,
        .a1 = d1 / d0,
        .a2 = 0.0,
    };
}

}  // namespace

auto fir_window(std::size_t length, WindowType type) -> Result<std::vector<double>> {
    if (length == 0) return make_error<std::vector<double>>(MathError::domain_error);
    if (length > kMaxTaps) return make_error<std::vector<double>>(MathError::not_implemented);
    std::vector<double> w(length, 1.0);
    if (length == 1 || type == WindowType::rectangular) return w;

    const double denom = static_cast<double>(length - 1);
    for (std::size_t n = 0; n < length; ++n) {
        const double x = (2.0 * std::numbers::pi * static_cast<double>(n)) / denom;
        switch (type) {
        case WindowType::rectangular:
            w[n] = 1.0;
            break;
        case WindowType::hann:
            w[n] = 0.5 * (1.0 - std::cos(x));
            break;
        case WindowType::hamming:
            w[n] = 0.54 - 0.46 * std::cos(x);
            break;
        case WindowType::blackman:
            w[n] = 0.42 - 0.5 * std::cos(x) + 0.08 * std::cos(2.0 * x);
            break;
        }
    }
    return w;
}

auto fir_lowpass(std::size_t num_taps, double cutoff_norm, WindowType window)
    -> Result<std::vector<double>> {
    if (num_taps == 0 || (num_taps % 2) == 0 || !std::isfinite(cutoff_norm) ||
        cutoff_norm <= 0.0 || cutoff_norm >= 1.0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    auto win = fir_window(num_taps, window);
    if (!win) return win;

    const double mid = 0.5 * static_cast<double>(num_taps - 1);
    std::vector<double> h(num_taps, 0.0);
    double sum = 0.0;
    for (std::size_t n = 0; n < num_taps; ++n) {
        const double m = static_cast<double>(n) - mid;
        h[n] = cutoff_norm * sinc_pi(cutoff_norm * m) * (*win)[n];
        sum += h[n];
    }
    if (sum == 0.0) return make_error<std::vector<double>>(MathError::domain_error);
    for (double& v : h) v /= sum;
    return h;
}

auto fir_highpass(std::size_t num_taps, double cutoff_norm, WindowType window)
    -> Result<std::vector<double>> {
    auto lp = fir_lowpass(num_taps, cutoff_norm, window);
    if (!lp) return lp;
    for (double& v : *lp) v = -v;
    (*lp)[num_taps / 2] += 1.0;
    return lp;
}

auto fir_bandpass(std::size_t num_taps, double low_norm, double high_norm, WindowType window)
    -> Result<std::vector<double>> {
    if (!std::isfinite(low_norm) || !std::isfinite(high_norm) || low_norm <= 0.0 ||
        high_norm >= 1.0 || low_norm >= high_norm) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    auto lp_hi = fir_lowpass(num_taps, high_norm, window);
    auto lp_lo = fir_lowpass(num_taps, low_norm, window);
    if (!lp_hi) return lp_hi;
    if (!lp_lo) return lp_lo;
    for (std::size_t i = 0; i < num_taps; ++i) {
        (*lp_hi)[i] -= (*lp_lo)[i];
    }
    return lp_hi;
}

auto butterworth_lowpass(std::size_t order, double cutoff_norm)
    -> Result<std::vector<BiquadSection>> {
    if (order == 0 || !std::isfinite(cutoff_norm) || cutoff_norm <= 0.0 || cutoff_norm >= 1.0) {
        return make_error<std::vector<BiquadSection>>(MathError::domain_error);
    }
    if (order > kMaxOrder) {
        return make_error<std::vector<BiquadSection>>(MathError::not_implemented);
    }
    const double omega_p = std::tan(0.5 * std::numbers::pi * cutoff_norm);
    std::vector<BiquadSection> sos;
    const std::size_t pairs = order / 2;
    sos.reserve(pairs + (order % 2));

    for (std::size_t k = 0; k < pairs; ++k) {
        const double theta =
            std::numbers::pi * (2.0 * static_cast<double>(k) + static_cast<double>(order) + 1.0) /
            (2.0 * static_cast<double>(order));
        const std::complex<double> pole{std::cos(theta), std::sin(theta)};
        sos.push_back(bilinear_2nd_order_lp(pole, omega_p));
    }
    if (order % 2 == 1) {
        sos.push_back(bilinear_1st_order_lp(-1.0, omega_p));
    }
    return designed(std::move(sos));
}

auto chebyshev1_lowpass(std::size_t order, double ripple_db, double cutoff_norm)
    -> Result<std::vector<BiquadSection>> {
    if (order == 0 || !std::isfinite(ripple_db) || ripple_db <= 0.0 ||
        !std::isfinite(cutoff_norm) || cutoff_norm <= 0.0 || cutoff_norm >= 1.0) {
        return make_error<std::vector<BiquadSection>>(MathError::domain_error);
    }
    if (order > kMaxOrder) {
        return make_error<std::vector<BiquadSection>>(MathError::not_implemented);
    }
    // expm1: 10^(ripple/10) - 1 loses every digit of a small ripple.
    const double eps = std::sqrt(std::expm1(ripple_db * std::numbers::ln10 / 10.0));
    const double mu = std::asinh(1.0 / eps) / static_cast<double>(order);
    const double sh = std::sinh(mu);
    const double ch = std::cosh(mu);
    const double omega_p = std::tan(0.5 * std::numbers::pi * cutoff_norm);

    std::vector<BiquadSection> sos;
    const std::size_t pairs = order / 2;
    sos.reserve(pairs + (order % 2));

    for (std::size_t k = 0; k < pairs; ++k) {
        const double theta =
            std::numbers::pi * (2.0 * static_cast<double>(k) + 1.0) /
            (2.0 * static_cast<double>(order));
        const std::complex<double> pole{-sh * std::sin(theta), ch * std::cos(theta)};
        sos.push_back(bilinear_2nd_order_lp(pole, omega_p));
    }
    if (order % 2 == 1) {
        sos.push_back(bilinear_1st_order_lp(-sh, omega_p));
    } else if (!sos.empty()) {
        // Even-order Chebyshev Type I has DC gain 1 / sqrt(1 + eps^2) = 10^(-ripple_db / 20).
        const double dc_scale = 1.0 / std::sqrt(1.0 + eps * eps);
        sos[0].b0 *= dc_scale;
        sos[0].b1 *= dc_scale;
        sos[0].b2 *= dc_scale;
    }
    return designed(std::move(sos));
}

auto fir_filter(std::span<const double> taps, std::span<const double> x)
    -> Result<std::vector<double>> {
    if (taps.empty() || !finite_values(taps) || !finite_values(x)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (too_much(x.size(), taps.size())) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    std::vector<double> y(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        double acc = 0.0;
        const std::size_t kmax = std::min(n + 1, taps.size());
        for (std::size_t k = 0; k < kmax; ++k) {
            acc += taps[k] * x[n - k];
        }
        y[n] = acc;
    }
    if (!finite_values(y)) return make_error<std::vector<double>>(MathError::overflow);
    return y;
}

auto biquad_filter(std::span<const BiquadSection> sos, std::span<const double> x)
    -> Result<std::vector<double>> {
    if (sos.empty() || !finite_sections(sos) || !finite_values(x)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (too_much(x.size(), sos.size())) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    std::vector<double> buf(x.begin(), x.end());
    for (const auto& s : sos) {
        double z1 = 0.0;
        double z2 = 0.0;
        for (double& sample : buf) {
            const double in = sample;
            const double out = s.b0 * in + z1;
            z1 = s.b1 * in - s.a1 * out + z2;
            z2 = s.b2 * in - s.a2 * out;
            sample = out;
        }
    }
    if (!finite_values(buf)) return make_error<std::vector<double>>(MathError::overflow);
    return buf;
}

auto freqz(std::span<const double> b, std::span<const double> a, std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>> {
    if (b.empty() || a.empty() || a[0] == 0.0 || !finite_values(b) || !finite_values(a)) {
        return make_error<std::vector<std::complex<double>>>(MathError::domain_error);
    }
    if (too_much(omegas.size(), b.size()) || too_much(omegas.size(), a.size())) {
        return make_error<std::vector<std::complex<double>>>(MathError::not_implemented);
    }
    std::vector<std::complex<double>> out;
    out.reserve(omegas.size());
    for (const double w : omegas) {
        if (!std::isfinite(w)) {
            return make_error<std::vector<std::complex<double>>>(MathError::domain_error);
        }
        const std::complex<double> zm1 = std::polar(1.0, -w);
        std::complex<double> num{0.0, 0.0};
        std::complex<double> pow_z{1.0, 0.0};
        for (const double bk : b) {
            num += bk * pow_z;
            pow_z *= zm1;
        }
        std::complex<double> den{0.0, 0.0};
        pow_z = {1.0, 0.0};
        for (const double ak : a) {
            den += ak * pow_z;
            pow_z *= zm1;
        }
        if (std::abs(den) == 0.0) {
            return make_error<std::vector<std::complex<double>>>(MathError::division_by_zero);
        }
        const std::complex<double> h = num / den;
        if (!std::isfinite(h.real()) || !std::isfinite(h.imag())) {
            return make_error<std::vector<std::complex<double>>>(MathError::overflow);
        }
        out.push_back(h);
    }
    return out;
}

auto freqz_sos(std::span<const BiquadSection> sos, std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>> {
    if (sos.empty() || !finite_sections(sos)) {
        return make_error<std::vector<std::complex<double>>>(MathError::domain_error);
    }
    if (too_much(omegas.size(), sos.size())) {
        return make_error<std::vector<std::complex<double>>>(MathError::not_implemented);
    }
    std::vector<std::complex<double>> out;
    out.reserve(omegas.size());
    for (const double w : omegas) {
        if (!std::isfinite(w)) {
            return make_error<std::vector<std::complex<double>>>(MathError::domain_error);
        }
        const std::complex<double> zm1 = std::polar(1.0, -w);
        const std::complex<double> zm2 = zm1 * zm1;
        std::complex<double> total{1.0, 0.0};
        for (const auto& s : sos) {
            const std::complex<double> num = s.b0 + s.b1 * zm1 + s.b2 * zm2;
            const std::complex<double> den = 1.0 + s.a1 * zm1 + s.a2 * zm2;
            if (std::abs(den) == 0.0) {
                return make_error<std::vector<std::complex<double>>>(MathError::division_by_zero);
            }
            total *= (num / den);
        }
        if (!std::isfinite(total.real()) || !std::isfinite(total.imag())) {
            return make_error<std::vector<std::complex<double>>>(MathError::overflow);
        }
        out.push_back(total);
    }
    return out;
}

}  // namespace nimblecas::dsp
