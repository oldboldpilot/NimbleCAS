// Fuzz tests for nimblecas.dsp.
// @author Olumuyiwa Oluwasanmi
//
// Designed filters are held to the gains that define them (at zero frequency and at the
// cutoff) and to stability; the filtering loops to the frequency responses, by way of the
// impulse response.

import std;
import nimblecas.core;
import nimblecas.dsp;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::dsp;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto window_of(std::int64_t w) -> WindowType {
    constexpr std::array<WindowType, 4> all{WindowType::rectangular, WindowType::hann,
                                            WindowType::hamming, WindowType::blackman};
    return all.at(static_cast<std::size_t>(w));
}

[[nodiscard]] auto total(const Doubles& v) -> double {
    return std::accumulate(v.begin(), v.end(), 0.0);
}

// Linear phase taps, symmetric, passing or stopping the zero frequency.
auto fir(std::int64_t half, std::int64_t window, std::int64_t low, std::int64_t high)
    -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(2 * half + 1);
    const double a = static_cast<double>(std::min(low, high)) / 100.0;
    const double b = static_cast<double>(std::max(low, high)) / 100.0;
    const auto lp = fir_lowpass(n, a, window_of(window));
    const auto hp = fir_highpass(n, a, window_of(window));
    if (!lp || !hp || lp->size() != n) {
        return "refused";
    }
    if (std::abs(total(*lp) - 1.0) > 1e-9 || std::abs(total(*hp)) > 1e-9) {
        return "gain at zero frequency";
    }
    for (std::size_t i = 0; i < n; ++i) {
        const double delta = i == n / 2 ? 1.0 : 0.0;
        if (std::abs(lp->at(i) - lp->at(n - 1 - i)) > 1e-12 ||
            std::abs(lp->at(i) + hp->at(i) - delta) > 1e-12) {
            return "not symmetric, or the two filters do not add up to the identity";
        }
    }
    if (a < b) {
        const auto bp = fir_bandpass(n, a, b, window_of(window));
        if (!bp || std::abs(total(*bp)) > 1e-9) {
            return "the bandpass passes the zero frequency";
        }
    }
    const auto w = fir_window(n, window_of(window));
    if (!w) {
        return "no window";
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (w->at(i) < -1e-12 || w->at(i) > 1.0 + 1e-12 ||
            std::abs(w->at(i) - w->at(n - 1 - i)) > 1e-12) {
            return "window";
        }
    }
    return fuzz::pass();
}

// Both poles of z^2 + a1 z + a2 are inside the unit circle exactly when these hold.
[[nodiscard]] auto stable(const BiquadSection& s) -> bool {
    return std::abs(s.a2) < 1.0 && std::abs(s.a1) < 1.0 + s.a2;
}

auto iir(std::int64_t order, std::int64_t cutoff, std::int64_t ripple) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(order);
    const double wc = static_cast<double>(cutoff) / 100.0;
    const double db = static_cast<double>(ripple) / 10.0;
    const auto butter = butterworth_lowpass(n, wc);
    const auto cheby = chebyshev1_lowpass(n, db, wc);
    if (!butter || !cheby || butter->size() != (n + 1) / 2 || cheby->size() != (n + 1) / 2) {
        return "refused";
    }
    if (!std::ranges::all_of(*butter, stable) || !std::ranges::all_of(*cheby, stable)) {
        return "unstable";
    }
    const Doubles at{0.0, std::numbers::pi * wc};
    const auto hb = freqz_sos(*butter, at);
    const auto hc = freqz_sos(*cheby, at);
    if (!hb || !hc) {
        return "no response";
    }
    const double edge = std::pow(10.0, -db / 20.0);
    const double flat = n % 2 == 1 ? 1.0 : edge;
    if (std::abs(std::abs(hb->at(0)) - 1.0) > 1e-6 ||
        std::abs(std::abs(hb->at(1)) - std::numbers::sqrt2 / 2.0) > 1e-6) {
        return std::format("Butterworth gains {} {}", std::abs(hb->at(0)), std::abs(hb->at(1)));
    }
    if (std::abs(std::abs(hc->at(0)) - flat) > 1e-6 ||
        std::abs(std::abs(hc->at(1)) - edge) > 1e-6) {
        return std::format("Chebyshev gains {} {}", std::abs(hc->at(0)), std::abs(hc->at(1)));
    }
    return fuzz::pass();
}

// The transform of the impulse response of a stable filter is its frequency response.
auto responses(std::int64_t order, std::int64_t cutoff, std::int64_t at) -> fuzz::Verdict {
    const auto sos =
        butterworth_lowpass(static_cast<std::size_t>(order), static_cast<double>(cutoff) / 100.0);
    if (!sos) {
        return "refused";
    }
    Doubles impulse(2000, 0.0);
    impulse.front() = 1.0;
    const auto h = biquad_filter(*sos, impulse);
    if (!h) {
        return "no impulse response";
    }
    const Doubles w{static_cast<double>(at) / 10.0};
    const auto direct = freqz_sos(*sos, w);
    const Doubles one{1.0};
    const auto summed = freqz(*h, one, w);
    const auto through = fir_filter(*h, impulse);
    if (!direct || !summed || !through || std::abs(direct->front() - summed->front()) > 1e-8) {
        return "the impulse response and the frequency response differ";
    }
    return *through == *h ? fuzz::pass() : fuzz::Verdict{"an impulse does not give the taps"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double most = std::numeric_limits<double>::max();
    const auto any = fuzz::one_of(Doubles{-inf, inf, nan, -most, -1.0, -5e-324, 0.0, 5e-324,
                                          1e-300, 1e-9, 0.25, 0.5, 0.9999999999999999, 1.0, 2.0,
                                          3000.0, most});
    const auto sizes = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 3, 8, 33, 1001, (std::size_t{1} << 22) + 1,
        std::numeric_limits<std::size_t>::max()});
    const auto windows = fuzz::mapped(fuzz::integers(0, 3), window_of);
    const auto data = fuzz::vectors_of(any, 0, 5);
    const auto section = fuzz::mapped(fuzz::vectors_of(any, 5, 5), [](const Doubles& v) {
        return BiquadSection{v.at(0), v.at(1), v.at(2), v.at(3), v.at(4)};
    });
    const auto sections = fuzz::vectors_of(section, 0, 3);

    return fuzz::Suite("fuzz: nimblecas.dsp", 500)
        .function("fir_window", [](std::size_t n, WindowType w) { return fir_window(n, w); },
                  sizes, windows)
        .function("fir_lowpass",
                  [](std::size_t n, double c, WindowType w) { return fir_lowpass(n, c, w); },
                  sizes, any, windows)
        .function("fir_highpass",
                  [](std::size_t n, double c, WindowType w) { return fir_highpass(n, c, w); },
                  sizes, any, windows)
        .function("fir_bandpass",
                  [](std::size_t n, double a, double b, WindowType w) {
                      return fir_bandpass(n, a, b, w);
                  },
                  sizes, any, any, windows)
        .function("butterworth_lowpass",
                  [](std::size_t n, double c) {
                      return butterworth_lowpass(n, c).transform(
                          [](const std::vector<BiquadSection>& v) { return v.size(); });
                  },
                  sizes, any)
        .function("chebyshev1_lowpass",
                  [](std::size_t n, double r, double c) {
                      return chebyshev1_lowpass(n, r, c).transform(
                          [](const std::vector<BiquadSection>& v) { return v.size(); });
                  },
                  sizes, any, any)
        .function("fir_filter",
                  [](const Doubles& t, const Doubles& x) { return fir_filter(t, x); }, data, data)
        .function("biquad_filter",
                  [](const std::vector<BiquadSection>& s, const Doubles& x) {
                      return biquad_filter(s, x);
                  },
                  sections, data)
        .function("freqz",
                  [](const Doubles& b, const Doubles& a, const Doubles& w) {
                      return freqz(b, a, w);
                  },
                  data, data, data)
        .function("freqz_sos",
                  [](const std::vector<BiquadSection>& s, const Doubles& w) {
                      return freqz_sos(s, w);
                  },
                  sections, data)
        .law("fir", fir, fuzz::integers(0, 40), fuzz::integers(0, 3), fuzz::integers(1, 99),
             fuzz::integers(1, 99))
        .law("iir", iir, fuzz::integers(1, 12), fuzz::integers(5, 95), fuzz::integers(1, 60))
        .law("responses", responses, fuzz::integers(1, 6), fuzz::integers(10, 90),
             fuzz::integers(0, 31))
        .run();
}
