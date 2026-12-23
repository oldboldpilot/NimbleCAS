// Fuzz tests for nimblecas.spectra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.spectra;

using namespace nimblecas;
using namespace nimblecas::spectra;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;
using fuzz::Verdict;

constexpr double kPi = std::numbers::pi;

auto value() -> fuzz::Domain<double> { return fuzz::reals(-4.0, 4.0); }
auto wild() -> fuzz::Domain<double> { return fuzz::mixed(value(), fuzz::any_real(), 0.15); }
auto signal(std::size_t lo = 1, std::size_t hi = 48) -> fuzz::Domain<RV> {
    return fuzz::vectors_of(value(), lo, hi);
}
auto hostile(std::size_t hi = 24) -> fuzz::Domain<RV> {
    return fuzz::mixed(fuzz::vectors_of(value(), 1, hi), fuzz::vectors_of(fuzz::any_real(), 0, 8), 0.3);
}
auto count(std::int64_t lo, std::int64_t hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi),
                        [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
auto sizes(std::int64_t hi = 16) -> fuzz::Domain<std::size_t> {
    return fuzz::mixed(count(0, hi), fuzz::Arbitrary<std::size_t>::make(), 0.1);
}
auto rates() -> fuzz::Domain<double> { return fuzz::mixed(fuzz::reals(0.5, 8.0), wild(), 0.15); }
// A record that is not all zero, from a fixed generator.
auto noise(std::size_t n, std::uint64_t seed) -> RV {
    fuzz::Source s(seed);
    RV x(n);
    std::ranges::generate(x, [&] { return 2.0 * s.unit() - 1.0; });
    return x;
}

template <class V>
auto magnitude(const V& v) -> double {
    double total = 0.0;
    for (const auto& e : v) {
        total += std::abs(e);
    }
    return total;
}
auto energy(const RV& v) -> double { return std::inner_product(v.begin(), v.end(), v.begin(), 0.0); }
template <class V>
auto near(const V& got, const V& want, double tolerance) -> Verdict {
    if (got.size() != want.size()) {
        return std::format("sizes {} and {}", got.size(), want.size());
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!(std::abs(got[i] - want[i]) <= tolerance)) {
            return std::format("index {}: {} and {} differ by more than {}", i, fuzz::show(got[i]),
                               fuzz::show(want[i]), tolerance);
        }
    }
    return fuzz::pass();
}

// Parseval: the density integrates to the window-weighted mean square.
auto periodogram_integrates_to_the_power(const RV& x, double rate, std::uint64_t seed) -> Verdict {
    RV window = noise(x.size(), seed);
    for (double& w : window) {
        w += 1.5;
    }
    const auto s = periodogram(x, window, rate);
    if (!s) {
        return "refused";
    }
    double top = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        top += window[i] * x[i] * window[i] * x[i];
    }
    double total = 0.0;
    for (double p : s->power) {
        total += p * rate / static_cast<double>(x.size());
    }
    return fuzz::agree(total, top / energy(window), 1e-11, top / energy(window) + 1.0);
}
// Welch is the average of the periodograms of its segments; the cross spectrum of a signal with
// a scaled copy is that multiple of the auto spectrum, and their coherence is 1.
auto welch_averages_segments(const RV& x, std::size_t length, std::size_t overlap, double gain)
    -> Verdict {
    if (length > x.size() || overlap >= length) {
        return fuzz::skip();
    }
    const RV window(length, 1.0);
    const auto s = welch(x, window, overlap, 1.0);
    if (!s) {
        return "refused";
    }
    RV want(length / 2 + 1, 0.0);
    std::size_t segments = 0;
    for (std::size_t start = 0; start + length <= x.size(); start += length - overlap) {
        const auto part = std::span{x}.subspan(start, length);
        const auto one = periodogram(part, window, 1.0);
        if (!one) {
            return "segment refused";
        }
        for (std::size_t k = 0; k < want.size(); ++k) {
            want[k] += one->power[k];
        }
        ++segments;
    }
    for (double& v : want) {
        v /= static_cast<double>(segments);
    }
    const double tolerance = 1e-10 * (energy(x) + 1.0);
    if (auto v = near(s->power, want, tolerance)) {
        return v;
    }
    RV y = x;
    for (double& v : y) {
        v *= gain;
    }
    const auto c = cross_spectrum(x, y, window, overlap, 1.0);
    if (!c) {
        return "cross refused";
    }
    for (std::size_t k = 0; k < want.size(); ++k) {
        if (std::abs(c->power[k] - gain * want[k]) > tolerance * (std::abs(gain) + 1.0)) {
            return "cross spectrum of a scaled copy";
        }
    }
    const auto h = coherence(x, y, window, overlap, 1.0);
    if (h) {
        for (double v : h->power) {
            if (std::abs(v - 1.0) > 1e-6) {
                return std::format("coherence {} of a scaled copy", v);
            }
        }
    }
    return fuzz::pass();
}
// A sinusoid on a bin is found there by every estimator.
auto estimators_find_a_line(std::size_t bin, double phase, std::uint64_t seed) -> Verdict {
    constexpr std::size_t n = 128;
    RV x = noise(n, seed);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = std::cos(2.0 * kPi * static_cast<double>(bin) * static_cast<double>(i) / 64.0 + phase) +
               1e-3 * x[i];
    }
    const double f = static_cast<double>(bin) / 64.0;
    const auto peak = [](const RV& p) {
        return static_cast<std::size_t>(std::ranges::max_element(p) - p.begin());
    };
    const auto b = bartlett(x, 64, 1.0);
    if (!b || peak(b->power) != bin) {
        return "bartlett";
    }
    const auto m = multitaper(x, 3.0, 4, 1.0);
    if (!m || std::abs(static_cast<double>(peak(m->spectrum.power)) / n - f) > 3.5 / n) {
        return "multitaper";
    }
    RV times(n);
    std::iota(times.begin(), times.end(), 0.0);
    RV omega;
    for (std::size_t k = 1; k < 32; ++k) {
        omega.push_back(2.0 * kPi * static_cast<double>(k) / 64.0);
    }
    const auto l = lomb_scargle(times, x, omega);
    if (!l || peak(*l) + 1 != bin) {
        return "Lomb-Scargle";
    }
    for (const auto& model : {yule_walker(x, 8), burg(x, 8), covariance_method(x, 8),
                              modified_covariance(x, 8)}) {
        if (!model) {
            return "model refused";
        }
        RV grid;
        for (std::size_t k = 0; k <= 256; ++k) {
            grid.push_back(static_cast<double>(k) / 512.0);
        }
        const auto s = ar_spectrum(*model, grid, 1.0);
        if (!s || std::abs(static_cast<double>(peak(*s)) / 512.0 - f) > 0.02) {
            return "autoregressive peak";
        }
    }
    const auto c = capon(x, 16, RV{f, f < 0.25 ? f + 0.2 : f - 0.2}, 1.0);
    if (!c || !((*c)[0] > 20.0 * (*c)[1])) {
        return "Capon";
    }
    return fuzz::pass();
}
// Noiseless sinusoids are recovered exactly.
auto subspace_methods_are_exact(double f1, double gap, double amplitude, double phase) -> Verdict {
    const double f2 = f1 + gap;
    RV x;
    for (std::size_t i = 0; i < 60; ++i) {
        const auto t = static_cast<double>(i);
        x.push_back(std::cos(2.0 * kPi * f1 * t) + amplitude * std::sin(2.0 * kPi * f2 * t + phase));
    }
    const RV truth{f1, f2};
    const auto a = esprit(x, 20, 2, 1.0);
    const auto b = root_music(x, 20, 2, 1.0);
    if (!a || !b) {
        return std::format("refused: {} {}", a.has_value(), b.has_value());
    }
    if (auto v = near(*a, truth, 1e-6)) {
        return v;
    }
    if (auto v = near(*b, truth, 1e-6)) {
        return v;
    }
    const auto p = music(x, 20, 2, RV{f1, f2, f1 + 0.5 * gap}, 1.0);
    return p && (*p)[0] > 100.0 * (*p)[2] && (*p)[1] > 100.0 * (*p)[2] ? fuzz::pass()
                                                                      : Verdict{"MUSIC"};
}
// The normal equations of each method, and stability of the two stable ones.
auto models_solve_their_equations(std::size_t order, std::size_t extra, std::uint64_t seed)
    -> Verdict {
    const RV x = noise(order + extra, seed);
    const auto r = autocorrelation(x, order);
    const auto yw = yule_walker(x, order);
    const auto bg = burg(x, order);
    if (!r || !yw || !bg) {
        return "refused";
    }
    for (std::size_t i = 1; i <= order; ++i) {
        double sum = 0.0;
        for (std::size_t k = 0; k <= order; ++k) {
            sum += yw->coefficients[k] * r->at(i > k ? i - k : k - i);
        }
        if (std::abs(sum) > 1e-9 * (*r)[0]) {
            return "Yule-Walker equations";
        }
    }
    for (const auto& model : {*yw, *bg}) {
        for (double k : model.reflection) {
            if (!(std::abs(k) <= 1.0)) {
                return "unstable";
            }
        }
    }
    const auto again = levinson_durbin(*r);
    if (!again) {
        return "Levinson refused";
    }
    if (auto v = near(again->coefficients, yw->coefficients, 1e-12)) {
        return v;
    }
    // The least-squares residual is orthogonal to every regressor.
    const auto cov = covariance_method(x, order);
    if (cov) {
        for (std::size_t j = 1; j <= order; ++j) {
            double dot = 0.0;
            for (std::size_t n = order; n < x.size(); ++n) {
                double e = 0.0;
                for (std::size_t k = 0; k <= order; ++k) {
                    e += cov->coefficients[k] * x.at(n - k);
                }
                dot += e * x.at(n - j);
            }
            if (std::abs(dot) > 1e-7 * (energy(x) + 1.0) * (magnitude(cov->coefficients) + 1.0)) {
                return "residual not orthogonal";
            }
        }
    }
    return fuzz::pass();
}
// Each reflection coefficient of Burg's method minimizes the sum of the forward and backward
// errors of its order.
auto burg_minimizes_both_errors(std::size_t order, std::size_t extra, std::uint64_t seed) -> Verdict {
    const RV x = noise(order + extra, seed);
    const auto model = burg(x, order);
    if (!model) {
        return "refused";
    }
    const auto cost = [&x](const RV& reflection) {
        RV a{1.0};
        for (double k : reflection) {
            RV next = a;
            next.push_back(0.0);
            for (std::size_t i = 1; i < next.size(); ++i) {
                next[i] += k * a.at(a.size() - i);
            }
            a = std::move(next);
        }
        const std::size_t m = reflection.size();
        double total = 0.0;
        for (std::size_t n = m; n < x.size(); ++n) {
            double forward = 0.0;
            double backward = 0.0;
            for (std::size_t k = 0; k <= m; ++k) {
                forward += a[k] * x.at(n - k);
                backward += a[k] * x.at(n - m + k);
            }
            total += forward * forward + backward * backward;
        }
        return total;
    };
    for (std::size_t m = 1; m <= order; ++m) {
        RV k(model->reflection.begin(), model->reflection.begin() + static_cast<std::ptrdiff_t>(m));
        const double best = cost(k);
        for (double delta : {1e-4, -1e-4}) {
            RV moved = k;
            moved.back() += delta;
            if (cost(moved) < best * (1.0 - 1e-12)) {
                return std::format("reflection {} is not the minimizer", m);
            }
        }
    }
    return fuzz::pass();
}
auto stft_inverts(const RV& x, std::size_t length, std::size_t hop, std::uint64_t seed) -> Verdict {
    if (hop > length) {
        return fuzz::skip();
    }
    RV window = noise(length, seed);
    for (double& w : window) {
        w = std::abs(w) + 0.1;
    }
    const auto s = stft(x, window, hop);
    if (!s) {
        return "refused";
    }
    const auto y = inverse_stft(*s, window);
    if (!y) {
        return "inverse refused";
    }
    if (auto v = near(*y, x, 1e-9 * (magnitude(x) + 1.0))) {
        return v;
    }
    const auto sums = overlap_add_sums(window, hop);
    if (!sums) {
        return "sums refused";
    }
    // Far from the ends the windows add to the reported mean within the reported deviation.
    for (std::size_t n = 0; n < hop; ++n) {
        double total = 0.0;
        for (std::size_t m = n; m < window.size(); m += hop) {
            total += window[m];
        }
        if (std::abs(total - sums->mean) > sums->deviation + 1e-12 * static_cast<double>(length)) {
            return "overlap-add sum";
        }
    }
    return fuzz::pass();
}
auto wigner_marginal(const RV& x) -> Verdict {
    const auto w = wigner_ville(x);
    if (!w) {
        return "refused";
    }
    const auto n = x.size();
    const double tolerance = 1e-10 * (energy(x) * static_cast<double>(n) + 1.0);
    for (std::size_t t = 0; t < n; ++t) {
        double sum = 0.0;
        for (double v : (*w)[t]) {
            sum += v;
        }
        // The analytic signal has x as its real part.
        if (sum + tolerance < static_cast<double>(n) * x[t] * x[t]) {
            return std::format("marginal {} below n x^2 at {}", sum, t);
        }
    }
    const auto same = smoothed_wigner_ville(x, RV{1.0}, RV(2 * n - 1, 1.0));
    if (!same) {
        return "smoothed refused";
    }
    for (std::size_t t = 0; t < n; ++t) {
        if (auto v = near((*same)[t], (*w)[t], tolerance)) {
            return v;
        }
    }
    return fuzz::pass();
}
auto reassignment_locates_a_click(std::size_t at, std::size_t half, std::size_t hop) -> Verdict {
    RV x(64, 0.0);
    x[at] = 1.0;
    const auto r = reassigned_spectrogram(x, 2 * half + 1, static_cast<double>(half) / 2.0 + 0.5, hop,
                                          1e-6);
    if (!r) {
        return "refused";
    }
    for (double t : r->times) {
        if (std::abs(t - static_cast<double>(at)) > 1e-8) {
            return std::format("time {} instead of {}", t, at);
        }
    }
    return fuzz::pass();
}
auto cepstrum_inverts(const RV& tail, std::int64_t turn) -> Verdict {
    // A dominant first sample keeps the spectrum away from zero, and a rotation is a delay.
    RV x{magnitude(tail) * 1.5 + 1.0};
    x.insert(x.end(), tail.begin(), tail.end());
    const auto length = static_cast<std::int64_t>(x.size());
    const std::int64_t delay = turn % (length / 5 + 1);
    std::ranges::rotate(x, x.begin() + (delay > 0 ? length - delay : -delay));
    const auto c = complex_cepstrum(x);
    if (!c) {
        return "refused";
    }
    if (c->delay != delay) {
        return std::format("delay {} instead of {}", c->delay, delay);
    }
    const auto back = inverse_complex_cepstrum(*c);
    if (!back) {
        return "no inverse";
    }
    if (auto v = near(*back, x, 1e-9 * (magnitude(x) + 1.0))) {
        return v;
    }
    const auto r = real_cepstrum(x);
    if (!r) {
        return "no real cepstrum";
    }
    // The real cepstrum is the even part of the complex one.
    const std::size_t n = x.size();
    for (std::size_t i = 0; i < n; ++i) {
        // A delay changes the phase only.
        if (std::abs((*r)[i] - 0.5 * (c->values[i] + c->values.at((n - i) % n))) > 1e-9) {
            return "not the even part";
        }
    }
    return fuzz::pass();
}
auto line_spectra_round_trip(const RV& reflection) -> Verdict {
    RV a{1.0};
    for (double k : reflection) {
        RV next = a;
        next.push_back(0.0);
        for (std::size_t i = 1; i < next.size(); ++i) {
            next[i] += k * a.at(a.size() - i);
        }
        a = std::move(next);
    }
    const auto w = line_spectral_frequencies(a);
    if (!w) {
        return std::format("refused: {}", to_string_view(w.error()));
    }
    if (w->size() != reflection.size() || !std::ranges::is_sorted(*w, std::less_equal{})) {
        return "not interlaced";
    }
    const auto back = from_line_spectral_frequencies(*w);
    if (!back) {
        return "no polynomial";
    }
    return near(*back, a, 1e-6);
}
auto mel_inverts(double f) -> Verdict {
    const auto m = hertz_to_mel(f);
    if (!m) {
        return "refused";
    }
    const auto back = mel_to_hertz(*m);
    return back ? fuzz::agree(*back, f, 1e-12, f + 1.0) : Verdict{"no inverse"};
}

auto any_model() -> fuzz::Domain<ArModel> {
    return {.draw = [](fuzz::Source& s) {
        return ArModel{.coefficients = hostile(6).draw(s), .variance = wild().draw(s), .reflection = {}};
    }};
}
auto any_stft() -> fuzz::Domain<Stft> {
    return {.draw = [](fuzz::Source& s) {
        const RV x = signal(1, 12).draw(s);
        const RV window(1 + s.below(8), 1.0);
        auto made = stft(x, window, 1 + s.below(window.size()));
        Stft out = made ? *made : Stft{};
        if (s.chance(0.3)) {
            out.hop = sizes().draw(s);
        }
        if (s.chance(0.2)) {
            out.signal_length = sizes(40).draw(s);
        }
        if (s.chance(0.2) && !out.frames.empty()) {
            out.frames.front().push_back(cd{wild().draw(s), 0.0});
        }
        return out;
    }};
}
auto any_cepstrum() -> fuzz::Domain<Cepstrum> {
    return {.draw = [](fuzz::Source& s) {
        return Cepstrum{.values = hostile(8).draw(s),
                        .delay = static_cast<std::int64_t>(fuzz::Arbitrary<std::int32_t>::make().draw(s))};
    }};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000),
                                    [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto rate = rates();
    const auto real = wild();
    const auto short_signal = hostile(16);
    const auto window = hostile(8);

    return fuzz::Suite("fuzz: nimblecas.spectra", 300)
        .function("periodogram", periodogram, short_signal, short_signal, rate)
        .function("welch", welch, hostile(), window, sizes(), rate)
        .function("bartlett", bartlett, hostile(), sizes(), rate)
        .function("multitaper", multitaper, hostile(), real, sizes(6), rate)
        .function("lomb_scargle", lomb_scargle, short_signal, short_signal, hostile(4))
        .function("cross_spectrum", cross_spectrum, short_signal, short_signal, window, sizes(), rate)
        .function("coherence", coherence, short_signal, short_signal, window, sizes(), rate)
        .function("autocorrelation", autocorrelation, hostile(), sizes())
        .function("levinson_durbin", levinson_durbin, hostile(8))
        .function("yule_walker", yule_walker, hostile(), sizes(8))
        .function("burg", burg, hostile(), sizes(8))
        .function("covariance_method", covariance_method, hostile(), sizes(8))
        .function("modified_covariance", modified_covariance, hostile(), sizes(8))
        .function("ar_spectrum", ar_spectrum, any_model(), hostile(4), rate)
        .function("music", music, hostile(), sizes(12), sizes(3), hostile(4), rate)
        .function("root_music", root_music, hostile(), sizes(10), sizes(3), rate)
        .function("esprit", esprit, hostile(), sizes(10), sizes(3), rate)
        .function("capon", capon, hostile(), sizes(8), hostile(4), rate)
        .function("stft", stft, hostile(), window, sizes(8))
        .function("inverse_stft", inverse_stft, any_stft(), window)
        .function("overlap_add_sums", overlap_add_sums, window, sizes(8))
        .function("wigner_ville", wigner_ville, short_signal)
        .function("smoothed_wigner_ville", smoothed_wigner_ville, short_signal, hostile(5), hostile(5))
        .function("reassigned_spectrogram", reassigned_spectrogram, short_signal, sizes(11), real,
                  sizes(6), fuzz::mixed(fuzz::reals(0.0, 0.9), real, 0.2))
        .function("real_cepstrum", real_cepstrum, hostile())
        .function("complex_cepstrum", complex_cepstrum, hostile())
        .function("inverse_complex_cepstrum", inverse_complex_cepstrum, any_cepstrum())
        .function("hertz_to_mel", hertz_to_mel, fuzz::mixed(fuzz::magnitudes(-3.0, 5.0), real, 0.3))
        .function("mel_to_hertz", mel_to_hertz, fuzz::mixed(fuzz::magnitudes(-3.0, 4.0), real, 0.3))
        .function("mel_filterbank", mel_filterbank, sizes(8), sizes(40),
                  fuzz::mixed(fuzz::reals(100.0, 8000.0), real, 0.2),
                  fuzz::mixed(fuzz::reals(0.0, 50.0), real, 0.2),
                  fuzz::mixed(fuzz::reals(60.0, 4000.0), real, 0.2))
        .function("mel_cepstrum", mel_cepstrum, hostile(40), sizes(6), sizes(6),
                  fuzz::mixed(fuzz::reals(100.0, 8000.0), real, 0.2))
        .function("line_spectral_frequencies", line_spectral_frequencies,
                  fuzz::mapped(hostile(6), [](RV v) {
                      for (std::size_t i = 1; i < v.size(); ++i) {
                          v[i] /= 8.0;
                      }
                      if (!v.empty() && v[0] == 0.0) {
                          return v;
                      }
                      if (!v.empty()) {
                          v[0] = 1.0;
                      }
                      return v;
                  }))
        .function("from_line_spectral_frequencies", from_line_spectral_frequencies,
                  fuzz::mapped(hostile(6), [](RV v) {
                      for (double& w : v) {
                          w = std::abs(w) * 0.7;
                      }
                      std::ranges::sort(v);
                      return v;
                  }))
        .law("periodogram_integrates_to_the_power", periodogram_integrates_to_the_power, signal(), 
             fuzz::reals(0.1, 100.0), seeds)
        .law("welch_averages_segments", welch_averages_segments, signal(), count(1, 16), count(0, 15),
             fuzz::reals(0.25, 4.0))
        .law("estimators_find_a_line", estimators_find_a_line, count(5, 27), fuzz::reals(-3.0, 3.0),
             seeds)
        .law("subspace_methods_are_exact", subspace_methods_are_exact, fuzz::reals(0.07, 0.22),
             fuzz::reals(0.08, 0.2), fuzz::reals(0.3, 2.0), fuzz::reals(-3.0, 3.0))
        .law("models_solve_their_equations", models_solve_their_equations, count(1, 10), count(12, 80),
             seeds)
        .law("stft_inverts", stft_inverts, signal(), count(1, 20), count(1, 20), seeds)
        .law("wigner_marginal", wigner_marginal, signal(1, 24))
        .law("reassignment_locates_a_click", reassignment_locates_a_click, count(0, 63), count(1, 12),
             count(1, 9))
        .law("cepstrum_inverts", cepstrum_inverts, signal(0, 24), fuzz::integers(-6, 6))
        .law("burg_minimizes_both_errors", burg_minimizes_both_errors, count(1, 8), count(12, 60), seeds)
        .law("line_spectra_round_trip", line_spectra_round_trip,
             fuzz::vectors_of(fuzz::reals(-0.85, 0.85), 0, 10))
        .law("mel_inverts", mel_inverts, fuzz::magnitudes(-6.0, 6.0))
        .run();
}
