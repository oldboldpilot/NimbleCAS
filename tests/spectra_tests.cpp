// Tests for nimblecas.spectra. Reference values: scipy 1.16.3 (scipy.signal.periodogram, welch,
// csd, coherence with detrend=False, lombscargle); the rest are hand derivations and signals
// whose spectrum is known.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.spectra;
import nimblecas.testing;

using namespace nimblecas::spectra;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;

constexpr double kPi = std::numbers::pi;

const RV kX{1, 4, 2, 8, 5, 7, 1, 3, 9, 6, 2, 5, 8, 4, 1, 7};
const RV kY{2, 3, 1, 7, 6, 5, 2, 2, 8, 7, 1, 4, 9, 3, 2, 6};

[[nodiscard]] auto close(std::span<const double> got, std::span<const double> want,
                         double tolerance = 1e-10) -> bool {
    return std::ranges::equal(got, want, [tolerance](double a, double b) {
        return std::abs(a - b) <= tolerance;
    });
}
[[nodiscard]] auto close(const Result<RV>& got, const RV& want, double tolerance = 1e-10) -> bool {
    return got && close(std::span<const double>{*got}, want, tolerance);
}
template <class T>
[[nodiscard]] auto fails(const Result<T>& r, MathError e) -> bool {
    return !r && r.error() == e;
}

[[nodiscard]] auto raised_cosine(std::size_t n, double a, double b, double period) -> RV {
    RV w;
    for (std::size_t i = 0; i < n; ++i) {
        w.push_back(a - b * std::cos(2.0 * kPi * static_cast<double>(i) / period));
    }
    return w;
}
// Two sinusoids at 0.11 and 0.23 cycles per sample.
[[nodiscard]] auto tones(std::size_t n) -> RV {
    RV x;
    for (std::size_t i = 0; i < n; ++i) {
        const auto t = static_cast<double>(i);
        x.push_back(std::sin(2.0 * kPi * 0.11 * t + 0.4) + 0.7 * std::cos(2.0 * kPi * 0.23 * t));
    }
    return x;
}

auto averaged(TestContext& t) -> void {
    const RV hamming = raised_cosine(16, 0.54, 0.46, 15.0);
    const auto per = periodogram(kX, hamming, 2.0);
    t.expect(per && close(per->power,
                          RV{134.55097209086532, 59.42881336859837, 1.1871760116811594,
                             9.838565847949452, 25.587837210871076, 15.314115036650161,
                             4.1825410468377715, 2.900970272962593, 1.1938871322896933}),
             "periodogram");
    t.expect(per && per->frequencies[1] == 0.125 && per->frequencies.back() == 1.0, "bins");
    const RV hann = raised_cosine(8, 0.5, 0.5, 7.0);
    const auto w = welch(kX, hann, 4, 2.0);
    t.expect(w && close(w->power, RV{60.70852534080461, 60.7148448236675, 15.153084258609804,
                                     6.3313937160749445, 2.8745743136801134}),
             "welch");
    const auto c = cross_spectrum(kX, kY, hann, 4, 2.0);
    const CV want{{56.216459153727214, 0}, {57.31025997204382, -3.021601502184599},
                  {15.888957637573288, -2.384519380001784}, {6.006573366464001, -2.318051740000321},
                  {1.7908171100909593, 0}};
    t.expect(c && std::ranges::equal(c->power, want, [](cd a, cd b) { return std::abs(a - b) < 1e-10; }),
             "cross spectrum");
    const auto coh = coherence(kX, kY, hann, 4, 2.0);
    t.expect(coh && close(coh->power, RV{0.9995257864951681, 0.9996507281731294, 0.9688179584200209,
                                         0.8322247227350559, 0.759681188172078}),
             "coherence");
    t.expect(fails(coherence(kX, kY, RV(16, 1.0), 0, 1.0), MathError::domain_error),
             "one segment");
    const auto b = bartlett(RV{1, 1, 1, 1, 1, 1}, 3, 1.0);
    t.expect(b && close(b->power, RV{3.0, 0.0}), "bartlett of a constant");
    const RV times{0, 0.4, 1.1, 1.5, 2.7, 3.0, 4.2, 5.5, 6.1, 7.9};
    t.expect(close(lomb_scargle(times, std::span{kX}.first(10), RV{0.5, 1.0, 2.5}),
                   {41.62932336402635, 30.342128389977958, 51.55757831499716}),
             "Lomb-Scargle");
    // Found by fuzzing: a rate near the largest double once gave infinite bin frequencies.
    const auto huge = bartlett(RV(16, 1e150), 8, 1e308);
    t.expect(huge && huge->frequencies.back() == 0.5e308 &&
                 std::abs(huge->power[0] / 8e-8 - 1.0) < 1e-12,
             "huge rate");
    const auto m = multitaper(tones(256), 4.0, 6, 1.0);
    t.expect(m.has_value(), "multitaper");
    if (m) {
        // The line at 0.11 stands above the floor between the lines.
        t.expect(m->spectrum.power[28] > 1e4 * m->spectrum.power[90], "multitaper line");
        t.expect(std::ranges::all_of(m->degrees_of_freedom,
                                     [](double v) { return v >= 0.0 && v <= 12.0 + 1e-9; }),
                 "degrees of freedom at most 2K");
    }
}

auto models(TestContext& t) -> void {
    t.expect(close(autocorrelation(RV{1, 2, 3}, 2), {14.0 / 3, 8.0 / 3, 1.0}), "autocorrelation");
    const auto l = levinson_durbin(RV{1.0, 0.5, 0.25});
    t.expect(l && close(l->coefficients, RV{1.0, -0.5, 0.0}) && std::abs(l->variance - 0.75) < 1e-12,
             "Levinson");
    // By hand: k1 = -0.5, then k2 = -(0.1 - 0.5 * 0.5) / 0.75 = 0.2 and the variance 0.75 * 0.96.
    t.expect(levinson_durbin(RV{1.0, 0.5, 0.1})
                 .transform([](const ArModel& m) {
                     return close(m.coefficients, RV{1.0, -0.6, 0.2}) && close(m.reflection, RV{-0.5, 0.2}) && std::abs(m.variance - 0.72) < 1e-12;
                 })
                 .value_or(false),
             "the signs of Levinson's reflection coefficients");
    t.expect(fails(levinson_durbin(RV{1.0, 2.0}), MathError::domain_error), "not positive");
    // k1 = -2 (2*1 + 3*2) / (4 + 1 + 9 + 4) = -8/9.
    const auto b = burg(RV{1, 2, 3}, 1);
    t.expect(b && close(b->coefficients, RV{1.0, -8.0 / 9}), "Burg");
    // x[n] = 1.2 x.at(n-1) - 0.8 x.at(n-2) exactly.
    RV x{1.0, 0.5};
    for (std::size_t n = 2; n < 30; ++n) {
        x.push_back(1.2 * x.at(n - 1) - 0.8 * x.at(n - 2));
    }
    for (const auto& model : {covariance_method(x, 2), modified_covariance(tones(40), 4)}) {
        t.expect(model && model->variance < 1e-20, "exact recursion fitted");
    }
    const auto c = covariance_method(x, 2);
    t.expect(c && close(c->coefficients, RV{1.0, -1.2, 0.8}), "coefficients recovered");
    t.expect(fails(covariance_method(x, 3), MathError::not_converged), "dependent columns");
    const auto s = ar_spectrum({.coefficients = {1.0, -0.5}, .variance = 1.0, .reflection = {}},
                               RV{0.0, 0.25, 0.5}, 1.0);
    t.expect(close(s, {4.0, 2.0 / 1.25, 1.0 / 2.25}), "AR spectrum");
    t.expect(fails(yule_walker(RV(5, 0.0), 2), MathError::domain_error), "no power");
}

auto subspace(TestContext& t) -> void {
    const RV x = tones(64);
    const RV truth{0.11, 0.23};
    t.expect(close(root_music(x, 12, 2, 1.0), truth, 1e-8), "root-MUSIC");
    t.expect(close(esprit(x, 12, 2, 1.0), truth, 1e-8), "ESPRIT");
    t.expect(close(esprit(x, 12, 2, 100.0), {11.0, 23.0}, 1e-6), "in hertz");
    const auto p = music(x, 12, 2, RV{0.11, 0.17, 0.23}, 1.0);
    t.expect(p && (*p)[0] > 1e6 * (*p)[1] && (*p)[2] > 1e6 * (*p)[1], "MUSIC peaks");
    // Order 1: the mean square.
    t.expect(close(capon(RV{3, -3, 3, -3}, 1, RV{0.2}, 2.0), {4.5}), "Capon of order 1");
    t.expect(fails(capon(RV(20, 1.0), 4, RV{0.2}, 1.0), MathError::undefined_value), "singular");
    t.expect(fails(esprit(x, 4, 2, 1.0), MathError::domain_error), "order too small");
    t.expect(fails(esprit(RV(40, 0.0), 12, 2, 1.0), MathError::not_converged), "no signal");
}

auto short_time(TestContext& t) -> void {
    const RV hann = raised_cosine(8, 0.5, 0.5, 8.0);
    const auto sums = overlap_add_sums(hann, 4);
    t.expect(sums && std::abs(sums->mean - 1.0) < 1e-12 && sums->deviation < 1e-12, "Hann at half");
    for (std::size_t hop : {1U, 3U, 4U, 7U}) {
        const auto s = stft(kX, hann, hop);
        t.expect(s && close(inverse_stft(*s, hann), kX), std::format("inversion, hop {}", hop));
    }
    const auto s = stft(RV{5.0}, hann, 2);
    t.expect(s && close(inverse_stft(*s, hann), {5.0}), "one sample");
    const auto gap = stft(kX, hann, 8);
    t.expect(gap && fails(inverse_stft(*gap, hann), MathError::undefined_value),
             "a sample no window weights");

    const RV tone = tones(64);
    const auto w = wigner_ville(tone);
    t.expect(w && w->size() == 64 && (*w)[0].size() == 64, "Wigner-Ville shape");
    // A lone cosine concentrates in bin 2 n f.
    RV cosine;
    for (std::size_t n = 0; n < 64; ++n) {
        cosine.push_back(std::cos(2.0 * kPi * 8.0 / 64.0 * static_cast<double>(n)));
    }
    const auto c = wigner_ville(cosine);
    t.expect(c && std::ranges::max_element((*c)[32]) - (*c)[32].begin() == 16, "tone ridge");
    const auto smooth = smoothed_wigner_ville(cosine, RV{1.0}, RV(63, 1.0));
    t.expect(smooth && std::ranges::max_element((*smooth)[32]) - (*smooth)[32].begin() == 16,
             "smoothed ridge");

    RV click(64, 0.0);
    click[31] = 1.0;
    const auto r = reassigned_spectrogram(click, 21, 3.0, 5, 1e-6);
    t.expect(r && !r->times.empty() &&
                 std::ranges::all_of(r->times, [](double v) { return std::abs(v - 31.0) < 1e-9; }),
             "a click reassigns to its time");
    const auto f = reassigned_spectrogram(cosine, 41, 6.0, 8, 0.5);
    bool exact = f.has_value() && !f->times.empty();
    for (std::size_t i = 0; exact && i < f->times.size(); ++i) {
        if (f->times[i] > 20 && f->times[i] < 44) {
            exact = std::abs(f->frequencies[i] - 0.125) < 1e-6;
        }
    }
    t.expect(exact, "a tone reassigns to its frequency");
}

auto cepstra(TestContext& t) -> void {
    // log(1 + z^-1 / 2) = sum -(-1/2)^n / n z^-n.
    RV x(32, 0.0);
    x[0] = 1.0;
    x[1] = 0.5;
    const auto c = complex_cepstrum(x);
    t.expect(c && c->delay == 0 && std::abs(c->values[0]) < 1e-9 && std::abs(c->values[1] - 0.5) < 1e-9 &&
                 std::abs(c->values[2] + 0.125) < 1e-9 && std::abs(c->values[3] - 1.0 / 24) < 1e-9,
             "complex cepstrum");
    t.expect(c && close(inverse_complex_cepstrum(*c), x), "and back");
    const auto r = real_cepstrum(x);
    t.expect(r && std::abs((*r)[1] - 0.25) < 1e-9 && std::abs((*r)[31] - 0.25) < 1e-9, "real cepstrum");
    t.expect(fails(real_cepstrum(RV{1.0, -1.0}), MathError::undefined_value), "spectral zero");

    const auto m = hertz_to_mel(700.0);
    t.expect(m && std::abs(*m - 2595.0 * std::log10(2.0)) < 1e-10, "mel of 700 Hz");
    const auto f = mel_to_hertz(*m);
    t.expect(f && std::abs(*f - 700.0) < 1e-9, "and back");
    const auto bank = mel_filterbank(4, 64, 8000.0, 0.0, 4000.0);
    t.expect(bank && bank->size() == 4 && (*bank)[0].size() == 33, "filterbank shape");
    RV impulse(64, 0.0);
    impulse[0] = 1.0;
    const auto mc = mel_cepstrum(impulse, 4, 3, 8000.0);
    t.expect(mc && mc->size() == 3, "mel cepstrum");

    // p = 1: cos w = -a1.
    t.expect(close(line_spectral_frequencies(RV{1.0, -0.5}), {kPi / 3}), "one line");
    const RV a{1.0, -0.9, 0.64, -0.2};
    const auto lsf = line_spectral_frequencies(a);
    t.expect(lsf && lsf->size() == 3 && close(from_line_spectral_frequencies(*lsf), a), "round trip");
    t.expect(fails(line_spectral_frequencies(RV{1.0, -2.0}), MathError::domain_error),
             "not minimum phase");
    t.expect(fails(from_line_spectral_frequencies(RV{2.0, 1.0}), MathError::domain_error), "order");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spectra")
        .test("averaged_periodograms", averaged)
        .test("autoregressive", models)
        .test("subspace", subspace)
        .test("time_frequency", short_time)
        .test("cepstrum_and_lines", cepstra)
        .run();
}
