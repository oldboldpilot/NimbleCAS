// Tests for nimblecas.adaptive. Reference values: mpmath 1.x quadrature of the phase density for
// PSK error rates, scipy 1.16.3 (stats.chi2, stats.norm) for the detectors; the rest are hand
// derivations and noiseless systems with known answers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.kalman;
import nimblecas.adaptive;
import nimblecas.testing;

using namespace nimblecas::adaptive;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;

constexpr double kPi = std::numbers::pi;

template <class V>
[[nodiscard]] auto close(const V& got, const V& want, double tolerance = 1e-10) -> bool {
    return std::ranges::equal(got, want, [tolerance](auto a, auto b) {
        return std::abs(a - b) <= tolerance;
    });
}
template <class T>
[[nodiscard]] auto fails(const Result<T>& r, MathError e) -> bool {
    return !r && r.error() == e;
}
[[nodiscard]] auto relative(double got, double want, double tolerance = 1e-9) -> bool {
    return std::abs(got - want) <= tolerance * std::abs(want);
}

// Pseudo-random signs, then zeros so that the correlation estimates have no end effects.
[[nodiscard]] auto probe(std::size_t n, std::size_t zeros) -> RV {
    std::mt19937 engine(7);
    RV x;
    for (std::size_t i = 0; i < n; ++i) {
        x.push_back(static_cast<double>(engine()) / 4294967296.0 * 2.0 - 1.0);
    }
    x.resize(n + zeros, 0.0);
    return x;
}
[[nodiscard]] auto through(const RV& x, const RV& h) -> RV {
    RV d(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        for (std::size_t k = 0; k < h.size() && k <= n; ++k) {
            d[n] += h[k] * x.at(n - k);
        }
    }
    return d;
}

auto filtering(TestContext& t) -> void {
    const RV h{0.8, -0.4, 0.2};
    const RV x = probe(2000, 0);
    const RV d = through(x, h);
    const auto a = lms(x, d, 3, 0.1);
    t.expect(a && close(a->weights, h, 1e-9), "LMS identifies");
    const auto b = nlms(x, d, 3, 0.5, 1e-9);
    t.expect(b && close(b->weights, h, 1e-9), "NLMS identifies");
    const auto c = affine_projection(x, d, 3, 2, 0.5, 1e-9);
    t.expect(c && close(c->weights, h, 1e-6), "affine projection identifies");
    const auto e = rls(x, d, 3, 0.99, 1e-8);
    t.expect(e && close(e->weights, h, 1e-8), "RLS identifies");
    // One step by hand: w = 0, e = 2, w = 0.25 * 2 * 1.
    const auto one = lms(RV{1.0}, RV{2.0}, 1, 0.25);
    t.expect(one && one->weights == RV{0.5} && one->error == RV{2.0}, "one step");
    // Order 1 least squares with prior: w = x d / (x^2 + delta).
    const auto prior = rls(RV{2.0}, RV{6.0}, 1, 1.0, 5.0);
    t.expect(prior && std::abs(prior->weights[0] - 12.0 / 9.0) < 1e-12, "regularized start");
    t.expect(fails(lms(RV(2000, 10.0), RV(2000, 1.0), 4, 1.0), MathError::overflow), "divergence");

    const RV padded = probe(200, 3);
    const auto w = wiener_fir(padded, through(padded, h), 3);
    t.expect(w && close(*w, h), "Wiener");
    t.expect(fails(wiener_fir(RV(8, 0.0), RV(8, 1.0), 2), MathError::not_converged), "no input");
    const auto g = wiener_gain(RV{3.0, 0.0, 1.0}, RV{1.0, 0.0, 0.0});
    t.expect(g && close(*g, RV{0.75, 0.0, 1.0}), "Wiener gain");
}

auto smoothing(TestContext& t) -> void {
    // A constant seen twice with unit noise and a unit prior at 0: both smoothed states are the
    // posterior mean (3 + 5) / 3 with variance 1/3.
    const nimblecas::kalman::KalmanState prior{{0.0}, {1.0}, 1};
    const RV one{1.0};
    const RV none{0.0};
    const auto s = kalman_smoother(prior, {{3.0}, {5.0}}, one, one, none, one);
    t.expect(s && s->size() == 2, "two states");
    if (s) {
        for (const auto& state : *s) {
            t.expect(std::abs(state.x[0] - 8.0 / 3) < 1e-12 && std::abs(state.P[0] - 1.0 / 3) < 1e-12,
                     "posterior");
        }
    }
}

auto detection(TestContext& t) -> void {
    const auto y = matched_filter(RV{0, 0, 1, 2, -1, 0}, RV{1, 2, -1});
    t.expect(y && close(*y, RV{0, 0, -1, 0, 6, 0, -1, 0}), "matched filter");
    const auto n = neyman_pearson(1e-4, 9.0, 2.0);
    t.expect(n && relative(n->threshold, 22.31409891273408) &&
                 relative(n->detection_probability, 0.013242801504969941),
             "Neyman-Pearson");
    const auto a = energy_detector(0.1, 1, 1.0);
    t.expect(a && relative(a->threshold, 2.70554345409542) &&
                 relative(a->detection_probability, 0.2447941436533457),
             "energy, one sample");
    const auto b = energy_detector(1e-3, 10, 0.5);
    t.expect(b && relative(b->threshold, 29.58829844507442) &&
                 relative(b->detection_probability, 0.0319582146657758),
             "energy, ten");
    const auto c = energy_detector(1e-8, 100, 1.0);
    t.expect(c && relative(c->threshold, 200.63190873681665) &&
                 relative(c->detection_probability, 0.4723083832583393),
             "energy, small false alarm");
}

auto analog(TestContext& t) -> void {
    RV m;
    for (std::size_t n = 0; n < 64; ++n) {
        m.push_back(0.5 * std::cos(2.0 * kPi * 2.0 * static_cast<double>(n) / 64.0));
    }
    const auto am = am_modulate(m, 0.25, 0.8);
    const auto back = am ? am_demodulate(*am, 0.8) : Result<RV>{};
    t.expect(back && close(*back, m), "AM");
    const auto fm = fm_modulate(m, 0.3);
    const auto f = fm ? fm_demodulate(*fm, 0.3) : Result<RV>{};
    t.expect(f && close(*f, m), "FM");
    const auto pm = pm_modulate(m, 2.0);
    const auto p = pm ? pm_demodulate(*pm, 2.0) : Result<RV>{};
    t.expect(p && close(*p, m), "PM");
    t.expect(fails(am_modulate(m, 0.25, 3.0), MathError::domain_error), "overmodulation");
}

auto digital(TestContext& t) -> void {
    const double r = std::sqrt(0.5);
    const auto q = constellation(Scheme::qam, 4);
    t.expect(q && close(*q, CV{{-r, -r}, {-r, r}, {r, -r}, {r, r}}), "QPSK points");
    for (auto [scheme, order] : {std::pair{Scheme::ask, 8}, {Scheme::psk, 8}, {Scheme::qam, 16}}) {
        const auto points = constellation(scheme, order);
        double energy = 0.0;
        for (const cd& p : points.value_or(CV{})) {
            energy += std::norm(p);
        }
        t.expect(std::abs(energy - order) < 1e-10, "unit mean energy");
    }
    // PSK references from mpmath; QPSK and BPSK equal Q(sqrt(2 Eb/N0)).
    const auto rate = [](Scheme s, std::size_t m, double db) {
        return bit_error_rate(s, m, db).value_or(-1.0);
    };
    t.expect(relative(rate(Scheme::psk, 2, 6), 0.002388290780932806), "BPSK");
    t.expect(relative(rate(Scheme::qam, 4, 6), 0.002388290780932806), "QPSK");
    t.expect(relative(rate(Scheme::psk, 4, 6), 0.002388290780932806), "QPSK as PSK");
    t.expect(relative(rate(Scheme::psk, 8, 6), 0.020481966282913242), "8-PSK");
    t.expect(relative(rate(Scheme::psk, 8, 12), 6.337878823300319e-05), "8-PSK at 12 dB");
    t.expect(relative(rate(Scheme::psk, 16, 10), 0.020248957901762718), "16-PSK");

    // Measured rate of 16-QAM at 8 dB against the formula, within four standard deviations.
    std::mt19937 engine(11);
    std::normal_distribution<double> gauss(0.0, std::sqrt(0.5 / (4.0 * std::pow(10.0, 0.8))));
    std::vector<std::uint8_t> bits(400000);
    for (auto& b : bits) {
        b = static_cast<std::uint8_t>(engine() & 1U);
    }
    auto symbols = modulate(bits, Scheme::qam, 16);
    t.expect(symbols.has_value(), "modulate");
    if (symbols) {
        for (cd& s : *symbols) {
            const double i = gauss(engine);
            const double j = gauss(engine);
            s += cd{i, j};
        }
        const auto got = demodulate(*symbols, Scheme::qam, 16);
        std::size_t wrong = 0;
        for (std::size_t i = 0; got && i < bits.size(); ++i) {
            wrong += bits[i] != (*got)[i] ? 1 : 0;
        }
        const double p = rate(Scheme::qam, 16, 8);
        const auto total = static_cast<double>(bits.size());
        t.expect(std::abs(static_cast<double>(wrong) / total - p) < 4.0 * std::sqrt(p / total),
                 "16-QAM measured");
    }

    const CV data{{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
    const CV channel{{1.0, 0.0}, {0.4, -0.2}};
    const auto tx = ofdm_modulate(data, 4, 1);
    t.expect(tx && tx->size() == 5 && std::abs(tx->front() - tx->back()) < 1e-12, "cyclic prefix");
    if (tx) {
        CV received(tx->size());
        for (std::size_t n = 0; n < tx->size(); ++n) {
            received[n] = channel[0] * (*tx)[n] + (n > 0 ? channel[1] * tx->at(n - 1) : cd{});
        }
        const auto out = ofdm_demodulate(received, 4, 1, channel);
        t.expect(out && close(*out, data), "one tap equalizer");
    }
    t.expect(fails(ofdm_demodulate(CV(5), 4, 1, CV{1.0, -1.0}), MathError::undefined_value),
             "nulled carrier");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.adaptive")
        .test("adaptive_and_wiener", filtering)
        .test("smoother", smoothing)
        .test("detection", detection)
        .test("analog_modulation", analog)
        .test("digital_modulation", digital)
        .run();
}
