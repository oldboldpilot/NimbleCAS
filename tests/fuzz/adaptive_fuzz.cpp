// Fuzz tests for nimblecas.adaptive (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.kalman;
import nimblecas.adaptive;

using namespace nimblecas;
using namespace nimblecas::adaptive;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;
using Bits = std::vector<std::uint8_t>;
using fuzz::Verdict;

auto value() -> fuzz::Domain<double> { return fuzz::reals(-2.0, 2.0); }
auto wild() -> fuzz::Domain<double> { return fuzz::mixed(value(), fuzz::any_real(), 0.15); }
auto positive() -> fuzz::Domain<double> { return fuzz::mixed(fuzz::reals(0.01, 1.5), fuzz::any_real(), 0.15); }
auto signal(std::size_t lo = 1, std::size_t hi = 40) -> fuzz::Domain<RV> {
    return fuzz::vectors_of(value(), lo, hi);
}
auto hostile(std::size_t hi = 16) -> fuzz::Domain<RV> {
    return fuzz::mixed(fuzz::vectors_of(value(), 1, hi), fuzz::vectors_of(fuzz::any_real(), 0, 8), 0.3);
}
auto points(std::size_t hi = 16) -> fuzz::Domain<CV> {
    return fuzz::vectors_of(fuzz::complex_of(wild(), wild()), 0, hi);
}
auto count(std::int64_t lo, std::int64_t hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi),
                        [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
auto sizes(std::int64_t hi = 8) -> fuzz::Domain<std::size_t> {
    return fuzz::mixed(count(0, hi), fuzz::Arbitrary<std::size_t>::make(), 0.1);
}
auto noise(std::size_t n, std::uint64_t seed) -> RV {
    fuzz::Source s(seed);
    RV x(n);
    std::ranges::generate(x, [&] { return 2.0 * s.unit() - 1.0; });
    return x;
}
auto through(const RV& x, const RV& h) -> RV {
    RV d(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        for (std::size_t k = 0; k < h.size() && k <= n; ++k) {
            d[n] += h[k] * x.at(n - k);
        }
    }
    return d;
}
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

// The recursion must end at the minimizer of the batch weighted least squares, whose gradient
// is therefore zero.
auto rls_is_batch_least_squares(const RV& d, std::size_t taps, double forgetting, double delta,
                                std::uint64_t seed) -> Verdict {
    const RV x = noise(d.size(), seed);
    const auto r = rls(x, d, taps, forgetting, delta);
    if (!r) {
        return "refused";
    }
    const std::size_t n = x.size();
    RV gradient(taps, 0.0);
    double scale = 1.0;
    for (std::size_t i = 0; i < taps; ++i) {
        gradient[i] = std::pow(forgetting, static_cast<double>(n)) * delta * r->weights[i];
    }
    for (std::size_t t = 0; t < n; ++t) {
        const double weight = std::pow(forgetting, static_cast<double>(n - 1 - t));
        double fitted = 0.0;
        for (std::size_t k = 0; k < taps && k <= t; ++k) {
            fitted += r->weights[k] * x.at(t - k);
        }
        for (std::size_t k = 0; k < taps && k <= t; ++k) {
            gradient[k] += weight * (fitted - d[t]) * x.at(t - k);
        }
        scale += weight * (std::abs(fitted) + std::abs(d[t]));
    }
    return near(gradient, RV(taps, 0.0), 1e-8 * scale);
}
// With a noiseless FIR plant every filter approaches it, and each step obeys its own equation.
auto filters_identify_a_plant(const RV& h, std::uint64_t seed) -> Verdict {
    const RV x = noise(1500, seed);
    const RV d = through(x, h);
    const std::size_t taps = h.size();
    for (const auto& r : {lms(x, d, taps, 0.2 / static_cast<double>(taps)),
                          nlms(x, d, taps, 0.8, 1e-9),
                          affine_projection(x, d, taps, 3, 0.5, 1e-6), rls(x, d, taps, 1.0, 1e-8)}) {
        if (!r) {
            return "refused";
        }
        if (auto v = near(r->weights, h, 1e-5)) {
            return v;
        }
        for (std::size_t n = 0; n < d.size(); ++n) {
            if (std::abs(r->output[n] + r->error[n] - d[n]) > 1e-9) {
                return "output plus error is not the reference";
            }
        }
    }
    const RV padded = [&x, taps] {
        RV p = x;
        p.resize(p.size() + taps, 0.0);
        return p;
    }();
    const auto w = wiener_fir(padded, through(padded, h), taps);
    return w ? near(*w, h, 1e-8) : Verdict{"Wiener refused"};
}
// A step of affine projection at step 1 reproduces the references it projects on.
auto affine_projection_projects(const RV& d, std::size_t order, std::uint64_t seed) -> Verdict {
    constexpr std::size_t taps = 6;
    if (order > taps) {
        return fuzz::skip();
    }
    const RV x = noise(d.size(), seed);
    const auto r = affine_projection(x, d, taps, order, 1.0, 1e-11);
    if (!r) {
        return "refused";
    }
    for (std::size_t back = 0; back < order && back < x.size(); ++back) {
        const std::size_t n = x.size() - 1 - back;
        double fitted = 0.0;
        for (std::size_t k = 0; k < taps && k <= n; ++k) {
            fitted += r->weights[k] * x.at(n - k);
        }
        // A regressor of nearly no energy is dominated by the regularization.
        if (n >= order && std::abs(fitted - d[n]) > 1e-3) {
            return std::format("sample {}: {} instead of {}", n, fitted, d[n]);
        }
    }
    return fuzz::pass();
}
// The smoother maximizes the joint density of a scalar random walk: the normal equations of
// that least squares problem vanish.
auto smoother_solves_the_batch_problem(const RV& z, double q, double r) -> Verdict {
    const kalman::KalmanState prior{{0.0}, {1.0}, 1};
    std::vector<RV> measurements;
    for (double v : z) {
        measurements.push_back({v});
    }
    const RV one{1.0};
    const auto s = kalman_smoother(prior, measurements, one, one, RV{q}, RV{r});
    if (!s) {
        return "refused";
    }
    const std::size_t n = z.size();
    for (std::size_t k = 0; k < n; ++k) {
        const double here = (*s)[k].x[0];
        // x0 carries the prior N(0, 1 + q) after its first transition.
        double gradient = (here - z[k]) / r;
        gradient += k == 0 ? here / (1.0 + q) : (here - s->at(k - 1).x[0]) / q;
        if (k + 1 < n) {
            gradient += (here - s->at(k + 1).x[0]) / q;
        }
        if (std::abs(gradient) > 1e-8 / std::min(q, r)) {
            return std::format("gradient {} at {}", gradient, k);
        }
        if (!((*s)[k].P[0] > 0.0 && (*s)[k].P[0] <= std::min(r, 1.0 + static_cast<double>(k + 1) * q) + 1e-12)) {
            return "variance out of bounds";
        }
    }
    return fuzz::pass();
}
auto matched_filter_peaks_at_the_delay(const RV& pattern, std::size_t delay) -> Verdict {
    const double energy =
        std::inner_product(pattern.begin(), pattern.end(), pattern.begin(), 0.0);
    RV x(delay, 0.0);
    x.insert(x.end(), pattern.begin(), pattern.end());
    x.resize(x.size() + 3, 0.0);
    const auto y = matched_filter(x, pattern);
    if (!y) {
        return "refused";
    }
    if (std::abs(y->at(delay + pattern.size() - 1) - energy) > 1e-10 * (energy + 1.0)) {
        return "peak is not the energy";
    }
    for (double v : *y) {
        if (v > energy * (1.0 + 1e-10) + 1e-12) {
            return "a value above the energy";
        }
    }
    return fuzz::pass();
}
auto detectors_trade_off(double a, double b, std::size_t samples, double snr) -> Verdict {
    if (!(a < b)) {
        return fuzz::skip();
    }
    const auto first = energy_detector(a, samples, snr);
    const auto second = energy_detector(b, samples, snr);
    const auto still = energy_detector(a, samples, 0.0);
    const auto known = neyman_pearson(a, snr + 0.1, 1.0);
    const auto looser = neyman_pearson(b, snr + 0.1, 1.0);
    if (!first || !second || !still || !known || !looser) {
        return "refused";
    }
    if (!(first->threshold >= second->threshold) ||
        !(first->detection_probability <= second->detection_probability * (1 + 1e-9)) ||
        !(known->detection_probability <= looser->detection_probability * (1 + 1e-9))) {
        return "not monotone";
    }
    if (!(known->detection_probability >= a * (1 - 1e-9))) {
        return "detects less often than it false alarms";
    }
    return fuzz::agree(still->detection_probability, a, 1e-6, 0.0);
}
auto analog_round_trips(const RV& m, double amount) -> Verdict {
    const auto fm = fm_modulate(m, 0.45 * amount / 2.0);
    const auto pm = pm_modulate(m, 1.5 * amount);
    if (!fm || !pm) {
        return "refused";
    }
    const auto a = fm_demodulate(*fm, 0.45 * amount / 2.0);
    const auto b = pm_demodulate(*pm, 1.5 * amount);
    if (!a || !b) {
        return "no inverse";
    }
    if (auto v = near(*a, m, 1e-10 / amount)) {
        return v;
    }
    return near(*b, m, 1e-10 / amount);
}
auto am_round_trips(std::size_t cycles, std::size_t carrier, double phase, double depth) -> Verdict {
    constexpr std::size_t n = 96;
    RV m;
    for (std::size_t i = 0; i < n; ++i) {
        m.push_back(std::cos(2.0 * std::numbers::pi * static_cast<double>(cycles * i) / n + phase));
    }
    const auto y = am_modulate(m, static_cast<double>(carrier) / n, depth);
    if (!y) {
        return "refused";
    }
    const auto back = am_demodulate(*y, depth);
    return back ? near(*back, m, 1e-9 / depth) : Verdict{"no inverse"};
}
auto pick(std::size_t which) -> std::pair<Scheme, std::size_t> {
    constexpr std::array<std::pair<Scheme, std::size_t>, 9> all{
        {{Scheme::ask, 2}, {Scheme::ask, 8}, {Scheme::psk, 2}, {Scheme::psk, 4}, {Scheme::psk, 8},
         {Scheme::psk, 32}, {Scheme::qam, 4}, {Scheme::qam, 16}, {Scheme::qam, 64}}};
    return all.at(which);
}
auto symbols_round_trip_and_are_gray(std::size_t which, const RV& raw) -> Verdict {
    const auto [scheme, m] = pick(which);
    const auto width = static_cast<std::size_t>(std::countr_zero(m));
    Bits bits;
    for (double v : raw) {
        for (std::size_t b = 0; b < width; ++b) {
            bits.push_back(static_cast<std::uint8_t>(std::fmod(std::abs(v) * (1U << b) * 7.0, 2.0) >= 1.0));
        }
    }
    const auto s = modulate(bits, scheme, m);
    if (!s) {
        return "refused";
    }
    const auto back = demodulate(*s, scheme, m);
    if (!back || *back != bits) {
        return "bits changed";
    }
    const auto table = constellation(scheme, m);
    if (!table) {
        return "no points";
    }
    double nearest = 1e9;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = i + 1; j < m; ++j) {
            nearest = std::min(nearest, std::abs((*table)[i] - (*table)[j]));
        }
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = i + 1; j < m; ++j) {
            if (std::abs((*table)[i] - (*table)[j]) < nearest * 1.000001 && std::popcount(i ^ j) != 1) {
                return std::format("neighbours {} and {} differ in more than one bit", i, j);
            }
        }
    }
    return fuzz::pass();
}
// The error rate of the formula against the decisions of demodulate over a grid of noise values
// (a quadrature of the Gaussian over both axes).
auto error_rate_matches_the_decisions(std::size_t which, double db) -> Verdict {
    const auto [scheme, m] = pick(which);
    if (m > 8) {
        return fuzz::skip();
    }
    const auto table = constellation(scheme, m);
    const auto p = bit_error_rate(scheme, m, db);
    if (!table || !p) {
        return "refused";
    }
    const auto width = static_cast<double>(std::countr_zero(m));
    const double sigma = std::sqrt(0.5 / (width * std::pow(10.0, db / 10.0)));
    constexpr int half = 60;
    CV received;
    RV weight;
    double total = 0.0;
    for (int i = -half; i <= half; ++i) {
        for (int j = -half; j <= half; ++j) {
            const double u = 5.0 * (i + 0.37) / half;
            const double v = 5.0 * (j + 0.37) / half;
            weight.push_back(std::exp(-0.5 * (u * u + v * v)));
            total += weight.back();
        }
    }
    double wrong = 0.0;
    for (std::size_t label = 0; label < m; ++label) {
        received.clear();
        for (int i = -half; i <= half; ++i) {
            for (int j = -half; j <= half; ++j) {
                received.push_back((*table)[label] +
                                   sigma * cd{5.0 * (i + 0.37) / half, 5.0 * (j + 0.37) / half});
            }
        }
        const auto got = demodulate(received, scheme, m);
        if (!got) {
            return "no decisions";
        }
        const auto bits = static_cast<std::size_t>(width);
        for (std::size_t n = 0; n < weight.size(); ++n) {
            std::size_t decided = 0;
            for (std::size_t b = 0; b < bits; ++b) {
                decided = (decided << 1U) | got->at(n * bits + b);
            }
            wrong += weight[n] * std::popcount(decided ^ label);
        }
    }
    const double measured = wrong / total / width / static_cast<double>(m);
    // The nodes resolve a decision boundary to about a sixteenth of the noise deviation.
    return std::abs(*p - measured) <= 0.015
               ? fuzz::pass()
               : Verdict{std::format("formula {} and decisions {}", *p, measured)};
}
auto ofdm_round_trips(const CV& data, std::size_t carriers, std::size_t prefix, const CV& echo)
    -> Verdict {
    if (prefix > carriers || data.size() < carriers || echo.size() > prefix ||
        echo.size() + 1 > carriers) {
        return fuzz::skip();
    }
    const std::span<const cd> used = std::span{data}.first(data.size() - data.size() % carriers);
    // A dominant first path keeps every carrier alive.
    CV channel{cd{1.0, 0.0}};
    for (const cd& e : echo) {
        channel.push_back(e / (4.0 * static_cast<double>(echo.size())));
    }
    const auto tx = ofdm_modulate(used, carriers, prefix);
    if (!tx) {
        return "refused";
    }
    CV rx(tx->size());
    for (std::size_t n = 0; n < tx->size(); ++n) {
        for (std::size_t k = 0; k < channel.size() && k <= n; ++k) {
            rx[n] += channel[k] * tx->at(n - k);
        }
    }
    const auto out = ofdm_demodulate(rx, carriers, prefix, channel);
    if (!out) {
        return "no inverse";
    }
    double size = 1.0;
    for (const cd& v : used) {
        size += std::abs(v);
    }
    return near(*out, CV(used.begin(), used.end()), 1e-10 * size);
}

auto smoothed_numbers(const kalman::KalmanState& initial, const std::vector<RV>& z, const RV& f,
                      const RV& h, const RV& q, const RV& r) -> Result<std::vector<RV>> {
    const auto states = kalman_smoother(initial, z, f, h, q, r);
    if (!states) {
        return make_error<std::vector<RV>>(states.error());
    }
    std::vector<RV> out;
    for (const kalman::KalmanState& s : *states) {
        out.push_back(s.x);
        out.push_back(s.P);
    }
    return out;
}
struct Model {
    kalman::KalmanState state;
    std::vector<RV> z;
    RV f, h, q, r;
};
auto smoothed_model(const Model& m) -> Result<std::vector<RV>> {
    return smoothed_numbers(m.state, m.z, m.f, m.h, m.q, m.r);
}
// Mostly consistent sizes, now and then a wrong or hostile part.
auto any_model() -> fuzz::Domain<Model> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = 1 + s.below(3);
        const std::size_t m = 1 + s.below(2);
        const auto entry = fuzz::mixed(value(), fuzz::any_real(), 0.03);
        const auto draw = [&s, &entry](std::size_t length) {
            RV v(s.chance(0.03) ? s.below(5) : length);
            std::ranges::generate(v, [&] { return entry.draw(s); });
            return v;
        };
        const auto diagonal = [&s, &entry](std::size_t k) {
            RV v(k * k, 0.0);
            for (std::size_t i = 0; i < k; ++i) {
                v.at(i * k + i) = s.chance(0.1) ? entry.draw(s) : 1.0;
            }
            return v;
        };
        Model out{.state = {draw(n), diagonal(n), n}, .z = {}, .f = draw(n * n), .h = draw(m * n),
                  .q = diagonal(n), .r = diagonal(m)};
        for (std::size_t k = s.below(5); k > 0; --k) {
            out.z.push_back(draw(m));
        }
        if (s.chance(0.05)) {
            out.state.dim = sizes().draw(s);
        }
        return out;
    }};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000),
                                    [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto real = wild();
    const auto pos = positive();
    const auto sig = hostile();
    const auto scheme = fuzz::mapped(fuzz::integers(0, 2), [](std::int64_t v) {
        return static_cast<Scheme>(v);
    });
    const auto order = fuzz::mixed(
        fuzz::mapped(fuzz::integers(0, 10), [](std::int64_t v) { return std::size_t{1} << v; }),
        sizes(), 0.2);
    const auto bit_vectors = fuzz::vectors_of(
        fuzz::mapped(fuzz::integers(0, 2), [](std::int64_t v) { return static_cast<std::uint8_t>(v); }),
        0, 24);

    return fuzz::Suite("fuzz: nimblecas.adaptive", 300)
        .function("lms", lms, sig, sig, sizes(), pos)
        .function("nlms", nlms, sig, sig, sizes(), pos, pos)
        .function("affine_projection", affine_projection, sig, sig, sizes(), sizes(4), pos, pos)
        .function("rls", rls, sig, sig, sizes(), pos, pos)
        .function("wiener_fir", wiener_fir, sig, sig, sizes())
        .function("wiener_gain", wiener_gain, hostile(4), hostile(4))
        // KalmanState has no equality, so the states are compared as their numbers.
        .function("kalman_smoother", smoothed_model, any_model())
        .function("matched_filter", matched_filter, sig, sig)
        .function("neyman_pearson", neyman_pearson, pos, pos, pos)
        .function("energy_detector", energy_detector,
                  fuzz::mixed(fuzz::magnitudes(-12.0, -0.1), real, 0.2), sizes(200), pos)
        .function("am_modulate", am_modulate, sig, pos, pos)
        .function("am_demodulate", am_demodulate, sig, pos)
        .function("fm_modulate", fm_modulate, sig, pos)
        .function("fm_demodulate", fm_demodulate, points(), pos)
        .function("pm_modulate", pm_modulate, sig, pos)
        .function("pm_demodulate", pm_demodulate, points(), pos)
        .function("constellation", constellation, scheme, order)
        .function("modulate", modulate, bit_vectors, scheme, order)
        .function("demodulate", demodulate, points(), scheme, order)
        .function("bit_error_rate", bit_error_rate, scheme, order,
                  fuzz::mixed(fuzz::reals(-30.0, 40.0), real, 0.2))
        .function("ofdm_modulate", ofdm_modulate, points(), sizes(), sizes())
        .function("ofdm_demodulate", ofdm_demodulate, points(), sizes(), sizes(), points(4))
        .law("rls_is_batch_least_squares", rls_is_batch_least_squares, signal(), count(1, 5),
             fuzz::reals(0.8, 1.0), fuzz::magnitudes(-2.0, 1.0), seeds)
        .law("filters_identify_a_plant", filters_identify_a_plant,
             fuzz::vectors_of(value(), 1, 4), seeds)
        .law("affine_projection_projects", affine_projection_projects, signal(8, 30), count(1, 3), seeds)
        .law("smoother_solves_the_batch_problem", smoother_solves_the_batch_problem, signal(1, 20),
             fuzz::magnitudes(-2.0, 1.0), fuzz::magnitudes(-2.0, 1.0))
        .law("matched_filter_peaks_at_the_delay", matched_filter_peaks_at_the_delay, signal(1, 12),
             count(0, 12))
        .law("detectors_trade_off", detectors_trade_off, fuzz::magnitudes(-10.0, -0.3),
             fuzz::magnitudes(-10.0, -0.3), count(1, 200), fuzz::reals(0.0, 4.0))
        .law("analog_round_trips", analog_round_trips, fuzz::vectors_of(fuzz::reals(-1.0, 1.0), 1, 32),
             fuzz::reals(0.05, 1.0))
        .law("am_round_trips", am_round_trips, count(1, 8), count(12, 36), fuzz::reals(-3.0, 3.0),
             fuzz::reals(0.1, 1.0))
        .law("symbols_round_trip_and_are_gray", symbols_round_trip_and_are_gray, count(0, 8),
             signal(1, 24))
        .law("error_rate_matches_the_decisions", error_rate_matches_the_decisions, count(0, 8),
             fuzz::reals(-4.0, 6.0))
        .law("ofdm_round_trips", ofdm_round_trips, fuzz::vectors_of(fuzz::complex_of(value(), value()), 8, 32),
             count(1, 8), count(0, 4), fuzz::vectors_of(fuzz::complex_of(fuzz::reals(-0.7, 0.7), fuzz::reals(-0.7, 0.7)), 0, 3))
        .run();
}
