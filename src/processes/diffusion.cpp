// Brownian motion, its bridge, geometric Brownian motion and the Ornstein-Uhlenbeck process.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.quadrature;
import nimblecas.rng;
import nimblecas.special;
import :tools;

namespace nimblecas {

auto tilted_normal(double a, double z) -> double {
    if (z > 0.0) {
        return std::exp(a) * (1.0 - 0.5 * std::erfc(z / std::numbers::sqrt2));
    }
    if (std::isinf(z)) {
        return 0.0;
    }
    return 0.5 * std::exp(a - 0.5 * z * z) * number(erfcx(-z / std::numbers::sqrt2));
}

namespace {

// log(sinh(z) / z).
auto log_sinhc(double z) -> double {
    const double a = std::abs(z);
    const double s = a * a;
    return a < 0.1 ? s / 6.0 * (1.0 - s / 30.0 * (1.0 - s * (4.0 / 63.0 - s / 210.0)))
                   : a + std::log1p(-std::exp(-2.0 * a)) - std::log(2.0 * a);
}
// log of barrier_share(k, u, length) length / u.
auto log_share_excess(double k, double u, double length) -> double {
    return 0.5 * k * (u - length) + log_sinhc(0.5 * k * u) - log_sinhc(0.5 * k * length);
}

}  // namespace

auto barrier_share(double k, double u, double length) -> double {
    if (u <= 0.0 || u >= length) {
        return u <= 0.0 ? 0.0 : 1.0;
    }
    if (k <= 0.0) {
        return k == 0.0 ? u / length : std::expm1(k * u) / std::expm1(k * length);
    }
    return std::exp(k * (u - length)) * (std::expm1(-k * u) / std::expm1(-k * length));
}
auto barrier_time(double k, double u, double length) -> double {
    if (k == 0.0) {
        return 0.5 * u * (length - u);
    }
    return u * std::expm1(log_share_excess(k, u, length)) / -k;
}

auto steps_of(std::span<const double> times) -> Result<std::vector<double>> {
    std::vector<double> steps;
    double last = 0.0;
    for (const double t : times) {
        if (!(t >= last) || std::isinf(t)) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        steps.push_back(t - last);
        last = t;
    }
    return steps;
}

auto draw_standard(Rng& rng) -> double {
    // The polar method of Marsaglia, without the second variate.
    while (true) {
        const double u = 2.0 * rng.next_unit() - 1.0;
        const double v = 2.0 * rng.next_unit() - 1.0;
        const double s = u * u + v * v;
        if (s > 0.0 && s < 1.0) {
            return u * std::sqrt(-2.0 * std::log(s) / s);
        }
    }
}

namespace {

// A barrier at distance b > 0 with the drift towards it.
struct Barrier {
    double b;
    double drift;
    double deviation;  // of the position at time t
    double t;
    double k;  // 2 drift / volatility^2
};
auto barrier_of(const BrownianMotion& x, double level, double t) -> Result<Barrier> {
    return require(std::isfinite(level) && level != 0.0 && not_negative(t)).transform([&] {
        const double drift = level > 0.0 ? x.drift() : -x.drift();
        return Barrier{.b = std::abs(level), .drift = drift, .deviation = x.volatility() * std::sqrt(t), .t = t,
                       .k = 2.0 * drift / x.volatility() / x.volatility()};
    });
}

// The interval as the distance u of 0 from its lower end and its length.
struct Interval {
    double u;
    double length;
    double k;  // 2 drift / volatility^2
};
auto interval_of(const BrownianMotion& x, double lower, double upper) -> Result<Interval> {
    return require(lower < 0.0 && upper > 0.0 && std::isfinite(upper - lower)).transform([&] {
        return Interval{.u = -lower, .length = upper - lower, .k = 2.0 * x.drift() / x.volatility() / x.volatility()};
    });
}

}  // namespace

auto BrownianMotion::make(double drift, double volatility) -> Result<BrownianMotion> {
    // The square of the volatility and its reciprocal must be numbers.
    return require(std::isfinite(drift) && positive(volatility))
        .and_then([&] { return require(volatility > 1e-100 && volatility < 1e100 && std::abs(drift) < 1e100, MathError::not_implemented); })
        .transform([&] { return BrownianMotion{drift, volatility}; });
}
auto BrownianMotion::position(double t) const -> Result<Distribution> {
    return require(positive(t)).and_then([&] { return normal_distribution(drift_ * t, volatility_ * std::sqrt(t)); });
}
auto BrownianMotion::transition_density(double t, double x, double y) const -> Result<double> {
    return require(std::isfinite(x) && std::isfinite(y)).and_then([&] { return position(t); }).and_then([&](const Distribution& d) {
        return d.density(y - x);
    });
}
auto BrownianMotion::covariance(double s, double t) const -> Result<double> {
    return require(not_negative(s) && not_negative(t)).and_then([&] {
        return finite(volatility_ * volatility_ * std::min(s, t));
    });
}
auto BrownianMotion::passage_cdf(double level, double t) const -> Result<double> {
    return barrier_of(*this, level, t).transform([](const Barrier& w) {
        if (w.deviation == 0.0) {
            return 0.0;
        }
        return std::min(1.0, tilted_normal(0.0, (w.drift * w.t - w.b) / w.deviation) +
                                 tilted_normal(w.k * w.b, (-w.b - w.drift * w.t) / w.deviation));
    });
}
auto BrownianMotion::passage_density(double level, double t) const -> Result<double> {
    return barrier_of(*this, level, t).and_then([](const Barrier& w) -> Result<double> {
        if (w.deviation == 0.0) {
            return 0.0;
        }
        const double z = (w.b - w.drift * w.t) / w.deviation;
        return finite(std::exp(-0.5 * z * z + std::log(w.b / w.deviation) - std::log(w.t)) / std::sqrt(2.0 * kPi));
    });
}
auto BrownianMotion::passage_probability(double level) const -> Result<double> {
    return barrier_of(*this, level, 1.0).transform([](const Barrier& w) { return std::exp(std::min(0.0, w.k * w.b)); });
}
auto BrownianMotion::mean_passage_time(double level) const -> Result<double> {
    return barrier_of(*this, level, 1.0).and_then([](const Barrier& w) {
        return w.drift > 0.0 ? finite(w.b / w.drift) : make_error<double>(MathError::undefined_value);
    });
}
auto BrownianMotion::maximum_cdf(double t, double m) const -> Result<double> {
    return require(std::isfinite(m) && not_negative(t)).and_then([&]() -> Result<double> {
        if (m <= 0.0) {
            return m == 0.0 && t == 0.0 ? 1.0 : 0.0;
        }
        return passage_cdf(m, t).transform([&](double reached) {
            // For a low maximum the two terms of the difference are close, and each is accurate.
            const double s = volatility_ * std::sqrt(t);
            const double k = 2.0 * drift_ / volatility_ / volatility_;
            return reached < 0.5 ? 1.0 - reached
                                 : std::max(0.0, tilted_normal(0.0, (m - drift_ * t) / s) - tilted_normal(k * m, (-m - drift_ * t) / s));
        });
    });
}
auto BrownianMotion::minimum_cdf(double t, double m) const -> Result<double> {
    return require(std::isfinite(m) && not_negative(t)).and_then([&]() -> Result<double> {
        return m >= 0.0 ? Result<double>{1.0} : passage_cdf(m, t);
    });
}
auto BrownianMotion::maximum_and_position(double t, double m, double x) const -> Result<double> {
    return require(not_negative(m) && std::isfinite(x) && x <= m && positive(t)).transform([&] {
        const double k = 2.0 * drift_ / volatility_ / volatility_;
        return tilted_normal(k * m, (x - 2.0 * m - drift_ * t) / (volatility_ * std::sqrt(t)));
    });
}
auto BrownianMotion::exit_up_probability(double lower, double upper) const -> Result<double> {
    return interval_of(*this, lower, upper).transform([](const Interval& i) { return barrier_share(-i.k, i.u, i.length); });
}
auto BrownianMotion::mean_exit_time(double lower, double upper) const -> Result<double> {
    return interval_of(*this, lower, upper).and_then([&](const Interval& i) {
        return finite(2.0 * barrier_time(-i.k, i.u, i.length) / volatility_ / volatility_);
    });
}
auto BrownianMotion::exit_survival(double lower, double upper, double t) const -> Result<double> {
    return require(not_negative(t)).and_then([&] { return interval_of(*this, lower, upper); }).transform([&](const Interval& i) {
        const double s = volatility_ * std::sqrt(t);
        const double shift = drift_ * t;
        if (s == 0.0) {
            return 1.0;
        }
        const double a = 0.5 * i.k;
        double sum = 0.0;
        if (s < 0.6 * i.length) {
            // Images of the start in the two barriers.
            const auto between = [&](double exponent, double centre) {
                // The smaller tail, so that the difference keeps its digits.
                const double low = (-centre - shift) / s;
                const double high = (i.length - centre - shift) / s;
                return low > 0.0 ? tilted_normal(exponent, -low) - tilted_normal(exponent, -high)
                                 : tilted_normal(exponent, high) - tilted_normal(exponent, low);
            };
            for (int n = -6; n <= 6; ++n) {
                const double c = 2.0 * n * i.length;
                sum += between(a * c, i.u + c) - between(a * (c - 2.0 * i.u), c - i.u);
            }
        } else {
            // Eigenfunctions of the generator that vanish at the barriers.
            const double lost = 0.5 * a * a * s * s;
            const double from_low = std::exp(-a * i.u - lost);
            const double from_high = std::exp(a * (i.length - i.u) - lost);
            for (int n = 1; n < 40; ++n) {
                const double w = n * kPi / i.length;
                const double sign = n % 2 == 0 ? 1.0 : -1.0;
                sum += 2.0 / i.length * w * std::sin(w * i.u) / (a * a + w * w) * std::exp(-0.5 * w * w * s * s) *
                       (from_low - sign * from_high);
            }
        }
        return std::clamp(sum, 0.0, 1.0);
    });
}
auto BrownianMotion::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return walk_path(times, 0.0, [&](double at, double step) {
        return finite(at + drift_ * step + volatility_ * std::sqrt(step) * draw_standard(rng));
    });
}

auto BrownianBridge::make(double start, double end, double duration, double volatility) -> Result<BrownianBridge> {
    return require(std::isfinite(start) && std::isfinite(end) && std::isfinite(end - start) && positive(duration) && positive(volatility))
        .transform([&] { return BrownianBridge{start, end, duration, volatility}; });
}
auto BrownianBridge::position(double t) const -> Result<Distribution> {
    return require(t > 0.0 && t < duration_).and_then([&] {
        const double share = t / duration_;
        return normal_distribution(std::lerp(start_, end_, share), volatility_ * std::sqrt(share * (duration_ - t)));
    });
}
auto BrownianBridge::covariance(double s, double t) const -> Result<double> {
    return require(not_negative(s) && not_negative(t) && s <= duration_ && t <= duration_).and_then([&] {
        return finite(volatility_ * volatility_ * (std::min(s, t) / duration_) * (duration_ - std::max(s, t)));
    });
}
auto BrownianBridge::maximum_survival(double m) const -> Result<double> {
    return require(std::isfinite(m)).transform([&] {
        const double scale = volatility_ * std::sqrt(duration_);
        return m <= std::max(start_, end_) ? 1.0 : std::exp(-2.0 * ((m - start_) / scale) * ((m - end_) / scale));
    });
}
auto BrownianBridge::minimum_cdf(double m) const -> Result<double> {
    return BrownianBridge{-start_, -end_, duration_, volatility_}.maximum_survival(-m);
}
auto BrownianBridge::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    double left = duration_;
    return walk_path(times, start_, [&](double at, double step) -> Result<double> {
        // The rest of the way is a bridge too.
        const double rest = left - step;
        if (!(rest >= 0.0)) {
            return make_error<double>(MathError::domain_error);
        }
        const double share = step / left;
        const double next = rest == 0.0 ? end_ : std::lerp(at, end_, share) + volatility_ * std::sqrt(share * rest) * draw_standard(rng);
        left = rest;
        return finite(next);
    });
}

auto GeometricBrownian::make(double start, double drift, double volatility) -> Result<GeometricBrownian> {
    return require(positive(start)).and_then([&] { return BrownianMotion::make(drift, volatility); }).transform([&](const auto&) {
        return GeometricBrownian{start, drift, volatility};
    });
}
auto GeometricBrownian::logarithm() const -> Result<BrownianMotion> {
    return BrownianMotion::make(drift_ - 0.5 * volatility_ * volatility_, volatility_);
}
auto GeometricBrownian::position(double t) const -> Result<Distribution> {
    return require(positive(t)).and_then([&] {
        return lognormal_distribution(std::log(start_) + (drift_ - 0.5 * volatility_ * volatility_) * t, volatility_ * std::sqrt(t));
    });
}
auto GeometricBrownian::mean(double t) const -> Result<double> {
    return require(not_negative(t)).and_then([&] { return finite(start_ * std::exp(drift_ * t)); });
}
auto GeometricBrownian::covariance(double s, double t) const -> Result<double> {
    return require(not_negative(s) && not_negative(t)).and_then([&] {
        return finite(start_ * std::exp(drift_ * s) * (start_ * std::exp(drift_ * t)) *
                      std::expm1(volatility_ * volatility_ * std::min(s, t)));
    });
}
auto GeometricBrownian::passage_cdf(double level, double t) const -> Result<double> {
    return require(positive(level)).and_then([&] { return logarithm(); }).and_then([&](const BrownianMotion& x) {
        return x.passage_cdf(std::log(level / start_), t);
    });
}
auto GeometricBrownian::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return logarithm().and_then([&](const BrownianMotion& x) { return x.path(times, rng); }).and_then([&](std::vector<double> path) {
        std::ranges::transform(path, path.begin(), [&](double v) { return start_ * std::exp(v); });
        return std::ranges::all_of(path, [](double v) { return std::isfinite(v); })
                   ? Result<std::vector<double>>{std::move(path)}
                   : make_error<std::vector<double>>(MathError::overflow);
    });
}

auto OrnsteinUhlenbeck::make(double reversion, double mean, double volatility) -> Result<OrnsteinUhlenbeck> {
    return require(positive(reversion) && std::isfinite(mean) && positive(volatility))
        .and_then([&] {
            return require(reversion > 1e-100 && reversion < 1e100 && volatility > 1e-100 && volatility < 1e100,
                           MathError::not_implemented);
        })
        .transform([&] { return OrnsteinUhlenbeck{reversion, mean, volatility}; });
}
auto OrnsteinUhlenbeck::position(double start, double t) const -> Result<Distribution> {
    return require(std::isfinite(start) && positive(t)).and_then([&] {
        // sqrt(volatility^2 (1 - exp(-2 reversion t)) / (2 reversion))
        return normal_distribution(mean_ + (start - mean_) * std::exp(-reversion_ * t),
                                   volatility_ * std::sqrt(t * decay_mean(2.0 * reversion_ * t)));
    });
}
auto OrnsteinUhlenbeck::stationary() const -> Result<Distribution> {
    return normal_distribution(mean_, volatility_ / std::sqrt(2.0 * reversion_));
}
auto OrnsteinUhlenbeck::covariance(double s, double t) const -> Result<double> {
    return require(not_negative(s) && not_negative(t)).and_then([&] {
        const double first = std::min(s, t);
        return finite(volatility_ * volatility_ * std::exp(-reversion_ * std::abs(t - s)) * first * decay_mean(2.0 * reversion_ * first));
    });
}
auto OrnsteinUhlenbeck::stationary_covariance(double lag) const -> Result<double> {
    return require(std::isfinite(lag)).and_then([&] {
        return finite(0.5 * volatility_ * volatility_ / reversion_ * std::exp(-reversion_ * std::abs(lag)));
    });
}
auto OrnsteinUhlenbeck::mean_passage_time(double start, double level) const -> Result<double> {
    return require(std::isfinite(start) && std::isfinite(level)).and_then([&]() -> Result<double> {
        // Upwards, in units of the stationary deviation: the integral of sqrt(2 pi) Phi(z) exp(z^2 / 2).
        const double scale = std::sqrt(2.0 * reversion_) / volatility_;
        const double sign = level < start ? -1.0 : 1.0;
        const double from = sign * (start - mean_) * scale;
        const double to = sign * (level - mean_) * scale;
        if (from == to) {
            return 0.0;
        }
        if (to > 38.0) {
            return make_error<double>(MathError::overflow);
        }
        QuadratureOptions options{.absolute = 1e-300, .relative = 1e-12};
        for (double b = -1.0; b > from; b *= 4.0) {
            if (b < to) {
                options.breakpoints.push_back(b);
            }
        }
        return integrate_adaptive([](double z) { return number(erfcx(-z / std::numbers::sqrt2)); }, from, to, options)
            .and_then([&](const QuadratureResult& r) { return finite(r.value * std::sqrt(0.5 * kPi) / reversion_); });
    });
}
auto OrnsteinUhlenbeck::path(double start, std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return require(std::isfinite(start)).and_then([&] {
        return walk_path(times, start, [&](double at, double step) {
            return finite(mean_ + (at - mean_) * std::exp(-reversion_ * step) +
                          volatility_ * std::sqrt(step * decay_mean(2.0 * reversion_ * step)) * draw_standard(rng));
        });
    });
}

}  // namespace nimblecas
