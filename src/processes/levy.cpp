// Levy processes by their characteristic exponents.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.random_variables;
import nimblecas.rng;
import :tools;

namespace nimblecas {

namespace {

using Complex = std::complex<double>;
constexpr Complex kI{0.0, 1.0};
constexpr Complex kUnknown{kNan, kNan};

auto drawn(const Result<Distribution>& law, Rng& rng) -> Result<double> {
    return law.and_then([&](const Distribution& d) { return d.sample(rng); });
}

}  // namespace

auto LevyProcess::brownian(double drift, double volatility) -> Result<LevyProcess> {
    return BrownianMotion::make(drift, volatility).transform([&](const BrownianMotion&) {
        return LevyProcess{{Part{
            .exponent = [=](double u) { return Complex{-0.5 * volatility * volatility * u * u, drift * u}; },
            .mean = drift,
            .variance = volatility * volatility,
            .increment = [=](double t, Rng& rng) { return finite(drift * t + volatility * std::sqrt(t) * draw_standard(rng)); }}}};
    });
}
auto LevyProcess::compound_poisson(double rate, const Distribution& jump) -> Result<LevyProcess> {
    return CompoundPoisson::make(rate, jump).transform([&](const CompoundPoisson& sum) {
        return LevyProcess{{Part{
            .exponent = [=](double u) { return rate * (characteristic_value(jump, u).value_or(kUnknown) - 1.0); },
            .mean = sum.mean(1.0),
            .variance = sum.variance(1.0),
            .increment = [=](double t, Rng& rng) {
                const std::array times{t};
                return sum.path(times, rng).transform([](const std::vector<double>& path) { return path.back(); });
            }}}};
    });
}
auto LevyProcess::gamma(double shape, double scale) -> Result<LevyProcess> {
    return gamma_distribution(shape, scale).transform([&](const Distribution&) {
        return LevyProcess{{Part{
            .exponent = [=](double u) { return -shape * std::log(1.0 - kI * (u * scale)); },
            .mean = finite(shape * scale),
            .variance = finite(shape * scale * scale),
            .increment = [=](double t, Rng& rng) { return drawn(gamma_distribution(shape * t, scale), rng); }}}};
    });
}
auto LevyProcess::inverse_gaussian(double mean, double shape) -> Result<LevyProcess> {
    return inverse_gaussian_distribution(mean, shape).transform([&](const Distribution&) {
        return LevyProcess{{Part{
            .exponent = [=](double u) {
                const Complex w = 2.0 * kI * (mean * mean * u / shape);
                return shape / mean * w / (1.0 + std::sqrt(1.0 - w));
            },
            .mean = mean,
            .variance = finite(mean * mean / shape * mean),
            .increment = [=](double t, Rng& rng) { return drawn(inverse_gaussian_distribution(mean * t, shape * t * t), rng); }}}};
    });
}
auto LevyProcess::cauchy(double location, double scale) -> Result<LevyProcess> {
    return cauchy_distribution(location, scale).transform([&](const Distribution&) {
        const Result<double> none = make_error<double>(MathError::undefined_value);
        return LevyProcess{{Part{
            .exponent = [=](double u) { return Complex{-scale * std::abs(u), location * u}; },
            .mean = none,
            .variance = none,
            .increment = [=](double t, Rng& rng) { return drawn(cauchy_distribution(location * t, scale * t), rng); }}}};
    });
}
auto LevyProcess::variance_gamma(double drift, double volatility, double rate) -> Result<LevyProcess> {
    return require(positive(rate)).and_then([&] { return BrownianMotion::make(drift, volatility); }).transform([&](const BrownianMotion&) {
        return LevyProcess{{Part{
            .exponent = [=](double u) {
                return -std::log(1.0 + rate * Complex{0.5 * volatility * volatility * u * u, -drift * u}) / rate;
            },
            .mean = drift,
            .variance = finite(volatility * volatility + drift * drift * rate),
            .increment = [=](double t, Rng& rng) {
                return drawn(gamma_distribution(t / rate, rate), rng).and_then([&](double clock) {
                    return finite(drift * clock + volatility * std::sqrt(clock) * draw_standard(rng));
                });
            }}}};
    });
}
auto LevyProcess::normal_inverse_gaussian(double a, double b, double scale) -> Result<LevyProcess> {
    return require(positive(a) && std::abs(b) < a && positive(scale)).transform([&] {
        const double root = std::sqrt((a - b) * (a + b));
        return LevyProcess{{Part{
            .exponent = [=](double u) {
                const Complex w{u * u, -2.0 * b * u};
                return -scale * w / (root + std::sqrt(root * root + w));
            },
            .mean = finite(scale * b / root),
            .variance = finite(scale * a / root * a / root / root),
            .increment = [=](double t, Rng& rng) {
                return drawn(inverse_gaussian_distribution(scale * t / root, scale * scale * t * t), rng).and_then([&](double clock) {
                    return finite(b * clock + std::sqrt(clock) * draw_standard(rng));
                });
            }}}};
    });
}
auto LevyProcess::plus(const LevyProcess& other) const -> LevyProcess {
    std::vector<Part> all = parts_;
    all.append_range(other.parts_);
    return LevyProcess{std::move(all)};
}

auto LevyProcess::exponent(double u) const -> Result<std::complex<double>> {
    return require(std::isfinite(u)).and_then([&]() -> Result<Complex> {
        const Complex sum = std::ranges::fold_left(parts_, Complex{}, [u](Complex s, const Part& part) { return s + part.exponent(u); });
        return std::isfinite(std::abs(sum)) ? Result<Complex>{sum} : make_error<Complex>(MathError::overflow);
    });
}
auto LevyProcess::characteristic(double t, double u) const -> Result<std::complex<double>> {
    return require(not_negative(t)).and_then([&] { return exponent(u); }).transform([t](Complex psi) { return std::exp(t * psi); });
}
auto LevyProcess::mean(double t) const -> Result<double> {
    return std::ranges::fold_left(parts_, require(not_negative(t)).transform([] { return 0.0; }),
                                  [t](const Result<double>& sum, const Part& part) {
                                      return sum.and_then([&](double s) {
                                          return part.mean.and_then([&](double m) { return finite(s + t * m); });
                                      });
                                  });
}
auto LevyProcess::variance(double t) const -> Result<double> {
    return std::ranges::fold_left(parts_, require(not_negative(t)).transform([] { return 0.0; }),
                                  [t](const Result<double>& sum, const Part& part) {
                                      return sum.and_then([&](double s) {
                                          return part.variance.and_then([&](double v) { return finite(s + t * v); });
                                      });
                                  });
}
auto LevyProcess::density(double t, double x) const -> Result<double> {
    return require(positive(t)).and_then([&] {
        return density_from_characteristic([&](double u) { return characteristic(t, u).value_or(kUnknown); }, x);
    }).transform([](double v) { return std::max(v, 0.0); });
}
auto LevyProcess::cdf(double t, double x) const -> Result<double> {
    return require(positive(t)).and_then([&] {
        return cdf_from_characteristic([&](double u) { return characteristic(t, u).value_or(kUnknown); }, x);
    });
}
auto LevyProcess::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return walk_path(times, 0.0, [&](double at, double step) {
        return std::ranges::fold_left(parts_, Result<double>{at}, [&](const Result<double>& sum, const Part& part) {
            return sum.and_then([&](double s) {
                return part.increment(step, rng).and_then([&](double v) { return finite(s + v); });
            });
        });
    });
}

}  // namespace nimblecas
