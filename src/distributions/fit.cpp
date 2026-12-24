// Maximum likelihood for one univariate family.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import :law;

namespace nimblecas {

namespace {

using Data = std::span<const double>;

template <class F>
auto average(Data data, F f) -> double {
    Accumulator sum;
    for (const double x : data) {
        sum.add(f(x));
    }
    return sum.total() / static_cast<double>(data.size());
}
auto mean_of(Data data) -> double {
    return average(data, [](double x) { return x; });
}
auto deviation(Data data, double from) -> double {
    return std::sqrt(average(data, [=](double x) { return (x - from) * (x - from); }));
}
auto all_equal(Data data) -> bool { return std::ranges::min(data) == std::ranges::max(data); }
auto refused() -> Result<Distribution> { return make_error<Distribution>(MathError::domain_error); }

// The zero of an increasing function of a positive number, bracketed from a guess.
auto positive_root(const std::function<Result<double>(double)>& f, double guess) -> Result<double> {
    double lo = guess;
    double hi = guess;
    for (int i = 0; i < 1000; ++i) {
        const auto low = f(lo);
        const auto high = f(hi);
        if (!low || !high) {
            return low ? high : low;
        }
        if (*low < 0.0 && *high >= 0.0) {
            return bracketed_root(f, lo, hi);
        }
        lo = *low < 0.0 ? lo : 0.5 * lo;
        hi = *high >= 0.0 ? hi : 2.0 * hi;
    }
    return make_error<double>(MathError::not_converged);
}

// log(a) - digamma(a) = excess, where the left side falls from infinity to 0.
auto gamma_shape(double excess) -> Result<double> {
    return positive_root(
        [=](double a) { return digamma(a).transform([=](double v) { return excess - (std::log(a) - v); }); },
        0.5 / excess);
}

auto fit_gamma(Data data) -> Result<Distribution> {
    const double mean = mean_of(data);
    // log(mean) - mean(log), written with ratios to the mean.
    const double excess = -average(data, [=](double x) { return std::log(x / mean); });
    return gamma_shape(excess).and_then([=](double a) { return gamma_distribution(a, mean / a); });
}

auto fit_beta(Data data) -> Result<Distribution> {
    // The equations digamma(a) - digamma(a + b) = mean(log x), and for b with log(1 - x), by Newton's
    // method in the logarithms of a and b. The likelihood is concave, so damping is enough.
    const double p = average(data, [](double x) { return std::log(x); });
    const double q = average(data, [](double x) { return std::log1p(-x); });
    const double mean = mean_of(data);
    const double variance = std::pow(deviation(data, mean), 2);
    const double size = std::max(mean * (1.0 - mean) / variance - 1.0, 0.1);
    double a = mean * size;
    double b = (1.0 - mean) * size;
    const auto value = [&](double u, double v) { return (u - 1.0) * p + (v - 1.0) * q - log_beta(u, v); };
    return try_find_first(std::views::iota(0, 200), [&](int i) -> Result<std::optional<Distribution>> {
        return digamma(a).and_then([&](double da) {
            return digamma(b).and_then([&](double db) {
                return digamma(a + b).and_then([&](double ds) {
                    return polygamma(1, a).and_then([&](double ta) {
                        return polygamma(1, b).and_then([&](double tb) {
                            return polygamma(1, a + b).transform([&](double ts) {
                                const double ga = p - da + ds;
                                const double gb = q - db + ds;
                                const double det = ta * tb - ts * (ta + tb);
                                return std::pair{(ga * (tb - ts) + gb * ts) / det, (gb * (ta - ts) + ga * ts) / det};
                            });
                        });
                    });
                });
            });
        }).and_then([&](const auto& step) -> Result<std::optional<Distribution>> {
            const auto [da, db] = step;
            double t = 1.0;
            while (t > 1e-12 && !(a + t * da > 0.0 && b + t * db > 0.0 &&
                                  value(a + t * da, b + t * db) >= value(a, b) - 1e-12 * std::abs(value(a, b)))) {
                t *= 0.5;
            }
            a += t * da;
            b += t * db;
            if (std::abs(da) <= 1e-13 * a && std::abs(db) <= 1e-13 * b) {
                return beta_distribution(a, b);
            }
            if (i > 20 && std::abs(da) <= 1e-9 * a && std::abs(db) <= 1e-9 * b) {
                return beta_distribution(a, b);  // rounding of digamma keeps the last digits moving
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<Distribution> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<Distribution>(MathError::not_converged);
    });
}

auto fit_weibull(Data data) -> Result<Distribution> {
    // 1 / k = sum(x^k log x) / sum(x^k) - mean(log x), with x divided by the largest value.
    const double top = std::ranges::max(data);
    const double mean_log = average(data, [=](double x) { return std::log(x / top); });
    const double spread = std::sqrt(average(data, [=](double x) { return std::pow(std::log(x / top) - mean_log, 2); }));
    const auto power_mean = [&](double k) { return average(data, [=](double x) { return std::pow(x / top, k); }); };
    return positive_root(
               [&](double k) -> Result<double> {
                   const double weighted =
                       average(data, [=](double x) { return std::pow(x / top, k) * std::log(x / top); });
                   return weighted / power_mean(k) - mean_log - 1.0 / k;
               },
               1.2 / spread)
        .and_then([&](double k) { return weibull_distribution(k, top * std::pow(power_mean(k), 1.0 / k)); });
}

auto fit_gumbel(Data data) -> Result<Distribution> {
    // b = mean - sum(x e^(-x/b)) / sum(e^(-x/b)), with x measured from the least value.
    const double low = std::ranges::min(data);
    const double mean = mean_of(data);
    const auto weight_mean = [&](double b) { return average(data, [=](double x) { return std::exp((low - x) / b); }); };
    return positive_root(
               [&](double b) -> Result<double> {
                   const double weighted =
                       average(data, [=](double x) { return (x - low) * std::exp((low - x) / b); });
                   return b - (mean - low) + weighted / weight_mean(b);
               },
               0.78 * deviation(data, mean))
        .and_then([&](double b) { return gumbel_distribution(low - b * std::log(weight_mean(b)), b); });
}

auto lower_median(Data data) -> double {
    std::vector<double> sorted(data.begin(), data.end());
    std::ranges::sort(sorted);
    return sorted.at((sorted.size() - 1) / 2);
}

}  // namespace

auto fit_distribution(FitFamily family, std::span<const double> data) -> Result<Distribution> {
    if (data.empty() || !std::ranges::all_of(data, [](double x) { return std::isfinite(x); })) {
        return refused();
    }
    const double low = std::ranges::min(data);
    const double high = std::ranges::max(data);
    const double mean = mean_of(data);
    if (!std::isfinite(mean)) {
        return make_error<Distribution>(MathError::overflow);
    }
    const bool integers = std::ranges::all_of(data, [](double x) { return x == std::floor(x); });
    switch (family) {
        case FitFamily::normal:
            return all_equal(data) ? refused() : normal_distribution(mean, deviation(data, mean));
        case FitFamily::lognormal: {
            if (low <= 0.0 || all_equal(data)) {
                return refused();
            }
            const double m = average(data, [](double x) { return std::log(x); });
            return lognormal_distribution(
                m, std::sqrt(average(data, [=](double x) { return std::pow(std::log(x) - m, 2); })));
        }
        case FitFamily::uniform: return uniform_distribution(low, high);
        case FitFamily::exponential: return low < 0.0 ? refused() : exponential_distribution(1.0 / mean);
        case FitFamily::laplace: {
            const double m = lower_median(data);
            return laplace_distribution(m, average(data, [=](double x) { return std::abs(x - m); }));
        }
        case FitFamily::gamma: return low <= 0.0 || all_equal(data) ? refused() : fit_gamma(data);
        case FitFamily::beta: return low <= 0.0 || high >= 1.0 || all_equal(data) ? refused() : fit_beta(data);
        case FitFamily::weibull: return low <= 0.0 || all_equal(data) ? refused() : fit_weibull(data);
        case FitFamily::pareto:
            return low <= 0.0 || all_equal(data)
                       ? refused()
                       : pareto_distribution(low, 1.0 / average(data, [=](double x) { return std::log(x / low); }));
        case FitFamily::rayleigh:
            return low < 0.0 ? refused() : rayleigh_distribution(deviation(data, 0.0) / std::numbers::sqrt2);
        case FitFamily::inverse_gaussian:
            // mean(1 / x) - 1 / mean, as a sum of squares.
            return low <= 0.0 || all_equal(data)
                       ? refused()
                       : inverse_gaussian_distribution(mean, 1.0 / average(data, [=](double x) {
                             return (x - mean) / mean * ((x - mean) / mean) / x;
                         }));
        case FitFamily::gumbel: return all_equal(data) ? refused() : fit_gumbel(data);
        case FitFamily::bernoulli:
            return integers && low >= 0.0 && high <= 1.0 ? bernoulli_distribution(mean) : refused();
        case FitFamily::poisson: return integers && low >= 0.0 ? poisson_distribution(mean) : refused();
        case FitFamily::geometric: return integers && low >= 1.0 ? geometric_distribution(1.0 / mean) : refused();
    }
    return refused();
}

}  // namespace nimblecas
