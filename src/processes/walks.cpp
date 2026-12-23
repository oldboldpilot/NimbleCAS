// The simple random walk, and sums stopped at random.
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

constexpr std::int64_t kMaxSteps = 1'000'000'000;

auto steps_right(std::int64_t n) -> Result<void> {
    return require(n >= 0).and_then([&] { return require(n <= kMaxSteps, MathError::not_implemented); });
}

}  // namespace

auto SimpleWalk::make(double p) -> Result<SimpleWalk> {
    return require(p > 0.0 && p < 1.0).transform([&] { return SimpleWalk{p}; });
}
auto SimpleWalk::position_mass(std::int64_t n, std::int64_t k) const -> Result<double> {
    return steps_right(n).and_then([&]() -> Result<double> {
        if (k < -n || k > n || (n - k) % 2 != 0) {
            return 0.0;
        }
        return binomial_distribution(n, p_).and_then([&](const Distribution& d) { return d.density(static_cast<double>((n + k) / 2)); });
    });
}
auto SimpleWalk::first_return_mass(std::int64_t n) const -> Result<double> {
    return require(n >= 1).and_then([&] { return position_mass(n, 0); }).transform([&](double at_zero) {
        return at_zero / static_cast<double>(std::max<std::int64_t>(n - 1, 1));
    });
}
auto SimpleWalk::return_probability() const -> double { return 2.0 * std::min(p_, 1.0 - p_); }
auto SimpleWalk::hitting_mass(std::int64_t k, std::int64_t n) const -> Result<double> {
    // The hitting time theorem.
    return steps_right(n).and_then([&]() -> Result<double> {
        if (k == 0 || n == 0) {
            return k == 0 && n == 0 ? 1.0 : 0.0;
        }
        return position_mass(n, k).transform([&](double at) { return at * (std::abs(static_cast<double>(k)) / static_cast<double>(n)); });
    });
}
auto SimpleWalk::hitting_cdf(std::int64_t k, std::int64_t n) const -> Result<double> {
    return steps_right(n).and_then([&]() -> Result<double> {
        if (k == 0 || k > n || k < -n) {
            return k == 0 ? 1.0 : 0.0;
        }
        const double up = k > 0 ? p_ : 1.0 - p_;
        const std::int64_t level = k > 0 ? k : -k;
        // Reflection: P(S_n >= level) + (up / down)^level P(S_n > level for the walk with up and down exchanged).
        const auto log_beyond = [&](double p, std::int64_t position) -> Result<double> {
            // P(S_n > position) = P(more than (n + position) / 2 steps up).
            return binomial_distribution(n, p).and_then([&](const Distribution& d) {
                return d.log_survival(std::floor(0.5 * static_cast<double>(n + position))).or_else([](MathError e) {
                    return e == MathError::domain_error ? Result<double>{-kInf} : make_error<double>(e);
                });
            });
        };
        return log_beyond(up, level - 1).and_then([&](double direct) {
            return log_beyond(1.0 - up, level).transform([&](double reflected) {
                const double tilt = static_cast<double>(level) * (std::log(up) - std::log1p(-up));
                return std::min(1.0, std::exp(direct) + (reflected == -kInf ? 0.0 : std::exp(tilt + reflected)));
            });
        });
    });
}
auto SimpleWalk::hitting_probability(std::int64_t k) const -> Result<double> {
    const double log_ratio = std::log(p_) - std::log1p(-p_);
    return std::exp(std::min(0.0, static_cast<double>(k) * log_ratio));
}
auto SimpleWalk::maximum_survival(std::int64_t n, std::int64_t k) const -> Result<double> {
    return k <= 0 ? steps_right(n).transform([] { return 1.0; }) : hitting_cdf(k, n);
}
auto SimpleWalk::ruin_probability(std::int64_t start, std::int64_t top) const -> Result<double> {
    return require(start >= 0 && start <= top && top >= 1)
        .and_then([&] { return require(top <= kMaxSteps, MathError::not_implemented); })
        .transform([&] {
            // Seen from the top: the share of a barrier for the reversed walk.
            const double log_ratio = std::log(p_) - std::log1p(-p_);
            return barrier_share(log_ratio, static_cast<double>(top - start), static_cast<double>(top));
        });
}
auto SimpleWalk::mean_duration(std::int64_t start, std::int64_t top) const -> Result<double> {
    return require(start >= 0 && start <= top && top >= 1)
        .and_then([&] { return require(top <= kMaxSteps, MathError::not_implemented); })
        .and_then([&] {
            const double drift = p_ - (1.0 - p_);
            const double log_ratio = std::log1p(-p_) - std::log(p_);
            const auto at = static_cast<double>(start);
            const auto length = static_cast<double>(top);
            // (top P(top first) - start) / drift, and log_ratio tends to -2 drift.
            return finite(barrier_time(log_ratio, at, length) * (drift == 0.0 ? 2.0 : -log_ratio / drift));
        });
}
auto SimpleWalk::path(std::size_t n, Rng& rng) const -> std::vector<std::int64_t> {
    std::vector<std::int64_t> positions{0};
    for (std::size_t i = 0; i < n; ++i) {
        positions.push_back(positions.back() + (rng.next_unit() < p_ ? 1 : -1));
    }
    return positions;
}

auto random_sum_moments(const Distribution& x, const Distribution& count) -> Result<SumMoments> {
    return require(count.is_discrete() && count.support().lower.value_or(-kInf) >= 0.0).and_then([&] { return x.mean(); }).and_then([&](double m) {
        return x.variance().and_then([&](double v) {
            return count.mean().and_then([&](double n) {
                return count.variance().and_then([&](double w) {
                    return finite(n * m).and_then([&](double mean) {
                        return finite(n * v + w * m * m).transform([&](double variance) { return SumMoments{mean, variance}; });
                    });
                });
            });
        });
    });
}
auto wald_mean(const Distribution& x, double mean_count) -> Result<double> {
    return require(not_negative(mean_count)).and_then([&] { return x.mean(); }).and_then([&](double m) { return finite(m * mean_count); });
}
auto adjustment_coefficient(const Distribution& step) -> Result<double> {
    // The cumulant generating function is convex, 0 at 0, and falls first. Beyond its domain it is infinite.
    const auto grown = [&](double r) {
        return cumulant_generating(step, r).or_else([](MathError e) {
            return e == MathError::undefined_value || e == MathError::overflow ? Result<double>{kInf} : make_error<double>(e);
        });
    };
    return step.mean().and_then([](double mean) { return require(mean < 0.0); }).and_then([&] {
        // Without a chance to go up there is no root.
        return step.survival(0.0);
    }).and_then([](double up) { return require(up > 0.0, MathError::undefined_value); }).and_then([&] { return step.standard_deviation(); })
        .and_then([&](double deviation) -> Result<double> {
            double below = 0.0;
            double above = 1.0 / deviation;
            for (int i = 0; i < 2000; ++i) {
                const auto value = grown(above);
                if (!value) {
                    return value;
                }
                if (*value > 0.0) {
                    break;
                }
                below = above;
                above *= 2.0;
                if (std::isinf(above)) {
                    return make_error<double>(MathError::overflow);
                }
            }
            // For a root far below 1 / deviation, first find where the function is negative.
            double lower = below;
            for (double r = 0.5 * above; below == 0.0; r *= 0.5) {
                const auto value = grown(r);
                if (!value) {
                    return value;
                }
                if (*value < 0.0) {
                    lower = r;
                    break;
                }
                above = r;
                if (r < 1e-300) {
                    return make_error<double>(MathError::not_converged);
                }
            }
            bool finite_above = false;
            while (above - lower > 4e-16 * above) {
                const double middle = std::midpoint(lower, above);
                if (middle == lower || middle == above) {
                    break;
                }
                const auto value = grown(middle);
                if (!value) {
                    return value;
                }
                if (*value > 0.0) {
                    above = middle;
                    finite_above = std::isfinite(*value);
                } else {
                    lower = middle;
                }
            }
            // The function may jump from a negative value to infinity at the end of its domain.
            return finite_above ? Result<double>{std::midpoint(lower, above)}
                                : grown(above).and_then([&](double v) {
                                      return std::isfinite(v) ? Result<double>{above} : make_error<double>(MathError::undefined_value);
                                  });
        });
}

}  // namespace nimblecas
