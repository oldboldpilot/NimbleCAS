// Conjugate updates and their integrals.
// @author Olumuyiwa Oluwasanmi
module nimblecas.bayes;

import std;
import nimblecas.core;
import nimblecas.special;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

// Larger parameters lose all digits in the differences of log gamma functions.
constexpr double kLargest = 1e8;

[[nodiscard]] auto positive(double v) -> bool { return v > 0.0 && v <= kLargest; }
[[nodiscard]] auto moderate(double v) -> bool { return std::abs(v) <= 1e100; }

[[nodiscard]] auto valid(const BetaDistribution& d) -> bool {
    return positive(d.a) && positive(d.b);
}
[[nodiscard]] auto valid(const GammaDistribution& d) -> bool {
    return positive(d.shape) && d.rate > 0.0 && std::isfinite(d.rate);
}
[[nodiscard]] auto valid(const NormalDistribution& d) -> bool {
    return moderate(d.mean) && d.variance > 0.0 && d.variance <= 1e200;
}
[[nodiscard]] auto valid(const NormalInverseGamma& d) -> bool {
    return moderate(d.mean) && positive(d.kappa) && positive(d.shape) && d.scale > 0.0 &&
           d.scale <= 1e200;
}
[[nodiscard]] auto valid_counts(std::span<const std::int64_t> counts) -> bool {
    return std::ranges::all_of(counts,
                               [](std::int64_t c) { return c >= 0 && c <= 100'000'000; });
}
[[nodiscard]] auto valid_data(std::span<const double> data) -> bool {
    return data.size() <= 10'000'000 && std::ranges::all_of(data, moderate);
}

[[nodiscard]] auto log_beta(double a, double b) -> double {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

[[nodiscard]] auto checked(double v) -> Result<double> {
    if (!std::isfinite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

// The x in [lo, hi] where an increasing cdf reaches p; empty when the cdf fails.
[[nodiscard]] auto invert(const std::function<std::optional<double>(double)>& cdf, double p,
                          double lo, double hi) -> std::optional<double> {
    for (int i = 0; i < 2000; ++i) {
        // Geometric steps while the bracket spans many magnitudes.
        double mid = lo >= 0.0 && hi > 4.0 * lo
                         ? std::sqrt(std::max(lo, 1e-300)) * std::sqrt(hi)
                         : lo + 0.5 * (hi - lo);
        if (!(mid > lo && mid < hi)) {
            mid = lo + 0.5 * (hi - lo);
        }
        if (!(mid > lo && mid < hi)) {
            return mid;
        }
        const auto value = cdf(mid);
        if (!value) {
            return std::nullopt;
        }
        (*value < p ? lo : hi) = mid;
    }
    return lo + 0.5 * (hi - lo);
}

[[nodiscard]] auto optional_of(const Result<double>& v) -> std::optional<double> {
    return v ? std::optional<double>{*v} : std::nullopt;
}

[[nodiscard]] auto level_ok(double level) -> bool { return level > 0.0 && level < 1.0; }

struct Summary {
    double mean{};
    double squares{};  // about the mean
};
[[nodiscard]] auto summarize(std::span<const double> data) -> Summary {
    Summary s;
    double n = 0.0;
    for (const double v : data) {
        n += 1.0;
        const double delta = v - s.mean;
        s.mean += delta / n;
        s.squares += delta * (v - s.mean);
    }
    return s;
}

}  // namespace

auto beta_binomial_posterior(const BetaDistribution& prior, std::int64_t successes,
                             std::int64_t trials) -> Result<BetaDistribution> {
    if (!valid(prior) || successes < 0 || trials < successes || trials > 100'000'000) {
        return make_error<BetaDistribution>(MathError::domain_error);
    }
    const BetaDistribution out{prior.a + static_cast<double>(successes),
                               prior.b + static_cast<double>(trials - successes)};
    if (!valid(out)) {
        return make_error<BetaDistribution>(MathError::overflow);
    }
    return out;
}

auto gamma_poisson_posterior(const GammaDistribution& prior, std::span<const std::int64_t> counts)
    -> Result<GammaDistribution> {
    if (!valid(prior) || !valid_counts(counts)) {
        return make_error<GammaDistribution>(MathError::domain_error);
    }
    GammaDistribution out = prior;
    for (const std::int64_t c : counts) {
        out.shape += static_cast<double>(c);
    }
    out.rate += static_cast<double>(counts.size());
    if (!valid(out)) {
        return make_error<GammaDistribution>(MathError::overflow);
    }
    return out;
}

auto gamma_exponential_posterior(const GammaDistribution& prior, std::span<const double> data)
    -> Result<GammaDistribution> {
    if (!valid(prior) || !valid_data(data) ||
        std::ranges::any_of(data, [](double v) { return v < 0.0; })) {
        return make_error<GammaDistribution>(MathError::domain_error);
    }
    const GammaDistribution out{prior.shape + static_cast<double>(data.size()),
                                std::accumulate(data.begin(), data.end(), prior.rate)};
    if (!valid(out)) {
        return make_error<GammaDistribution>(MathError::overflow);
    }
    return out;
}

auto normal_mean_posterior(const NormalDistribution& prior, double variance,
                           std::span<const double> data) -> Result<NormalDistribution> {
    if (!valid(prior) || !(variance > 0.0 && variance <= 1e200) || !valid_data(data)) {
        return make_error<NormalDistribution>(MathError::domain_error);
    }
    if (data.empty()) {
        return prior;
    }
    const double n = static_cast<double>(data.size());
    const double sample = summarize(data).mean;
    // Weight of the data: n v0 / (n v0 + variance).
    const double weight = 1.0 / (1.0 + variance / (n * prior.variance));
    const NormalDistribution out{prior.mean + weight * (sample - prior.mean),
                                 weight * variance / n};
    if (!valid(out)) {
        return make_error<NormalDistribution>(MathError::overflow);
    }
    return out;
}

auto normal_inverse_gamma_posterior(const NormalInverseGamma& prior, std::span<const double> data)
    -> Result<NormalInverseGamma> {
    if (!valid(prior) || !valid_data(data)) {
        return make_error<NormalInverseGamma>(MathError::domain_error);
    }
    if (data.empty()) {
        return prior;
    }
    const double n = static_cast<double>(data.size());
    const Summary s = summarize(data);
    const double kappa = prior.kappa + n;
    const double shift = s.mean - prior.mean;
    const NormalInverseGamma out{
        prior.mean + n / kappa * shift, kappa, prior.shape + 0.5 * n,
        prior.scale + 0.5 * s.squares + 0.5 * prior.kappa * n / kappa * shift * shift};
    if (!valid(out)) {
        return make_error<NormalInverseGamma>(MathError::overflow);
    }
    return out;
}

auto dirichlet_multinomial_posterior(std::span<const double> prior,
                                     std::span<const std::int64_t> counts) -> Result<Values> {
    if (prior.size() < 2 || prior.size() != counts.size() || !valid_counts(counts) ||
        !std::ranges::all_of(prior, positive)) {
        return make_error<Values>(MathError::domain_error);
    }
    Values out;
    for (const auto& [a, c] : std::views::zip(prior, counts)) {
        out.push_back(a + static_cast<double>(c));
    }
    return out;
}

auto beta_binomial_log_marginal(const BetaDistribution& prior, std::int64_t successes,
                                std::int64_t trials) -> Result<double> {
    return beta_binomial_posterior(prior, successes, trials)
        .and_then([&](const BetaDistribution& post) {
            const double n = static_cast<double>(trials);
            const double k = static_cast<double>(successes);
            return checked(std::lgamma(n + 1.0) - std::lgamma(k + 1.0) -
                           std::lgamma(n - k + 1.0) + log_beta(post.a, post.b) -
                           log_beta(prior.a, prior.b));
        });
}

auto gamma_poisson_log_marginal(const GammaDistribution& prior,
                                std::span<const std::int64_t> counts) -> Result<double> {
    return gamma_poisson_posterior(prior, counts).and_then([&](const GammaDistribution& post) {
        double factorials = 0.0;
        for (const std::int64_t c : counts) {
            factorials += std::lgamma(static_cast<double>(c) + 1.0);
        }
        return checked(std::lgamma(post.shape) - std::lgamma(prior.shape) +
                       prior.shape * std::log(prior.rate) - post.shape * std::log(post.rate) -
                       factorials);
    });
}

auto gamma_exponential_log_marginal(const GammaDistribution& prior, std::span<const double> data)
    -> Result<double> {
    return gamma_exponential_posterior(prior, data).and_then([&](const GammaDistribution& post) {
        return checked(std::lgamma(post.shape) - std::lgamma(prior.shape) +
                       prior.shape * std::log(prior.rate) - post.shape * std::log(post.rate));
    });
}

auto normal_mean_log_marginal(const NormalDistribution& prior, double variance,
                              std::span<const double> data) -> Result<double> {
    if (!valid(prior) || !(variance > 0.0 && variance <= 1e200) || !valid_data(data)) {
        return make_error<double>(MathError::domain_error);
    }
    if (data.empty()) {
        return 0.0;
    }
    // The data are N(m0, variance I + v0 J).
    const double n = static_cast<double>(data.size());
    const Summary s = summarize(data);
    const double total = variance + n * prior.variance;
    const double shift = s.mean - prior.mean;
    return checked(-0.5 * (n * std::log(2.0 * std::numbers::pi) + (n - 1.0) * std::log(variance) +
                           std::log(total) + s.squares / variance + n * shift * shift / total));
}

auto normal_inverse_gamma_log_marginal(const NormalInverseGamma& prior,
                                       std::span<const double> data) -> Result<double> {
    return normal_inverse_gamma_posterior(prior, data)
        .and_then([&](const NormalInverseGamma& post) {
            const double n = static_cast<double>(data.size());
            return checked(std::lgamma(post.shape) - std::lgamma(prior.shape) +
                           prior.shape * std::log(prior.scale) -
                           post.shape * std::log(post.scale) +
                           0.5 * (std::log(prior.kappa) - std::log(post.kappa)) -
                           0.5 * n * std::log(2.0 * std::numbers::pi));
        });
}

auto dirichlet_multinomial_log_marginal(std::span<const double> prior,
                                        std::span<const std::int64_t> counts) -> Result<double> {
    return dirichlet_multinomial_posterior(prior, counts).and_then([&](const Values& post) {
        double n = 0.0;
        double total = 0.0;
        double out = 0.0;
        for (const auto& [a, c, b] : std::views::zip(prior, counts, post)) {
            const double count = static_cast<double>(c);
            n += count;
            total += a;
            out += std::lgamma(b) - std::lgamma(a) - std::lgamma(count + 1.0);
        }
        return checked(out + std::lgamma(n + 1.0) + std::lgamma(total) - std::lgamma(total + n));
    });
}

auto beta_binomial_predictive(const BetaDistribution& posterior, std::int64_t trials)
    -> Result<Values> {
    if (!valid(posterior) || trials < 0 || trials > 100'000) {
        return make_error<Values>(MathError::domain_error);
    }
    Values out;
    for (std::int64_t k = 0; k <= trials; ++k) {
        const auto log_p = beta_binomial_log_marginal(posterior, k, trials);
        if (!log_p) {
            return make_error<Values>(log_p.error());
        }
        out.push_back(std::exp(*log_p));
    }
    return out;
}

auto gamma_poisson_predictive(const GammaDistribution& posterior, std::int64_t count)
    -> Result<double> {
    const std::array<std::int64_t, 1> one{count};
    return gamma_poisson_log_marginal(posterior, one).transform(
        [](double log_p) { return std::exp(log_p); });
}

auto gamma_exponential_predictive(const GammaDistribution& posterior, double x)
    -> Result<double> {
    if (!valid(posterior) || !(x >= 0.0 && moderate(x))) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(posterior.shape / (posterior.rate + x) *
                   std::exp(-posterior.shape * std::log1p(x / posterior.rate)));
}

auto normal_mean_predictive(const NormalDistribution& posterior, double variance)
    -> Result<NormalDistribution> {
    if (!valid(posterior) || !(variance > 0.0 && variance <= 1e200)) {
        return make_error<NormalDistribution>(MathError::domain_error);
    }
    return NormalDistribution{posterior.mean, posterior.variance + variance};
}

auto normal_inverse_gamma_predictive(const NormalInverseGamma& posterior)
    -> Result<StudentDistribution> {
    if (!valid(posterior)) {
        return make_error<StudentDistribution>(MathError::domain_error);
    }
    const double scale = std::sqrt(posterior.scale / posterior.shape *
                                   (posterior.kappa + 1.0) / posterior.kappa);
    if (!std::isfinite(scale) || !(scale > 0.0)) {
        return make_error<StudentDistribution>(MathError::overflow);
    }
    return StudentDistribution{2.0 * posterior.shape, posterior.mean, scale};
}

auto normal_inverse_gamma_mean(const NormalInverseGamma& posterior)
    -> Result<StudentDistribution> {
    if (!valid(posterior)) {
        return make_error<StudentDistribution>(MathError::domain_error);
    }
    const double scale = std::sqrt(posterior.scale / posterior.shape / posterior.kappa);
    if (!std::isfinite(scale) || !(scale > 0.0)) {
        return make_error<StudentDistribution>(MathError::overflow);
    }
    return StudentDistribution{2.0 * posterior.shape, posterior.mean, scale};
}

auto beta_credible_interval(const BetaDistribution& d, double level)
    -> Result<CredibleInterval> {
    if (!valid(d) || !level_ok(level)) {
        return make_error<CredibleInterval>(MathError::domain_error);
    }
    const auto cdf = [&](double x) -> std::optional<double> {
        return optional_of(betainc(d.a, d.b, x));
    };
    const double tail = 0.5 * (1.0 - level);
    const auto lo = invert(cdf, tail, 0.0, 1.0);
    const auto hi = invert(cdf, 1.0 - tail, 0.0, 1.0);
    if (!lo || !hi) {
        return make_error<CredibleInterval>(MathError::not_converged);
    }
    return CredibleInterval{*lo, *hi};
}

auto gamma_credible_interval(const GammaDistribution& d, double level)
    -> Result<CredibleInterval> {
    if (!valid(d) || !level_ok(level)) {
        return make_error<CredibleInterval>(MathError::domain_error);
    }
    const auto cdf = [&](double x) -> std::optional<double> {
        return optional_of(gammainc_p(d.shape, x));
    };
    const double tail = 0.5 * (1.0 - level);
    const double top = 2.0 * d.shape + 100.0 * std::sqrt(d.shape) + 1000.0;
    const auto lo = invert(cdf, tail, 0.0, top);
    const auto hi = invert(cdf, 1.0 - tail, 0.0, top);
    if (!lo || !hi) {
        return make_error<CredibleInterval>(MathError::not_converged);
    }
    const CredibleInterval out{*lo / d.rate, *hi / d.rate};
    if (!std::isfinite(out.upper)) {
        return make_error<CredibleInterval>(MathError::overflow);
    }
    return out;
}

auto normal_credible_interval(const NormalDistribution& d, double level)
    -> Result<CredibleInterval> {
    if (!valid(d) || !level_ok(level)) {
        return make_error<CredibleInterval>(MathError::domain_error);
    }
    const auto cdf = [](double z) -> std::optional<double> {
        return 0.5 * std::erfc(-z / std::numbers::sqrt2);
    };
    // The lower tail keeps its digits; the other end is its mirror image.
    const auto z = invert(cdf, 0.5 * (1.0 - level), -40.0, 0.0);
    const double half = -z.value_or(0.0) * std::sqrt(d.variance);
    return CredibleInterval{d.mean - half, d.mean + half};
}

auto student_credible_interval(const StudentDistribution& d, double level)
    -> Result<CredibleInterval> {
    if (!(d.df > 0.0 && d.df <= kLargest) || !moderate(d.location) ||
        !(d.scale > 0.0 && d.scale <= 1e100) || !level_ok(level)) {
        return make_error<CredibleInterval>(MathError::domain_error);
    }
    // P(|T| > t) = I_{df / (df + t^2)}(df / 2, 1/2), decreasing in t.
    const auto inside = [&](double t) -> std::optional<double> {
        const double square = t * t;
        if (square < d.df) {
            return optional_of(betainc(0.5, 0.5 * d.df, square / (d.df + square)));
        }
        return optional_of(betainc(0.5 * d.df, 0.5, d.df / (d.df + square))
                               .transform([](double v) { return 1.0 - v; }));
    };
    const auto t = invert(inside, level, 0.0, 1e150);
    if (!t) {
        return make_error<CredibleInterval>(MathError::not_converged);
    }
    if (!(*t < 1e149)) {
        return make_error<CredibleInterval>(MathError::overflow);
    }
    const CredibleInterval out{d.location - *t * d.scale, d.location + *t * d.scale};
    if (!std::isfinite(out.lower) || !std::isfinite(out.upper)) {
        return make_error<CredibleInterval>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas
