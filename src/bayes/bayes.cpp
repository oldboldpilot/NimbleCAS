// Conjugate updates and their integrals.
// @author Olumuyiwa Oluwasanmi
module nimblecas.bayes;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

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

// log(n / m) for n = m + d
[[nodiscard]] auto log_quotient(double m, double d) -> double { return std::log1p(d / m); }

// What Stirling's formula gives for log[gamma(a + c) / (gamma(a) c!)] besides the entropy
// a log((a + c) / a) + c log((a + c) / c).
[[nodiscard]] auto choice(double a, double c) -> double {
    if (c == 0.0) {
        return 0.0;
    }
    return log_gamma_correction(a + c) - log_gamma_correction(a) - log_gamma_correction(c) -
           0.5 * std::log(2.0 * std::numbers::pi) + 0.5 * (std::log(a) - std::log(c) - std::log(a + c));
}

// The deviance of y > 0 from sum part / whole, with d the difference.
[[nodiscard]] auto deviance_from(double y, double sum, double part, double whole, double d)
    -> double {
    const double mean = sum * (part / whole);
    if (y > 0.0 && mean < 1e-290) {
        return y * (std::log(y) - std::log(sum) - std::log(part) + std::log(whole)) - d;
    }
    return deviance_term(y, mean, d);
}

// log[prod gamma(a + c) / (gamma(a) c!)] - log[gamma(A + n) / (gamma(A) n!)] with A and n the sums.
// The entropies combine to the deviance of the table with the rows a and c from independence.
[[nodiscard]] auto log_polya(std::span<const double> prior, std::span<const std::int64_t> counts)
    -> double {
    const double total = std::accumulate(prior.begin(), prior.end(), 0.0);
    double n = 0.0;
    for (const std::int64_t c : counts) {
        n += static_cast<double>(c);
    }
    double out = -choice(total, n);
    if (n == 0.0) {
        return out;
    }
    const double prior_share = total / (total + n);
    const double count_share = n / (total + n);
    for (const auto& [a, k] : std::views::zip(prior, counts)) {
        const double c = static_cast<double>(k);
        const double d = a * count_share - c * prior_share;
        out += choice(a, c) - deviance_from(a, a + c, total, total + n, d) -
               deviance_from(c, a + c, n, total + n, -d);
    }
    return out;
}

// log[gamma(a + n) / gamma(a) r^a / (r + s)^(a + n)]
[[nodiscard]] auto log_gamma_evidence(const GammaDistribution& prior, double n, double s) -> double {
    const double a = prior.shape;
    const double r = prior.rate;
    if (n == 0.0 && s == 0.0) {
        return 0.0;
    }
    const double prior_share = r / (r + s);
    const double data_share = s / (r + s);
    const double d = a * data_share - n * prior_share;
    return -deviance_from(a, a + n, r, r + s, d) - (a + n) * data_share +
           n * (std::log(a + n) - std::log(r + s)) -
           0.5 * log_quotient(a, n) + log_gamma_correction(a + n) - log_gamma_correction(a);
}

// (w m + n s) / (w + n) for two means with weights
[[nodiscard]] auto pooled_mean(double m, double w, double s, double n) -> double {
    return w > n ? m + n / (w + n) * (s - m) : s + w / (w + n) * (m - s);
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
    // The mean with the smaller variance is the starting point: the other one may be so far away
    // that the difference loses it.
    const double noise = variance / n;
    if (noise > prior.variance) {
        const double ratio = prior.variance / noise;
        return NormalDistribution{prior.mean + ratio / (1.0 + ratio) * (sample - prior.mean),
                                  prior.variance / (1.0 + ratio)};
    }
    const double ratio = noise / prior.variance;
    return NormalDistribution{sample + ratio / (1.0 + ratio) * (prior.mean - sample),
                              noise / (1.0 + ratio)};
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
        pooled_mean(prior.mean, prior.kappa, s.mean, n), kappa, prior.shape + 0.5 * n,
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
        .and_then([&](const BetaDistribution&) {
            return checked(log_polya(std::array{prior.a, prior.b},
                                     std::array{successes, trials - successes}));
        });
}

auto gamma_poisson_log_marginal(const GammaDistribution& prior,
                                std::span<const std::int64_t> counts) -> Result<double> {
    return gamma_poisson_posterior(prior, counts).and_then([&](const GammaDistribution&) {
        const double m = static_cast<double>(counts.size());
        double total = 0.0;
        for (const std::int64_t c : counts) {
            total += static_cast<double>(c);
        }
        if (total == 0.0) {
            return checked(-prior.shape * log_quotient(prior.rate, m));
        }
        // The total is negative binomial, and the counts are multinomial given the total.
        const double a = prior.shape;
        const double both = prior.rate + m;
        const double d = a * (m / both) - total * (prior.rate / both);
        const double log_two_pi = std::log(2.0 * std::numbers::pi);
        double out = choice(a, total) - deviance_from(a, a + total, prior.rate, both, d) -
                     deviance_from(total, a + total, m, both, -d) +
                     log_gamma_correction(total) + 0.5 * (log_two_pi + std::log(total));
        const double mean = total / m;
        for (const std::int64_t k : counts) {
            const double c = static_cast<double>(k);
            out -= deviance_term(c, mean, c - mean);
            if (k > 0) {
                out -= log_gamma_correction(c) + 0.5 * (log_two_pi + std::log(c));
            }
        }
        return checked(out);
    });
}

auto gamma_exponential_log_marginal(const GammaDistribution& prior, std::span<const double> data)
    -> Result<double> {
    return gamma_exponential_posterior(prior, data).and_then([&](const GammaDistribution&) {
        return checked(log_gamma_evidence(prior, static_cast<double>(data.size()),
                                          std::accumulate(data.begin(), data.end(), 0.0)));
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
            const Summary s = summarize(data);
            const double shift = s.mean - prior.mean;
            const double gain =
                n == 0.0 ? 0.0 : 0.5 * (s.squares + prior.kappa * n / post.kappa * shift * shift);
            return checked(log_gamma_evidence({prior.shape, prior.scale}, 0.5 * n, gain) +
                           0.5 * (std::log(prior.kappa) - std::log(post.kappa)) -
                           0.5 * n * std::log(2.0 * std::numbers::pi));
        });
}

auto dirichlet_multinomial_log_marginal(std::span<const double> prior,
                                        std::span<const std::int64_t> counts) -> Result<double> {
    return dirichlet_multinomial_posterior(prior, counts).and_then(
        [&](const Values&) { return checked(log_polya(prior, counts)); });
}

auto beta_binomial_predictive(const BetaDistribution& posterior, std::int64_t trials)
    -> Result<Values> {
    if (!valid(posterior) || trials < 0 || trials > 100'000) {
        return make_error<Values>(MathError::domain_error);
    }
    Values out;
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, trials + 1)), [&](std::int64_t k) -> Result<void> {
        return beta_binomial_log_marginal(posterior, k, trials).transform([&](const auto& log_p) { out.push_back(std::exp(log_p)); });
    }).and_then([&]() -> Result<Values> { return std::move(out); });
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
    // Each end from its own tail, which keeps its digits.
    const auto below = [&](double x) {
        return optional_of(
            betainc_tails(d.a, d.b, x, 1.0 - x).transform([](const TailPair& t) { return t.lower; }));
    };
    const auto above = [&](double x) {
        return optional_of(
            betainc_tails(d.a, d.b, x, 1.0 - x).transform([](const TailPair& t) { return -t.upper; }));
    };
    const double tail = 0.5 * (1.0 - level);
    const auto lo = invert(below, tail, 0.0, 1.0);
    const auto hi = invert(above, -tail, 0.0, 1.0);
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
    const auto below = [&](double x) { return optional_of(gammainc_p(d.shape, x)); };
    const auto above = [&](double x) {
        return optional_of(gammainc_q(d.shape, x).transform([](double q) { return -q; }));
    };
    const double tail = 0.5 * (1.0 - level);
    const double top = 2.0 * d.shape + 100.0 * std::sqrt(d.shape) + 1000.0;
    const auto lo = invert(below, tail, 0.0, top);
    const auto hi = invert(above, -tail, 0.0, top);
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
    // From P(|Z| > z) or P(|Z| < z), whichever is smaller.
    const bool wide = level > 0.5;
    const auto inside = [wide](double z) -> std::optional<double> {
        const double u = z / std::numbers::sqrt2;
        return wide ? -std::erfc(u) : std::erf(u);
    };
    const auto z = invert(inside, wide ? level - 1.0 : level, 0.0, 40.0);
    const double half = z.value_or(0.0) * std::sqrt(d.variance);
    return CredibleInterval{d.mean - half, d.mean + half};
}

auto student_credible_interval(const StudentDistribution& d, double level)
    -> Result<CredibleInterval> {
    if (!(d.df > 0.0 && d.df <= kLargest) || !moderate(d.location) ||
        !(d.scale > 0.0 && d.scale <= 1e100) || !level_ok(level)) {
        return make_error<CredibleInterval>(MathError::domain_error);
    }
    // P(|T| > t) = I_x(df / 2, 1/2) with x = 1 / (1 + t^2 / df), or its complement if that is smaller.
    const bool wide = level > 0.5;
    const double log_df = std::log(d.df);
    const auto inside = [&](double t) {
        return optional_of(
            betainc_ratio_tails(0.5 * d.df, 0.5, t * t / d.df, 2.0 * std::log(t) - log_df)
                .transform([wide](const TailPair& p) { return wide ? -p.lower : p.upper; }));
    };
    const auto t = invert(inside, wide ? level - 1.0 : level, 0.0, 1e150);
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
