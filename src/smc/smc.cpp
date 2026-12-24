// The implementation of nimblecas.smc.
// @author Olumuyiwa Oluwasanmi

module nimblecas.smc;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;

namespace nimblecas::smc {

namespace {

// Re-normalise a weight vector, validating it on the railway. Returns w_i / sum(w). Empty
// => domain_error; any NaN/Inf entry => undefined_value; any negative entry or a
// non-positive total (all-zero, non-normalizable) => domain_error.
[[nodiscard]] auto normalized_weights(std::span<const double> w)
    -> Result<std::vector<double>> {
    if (w.empty()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    double total = 0.0;
    for (const double v : w) {
        if (!std::isfinite(v)) {
            return make_error<std::vector<double>>(MathError::undefined_value);
        }
        if (v < 0.0) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        total += v;
    }
    if (!(total > 0.0)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> out(w.size());
    for (std::size_t i = 0; i < w.size(); ++i) {
        out[i] = w[i] / total;
    }
    return out;
}

// Inclusive prefix sums (empirical CDF) of a normalized weight vector.
[[nodiscard]] auto build_cdf(std::span<const double> normalized) -> std::vector<double> {
    std::vector<double> cdf(normalized.size());
    double acc = 0.0;
    for (std::size_t i = 0; i < normalized.size(); ++i) {
        acc += normalized[i];
        cdf[i] = acc;
    }
    return cdf;
}

// First index i with cdf[i] > u, clamped into [0, n) so floating drift at the tail can
// never index past the end. cdf is non-decreasing, so upper_bound is exact.
[[nodiscard]] auto cdf_pick(std::span<const double> cdf, double u) -> std::size_t {
    const auto it = std::upper_bound(cdf.begin(), cdf.end(), u);
    std::size_t idx = static_cast<std::size_t>(it - cdf.begin());
    if (idx >= cdf.size()) {
        idx = cdf.size() - 1;
    }
    return idx;
}

// Numerically stable log(sum_j exp(a_j)). Returns -inf if every entry is -inf (the
// degenerate, non-normalizable case the caller must reject).
[[nodiscard]] auto log_sum_exp(std::span<const double> a) -> double {
    double m = -std::numeric_limits<double>::infinity();
    for (const double v : a) {
        if (v > m) {
            m = v;
        }
    }
    if (!std::isfinite(m)) {
        return m;  // -inf (all entries -inf) or, defensively, +inf
    }
    double s = 0.0;
    for (const double v : a) {
        s += std::exp(v - m);
    }
    return m + std::log(s);
}

// Dispatch to the requested public resampling scheme.
[[nodiscard]] auto resample_with(ResampleScheme scheme, std::span<const double> weights,
                                 std::uint64_t seed) -> Result<std::vector<std::size_t>> {
    switch (scheme) {
        case ResampleScheme::multinomial: return multinomial_resample(weights, seed);
        case ResampleScheme::systematic:  return systematic_resample(weights, seed);
        case ResampleScheme::stratified:  return stratified_resample(weights, seed);
        case ResampleScheme::residual:    return residual_resample(weights, seed);
    }
    return make_error<std::vector<std::size_t>>(MathError::domain_error);
}

}  // namespace

auto multinomial_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>> {
    return normalized_weights(weights).transform([seed](const std::vector<double>& w) {
        const std::size_t n = w.size();
        const std::vector<double> cdf = build_cdf(w);
        const std::uint64_t key = splitmix64(seed);

        std::vector<std::size_t> parents(n);
        for (std::size_t i = 0; i < n; ++i) {
            // Independent inverse-CDF draw per particle; index i keeps every draw a pure
            // function of its position, so the result is partition-independent.
            const double u = uniform_unit(counter_u64(key, static_cast<std::uint64_t>(i)));
            parents[i] = cdf_pick(cdf, u);
        }
        return parents;
    });
}

auto systematic_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>> {
    return normalized_weights(weights).transform([seed](const std::vector<double>& w) {
        const std::size_t n = w.size();
        const std::vector<double> cdf = build_cdf(w);
        const std::uint64_t key = splitmix64(seed);

        // A SINGLE uniform seeds the whole comb: positions (u0 + k) / n, k in [0, n).
        const double u0 = uniform_unit(counter_u64(key, 0));
        const double inv_n = 1.0 / static_cast<double>(n);

        std::vector<std::size_t> parents(n);
        for (std::size_t k = 0; k < n; ++k) {
            const double pos = (u0 + static_cast<double>(k)) * inv_n;
            parents[k] = cdf_pick(cdf, pos);
        }
        return parents;
    });
}

auto stratified_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>> {
    return normalized_weights(weights).transform([seed](const std::vector<double>& w) {
        const std::size_t n = w.size();
        const std::vector<double> cdf = build_cdf(w);
        const std::uint64_t key = splitmix64(seed);
        const double inv_n = 1.0 / static_cast<double>(n);

        std::vector<std::size_t> parents(n);
        for (std::size_t k = 0; k < n; ++k) {
            // One uniform per stratum: position (k + U_k) / n keeps exactly one draw in each
            // 1/n band.
            const double uk = uniform_unit(counter_u64(key, static_cast<std::uint64_t>(k)));
            const double pos = (static_cast<double>(k) + uk) * inv_n;
            parents[k] = cdf_pick(cdf, pos);
        }
        return parents;
    });
}

auto residual_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>> {
    return normalized_weights(weights).and_then([seed](const std::vector<double>& w) -> Result<std::vector<std::size_t>> {
        const std::size_t n = w.size();
        const double dn = static_cast<double>(n);

        std::vector<std::size_t> parents;
        parents.reserve(n);

        // Deterministic integer allocation: floor(n w_i) guaranteed copies of particle i.
        std::vector<double> residual(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double scaled = dn * w[i];
            const double floored = std::floor(scaled);
            const auto copies = static_cast<std::size_t>(floored);
            for (std::size_t c = 0; c < copies; ++c) {
                parents.push_back(i);
            }
            residual[i] = scaled - floored;  // fractional part in [0, 1)
        }

        // Fill the remaining R = n - deterministic slots by multinomial draws on the
        // normalised residuals. R equals the (integer) sum of the fractional parts.
        const std::size_t remaining = n - parents.size();
        if (remaining > 0) {
            double res_total = 0.0;
            for (const double r : residual) {
                res_total += r;
            }
            // remaining > 0 implies some fractional part is positive, so res_total > 0.
            if (!(res_total > 0.0)) {
                return make_error<std::vector<std::size_t>>(MathError::domain_error);
            }
            std::vector<double> res_norm(n);
            for (std::size_t i = 0; i < n; ++i) {
                res_norm[i] = residual[i] / res_total;
            }
            const std::vector<double> cdf = build_cdf(res_norm);
            const std::uint64_t key = splitmix64(seed);
            for (std::size_t m = 0; m < remaining; ++m) {
                const double u = uniform_unit(counter_u64(key, static_cast<std::uint64_t>(m)));
                parents.push_back(cdf_pick(cdf, u));
            }
        }
        return parents;
    });
}

auto effective_sample_size(std::span<const double> weights) -> Result<double> {
    if (weights.empty()) {
        return make_error<double>(MathError::domain_error);
    }
    double s1 = 0.0;
    double s2 = 0.0;
    for (const double v : weights) {
        if (!std::isfinite(v)) {
            return make_error<double>(MathError::undefined_value);
        }
        if (v < 0.0) {
            return make_error<double>(MathError::domain_error);
        }
        s1 += v;
        s2 += v * v;
    }
    if (!(s2 > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    // General (sum w)^2 / sum w^2 == 1 / sum w^2 for a normalized vector; lies in [1, N].
    return (s1 * s1) / s2;
}

auto bootstrap_particle_filter(const StateSampler& initial_sampler,
                               const TransitionSampler& propagate, const LogWeight& log_weight,
                               std::span<const double> observations, std::uint64_t particles,
                               std::uint64_t seed, double ess_threshold, ResampleScheme scheme)
    -> Result<BootstrapFilterResult> {
    if (particles == 0 || observations.empty()) {
        return make_error<BootstrapFilterResult>(MathError::domain_error);
    }

    const std::size_t n = static_cast<std::size_t>(particles);
    const double log_uniform = -std::log(static_cast<double>(n));

    // Deterministic per-(step, particle) streams from the counter core: no shared mutable
    // RNG state, so the run is reproducible and thread-count/partition independent.
    const auto root = Rng::seeded(seed);

    std::vector<double> state(n);
    std::vector<double> log_w(n, log_uniform);  // normalized log-weights, uniform to start
    {
        const auto init_root = root.split(0);  // split index 0 reserved for initialisation
        for (std::size_t j = 0; j < n; ++j) {
            auto rj = init_root.split(static_cast<std::uint64_t>(j));
            state[j] = initial_sampler(rj);
        }
    }

    BootstrapFilterResult result{};
    result.filtered_means.reserve(observations.size());
    result.effective_sample_sizes.reserve(observations.size());
    result.log_marginal_likelihood = 0.0;

    std::vector<double> a(n);  // scratch: log W_prev + loglik, reused each step

    return try_for_each(std::views::iota(0UZ, observations.size()), [&](std::size_t t) -> Result<void> {
        // Observation steps use split index t+1 so they never collide with init's index 0.
        const auto step_root = root.split(static_cast<std::uint64_t>(t) + 1);
        const auto prop_root = step_root.split(0);      // propagation streams
        const auto resample_root = step_root.split(1);  // resampling stream, disjoint from above

        // Propagate each particle through its own independent stream.
        for (std::size_t j = 0; j < n; ++j) {
            auto rj = prop_root.split(static_cast<std::uint64_t>(j));
            state[j] = propagate(state[j], rj);
        }

        // Unnormalised log-weights a_j = log W_prev_j + loglik_j.
        const double y = observations[t];
        for (std::size_t j = 0; j < n; ++j) {
            const double ll = log_weight(state[j], y);
            // Reject non-finite-upward log-likelihoods (NaN or +inf): they cannot be
            // normalised honestly. -inf (zero likelihood) is allowed and handled below.
            if (std::isnan(ll) || ll == std::numeric_limits<double>::infinity()) {
                return make_error<void>(MathError::undefined_value);
            }
            a[j] = log_w[j] + ll;
        }

        const double lse = log_sum_exp(a);
        if (!std::isfinite(lse)) {
            // Every weight collapsed to zero: the observation is impossible under all
            // particles — a non-normalizable step, not a garbage number.
            return make_error<void>(MathError::domain_error);
        }
        result.log_marginal_likelihood += lse;

        // Normalize: log W_j = a_j - lse; accumulate filtered mean and ESS.
        double mean = 0.0;
        double sum_sq = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            log_w[j] = a[j] - lse;
            const double wj = std::exp(log_w[j]);
            mean += wj * state[j];
            sum_sq += wj * wj;
        }
        const double ess = 1.0 / sum_sq;  // weights sum to 1 by construction
        result.filtered_means.push_back(mean);
        result.effective_sample_sizes.push_back(ess);

        // Adaptive resampling: only when the ESS drops below the threshold fraction of N.
        if (ess < ess_threshold * static_cast<double>(n)) {
            std::vector<double> w(n);
            for (std::size_t j = 0; j < n; ++j) {
                w[j] = std::exp(log_w[j]);
            }
            return resample_with(scheme, w, resample_root.key()).transform([&](const std::vector<std::size_t>& parents) {
                std::vector<double> resampled(n);
                for (std::size_t j = 0; j < n; ++j) {
                    resampled[j] = state[parents[j]];
                }
                state = std::move(resampled);
                std::fill(log_w.begin(), log_w.end(), log_uniform);  // reset to uniform weights
            });
        }
        return {};
    }).transform([&] { return std::move(result); });
}

// --- Variance-reduced integration ---

auto plain_estimate(const std::function<double(double)>& f, double a, double b,
                    std::uint64_t samples, std::uint64_t seed) -> Result<Estimate> {
    if (b < a || samples == 0) {
        return make_error<Estimate>(MathError::domain_error);
    }
    const std::uint64_t key = splitmix64(seed);
    const double width = b - a;
    const double dn = static_cast<double>(samples);

    double sum = 0.0;
    double sum_sq = 0.0;
    for (std::uint64_t i = 0; i < samples; ++i) {
        const double x = a + uniform_unit(counter_u64(key, i)) * width;
        const double fx = f(x);
        sum += fx;
        sum_sq += fx * fx;
    }

    const double mean = sum / dn;
    const double value = width * mean;
    // Sample variance of f (Bessel-corrected), then std error of the width-scaled mean.
    double std_error = std::numeric_limits<double>::quiet_NaN();
    if (samples >= 2) {
        const double var_f = (sum_sq - sum * sum / dn) / (dn - 1.0);
        std_error = width * std::sqrt(std::max(var_f, 0.0) / dn);
    }
    return Estimate{value, std_error};
}

auto antithetic_estimate(const std::function<double(double)>& f, double a, double b,
                         std::uint64_t pairs, std::uint64_t seed) -> Result<Estimate> {
    if (b < a || pairs == 0) {
        return make_error<Estimate>(MathError::domain_error);
    }
    const std::uint64_t key = splitmix64(seed);
    const double width = b - a;
    const double dp = static_cast<double>(pairs);

    // Each pair yields an unbiased replicate Y_k = width * (f(x(U)) + f(x(1-U)))/2.
    double sum = 0.0;
    double sum_sq = 0.0;
    for (std::uint64_t k = 0; k < pairs; ++k) {
        const double u = uniform_unit(counter_u64(key, k));
        const double x1 = a + u * width;
        const double x2 = a + (1.0 - u) * width;  // antithetic reflection
        const double yk = width * 0.5 * (f(x1) + f(x2));
        sum += yk;
        sum_sq += yk * yk;
    }

    const double value = sum / dp;
    double std_error = std::numeric_limits<double>::quiet_NaN();
    if (pairs >= 2) {
        const double var_y = (sum_sq - sum * sum / dp) / (dp - 1.0);
        std_error = std::sqrt(std::max(var_y, 0.0) / dp);
    }
    return Estimate{value, std_error};
}

auto control_variate_estimate(const std::function<double(double)>& f,
                              const std::function<double(double)>& control, double control_mean,
                              double a, double b, std::uint64_t samples, std::uint64_t seed)
    -> Result<Estimate> {
    if (b < a || samples == 0) {
        return make_error<Estimate>(MathError::domain_error);
    }
    const std::uint64_t key = splitmix64(seed);
    const double width = b - a;
    const double dn = static_cast<double>(samples);

    std::vector<double> fs(static_cast<std::size_t>(samples));
    std::vector<double> hs(static_cast<std::size_t>(samples));
    double sum_f = 0.0;
    double sum_h = 0.0;
    double sum_hh = 0.0;
    double sum_fh = 0.0;
    for (std::uint64_t i = 0; i < samples; ++i) {
        const double x = a + uniform_unit(counter_u64(key, i)) * width;
        const double fx = f(x);
        const double hx = control(x);
        fs[static_cast<std::size_t>(i)] = fx;
        hs[static_cast<std::size_t>(i)] = hx;
        sum_f += fx;
        sum_h += hx;
        sum_hh += hx * hx;
        sum_fh += fx * hx;
    }

    const double mf = sum_f / dn;
    const double mh = sum_h / dn;
    // Optimal coefficient c* = Cov(f, h) / Var(h), estimated from the sample (introduces a
    // small O(1/n) bias, so the estimator is consistent rather than exactly unbiased).
    double c_hat = 0.0;
    if (samples >= 2) {
        const double cov = (sum_fh - dn * mf * mh) / (dn - 1.0);
        const double var_h = (sum_hh - dn * mh * mh) / (dn - 1.0);
        if (var_h > 0.0) {
            c_hat = cov / var_h;
        }
    }

    // Adjusted samples g_i = f_i - c*(h_i - control_mean); their mean estimates E[f].
    double sum_g = 0.0;
    double sum_gg = 0.0;
    for (std::size_t i = 0; i < fs.size(); ++i) {
        const double g = fs[i] - c_hat * (hs[i] - control_mean);
        sum_g += g;
        sum_gg += g * g;
    }
    const double mean_g = sum_g / dn;
    const double value = width * mean_g;
    double std_error = std::numeric_limits<double>::quiet_NaN();
    if (samples >= 2) {
        const double var_g = (sum_gg - sum_g * sum_g / dn) / (dn - 1.0);
        std_error = width * std::sqrt(std::max(var_g, 0.0) / dn);
    }
    return Estimate{value, std_error};
}

auto stratified_estimate(const std::function<double(double)>& f, double a, double b,
                         std::uint64_t strata, std::uint64_t per_stratum, std::uint64_t seed)
    -> Result<Estimate> {
    if (b < a || strata == 0 || per_stratum == 0) {
        return make_error<Estimate>(MathError::domain_error);
    }
    const std::uint64_t key = splitmix64(seed);
    const double stratum_width = (b - a) / static_cast<double>(strata);
    const double dm = static_cast<double>(per_stratum);

    double value = 0.0;
    double var_est = 0.0;  // variance of the point estimate (sum of within-stratum terms)
    for (std::uint64_t k = 0; k < strata; ++k) {
        const double lo = a + static_cast<double>(k) * stratum_width;
        double sum = 0.0;
        double sum_sq = 0.0;
        for (std::uint64_t m = 0; m < per_stratum; ++m) {
            const std::uint64_t idx = k * per_stratum + m;
            const double u = uniform_unit(counter_u64(key, idx));
            const double x = lo + u * stratum_width;
            const double fx = f(x);
            sum += fx;
            sum_sq += fx * fx;
        }
        const double mean_k = sum / dm;
        value += stratum_width * mean_k;  // stratum contributes width * mean_k to the integral
        if (per_stratum >= 2) {
            const double var_k = (sum_sq - sum * sum / dm) / (dm - 1.0);
            // Var of this stratum's contribution: (stratum_width)^2 * var_k / per_stratum.
            var_est += stratum_width * stratum_width * (std::max(var_k, 0.0) / dm);
        }
    }
    const double std_error =
        per_stratum >= 2 ? std::sqrt(var_est) : std::numeric_limits<double>::quiet_NaN();
    return Estimate{value, std_error};
}

}  // namespace nimblecas::smc
