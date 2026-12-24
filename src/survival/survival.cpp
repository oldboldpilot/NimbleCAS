// Survival estimators and regressions.
// @author Olumuyiwa Oluwasanmi
module nimblecas.survival;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto usable(std::span<const double> times, std::span<const int> events) -> bool {
    return !times.empty() && times.size() == events.size() &&
           std::ranges::all_of(times,
                               [](double t) { return t >= 0.0 && std::isfinite(t); }) &&
           std::ranges::all_of(events, [](int e) { return e == 0 || e == 1; });
}

// Indices by increasing time.
[[nodiscard]] auto by_time(std::span<const double> times) -> std::vector<std::size_t> {
    std::vector<std::size_t> order(times.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return times[i]; });
    return order;
}

// The two-sided normal quantile for a confidence level.
[[nodiscard]] auto normal_point(double confidence) -> double {
    double lo = 0.0;
    double hi = 40.0;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        (std::erf(mid / std::numbers::sqrt2) < confidence ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

[[nodiscard]] auto curve(std::span<const double> times, std::span<const int> events,
                         double confidence, bool hazard) -> Result<SurvivalCurve> {
    if (!usable(times, events) || !(confidence > 0.0 && confidence < 1.0)) {
        return make_error<SurvivalCurve>(MathError::domain_error);
    }
    const double z = normal_point(confidence);
    const auto order = by_time(times);
    SurvivalCurve out;
    double survival = 1.0;
    double sum = 0.0;  // of d / (n (n - d)), or d / n for the hazard
    double squares = 0.0;
    for (std::size_t first = 0; first < order.size();) {
        const double time = times[order[first]];
        std::size_t next = first;
        std::size_t died = 0;
        for (; next < order.size() && times[order[next]] == time; ++next) {
            died += static_cast<std::size_t>(events[order[next]]);
        }
        const std::size_t at_risk = order.size() - first;
        first = next;
        if (died == 0) {
            continue;
        }
        const double n = static_cast<double>(at_risk);
        const double d = static_cast<double>(died);
        SurvivalStep step{time, at_risk, died, 0.0, 0.0, 0.0, 0.0};
        if (hazard) {
            sum += d / n;
            squares += d / (n * n);
            step.estimate = sum;
            step.variance = squares;
            const double factor = std::exp(z * std::sqrt(squares) / sum);
            step.lower = sum / factor;
            step.upper = sum * factor;
        } else {
            survival *= (n - d) / n;
            step.estimate = survival;
            if (died < at_risk) {
                sum += d / (n * (n - d));
                step.variance = survival * survival * sum;
                // exp(-exp(log(-log S) +- z se / (S |log S|)))
                const double spread = z * std::sqrt(sum) / std::abs(std::log(survival));
                step.lower = std::pow(survival, std::exp(spread));
                step.upper = std::pow(survival, std::exp(-spread));
            }
            if (!out.median && survival <= 0.5 + 1e-12) {
                out.median = time;
            }
        }
        out.steps.push_back(step);
    }
    if (out.steps.empty()) {
        return make_error<SurvivalCurve>(MathError::undefined_value);
    }
    return out;
}

// Value, gradient and information of the Cox partial likelihood at beta, for covariates
// already centred.
struct Partial {
    double value{};
    Values score;
    RealMatrix information;
    Values times;
    Values hazard;  // increments at the centred origin
};

[[nodiscard]] auto partial_likelihood(std::span<const double> times, std::span<const int> events,
                                      const RealMatrix& x, std::span<const std::size_t> order,
                                      std::span<const double> beta, CoxTies ties) -> Partial {
    const std::size_t p = x.cols();
    Partial out{0.0, Values(p, 0.0), RealMatrix(p, p), {}, {}};
    Values eta(x.rows());
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const auto row = x.row(i);
        eta[i] = std::inner_product(row.begin(), row.end(), beta.begin(), 0.0);
    }
    // The sums over the risk set hold exp(eta - top), with top the largest eta in it.
    double top = -std::numeric_limits<double>::infinity();
    double s0 = 0.0;
    Values s1(p, 0.0);
    RealMatrix s2(p, p);
    Values d1(p);
    RealMatrix d2(p, p);
    Values mean(p);
    // From the latest time back, so that the risk set only grows.
    for (std::size_t end = order.size(); end > 0;) {
        const std::size_t latest = order.subspan(end - 1, 1).front();
        const double time = times[latest];
        double d0 = 0.0;
        std::ranges::fill(d1, 0.0);
        d2 = RealMatrix(p, p);
        std::size_t died = 0;
        std::size_t first = end;
        double raised = top;
        for (; first > 0; --first) {
            const std::size_t i = order.subspan(first - 1, 1).front();
            if (times[i] != time) {
                break;
            }
            raised = std::max(raised, eta[i]);
        }
        const double shrink = std::exp(top - raised);
        top = raised;
        s0 *= shrink;
        for (std::size_t a = 0; a < p; ++a) {
            s1[a] *= shrink;
            for (double& v : s2.row(a)) {
                v *= shrink;
            }
        }
        for (const std::size_t i : order.subspan(first, end - first)) {
            const double weight = std::exp(eta[i] - top);
            const bool event = events[i] == 1;
            s0 += weight;
            d0 += event ? weight : 0.0;
            for (std::size_t a = 0; a < p; ++a) {
                const double wa = weight * x.at(i, a);
                s1[a] += wa;
                d1[a] += event ? wa : 0.0;
                for (std::size_t b = 0; b < p; ++b) {
                    const double wab = wa * x.at(i, b);
                    s2.set(a, b, s2.at(a, b) + wab);
                    if (event) {
                        d2.set(a, b, d2.at(a, b) + wab);
                    }
                }
            }
            if (event) {
                ++died;
                out.value += eta[i];
                for (std::size_t a = 0; a < p; ++a) {
                    out.score[a] += x.at(i, a);
                }
            }
        }
        end = first;
        if (died == 0) {
            continue;
        }
        double increment = 0.0;
        for (std::size_t r = 0; r < died; ++r) {
            const double fraction = ties == CoxTies::efron
                                        ? static_cast<double>(r) / static_cast<double>(died)
                                        : 0.0;
            const double total = s0 - fraction * d0;
            out.value -= std::log(total) + top;
            increment += std::exp(-top) / total;
            for (std::size_t a = 0; a < p; ++a) {
                mean[a] = (s1[a] - fraction * d1[a]) / total;
                out.score[a] -= mean[a];
            }
            for (std::size_t a = 0; a < p; ++a) {
                for (std::size_t b = 0; b < p; ++b) {
                    out.information.set(a, b,
                                        out.information.at(a, b) +
                                            (s2.at(a, b) - fraction * d2.at(a, b)) / total -
                                            mean[a] * mean[b]);
                }
            }
        }
        out.times.push_back(time);
        out.hazard.push_back(increment);
    }
    std::ranges::reverse(out.times);
    std::ranges::reverse(out.hazard);
    return out;
}

struct Centred {
    RealMatrix x;
    Values means;
    Values scales;
};

// Columns to mean zero and unit root mean square; empty for a constant column.
[[nodiscard]] auto centre(const RealMatrix& x) -> std::optional<Centred> {
    Centred out{x, Values(x.cols(), 0.0), Values(x.cols(), 0.0)};
    const double n = static_cast<double>(x.rows());
    for (std::size_t j = 0; j < x.cols(); ++j) {
        double raw = 0.0;
        for (std::size_t i = 0; i < x.rows(); ++i) {
            out.means[j] += x.at(i, j) / n;
        }
        for (std::size_t i = 0; i < x.rows(); ++i) {
            const double d = x.at(i, j) - out.means[j];
            out.scales[j] += d * d / n;
            raw += x.at(i, j) * x.at(i, j) / n;
        }
        if (!(out.scales[j] > 1e-24 * raw) || !std::isfinite(out.scales[j])) {
            return std::nullopt;
        }
        out.scales[j] = std::sqrt(out.scales[j]);
        for (std::size_t i = 0; i < x.rows(); ++i) {
            out.x.set(i, j, (x.at(i, j) - out.means[j]) / out.scales[j]);
        }
    }
    return out;
}

[[nodiscard]] auto cox_usable(std::span<const double> times, std::span<const int> events,
                              const RealMatrix& x) -> bool {
    return usable(times, events) && x.rows() == times.size() && x.cols() >= 1 &&
           x.cols() <= 50 && x.finite();
}

}  // namespace

auto kaplan_meier(std::span<const double> times, std::span<const int> events, double confidence)
    -> Result<SurvivalCurve> {
    return curve(times, events, confidence, false);
}

auto nelson_aalen(std::span<const double> times, std::span<const int> events, double confidence)
    -> Result<SurvivalCurve> {
    return curve(times, events, confidence, true);
}

auto log_rank(std::span<const double> times, std::span<const int> events,
              std::span<const std::size_t> groups) -> Result<LogRankResult> {
    using Out = LogRankResult;
    if (!usable(times, events) || groups.size() != times.size()) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t k = std::ranges::max(groups) + 1;
    if (k < 2 || k > groups.size() || k > 100) {
        return make_error<Out>(MathError::domain_error);
    }
    Values at_risk(k, 0.0);
    for (const std::size_t g : groups) {
        at_risk[g] += 1.0;
    }
    if (std::ranges::contains(at_risk, 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out{0.0, static_cast<double>(k - 1), 0.0, Values(k, 0.0), Values(k, 0.0)};
    RealMatrix variance(k - 1, k - 1);
    const auto order = by_time(times);
    Values died(k);
    Values left(k);
    for (std::size_t first = 0; first < order.size();) {
        const double time = times[order[first]];
        std::ranges::fill(died, 0.0);
        std::ranges::fill(left, 0.0);
        for (; first < order.size() && times[order[first]] == time; ++first) {
            const std::size_t i = order[first];
            died[groups[i]] += events[i];
            left[groups[i]] += 1.0;
        }
        const double n = std::accumulate(at_risk.begin(), at_risk.end(), 0.0);
        const double d = std::accumulate(died.begin(), died.end(), 0.0);
        if (d > 0.0) {
            for (std::size_t a = 0; a < k; ++a) {
                out.observed[a] += died[a];
                out.expected[a] += d * at_risk[a] / n;
            }
            if (n > 1.0) {
                const double factor = d * (n - d) / (n - 1.0);
                for (std::size_t a = 0; a + 1 < k; ++a) {
                    for (std::size_t b = 0; b + 1 < k; ++b) {
                        const double share = (a == b ? at_risk[a] / n : 0.0) -
                                             at_risk[a] * at_risk[b] / (n * n);
                        variance.set(a, b, variance.at(a, b) + factor * share);
                    }
                }
            }
        }
        for (std::size_t a = 0; a < k; ++a) {
            at_risk[a] -= left[a];
        }
    }
    Values u(k - 1);
    for (std::size_t a = 0; a + 1 < k; ++a) {
        u[a] = out.observed[a] - out.expected[a];
    }
    const auto solved = spd_solve(variance, u);
    if (!solved) {
        return make_error<Out>(MathError::undefined_value);
    }
    out.chi_square = std::inner_product(u.begin(), u.end(), solved->begin(), 0.0);
    return chi_square_sf(std::max(out.chi_square, 0.0), out.df).and_then([&](const auto& p) -> Result<Out> {
        out.p_value = p;
        return std::move(out);
    });
}

auto cox_log_likelihood(std::span<const double> times, std::span<const int> events,
                        const RealMatrix& covariates, std::span<const double> coefficients,
                        CoxTies ties) -> Result<double> {
    if (!cox_usable(times, events, covariates) || coefficients.size() != covariates.cols() ||
        !std::ranges::all_of(coefficients, [](double v) { return std::isfinite(v); })) {
        return make_error<double>(MathError::domain_error);
    }
    const auto order = by_time(times);
    const Partial at = partial_likelihood(times, events, covariates, order, coefficients, ties);
    if (at.times.empty()) {
        return make_error<double>(MathError::undefined_value);
    }
    if (!std::isfinite(at.value)) {
        return make_error<double>(MathError::overflow);
    }
    return at.value;
}

auto fit_cox(std::span<const double> times, std::span<const int> events,
             const RealMatrix& covariates, CoxTies ties) -> Result<CoxFit> {
    using Out = CoxFit;
    if (!cox_usable(times, events, covariates)) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto centred = centre(covariates);
    if (!centred) {
        return make_error<Out>(MathError::undefined_value);
    }
    const std::size_t p = covariates.cols();
    const auto order = by_time(times);
    Values beta(p, 0.0);
    Partial at = partial_likelihood(times, events, centred->x, order, beta, ties);
    if (at.times.empty()) {
        return make_error<Out>(MathError::undefined_value);
    }
    const double null = at.value;
    Out out;
    bool done = false;
    for (int iteration = 1; iteration <= 100 && !done; ++iteration) {
        const auto step = spd_solve(at.information, at.score);
        if (!step) {
            return make_error<Out>(MathError::undefined_value);
        }
        double size = 0.0;
        for (const double s : *step) {
            size = std::max(size, std::abs(s));
        }
        double length = 1.0;
        bool moved = false;
        for (int half = 0; half < 40 && !moved; ++half, length *= 0.5) {
            Values next = beta;
            for (std::size_t j = 0; j < p; ++j) {
                next[j] += length * (*step)[j];
            }
            Partial trial = partial_likelihood(times, events, centred->x, order, next, ties);
            if (std::isfinite(trial.value) &&
                trial.value >= at.value - 1e-12 * (std::abs(at.value) + 1.0)) {
                beta = next;
                at = std::move(trial);
                moved = true;
            }
        }
        out.iterations = iteration;
        done = size <= 1e-9 || !moved;
        // A coefficient running off means a monotone likelihood.
        if (std::ranges::any_of(beta, [](double b) { return std::abs(b) > 30.0; })) {
            return make_error<Out>(MathError::undefined_value);
        }
        if (!moved && size > 1e-5) {
            return make_error<Out>(MathError::not_converged);
        }
    }
    if (!done) {
        return make_error<Out>(MathError::not_converged);
    }
    const auto inverse = spd_inverse(at.information);
    if (!inverse) {
        return make_error<Out>(MathError::undefined_value);
    }
    double shift = 0.0;
    return try_for_each(std::views::iota(0UZ, p), [&](std::size_t j) -> Result<void> {
        const double b = beta[j] / centred->scales[j];
        const double se = std::sqrt(inverse->at(j, j)) / centred->scales[j];
        // Information that has all but vanished: the estimate is at infinity.
        if (!(std::sqrt(inverse->at(j, j)) < 1e3) || !std::isfinite(b) || !(se > 0.0)) {
            return make_error<void>(MathError::undefined_value);
        }
        out.coefficients.push_back(b);
        out.standard_errors.push_back(se);
        return normal_two_sided(b / se).transform([&](const auto& tail) {
            out.p_values.push_back(tail);
            shift += b * centred->means[j];
        });
    }).and_then([&]() -> Result<Out> {
        out.log_likelihood = at.value;
        out.null_log_likelihood = null;
        out.likelihood_ratio = 2.0 * (at.value - null);
        out.event_times = at.times;
        double total = 0.0;
        for (const double h : at.hazard) {
            total += h * std::exp(-shift);
            out.baseline_hazard.push_back(total);
        }
        if (!std::isfinite(total)) {
            return make_error<Out>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto fit_exponential_survival(std::span<const double> times, std::span<const int> events)
    -> Result<ExponentialSurvivalFit> {
    using Out = ExponentialSurvivalFit;
    if (!usable(times, events) || std::ranges::contains(times, 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double total = std::accumulate(times.begin(), times.end(), 0.0);
    const double d = std::accumulate(events.begin(), events.end(), 0.0);
    if (d == 0.0) {
        return make_error<Out>(MathError::undefined_value);
    }
    const double rate = d / total;
    const Out out{rate, rate / std::sqrt(d), d * std::log(rate) - d};
    if (!(rate > 0.0) || !std::isfinite(rate) || !std::isfinite(out.log_likelihood)) {
        return make_error<Out>(MathError::overflow);
    }
    return out;
}

auto fit_weibull(std::span<const double> times, std::span<const int> events)
    -> Result<WeibullFit> {
    using Out = WeibullFit;
    if (!usable(times, events) || std::ranges::contains(times, 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double d = std::accumulate(events.begin(), events.end(), 0.0);
    if (d == 0.0) {
        return make_error<Out>(MathError::undefined_value);
    }
    const double top = std::log(std::ranges::max(times));
    Values logs;  // log t - log of the largest, all <= 0
    double event_mean = 0.0;
    for (std::size_t i = 0; i < times.size(); ++i) {
        logs.push_back(std::log(times[i]) - top);
        event_mean += events[i] * logs.back() / d;
    }
    // Every event at the largest time: the likelihood grows with the shape without bound.
    if (!(event_mean < -1e-12)) {
        return make_error<Out>(MathError::undefined_value);
    }
    struct Sums {
        double s0{};
        double s1{};
        double s2{};
    };
    const auto sums = [&](double k) {
        Sums s;
        for (const double l : logs) {
            const double w = std::exp(k * l);
            s.s0 += w;
            s.s1 += w * l;
            s.s2 += w * l * l;
        }
        return s;
    };
    // The profile score in the shape, increasing.
    const auto score = [&](double k) {
        const Sums s = sums(k);
        return s.s1 / s.s0 - 1.0 / k - event_mean;
    };
    double lo = 1e-8;
    double hi = 1.0;
    while (score(hi) < 0.0 && hi < 1e15) {
        hi *= 2.0;
    }
    if (score(hi) < 0.0 || score(lo) > 0.0) {
        return make_error<Out>(MathError::undefined_value);
    }
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        (score(mid) < 0.0 ? lo : hi) = mid;
    }
    const double k = 0.5 * (lo + hi);
    const Sums s = sums(k);
    const double log_scale = std::log(s.s0 / d) / k;  // relative to the largest time
    Out out;
    out.shape = k;
    out.scale = std::exp(log_scale + top);
    out.log_likelihood = 0.0;
    for (std::size_t i = 0; i < logs.size(); ++i) {
        const double z = logs[i] - log_scale;
        out.log_likelihood +=
            events[i] * (std::log(k) - log_scale - top + (k - 1.0) * z) - std::exp(k * z);
    }
    // Observed information in (shape, scale) at the maximum, where sum (t/scale)^k = d.
    const double first = d * (s.s1 / s.s0 - log_scale);  // sum w z
    const double second =
        d * (s.s2 / s.s0 - 2.0 * log_scale * s.s1 / s.s0 + log_scale * log_scale);  // sum w z^2
    const double kk = d / (k * k) + second;
    const double ll = d * k * k;               // times 1 / scale^2
    const double kl = -k * first;              // times 1 / scale
    const double det = kk * ll - kl * kl;
    if (!(det > 0.0)) {
        return make_error<Out>(MathError::undefined_value);
    }
    out.shape_error = std::sqrt(ll / det);
    out.scale_error = out.scale * std::sqrt(kk / det);
    if (!std::isfinite(out.scale) || !(out.scale > 0.0) || !std::isfinite(out.log_likelihood) ||
        !std::isfinite(out.scale_error) || !std::isfinite(out.shape_error)) {
        return make_error<Out>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas
