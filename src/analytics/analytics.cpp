// Estimates and mean-variance portfolios of nimblecas.analytics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.analytics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas::analytics {
namespace {

[[nodiscard]] auto is_square_nonempty(std::span<const std::vector<double>> m) -> bool {
    if (m.empty()) { return false; }
    for (const auto& row : m) {
        if (row.size() != m.size()) { return false; }
    }
    return true;
}

// ceil((1 - conf) n) in [1, n]. The allowance keeps (1 - 0.95) * 20 = 1.0000000000000009 at 1.
[[nodiscard]] auto tail_count(double conf, std::size_t n) -> std::size_t {
    const double count = std::ceil((1.0 - conf) * static_cast<double>(n) - 1e-9);
    return std::clamp<std::size_t>(static_cast<std::size_t>(std::max(count, 1.0)), 1, n);
}

[[nodiscard]] auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}

[[nodiscard]] auto in_range(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}

[[nodiscard]] auto size_of(std::span<const double> x) -> double {
    double largest = 0.0;
    for (const double v : x) {
        largest = std::max(largest, std::fabs(v));
    }
    return largest;
}

// A standard deviation that is only the rounding of data of this size.
[[nodiscard]] auto no_spread(double deviation, double size) -> bool {
    return deviation <= 1e-14 * size;
}

[[nodiscard]] auto is_covariance(std::span<const std::vector<double>> m) -> bool {
    if (!is_square_nonempty(m) || !std::ranges::all_of(m, [](const auto& row) {
            return finite(row);
        })) {
        return false;
    }
    for (std::size_t i = 0; i < m.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const double a = m[i].at(j);
            const double b = m[j].at(i);
            if (!(std::fabs(a - b) <= 1e-12 * std::max(std::fabs(a), std::fabs(b)))) {
                return false;
            }
        }
    }
    return true;
}

}  // namespace

// --- Return series ----------------------------------------------------------

auto simple_returns(std::span<const double> prices) -> Result<std::vector<double>> {
    if (prices.size() < 2 || !finite(prices)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> r;
    r.reserve(prices.size() - 1);
    for (std::size_t i = 1; i < prices.size(); ++i) {
        if (prices[i - 1] == 0.0) { return make_error<std::vector<double>>(MathError::division_by_zero); }
        r.push_back(prices[i] / prices[i - 1] - 1.0);
    }
    if (!finite(r)) { return make_error<std::vector<double>>(MathError::overflow); }
    return r;
}

auto log_returns(std::span<const double> prices) -> Result<std::vector<double>> {
    if (prices.size() < 2 || !finite(prices)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> r;
    r.reserve(prices.size() - 1);
    for (std::size_t i = 1; i < prices.size(); ++i) {
        if (prices[i] <= 0.0 || prices[i - 1] <= 0.0) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        const double ratio = prices[i] / prices[i - 1];
        r.push_back(std::isnormal(ratio) ? std::log(ratio)
                                         : std::log(prices[i]) - std::log(prices.subspan(i - 1).front()));
    }
    return r;
}

// --- Summary statistics -----------------------------------------------------

auto stddev(std::span<const double> x, bool sample) -> Result<double> {
    return variance(x, sample).transform([](double v) { return std::sqrt(v); });
}

auto covariance(std::span<const double> x, std::span<const double> y, bool sample) -> Result<double> {
    const std::size_t n = x.size();
    if (n != y.size() || n < (sample ? 2u : 1u)) {
        return make_error<double>(MathError::domain_error);
    }
    auto mx = mean(x);
    auto my = mean(y);
    if (!mx) { return mx; }
    if (!my) { return my; }
    const auto constant = [](std::span<const double> v) {
        return std::ranges::adjacent_find(v, std::ranges::not_equal_to{}) == v.end();
    };
    if (constant(x) || constant(y)) { return 0.0; }
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) { s += (x[i] - *mx) * (y[i] - *my); }
    return in_range(s / static_cast<double>(sample ? n - 1 : n));
}

auto correlation(std::span<const double> x, std::span<const double> y) -> Result<double> {
    auto c = covariance(x, y);
    auto sx = stddev(x);
    auto sy = stddev(y);
    if (!sx) { return sx; }
    if (!sy) { return sy; }
    if (!c) { return c; }
    if (no_spread(*sx, size_of(x)) || no_spread(*sy, size_of(y))) {
        return make_error<double>(MathError::division_by_zero);
    }
    // One factor at a time: the product of the deviations can leave the range of a double.
    return in_range(*c / *sx / *sy).transform([](double r) { return std::clamp(r, -1.0, 1.0); });
}

auto covariance_matrix(std::span<const std::vector<double>> series, bool sample)
    -> Result<std::vector<std::vector<double>>> {
    if (series.empty()) { return make_error<std::vector<std::vector<double>>>(MathError::domain_error); }
    const std::size_t k = series.size();
    // Bound the number of series: the result is a dense k x k matrix and the fill is O(k^2 * n),
    // so an unbounded k is an OOM/CPU DoS. 4096 matches the solver dimension cap in portfolio.
    constexpr std::size_t kMaxDim = 4096;
    if (k > kMaxDim) { return make_error<std::vector<std::vector<double>>>(MathError::domain_error); }
    const std::size_t n = series[0].size();
    for (const auto& s : series) {
        if (s.size() != n) { return make_error<std::vector<std::vector<double>>>(MathError::domain_error); }
    }
    std::vector<std::vector<double>> cov(k, std::vector<double>(k, 0.0));
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = i; j < k; ++j) {
            auto c = covariance(series[i], series[j], sample);
            if (!c) { return make_error<std::vector<std::vector<double>>>(c.error()); }
            cov[i][j] = *c;
            cov[j][i] = *c;
        }
    }
    return cov;
}

// --- Performance ratios -----------------------------------------------------

auto sharpe_ratio(std::span<const double> returns, double risk_free_per_period, Annualisation ann)
    -> Result<double> {
    if (!std::isfinite(risk_free_per_period) || !(ann.periods_per_year > 0.0) ||
        !std::isfinite(ann.periods_per_year)) {
        return make_error<double>(MathError::domain_error);
    }
    auto m = mean(returns);
    auto sd = stddev(returns);
    if (!m) { return m; }
    if (!sd) { return sd; }
    if (no_spread(*sd, size_of(returns))) { return make_error<double>(MathError::division_by_zero); }
    const double per_period = (*m - risk_free_per_period) / *sd;
    return in_range(per_period * std::sqrt(ann.periods_per_year));
}

auto sortino_ratio(std::span<const double> returns, double mar, Annualisation ann) -> Result<double> {
    if (!std::isfinite(mar) || !(ann.periods_per_year > 0.0) ||
        !std::isfinite(ann.periods_per_year)) {
        return make_error<double>(MathError::domain_error);
    }
    auto m = mean(returns);
    if (!m) { return m; }
    double downside = 0.0;
    for (const double r : returns) { const double d = std::min(r - mar, 0.0); downside += d * d; }
    downside = std::sqrt(downside / static_cast<double>(returns.size()));
    if (downside == 0.0) { return make_error<double>(MathError::division_by_zero); }
    if (!std::isfinite(downside)) { return make_error<double>(MathError::overflow); }
    return in_range((*m - mar) / downside * std::sqrt(ann.periods_per_year));
}

auto treynor_ratio(std::span<const double> returns, std::span<const double> market,
                   double risk_free_per_period) -> Result<double> {
    if (!std::isfinite(risk_free_per_period)) { return make_error<double>(MathError::domain_error); }
    auto m = mean(returns);
    auto b = beta(returns, market);
    if (!m) { return m; }
    if (!b) { return b; }
    if (*b == 0.0) { return make_error<double>(MathError::division_by_zero); }
    return in_range((*m - risk_free_per_period) / *b);
}

auto information_ratio(std::span<const double> returns, std::span<const double> benchmark)
    -> Result<double> {
    if (returns.size() != benchmark.size() || returns.size() < 2) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> active(returns.size());
    for (std::size_t i = 0; i < returns.size(); ++i) { active[i] = returns[i] - benchmark[i]; }
    auto m = mean(active);
    auto sd = stddev(active);
    if (!m) { return m; }
    if (!sd) { return sd; }
    if (no_spread(*sd, std::max(size_of(returns), size_of(benchmark)))) {
        return make_error<double>(MathError::division_by_zero);
    }
    return in_range(*m / *sd);
}

auto beta(std::span<const double> asset, std::span<const double> market) -> Result<double> {
    auto cov = covariance(asset, market);
    auto vm = variance(market);
    if (!cov) { return cov; }
    if (!vm) { return vm; }
    if (no_spread(std::sqrt(*vm), size_of(market))) {
        return make_error<double>(MathError::division_by_zero);
    }
    return in_range(*cov / *vm);
}

auto alpha(std::span<const double> asset, std::span<const double> market, double risk_free_per_period)
    -> Result<double> {
    auto b = beta(asset, market);
    auto ma = mean(asset);
    auto mm = mean(market);
    if (!std::isfinite(risk_free_per_period)) { return make_error<double>(MathError::domain_error); }
    if (!b) { return b; }
    if (!ma) { return ma; }
    if (!mm) { return mm; }
    // Jensen's alpha: mean_asset - [rf + beta*(mean_market - rf)].
    return in_range(*ma - (risk_free_per_period + *b * (*mm - risk_free_per_period)));
}

// --- Drawdown & tail risk ---------------------------------------------------

auto max_drawdown(std::span<const double> equity_curve) -> Result<double> {
    if (equity_curve.empty() || !finite(equity_curve)) {
        return make_error<double>(MathError::domain_error);
    }
    double peak = equity_curve[0];
    double worst = 0.0;
    for (const double v : equity_curve) {
        peak = std::max(peak, v);
        if (peak > 0.0) { worst = std::max(worst, (peak - v) / peak); }
    }
    return in_range(worst);
}

auto value_at_risk_historical(std::span<const double> returns, double conf) -> Result<double> {
    if (returns.empty() || !finite(returns) || !(conf > 0.0 && conf < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> sorted(returns.begin(), returns.end());
    std::ranges::sort(sorted);
    // The ceil((1-conf)*n)-th smallest return is the VaR order statistic (consistent with the
    // CVaR tail below); report the loss as a positive number.
    const std::size_t n = sorted.size();
    const std::size_t cutoff = tail_count(conf, n);
    return -sorted.at(cutoff - 1);
}

auto conditional_var_historical(std::span<const double> returns, double conf) -> Result<double> {
    if (returns.empty() || !finite(returns) || !(conf > 0.0 && conf < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> sorted(returns.begin(), returns.end());
    std::ranges::sort(sorted);
    // Mean loss over the tail AT OR BEYOND VaR — the same ceil((1-conf)*n) cutoff as the VaR
    // order statistic, so CVaR >= VaR by construction (they share the boundary observation).
    const std::size_t n = sorted.size();
    const std::size_t cutoff = tail_count(conf, n);
    double s = 0.0;
    for (std::size_t i = 0; i < cutoff; ++i) { s += sorted[i]; }
    return in_range(-s / static_cast<double>(cutoff));  // mean loss in the tail, positive
}

// --- Portfolio optimization -------------------------------------------------

auto portfolio_return(std::span<const double> weights, std::span<const double> mean_returns)
    -> Result<double> {
    if (weights.size() != mean_returns.size() || weights.empty() || !finite(weights) ||
        !finite(mean_returns)) {
        return make_error<double>(MathError::domain_error);
    }
    double s = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i) { s += weights[i] * mean_returns[i]; }
    return in_range(s);
}

auto portfolio_variance(std::span<const double> weights, std::span<const std::vector<double>> cov)
    -> Result<double> {
    if (!is_covariance(cov) || weights.size() != cov.size() || !finite(weights)) {
        return make_error<double>(MathError::domain_error);
    }
    double s = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        for (std::size_t j = 0; j < weights.size(); ++j) { s += weights[i] * cov[i][j] * weights[j]; }
    }
    return in_range(s);
}

}  // namespace nimblecas::analytics

namespace nimblecas::analytics {

namespace {

using Covariance = std::span<const std::vector<double>>;
using Weights = std::vector<double>;

auto all_finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto within_range(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}
auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// The Cholesky factor of cov + ridge I.
auto factor_of(Covariance cov, double ridge) -> Result<RealMatrix> {
    const std::size_t n = cov.size();
    if (n > kMaxAssets) {
        return make_error<RealMatrix>(MathError::not_implemented);
    }
    const auto fits = [n](const std::vector<double>& row) { return row.size() == n && all_finite(row); };
    if (n == 0 || !(ridge >= 0.0) || !std::isfinite(ridge) || !std::ranges::all_of(cov, fits)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    RealMatrix a(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        std::ranges::copy(cov[i], a.row(i).begin());
        a.set(i, i, a.at(i, i) + ridge);
    }
    return spd_cholesky(a);
}

// z / sum(z). The sum has to be positive beyond the rounding of its terms.
auto with_sum_one(Weights z) -> Result<Weights> {
    const double total = std::ranges::fold_left(z, 0.0, std::plus{});
    const double gross = std::ranges::fold_left(z, 0.0, [](double sum, double v) { return sum + std::abs(v); });
    if (!(total > 1e-12 * gross)) {
        return make_error<Weights>(MathError::domain_error);
    }
    std::ranges::for_each(z, [total](double& w) { w /= total; });
    return all_finite(z) ? Result<Weights>{std::move(z)} : make_error<Weights>(MathError::overflow);
}

// All portfolios of the frontier are combinations of S^-1 1 and S^-1 mu.
struct Frontier {
    Weights ones;
    Weights means;
    double a;  // 1' S^-1 mu
    double b;  // mu' S^-1 mu
    double c;  // 1' S^-1 1
    double d;  // b c - a^2
};
auto frontier_of(Covariance cov, std::span<const double> mu, double ridge) -> Result<Frontier> {
    if (cov.size() <= kMaxAssets && (mu.size() != cov.size() || !all_finite(mu))) {
        return make_error<Frontier>(MathError::domain_error);
    }
    return factor_of(cov, ridge).and_then([mu](const RealMatrix& factor) {
        const std::vector<double> one(mu.size(), 1.0);
        return zip_results(cholesky_solve(factor, one), cholesky_solve(factor, mu))
            .and_then(unpacked([&](Weights ones, Weights means) {
                const double a = dot(one, means);
                const double b = dot(mu, means);
                const double c = dot(one, ones);
                const double d = b * c - a * a;
                // d is 0, up to rounding, when every mean is the same.
                return d > 1e-12 * b * c ? Result<Frontier>{Frontier{std::move(ones), std::move(means), a, b, c, d}}
                                         : make_error<Frontier>(MathError::domain_error);
            }));
    });
}
auto portfolio_at(const Frontier& f, Covariance cov, double target) -> Result<FrontierPoint> {
    const double lambda = (f.c * target - f.a) / f.d;
    const double gamma = (f.b - f.a * target) / f.d;
    Weights w = std::views::zip(f.ones, f.means) | std::views::transform([=](const auto& pair) {
                    return lambda * std::get<1>(pair) + gamma * std::get<0>(pair);
                }) |
                std::ranges::to<std::vector>();
    if (!all_finite(w)) {
        return make_error<FrontierPoint>(MathError::overflow);
    }
    return portfolio_variance(w, cov).transform([&](double variance) {
        return FrontierPoint{std::move(w), std::sqrt(std::max(variance, 0.0)), target};
    });
}

// The normal quantile of the tail 1 - conf.
auto tail_quantile(double mean_return, double std_return, double conf) -> Result<double> {
    return std::isfinite(mean_return) && std::isfinite(std_return) && std_return >= 0.0 && conf > 0.0 && conf < 1.0
               ? normal_quantile(1.0 - conf)
               : make_error<double>(MathError::domain_error);
}

}  // namespace

auto mean(std::span<const double> x) -> Result<double> { return real_mean(x); }
auto variance(std::span<const double> x, bool sample) -> Result<double> { return real_variance(x, sample ? 1 : 0); }

auto value_at_risk_gaussian(double mean_return, double std_return, double conf) -> Result<double> {
    return tail_quantile(mean_return, std_return, conf).and_then([&](double z) {
        return within_range(-(mean_return + std_return * z));
    });
}
auto conditional_var_gaussian(double mean_return, double std_return, double conf) -> Result<double> {
    return tail_quantile(mean_return, std_return, conf).and_then([&](double z) {
        const double density = std::exp(-0.5 * z * z) * std::numbers::inv_sqrtpi / std::numbers::sqrt2;
        return within_range(-mean_return + std_return * density / (1.0 - conf));
    });
}

auto min_variance_weights(Covariance cov, double ridge_lambda) -> Result<Weights> {
    return factor_of(cov, ridge_lambda)
        .and_then([](const RealMatrix& factor) { return cholesky_solve(factor, std::vector<double>(factor.rows(), 1.0)); })
        .and_then(with_sum_one);
}
auto tangency_weights(Covariance cov, std::span<const double> mean_returns, double risk_free, double ridge_lambda)
    -> Result<Weights> {
    if (cov.size() <= kMaxAssets &&
        (mean_returns.size() != cov.size() || !all_finite(mean_returns) || !std::isfinite(risk_free))) {
        return make_error<Weights>(MathError::domain_error);
    }
    const auto excess = mean_returns | std::views::transform([risk_free](double mu) { return mu - risk_free; }) |
                        std::ranges::to<std::vector>();
    return factor_of(cov, ridge_lambda)
        .and_then([&excess](const RealMatrix& factor) { return cholesky_solve(factor, excess); })
        .and_then(with_sum_one);
}
auto efficient_portfolio(Covariance cov, std::span<const double> mean_returns, double target_return, double ridge_lambda)
    -> Result<FrontierPoint> {
    if (!std::isfinite(target_return)) {
        return make_error<FrontierPoint>(MathError::domain_error);
    }
    return frontier_of(cov, mean_returns, ridge_lambda).and_then([&](const Frontier& f) {
        return portfolio_at(f, cov, target_return);
    });
}
auto efficient_frontier(Covariance cov, std::span<const double> mean_returns, int points, double ridge_lambda)
    -> Result<std::vector<FrontierPoint>> {
    using Out = std::vector<FrontierPoint>;
    if (points < 2 || mean_returns.empty()) {
        return make_error<Out>(MathError::domain_error);
    }
    if (points > kMaxFrontierPoints) {
        return make_error<Out>(MathError::not_implemented);
    }
    return frontier_of(cov, mean_returns, ridge_lambda).and_then([&](const Frontier& f) {
        const double low = f.a / f.c;
        const double high = std::max(low, std::ranges::max(mean_returns));  // short positions can bring low above every mean
        return try_transform(std::views::iota(0, points), [&](int i) {
            return portfolio_at(f, cov, low + (high - low) * static_cast<double>(i) / static_cast<double>(points - 1));
        });
    });
}

}  // namespace nimblecas::analytics
