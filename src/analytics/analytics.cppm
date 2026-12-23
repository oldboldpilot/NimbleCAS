// NimbleCAS portfolio & risk analytics — performance ratios, risk measures, optimization.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. Return series construction (simple / log), summary statistics (mean, variance,
// std, covariance/correlation matrices), performance ratios (Sharpe, Sortino, Treynor,
// information ratio, beta/alpha vs a benchmark), drawdown, value-at-risk and conditional
// VaR (expected shortfall) both historical and parametric-Gaussian, and MEAN-VARIANCE
// PORTFOLIO OPTIMIZATION (global minimum-variance and tangency/max-Sharpe portfolios in
// closed form, plus an efficient frontier by the two-fund theorem), by the Cholesky factorization of
// nimblecas.statbase. This is the MATLAB portopt/Portfolio +
// financial-ratio surface.
//
// HONESTY (config/cpp_details.txt Rule 32). This layer is NUMERICAL/STATISTICAL: every
// output is a sample estimate over the supplied series, not an exact quantity, and VaR/CVaR
// carry the usual estimation error of their sample. Failure rides the railway — an empty or
// too-short series, a mismatched pair of series, a non-positive-definite covariance (a
// singular or collinear market), or a degenerate optimizer input all return a MathError
// rather than a NaN. Ratios that would divide by a zero standard deviation return
// division_by_zero, never +/-inf dressed up as a number.

module;
#include <cassert>

export module nimblecas.analytics;

import std;
import nimblecas.core;

export namespace nimblecas::analytics {

// Annualisation policy for a ratio: multiply the numerator by `periods_per_year` and the
// denominator by its square root (the standard sqrt-of-time scaling). periods == 1 leaves
// the ratio per-period.
struct Annualisation {
    double periods_per_year{1.0};
};

// Every input must be finite (domain_error); a result that does not fit a double is overflow.
// A spread of at most 1e-14 times the size of the data is rounding and counts as no spread, so
// a ratio over a constant series is division_by_zero, not a huge number.

// --- Return series ----------------------------------------------------------
// Simple period returns r_t = P_t/P_{t-1} - 1 (needs >= 2 prices). Log returns
// ln(P_t/P_{t-1}). Non-positive prices in the log form -> domain_error.
[[nodiscard]] auto simple_returns(std::span<const double> prices) -> Result<std::vector<double>>;
[[nodiscard]] auto log_returns(std::span<const double> prices) -> Result<std::vector<double>>;

// --- Summary statistics -----------------------------------------------------
[[nodiscard]] auto mean(std::span<const double> x) -> Result<double>;
// Sample (n-1) variance/std by default; population when sample == false. mean and variance are
// real_mean and real_variance of nimblecas.statbase.
[[nodiscard]] auto variance(std::span<const double> x, bool sample = true) -> Result<double>;
[[nodiscard]] auto stddev(std::span<const double> x, bool sample = true) -> Result<double>;
[[nodiscard]] auto covariance(std::span<const double> x, std::span<const double> y,
                              bool sample = true) -> Result<double>;
[[nodiscard]] auto correlation(std::span<const double> x, std::span<const double> y)
    -> Result<double>;
// Covariance matrix of a set of return series (assets in rows, observations in columns).
[[nodiscard]] auto covariance_matrix(std::span<const std::vector<double>> series, bool sample = true)
    -> Result<std::vector<std::vector<double>>>;

// --- Performance ratios -----------------------------------------------------
// (mean(returns) - risk_free_per_period) / std(returns), optionally annualised.
[[nodiscard]] auto sharpe_ratio(std::span<const double> returns, double risk_free_per_period,
                                Annualisation ann = {}) -> Result<double>;
// Like Sharpe but the denominator is the downside deviation below `mar` (minimum acceptable
// return). Zero downside -> division_by_zero.
[[nodiscard]] auto sortino_ratio(std::span<const double> returns, double mar,
                                 Annualisation ann = {}) -> Result<double>;
// (mean(returns) - risk_free) / beta(returns, market).
[[nodiscard]] auto treynor_ratio(std::span<const double> returns, std::span<const double> market,
                                 double risk_free_per_period) -> Result<double>;
// mean(active) / std(active) where active = returns - benchmark (the tracking-error ratio).
[[nodiscard]] auto information_ratio(std::span<const double> returns,
                                     std::span<const double> benchmark) -> Result<double>;
// CAPM beta = cov(asset, market)/var(market); alpha = mean(asset) - beta*mean(market) (both
// per period; add the risk-free adjustment at the call site if desired).
[[nodiscard]] auto beta(std::span<const double> asset, std::span<const double> market)
    -> Result<double>;
[[nodiscard]] auto alpha(std::span<const double> asset, std::span<const double> market,
                         double risk_free_per_period) -> Result<double>;

// --- Drawdown & tail risk ---------------------------------------------------
// Maximum peak-to-trough fractional decline of an equity curve (a non-negative number;
// 0.2 == a 20% drawdown).
[[nodiscard]] auto max_drawdown(std::span<const double> equity_curve) -> Result<double>;
// Historical VaR at confidence `conf` (e.g. 0.95): the negated `1-conf` quantile of the
// return distribution, reported as a POSITIVE loss fraction. CVaR is the mean loss beyond it.
[[nodiscard]] auto value_at_risk_historical(std::span<const double> returns, double conf)
    -> Result<double>;
[[nodiscard]] auto conditional_var_historical(std::span<const double> returns, double conf)
    -> Result<double>;
// Parametric Gaussian VaR/CVaR from a mean and std at confidence `conf` (positive loss).
[[nodiscard]] auto value_at_risk_gaussian(double mean_return, double std_return, double conf)
    -> Result<double>;
[[nodiscard]] auto conditional_var_gaussian(double mean_return, double std_return, double conf)
    -> Result<double>;

// --- Portfolio construction & mean-variance optimization --------------------
inline constexpr std::size_t kMaxAssets = 4096;
inline constexpr int kMaxFrontierPoints = 100'000;
[[nodiscard]] auto portfolio_return(std::span<const double> weights, std::span<const double> mean_returns)
    -> Result<double>;
[[nodiscard]] auto portfolio_variance(std::span<const double> weights,
                                      std::span<const std::vector<double>> cov) -> Result<double>;
// The functions below take a covariance matrix that is symmetric and, once ridge_lambda (0 or more) is
// added to its diagonal, positive definite: domain_error otherwise, and not_implemented above kMaxAssets
// assets. A ridge makes a singular sample covariance usable. Weights sum to 1 and may be negative.
//
// The weights with the least variance: S^-1 1 / (1' S^-1 1), where S = cov + ridge_lambda I.
[[nodiscard]] auto min_variance_weights(std::span<const std::vector<double>> cov, double ridge_lambda = 0.0)
    -> Result<std::vector<double>>;
// The weights with the largest Sharpe ratio: S^-1 (mu - rf), with the sum 1. domain_error when risk_free is at or
// above the return of the portfolio with the least variance: no portfolio has the largest ratio then.
[[nodiscard]] auto tangency_weights(std::span<const std::vector<double>> cov, std::span<const double> mean_returns,
                                    double risk_free, double ridge_lambda = 0.0) -> Result<std::vector<double>>;
// A portfolio of the efficient frontier. The risk is the standard deviation for cov itself, without the ridge.
struct FrontierPoint {
    std::vector<double> weights;
    double risk{0.0};
    double ret{0.0};
};
// The portfolio with the least variance among those with the return `target_return`. domain_error when all
// means are the same: only one return can be had.
[[nodiscard]] auto efficient_portfolio(std::span<const std::vector<double>> cov, std::span<const double> mean_returns,
                                       double target_return, double ridge_lambda = 0.0) -> Result<FrontierPoint>;
// `points` portfolios, 2 to kMaxFrontierPoints (not_implemented above), with returns in equal steps from that of the
// least variance to the largest mean, or to itself when it is larger than every mean. One factorization serves all.
[[nodiscard]] auto efficient_frontier(std::span<const std::vector<double>> cov, std::span<const double> mean_returns,
                                      int points, double ridge_lambda = 0.0) -> Result<std::vector<FrontierPoint>>;

}  // namespace nimblecas::analytics

// ===========================================================================
// Implementation.
// ===========================================================================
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
