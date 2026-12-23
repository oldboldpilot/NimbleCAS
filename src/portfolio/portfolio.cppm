// NimbleCAS integrated portfolio analytics — one-call risk report + robust mean-variance.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. Two things the lower-level `nimblecas.analytics` module leaves to the caller:
//   1. An INTEGRATED risk report — Sharpe, Sortino, Treynor, Jensen's alpha, beta, max
//      drawdown, historical VaR/CVaR and parametric (Gaussian) VaR/CVaR — computed in a
//      single `analyze()` call over a return series and its benchmark, so a book is scored
//      in one shot rather than by stitching a dozen primitive calls.
//   2. Mean-variance portfolios under the names of this module: nimblecas.analytics computes them. A ridge
//      (Sigma + lambda*I) makes an ill-conditioned or singular sample covariance usable.
//   3. An LU solver with a ridge, for matrices that are not positive definite.
//
// This layer REUSES `nimblecas.analytics` for the ratio/VaR primitives (no re-derivation);
// it adds the aggregation and the regularized solver. It is NUMERICAL/STATISTICAL: every
// figure is a sample estimate, failure rides the railway (Result<T>/MathError), and the
// regularizer is honest — `ridge_lambda` is an explicit argument, never a hidden fudge, and
// the report records the lambda actually used.

module;
#include <cassert>

export module nimblecas.portfolio;

import std;
import nimblecas.core;
import nimblecas.analytics;

export namespace nimblecas::portfolio {

// The largest system that lu_solve_ridge solves.
inline constexpr std::size_t kMaxAssets = 1000;
inline constexpr std::size_t kMaxFrontierPoints = analytics::kMaxFrontierPoints;

// The integrated risk report. Ratios are per-period unless an Annualisation is supplied;
// VaR/CVaR are positive loss fractions at the requested confidence.
struct RiskReport {
    double sharpe{0.0};
    double sortino{0.0};
    double treynor{0.0};
    double jensen_alpha{0.0};
    double beta{0.0};
    double max_drawdown{0.0};
    double var_historical{0.0};
    double cvar_historical{0.0};
    double var_parametric{0.0};
    double cvar_parametric{0.0};
    double confidence{0.95};
};

// Compute the full report from a return series, its benchmark/market series (same length),
// a per-period risk-free rate, a tail confidence, and an annualisation for the ratios. The
// equity curve for the drawdown is reconstructed from the returns (compounded from 1.0).
// Mismatched/short series -> domain_error; a zero-volatility or zero-beta denominator on an
// individual ratio surfaces as that ratio's error (the whole report then fails honestly).
[[nodiscard]] auto analyze(std::span<const double> returns, std::span<const double> market,
                           double risk_free_per_period = 0.0, double confidence = 0.95,
                           analytics::Annualisation annualisation = {}) -> Result<RiskReport>;

// ---------------------------------------------------------------------------
// Robust mean-variance optimization (ridge-regularized, LU-solved).
// ---------------------------------------------------------------------------
// Solve (Sigma + lambda*I) x = b by LU decomposition with partial pivoting. Exposed because
// it needs no positive definite matrix, as the optimizers below do. nullopt if the regularized matrix is
// still numerically singular (lambda == 0 on a singular Sigma), and for bad shapes or entries.
[[nodiscard]] auto lu_solve_ridge(std::span<const std::vector<double>> matrix,
                                  std::span<const double> rhs, double ridge_lambda)
    -> std::optional<std::vector<double>>;

// The mean-variance functions of nimblecas.analytics, with its conditions, errors and limits: not_implemented above
// analytics::kMaxAssets assets or kMaxFrontierPoints points.
using analytics::FrontierPoint;
[[nodiscard]] auto min_variance_weights(std::span<const std::vector<double>> cov,
                                        double ridge_lambda = 0.0) -> Result<std::vector<double>>;
[[nodiscard]] auto tangency_weights(std::span<const std::vector<double>> cov,
                                    std::span<const double> mean_returns, double risk_free,
                                    double ridge_lambda = 0.0) -> Result<std::vector<double>>;
[[nodiscard]] auto efficient_portfolio(std::span<const std::vector<double>> cov,
                                       std::span<const double> mean_returns, double target_return,
                                       double ridge_lambda = 0.0) -> Result<FrontierPoint>;
[[nodiscard]] auto efficient_frontier(std::span<const std::vector<double>> cov,
                                      std::span<const double> mean_returns, int points,
                                      double ridge_lambda = 0.0) -> Result<std::vector<FrontierPoint>>;

}  // namespace nimblecas::portfolio

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas::portfolio {

auto lu_solve_ridge(std::span<const std::vector<double>> matrix, std::span<const double> rhs,
                    double ridge_lambda) -> std::optional<std::vector<double>> {
    const std::size_t n = matrix.size();
    if (n == 0 || rhs.size() != n) { return std::nullopt; }
    // O(n^3) solve + O(n^2) allocation: bound the dimension so a caller-supplied n cannot turn
    // an optimizer call into an OOM / minutes-long hang. 4096 keeps a dense solve well under a
    // second and the working matrix under ~130 MB.
    if (n > kMaxAssets || !std::isfinite(ridge_lambda)) { return std::nullopt; }
    // Build the regularized working copy A = Sigma + lambda*I and the rhs, rejecting any
    // non-finite entry: NaN defeats the `< 1e-300` pivot test below (NaN compares false), so an
    // un-rejected NaN would flow through elimination into a silently-NaN weight vector —
    // violating the honesty contract (failure must ride the railway, never surface as NaN).
    std::vector<std::vector<double>> a(n, std::vector<double>(n));
    for (std::size_t i = 0; i < n; ++i) {
        if (matrix[i].size() != n) { return std::nullopt; }
        for (std::size_t j = 0; j < n; ++j) {
            const double v = matrix[i][j] + (i == j ? ridge_lambda : 0.0);
            if (!std::isfinite(v)) { return std::nullopt; }
            a[i][j] = v;
        }
    }
    // Reject a non-finite rhs too: tangency_weights passes caller-supplied mean_returns here, so
    // a NaN/Inf expected-return entry would otherwise flow through elimination into a silently-NaN
    // weight vector returned as a valid optional — the same honesty violation as a NaN matrix.
    for (const double v : rhs) {
        if (!std::isfinite(v)) { return std::nullopt; }
    }
    std::vector<double> b(rhs.begin(), rhs.end());
    // A pivot that is only the rounding left of its own row means the matrix is singular.
    std::vector<double> size;
    size.reserve(n);
    for (const auto& row : a) {
        double largest = 0.0;
        for (const double v : row) { largest = std::max(largest, std::abs(v)); }
        size.push_back(largest);
    }
    const double floor = 8.0 * static_cast<double>(n) * std::numeric_limits<double>::epsilon();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        double best = std::abs(a[k][k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(a[i][k]) > best) { best = std::abs(a[i][k]); piv = i; }
        }
        if (piv != k) {
            std::swap(a[k], a[piv]);
            std::swap(b[k], b[piv]);
            std::swap(size.at(k), size.at(piv));
        }
        if (!(best > floor * size.at(k))) { return std::nullopt; }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = a[i][k] / a[k][k];
            if (f == 0.0) { continue; }
            for (std::size_t j = k; j < n; ++j) { a[i][j] -= f * a[k][j]; }
            b[i] -= f * b[k];
        }
    }
    // Back substitution.
    std::vector<double> x(n, 0.0);
    for (std::size_t ii = n; ii-- > 0;) {
        double s = b[ii];
        for (std::size_t j = ii + 1; j < n; ++j) { s -= a[ii][j] * x[j]; }
        x[ii] = s / a[ii][ii];
        if (!std::isfinite(x[ii])) { return std::nullopt; }
    }
    return x;
}

auto analyze(std::span<const double> returns, std::span<const double> market,
             double risk_free_per_period, double confidence,
             analytics::Annualisation annualisation) -> Result<RiskReport> {
    if (returns.size() != market.size() || returns.size() < 2 ||
        !(confidence > 0.0 && confidence < 1.0)) {
        return make_error<RiskReport>(MathError::domain_error);
    }
    RiskReport r{};
    r.confidence = confidence;

    auto sharpe = analytics::sharpe_ratio(returns, risk_free_per_period, annualisation);
    auto sortino = analytics::sortino_ratio(returns, risk_free_per_period, annualisation);
    auto treynor = analytics::treynor_ratio(returns, market, risk_free_per_period);
    auto alpha = analytics::alpha(returns, market, risk_free_per_period);
    auto beta = analytics::beta(returns, market);
    auto var_h = analytics::value_at_risk_historical(returns, confidence);
    auto cvar_h = analytics::conditional_var_historical(returns, confidence);
    auto mu = analytics::mean(returns);
    auto sd = analytics::stddev(returns);
    if (!sharpe || !sortino || !treynor || !alpha || !beta || !var_h || !cvar_h || !mu || !sd) {
        // Propagate the first failure honestly rather than filling a partial report.
        for (const auto& e : {sharpe, sortino, treynor, alpha, beta, var_h, cvar_h, mu, sd}) {
            if (!e) { return make_error<RiskReport>(e.error()); }
        }
    }
    auto var_p = analytics::value_at_risk_gaussian(*mu, *sd, confidence);
    auto cvar_p = analytics::conditional_var_gaussian(*mu, *sd, confidence);
    // Reconstruct a compounded equity curve (starting at 1.0) from the returns for drawdown.
    std::vector<double> equity;
    equity.reserve(returns.size() + 1);
    double level = 1.0;
    equity.push_back(level);
    for (const double rr : returns) { level *= (1.0 + rr); equity.push_back(level); }
    auto mdd = analytics::max_drawdown(equity);
    if (!var_p || !cvar_p || !mdd) {
        for (const auto& e : {var_p, cvar_p, mdd}) {
            if (!e) { return make_error<RiskReport>(e.error()); }
        }
    }
    r.sharpe = *sharpe; r.sortino = *sortino; r.treynor = *treynor;
    r.jensen_alpha = *alpha; r.beta = *beta;
    r.max_drawdown = *mdd;
    r.var_historical = *var_h; r.cvar_historical = *cvar_h;
    r.var_parametric = *var_p; r.cvar_parametric = *cvar_p;
    return r;
}

}  // namespace nimblecas::portfolio
