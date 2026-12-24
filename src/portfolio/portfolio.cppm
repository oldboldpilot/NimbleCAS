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
// still numerically singular (lambda == 0 on a singular Sigma), for bad shapes or entries, and without
// a service for nimblecas.port.linear_solver.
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
