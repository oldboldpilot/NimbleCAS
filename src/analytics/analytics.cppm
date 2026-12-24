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
