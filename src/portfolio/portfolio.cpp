// The mean-variance functions of nimblecas.portfolio, which nimblecas.analytics computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.portfolio;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.analytics;
import nimblecas.plugin;
import nimblecas.port.linear_solver;

namespace nimblecas::portfolio {

auto lu_solve_ridge(std::span<const std::vector<double>> matrix, std::span<const double> rhs, double ridge_lambda)
    -> std::optional<std::vector<double>> {
    const std::size_t n = matrix.size();
    const bool square = std::ranges::all_of(matrix, [n](const std::vector<double>& row) { return row.size() == n; });
    // The bound keeps a dense solve under a second, and the matrix near 130 MB.
    if (n == 0 || n > kMaxAssets || rhs.size() != n || !square) {
        return std::nullopt;
    }
    auto entries = matrix | std::views::join | std::ranges::to<std::vector>();
    for (double& v : entries | std::views::stride(n + 1)) {
        v += ridge_lambda;
    }
    const auto x = service<ports::ILinearSolver>()
                       .and_then([&](const std::shared_ptr<ports::ILinearSolver>& linear) { return linear->solve(entries, rhs); })
                       .and_then(&ports::LinearSolution::unless_singular);
    return x.transform([](const std::vector<double>& v) { return std::optional{v}; }).value_or(std::nullopt);
}

auto analyze(std::span<const double> returns, std::span<const double> market,
             double risk_free_per_period, double confidence,
             analytics::Annualisation annualisation) -> Result<RiskReport> {
    if (returns.size() != market.size() || returns.size() < 2 ||
        !(confidence > 0.0 && confidence < 1.0)) {
        return make_error<RiskReport>(MathError::domain_error);
    }
    // The equity curve that starts at 1 and compounds the returns, for the drawdown.
    std::vector<double> equity{1.0};
    equity.reserve(returns.size() + 1);
    for (const double rr : returns) { equity.push_back(equity.back() * (1.0 + rr)); }

    return zip_results(analytics::sharpe_ratio(returns, risk_free_per_period, annualisation),
                       analytics::sortino_ratio(returns, risk_free_per_period, annualisation),
                       analytics::treynor_ratio(returns, market, risk_free_per_period),
                       analytics::alpha(returns, market, risk_free_per_period), analytics::beta(returns, market),
                       analytics::value_at_risk_historical(returns, confidence),
                       analytics::conditional_var_historical(returns, confidence), analytics::mean(returns), analytics::stddev(returns))
        .and_then(unpacked([&](double sharpe, double sortino, double treynor, double alpha, double beta, double var_h, double cvar_h, double mu, double sd) {
            return zip_results(analytics::value_at_risk_gaussian(mu, sd, confidence), analytics::conditional_var_gaussian(mu, sd, confidence),
                               analytics::max_drawdown(equity))
                .transform(unpacked([&](double var_p, double cvar_p, double mdd) {
                    RiskReport r{};
                    r.confidence = confidence;
                    r.sharpe = sharpe; r.sortino = sortino; r.treynor = treynor;
                    r.jensen_alpha = alpha; r.beta = beta;
                    r.max_drawdown = mdd;
                    r.var_historical = var_h; r.cvar_historical = cvar_h;
                    r.var_parametric = var_p; r.cvar_parametric = cvar_p;
                    return r;
                }));
        }));
}

auto min_variance_weights(std::span<const std::vector<double>> cov, double ridge_lambda) -> Result<std::vector<double>> {
    return analytics::min_variance_weights(cov, ridge_lambda);
}
auto tangency_weights(std::span<const std::vector<double>> cov, std::span<const double> mean_returns, double risk_free,
                      double ridge_lambda) -> Result<std::vector<double>> {
    return analytics::tangency_weights(cov, mean_returns, risk_free, ridge_lambda);
}
auto efficient_portfolio(std::span<const std::vector<double>> cov, std::span<const double> mean_returns,
                         double target_return, double ridge_lambda) -> Result<FrontierPoint> {
    return analytics::efficient_portfolio(cov, mean_returns, target_return, ridge_lambda);
}
auto efficient_frontier(std::span<const std::vector<double>> cov, std::span<const double> mean_returns, int points,
                        double ridge_lambda) -> Result<std::vector<FrontierPoint>> {
    return analytics::efficient_frontier(cov, mean_returns, points, ridge_lambda);
}

}  // namespace nimblecas::portfolio
