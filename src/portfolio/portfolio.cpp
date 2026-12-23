// The mean-variance functions of nimblecas.portfolio, which nimblecas.analytics computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.portfolio;

import std;
import nimblecas.core;
import nimblecas.analytics;

namespace nimblecas::portfolio {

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
