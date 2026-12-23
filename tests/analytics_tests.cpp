// Tests for nimblecas.analytics: portfolio & risk analytics.
// @author Olumuyiwa Oluwasanmi
//
// Numerical/statistical layer checked against hand-computed statistics and the closed-form
// optima: returns, mean/variance/covariance/correlation on tiny exact series; Sharpe/beta/
// alpha/drawdown on constructed inputs; historical and Gaussian VaR/CVaR at known quantiles;
// and the mean-variance optima (min-variance weights proportional to inverse variances,
// tangency weights, fully-invested frontier points) via the internal Cholesky solve.

import std;
import nimblecas.core;
import nimblecas.analytics;
import nimblecas.testing;

using namespace nimblecas::analytics;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {
[[nodiscard]] auto close(double a, double b, double tol = 1e-9) -> bool { return std::abs(a - b) < tol; }
// NaN for an error, so that a comparison with it fails and is reported.
[[nodiscard]] auto ok(const nimblecas::Result<double>& r) -> double {
    return r.value_or(std::numeric_limits<double>::quiet_NaN());
}
}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.analytics")
        .test("returns and summary statistics",
              [](TestContext& t) {
                  const std::array<double, 3> px{100.0, 110.0, 121.0};
                  const auto r = simple_returns(px).value_or(std::vector<double>{});
                  t.expect(r.size() == 2 && close(r[0], 0.10) && close(r[1], 0.10),
                           "simple returns of 100,110,121 == [0.1,0.1]");
                  const std::array<double, 3> x{1.0, 2.0, 3.0};
                  t.expect(close(ok(mean(x)), 2.0), "mean == 2");
                  t.expect(close(ok(variance(x)), 1.0), "sample variance == 1");
                  t.expect(close(ok(stddev(x)), 1.0), "sample std == 1");
                  const std::array<double, 3> y{3.0, 2.0, 1.0};
                  t.expect(close(ok(covariance(x, y)), -1.0), "cov(asc,desc) == -1");
                  t.expect(close(ok(correlation(x, y)), -1.0), "corr(asc,desc) == -1");
                  t.expect(close(ok(correlation(x, x)), 1.0), "corr(x,x) == 1");
              })
        .test("performance ratios",
              [](TestContext& t) {
                  const std::array<double, 3> ret{0.01, 0.02, 0.03};
                  // mean 0.02, sample std 0.01 -> Sharpe (rf 0) == 2.
                  t.expect(close(ok(sharpe_ratio(ret, 0.0)), 2.0), "Sharpe == 2");
                  // Annualising by 4 scales by sqrt(4) == 2 -> 4.
                  t.expect(close(ok(sharpe_ratio(ret, 0.0, Annualisation{4.0})), 4.0),
                           "annualised Sharpe == 4");
                  const std::array<double, 3> mkt{0.01, 0.02, 0.03};
                  t.expect(close(ok(beta(ret, mkt)), 1.0), "beta(x,x) == 1");
                  t.expect(close(ok(alpha(ret, mkt, 0.005)), 0.0, 1e-12),
                           "alpha(x,x) == 0");
              })
        .test("drawdown and value-at-risk",
              [](TestContext& t) {
                  const std::array<double, 4> eq{100.0, 120.0, 90.0, 110.0};
                  t.expect(close(ok(max_drawdown(eq)), 0.25), "max drawdown == 25%");
                  const std::array<double, 5> ret{-0.05, -0.02, 0.0, 0.01, 0.03};
                  t.expect(close(ok(value_at_risk_historical(ret, 0.95)), 0.05),
                           "hist VaR95 == 0.05 (worst return)");
                  t.expect(close(ok(conditional_var_historical(ret, 0.95)), 0.05),
                           "hist CVaR95 == 0.05");
                  // Gaussian VaR at 95% of a standard normal is the 1.6449 quantile.
                  t.expect(close(ok(value_at_risk_gaussian(0.0, 1.0, 0.95)), 1.6448536, 1e-5),
                           "Gaussian VaR95 == 1.6449");
                  // Regression (M2): CVaR >= VaR by construction (shared tail cutoff). On a
                  // 10-point series at 90%, cutoff = ceil(0.1*10) = 1 -> VaR = worst loss.
                  const std::array<double, 10> r10{-0.08, -0.05, -0.03, -0.01, 0.0,
                                                   0.01, 0.02, 0.02, 0.03, 0.05};
                  const double v = ok(value_at_risk_historical(r10, 0.90));
                  const double cv = ok(conditional_var_historical(r10, 0.90));
                  t.expect(close(v, 0.08) && close(cv, 0.08), "10-pt VaR90/CVaR90 == 0.08");
                  t.expect(cv >= v - 1e-12, "CVaR >= VaR (consistent tail)");
              })
        .test("mean-variance optimization closed forms",
              [](TestContext& t) {
                  // Diagonal covariance: min-variance weights are proportional to 1/variance.
                  const std::vector<std::vector<double>> cov{{0.04, 0.0}, {0.0, 0.09}};
                  const auto w = min_variance_weights(cov).value_or(std::vector<double>(2, 0.0));
                  const double sum = w[0] + w[1];
                  t.expect(close(sum, 1.0), "min-var weights sum to 1");
                  // 1/0.04 : 1/0.09 == 25 : 11.111 -> 0.6923, 0.3077.
                  t.expect(close(w[0], 25.0 / (25.0 + 100.0 / 9.0), 1e-9), "min-var w0 == 0.6923");
                  // Equal variances + equal means -> tangency splits 50/50.
                  const std::vector<std::vector<double>> cov2{{0.04, 0.0}, {0.0, 0.04}};
                  const std::array<double, 2> mu{0.10, 0.10};
                  const auto tw = tangency_weights(cov2, mu, 0.02).value_or(std::vector<double>(2, 0.0));
                  t.expect(close(tw[0], 0.5) && close(tw[1], 0.5), "tangency 50/50");
                  // portfolio variance of a 50/50 diagonal book == 0.02.
                  const std::array<double, 2> half{0.5, 0.5};
                  t.expect(close(ok(portfolio_variance(half, cov2)), 0.02),
                           "portfolio variance == 0.02");
                  // A frontier point achieves its target return and sums to 1. (Distinct means
                  // are required — equal means make the frontier determinant degenerate, which
                  // efficient_portfolio honestly reports as an error rather than guessing.)
                  const std::array<double, 2> mu2{0.08, 0.12};
                  const auto pt = efficient_portfolio(cov2, mu2, 0.10)
                                      .value_or(nimblecas::analytics::FrontierPoint{{0.0, 0.0}});
                  t.expect(close(pt.ret, 0.10), "frontier point return == target");
                  t.expect(close(pt.weights[0] + pt.weights[1], 1.0), "frontier weights sum to 1");
                  // Equal means -> degenerate frontier -> honest error, not a bogus portfolio.
                  t.expect(!efficient_portfolio(cov2, mu, 0.10).has_value(),
                           "degenerate (equal-mean) frontier -> error");
                  // Non-PD covariance is refused, not silently solved.
                  const std::vector<std::vector<double>> bad{{0.0, 0.0}, {0.0, 0.0}};
                  t.expect(!min_variance_weights(bad).has_value(), "singular cov -> error");
              })
        .test("no number where there is none",
              [](TestContext& t) {
                  using nimblecas::MathError;
                  const std::array<double, 3> flat{0.1, 0.1, 0.1};
                  t.expect(sharpe_ratio(flat, 0.0) ==
                               std::unexpected(MathError::division_by_zero),
                           "a constant series has no Sharpe ratio");
                  // ceil((1 - 0.95) * 20) is 1, though 20 * (1 - 0.95) rounds above 1.
                  std::vector<double> twenty(20, 0.01);
                  twenty.front() = -0.5;
                  t.expect(close(ok(conditional_var_historical(twenty, 0.95)), 0.5),
                           "the worst of twenty");
                  const std::vector<std::vector<double>> cov{{0.04, 0.0}, {0.0, 0.04}};
                  const std::array<double, 2> mu{0.01, 0.02};
                  t.expect(tangency_weights(cov, mu, 0.10) ==
                               std::unexpected(MathError::domain_error),
                           "no tangency portfolio above the minimum-variance return");
                  const std::array<double, 2> huge{1e308, 1e308};
                  t.expect(close(ok(mean(huge)) / 1e308, 1.0), "a mean whose sum overflows");
              })
        .test("efficient frontier is monotone in return",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> cov{{0.04, 0.01}, {0.01, 0.09}};
                  const std::array<double, 2> mu{0.08, 0.12};
                  const auto ef = efficient_frontier(cov, mu, 5)
                                      .value_or(std::vector<nimblecas::analytics::FrontierPoint>{});
                  t.expect(ef.size() == 5, "frontier has 5 points");
                  bool monotone = true;
                  for (std::size_t i = 1; i < ef.size(); ++i) {
                      if (ef[i].ret < ef[i - 1].ret - 1e-12) { monotone = false; }
                  }
                  t.expect(monotone, "frontier returns non-decreasing");
              })
        .test("frontier_with_a_ridge",
              [](TestContext& t) {
                  // Two uncorrelated assets with variances 1 and 3; with the ridge 1 they are 2 and 4: weights 2/3, 1/3.
                  const std::vector<std::vector<double>> cov{{1.0, 0.0}, {0.0, 3.0}};
                  const std::vector<double> mu{0.1, 0.4};
                  t.expect_that(nimblecas::analytics::min_variance_weights(cov, 1.0),
                                [](const auto& w) { return std::abs(w.at(0) - 2.0 / 3.0) < 1e-15 && std::abs(w.at(1) - 1.0 / 3.0) < 1e-15; },
                                "the ridge changes the weights");
                  t.expect_error(nimblecas::analytics::min_variance_weights(cov, -1.0), nimblecas::MathError::domain_error, "a negative ridge");
                  // From the return (2 * 0.1 + 0.4) / 3 = 0.2 of the least variance to 0.4, all in the second asset.
                  t.expect_that(nimblecas::analytics::efficient_frontier(cov, mu, 3, 1.0), [](const auto& points) {
                                    return points.size() == 3 && std::abs(points.front().ret - 0.2) < 1e-15 &&
                                           std::abs(points.back().ret - 0.4) < 1e-15 && std::abs(points.back().weights.at(1) - 1.0) < 1e-14 &&
                                           std::abs(points.back().risk - std::sqrt(3.0)) < 1e-14;
                                }, "a frontier of three points");
              })
        .run();
}
