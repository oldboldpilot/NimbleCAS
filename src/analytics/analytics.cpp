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
