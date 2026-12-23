// Gaussian processes and their covariance functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.rng;
import :tools;

namespace nimblecas {

namespace {

using Values = std::vector<double>;

auto stationary_kernel(double amplitude, double length, std::function<double(double)> shape) -> Result<CovarianceFunction> {
    return require(positive(amplitude) && positive(length))
        .and_then([&] { return require(std::isfinite(amplitude * amplitude), MathError::overflow); })
        .transform([&]() -> CovarianceFunction {
        return [square = amplitude * amplitude, length, shape = std::move(shape)](double s, double t) {
            return square * shape(std::abs(s - t) / length);
        };
    });
}

// The lower triangle of a Cholesky factor, row by row.
using Triangle = std::vector<Values>;

auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::ranges::fold_left(std::views::zip_transform(std::multiplies<>{}, a, b), 0.0, std::plus<>{});
}
// L x = b.
auto forward(const Triangle& factor, std::span<const double> b) -> Values {
    Values x;
    for (const auto& [row, right] : std::views::zip(factor, b)) {
        x.push_back((right - dot(std::span{row}.first(x.size()), x)) / row.back());
    }
    return x;
}
// The next row of the factor of a matrix from its row up to the diagonal.
auto extend(Triangle& factor, const Values& row) -> Result<void> {
    Values next = forward(factor, std::span{row}.first(row.size() - 1));
    const double rest = row.back() - dot(next, next);
    if (!(rest > 1e-15 * row.back()) || std::isinf(rest)) {
        return make_error<void>(MathError::domain_error);
    }
    next.push_back(std::sqrt(rest));
    factor.push_back(std::move(next));
    return {};
}

// What the values at some times say about the others.
struct Evidence {
    RealFunction mean;
    CovarianceFunction covariance;
    Values times;
    Triangle factor;
    Values scores;  // the factor's inverse times the residuals

    [[nodiscard]] auto reduced(double t) const -> Values {
        const Values row = times | std::views::transform([&](double u) { return covariance(t, u); }) | std::ranges::to<Values>();
        return forward(factor, row);
    }
};

}  // namespace

auto squared_exponential_covariance(double amplitude, double length) -> Result<CovarianceFunction> {
    return stationary_kernel(amplitude, length, [](double d) { return std::exp(-0.5 * d * d); });
}
auto matern_covariance(double amplitude, double length, int derivatives) -> Result<CovarianceFunction> {
    return require(derivatives >= 0 && derivatives <= 2).and_then([&] {
        return stationary_kernel(amplitude, length, [derivatives](double d) {
            const double s = std::sqrt(2.0 * derivatives + 1.0) * d;
            const double polynomial = derivatives == 0 ? 1.0 : (derivatives == 1 ? 1.0 + s : 1.0 + s + s * s / 3.0);
            return s > 745.0 ? 0.0 : polynomial * std::exp(-s);
        });
    });
}
auto rational_quadratic_covariance(double amplitude, double length, double a) -> Result<CovarianceFunction> {
    return require(positive(a)).and_then([&] {
        return stationary_kernel(amplitude, length, [a](double d) { return std::exp(-a * std::log1p(0.5 * d * d / a)); });
    });
}
auto periodic_covariance(double amplitude, double length, double period) -> Result<CovarianceFunction> {
    return require(positive(period)).and_then([&] {
        return stationary_kernel(amplitude, 1.0, [length, period](double d) {
            const double s = std::sin(kPi * std::remainder(d, period) / period) / length;
            return std::exp(-2.0 * s * s);
        });
    }).and_then([&](CovarianceFunction k) { return require(positive(length)).transform([&] { return std::move(k); }); });
}
auto fractional_brownian_covariance(double hurst) -> Result<CovarianceFunction> {
    return require(hurst > 0.0 && hurst < 1.0).transform([&]() -> CovarianceFunction {
        return [h = 2.0 * hurst](double s, double t) {
            return s >= 0.0 && t >= 0.0 ? 0.5 * (std::pow(s, h) + std::pow(t, h) - std::pow(std::abs(s - t), h)) : kNan;
        };
    });
}

auto GaussianProcess::make(RealFunction mean, CovarianceFunction covariance) -> Result<GaussianProcess> {
    return require(mean && covariance).transform([&] { return GaussianProcess{std::move(mean), std::move(covariance)}; });
}
auto GaussianProcess::joint(std::span<const double> times) const -> Result<MultivariateNormal> {
    return require(!times.empty() && std::ranges::all_of(times, [](double t) { return std::isfinite(t); }))
        .and_then([&] { return require(times.size() <= 1000, MathError::not_implemented); })
        .and_then([&] {
            std::vector<Values> matrix;
            for (const double s : times) {
                matrix.push_back(times | std::views::transform([&](double t) { return s <= t ? covariance_(s, t) : covariance_(t, s); }) |
                                 std::ranges::to<Values>());
            }
            return MultivariateNormal::make(times | std::views::transform(mean_) | std::ranges::to<Values>(), std::move(matrix));
        });
}
auto GaussianProcess::given(std::span<const double> times, std::span<const double> values, double noise_variance) const
    -> Result<GaussianProcess> {
    return require(times.size() == values.size() && !times.empty() && not_negative(noise_variance) &&
                   std::ranges::all_of(times, [](double t) { return std::isfinite(t); }) &&
                   std::ranges::all_of(values, [](double v) { return std::isfinite(v); }))
        .and_then([&] { return require(times.size() <= 1000, MathError::not_implemented); })
        .and_then([&]() -> Result<GaussianProcess> {
            auto known = std::make_shared<Evidence>(mean_, covariance_, Values(times.begin(), times.end()), Triangle{}, Values{});
            for (std::size_t n = 1; n <= times.size(); ++n) {
                Values row = times.first(n) | std::views::transform([&](double u) { return covariance_(times.first(n).back(), u); }) |
                             std::ranges::to<Values>();
                row.back() += noise_variance;
                if (const auto added = extend(known->factor, row); !added) {
                    return added.transform([&] { return *this; });
                }
            }
            const Values residuals =
                std::views::zip_transform([&](double t, double v) { return v - mean_(t); }, times, values) | std::ranges::to<Values>();
            known->scores = forward(known->factor, residuals);
            const std::shared_ptr<const Evidence> fixed = std::move(known);
            return GaussianProcess{
                [fixed](double t) { return fixed->mean(t) + dot(fixed->reduced(t), fixed->scores); },
                [fixed](double s, double t) { return fixed->covariance(s, t) - dot(fixed->reduced(s), fixed->reduced(t)); }};
        });
}
auto GaussianProcess::at(double t) const -> Result<GaussianPrediction> {
    return require(std::isfinite(t)).and_then([&] {
        return finite(mean_(t)).and_then([&](double mean) {
            return finite(covariance_(t, t)).transform([&](double v) { return GaussianPrediction{mean, std::max(v, 0.0)}; });
        });
    }).transform_error([](MathError) { return MathError::domain_error; });
}
auto GaussianProcess::covariance(double s, double t) const -> Result<double> {
    return require(std::isfinite(s) && std::isfinite(t)).and_then([&] {
        return finite(covariance_(s, t));
    }).transform_error([](MathError) { return MathError::domain_error; });
}
auto GaussianProcess::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return joint(times).transform([&](const MultivariateNormal& law) { return law.sample(rng); });
}

}  // namespace nimblecas
