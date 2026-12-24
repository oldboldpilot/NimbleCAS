// The implementation of nimblecas.statinfer.
// @author Olumuyiwa Oluwasanmi

module nimblecas.statinfer;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.stats;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

using Values = std::vector<Rational>;

[[nodiscard]] auto product(const Matrix& a, std::span<const Rational> v) -> Result<Matrix> {
    return matrix_of(v.size(), 1, [&](std::size_t i, std::size_t) { return v[i]; }).and_then([&](const Matrix& column) { return a.multiply(column); });
}

// The normal equations gram beta = right.
struct Normal {
    Matrix gram;
    Matrix right;

    // domain_error for a singular matrix.
    [[nodiscard]] auto solve() const -> Result<Values> {
        return gram.solve(right).transform([](const Matrix& beta) { return column_of(beta, 0); });
    }
};

// X^T Z and X^T v; Z is X, or X with weights for its rows.
[[nodiscard]] auto normal_equations(const Matrix& x, const Matrix& z, std::span<const Rational> v) -> Result<Normal> {
    return x.transpose().and_then([&](const Matrix& xt) {
        return zip_results(xt.multiply(z), product(xt, v)).transform(unpacked([](Matrix gram, Matrix right) { return Normal{std::move(gram), std::move(right)}; }));
    });
}

// The length has to be the number of the observations.
[[nodiscard]] auto fits(const Matrix& x, std::span<const Rational> v) -> bool { return v.size() == x.rows(); }

// The sum of the squares of what the fit leaves over.
[[nodiscard]] auto residual_sum(const Matrix& x, std::span<const Rational> y, std::span<const Rational> beta) -> Result<Rational> {
    return predict(x, beta).and_then([&](const Values& fitted) { return squared_distance(y, fitted); });
}

}  // namespace

auto ols(const Matrix& X, std::span<const Rational> y) -> Result<std::vector<Rational>> {
    return fits(X, y) ? normal_equations(X, X, y).and_then([](const Normal& n) { return n.solve(); }) : make_error<Values>(MathError::domain_error);
}

auto ridge(const Matrix& X, std::span<const Rational> y, const Rational& lambda)
    -> Result<std::vector<Rational>> {
    if (!fits(X, y) || lambda.numerator() < 0) {
        return make_error<Values>(MathError::domain_error);
    }
    return normal_equations(X, X, y).and_then([&](const Normal& n) {
        return (n.gram + Matrix::identity(X.cols()).scale(lambda)).and_then([&](const Matrix& penalised) { return Normal{penalised, n.right}.solve(); });
    });
}

auto weighted_ols(const Matrix& X, std::span<const Rational> y, std::span<const Rational> weights)
    -> Result<std::vector<Rational>> {
    if (!fits(X, y) || !fits(X, weights) || std::ranges::any_of(weights, [](const Rational& w) { return w.numerator() < 0; })) {
        return make_error<Values>(MathError::domain_error);
    }
    // X^T W X beta = X^T W y
    return matrix_of(X.rows(), X.cols(), [&](std::size_t i, std::size_t j) { return weights[i].multiply(X.at(i, j)); }).and_then([&](const Matrix& wx) {
        return try_transform(std::views::zip(weights, y), [](const auto& pair) { return std::get<0>(pair).multiply(std::get<1>(pair)); })
            .and_then([&](const Values& wy) { return normal_equations(X, wx, wy); })
            .and_then([](const Normal& n) { return n.solve(); });
    });
}

auto predict(const Matrix& X, std::span<const Rational> beta) -> Result<std::vector<Rational>> {
    return beta.size() == X.cols() ? product(X, beta).transform([](const Matrix& fitted) { return fitted.rows() == 0 ? Values{} : column_of(fitted, 0); })
                                   : make_error<Values>(MathError::domain_error);
}

auto r_squared(const Matrix& X, std::span<const Rational> y, std::span<const Rational> beta)
    -> Result<Rational> {
    if (!fits(X, y)) {
        return make_error<Rational>(MathError::domain_error);
    }
    return residual_sum(X, y, beta).and_then([&](const Rational& left) {
        return mean(y).and_then([&](const Rational& m) { return squared_distance(y, std::views::repeat(m)); }).and_then([&](const Rational& total) {
            // Undefined for a constant response.
            return total.is_zero() ? make_error<Rational>(MathError::domain_error) : Rational::from_int(1) - left.divide(total);
        });
    });
}

auto coefficient_covariance(const Matrix& X, std::span<const Rational> y) -> Result<Matrix> {
    const std::size_t m = X.rows();
    const std::size_t n = X.cols();
    if (!fits(X, y) || m <= n) {
        return make_error<Matrix>(MathError::domain_error);
    }
    // sigma^2 (X^T X)^-1 with the unbiased variance sigma^2 of the residuals.
    return ols(X, y)
        .and_then([&](const Values& beta) { return residual_sum(X, y, beta); })
        .and_then([&](const Rational& left) { return left.divide(Rational::from_int(static_cast<std::int64_t>(m - n))); })
        .and_then([&](const Rational& sigma2) {
            return X.transpose().and_then([&](const Matrix& xt) { return xt.multiply(X); }).and_then([](const Matrix& gram) { return gram.inverse(); }).and_then([&](const Matrix& inverse) {
                return inverse.scale(sigma2);
            });
        });
}

auto method_of_moments(const Rational& sample_mean, const Rational& a, const Rational& b,
                       const Rational& c, const Rational& d) -> Result<Rational> {
    // m = (a t + b) / (c t + d) gives t (m c - a) = b - m d.
    const auto nonzero = [](const Rational& r) { return r.is_zero() ? make_error<Rational>(MathError::domain_error) : Result<Rational>{r}; };
    return (sample_mean.multiply(c) - a)
        .and_then(nonzero)
        .and_then([&](const Rational& below) { return (b - sample_mean.multiply(d)) / below; })
        // The mean of the model has to be defined at t.
        .and_then([&](const Rational& t) { return (c.multiply(t) + d).and_then(nonzero).transform([&](const Rational&) { return t; }); });
}

}  // namespace nimblecas
