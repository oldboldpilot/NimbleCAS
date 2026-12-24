// The implementation of nimblecas.hyptest.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hyptest;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.stats;
import nimblecas.statinfer;
import nimblecas.probdist;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

using Sample = std::span<const Rational>;
using Values = std::vector<Rational>;

[[nodiscard]] auto count_of(std::size_t n) -> Rational { return Rational::from_int(static_cast<std::int64_t>(n)); }
[[nodiscard]] auto one() -> Rational { return Rational::from_int(1); }
[[nodiscard]] auto square(const Rational& a) -> Result<Rational> { return a.multiply(a); }

[[nodiscard]] auto domain() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
// x, which must not be 0: a domain_error otherwise.
[[nodiscard]] auto nonzero(const Rational& x) -> Result<Rational> { return x.is_zero() ? Result<Rational>{domain()} : Result<Rational>{x}; }

// (x - y)^2
[[nodiscard]] auto squared_difference(const Rational& x, const Rational& y) -> Result<Rational> { return x.subtract(y).and_then(square); }

// n (mean - center)^2 / spread
[[nodiscard]] auto scaled_deviation(Sample data, const Rational& center, const Rational& spread) -> Result<Rational> {
    return mean(data).and_then([&](const Rational& m) { return count_of(data.size()) * squared_difference(m, center) / spread; });
}

[[nodiscard]] auto statistic(const Result<Rational>& value, std::int64_t df1, std::optional<std::int64_t> df2 = std::nullopt) -> Result<TestStatistic> {
    return value.transform([&](const Rational& v) { return TestStatistic{.value = v, .df1 = df1, .df2 = df2}; });
}

// The sum of (observed - expected)^2 / expected.
[[nodiscard]] auto chi_squared(Sample observed, Sample expected) -> Result<Rational> {
    return try_fold(std::views::zip(observed, expected), Rational{}, [](const Rational& sum, const auto& pair) {
        const auto& [o, e] = pair;
        return e.numerator() > 0 ? sum + squared_difference(o, e) / e : Result<Rational>{domain()};
    });
}

// --- Expressions ---

[[nodiscard]] auto sym(std::string name) -> Expr {
    return Expr::symbol(std::move(name));
}
[[nodiscard]] auto intg(std::int64_t v) -> Expr {
    return Expr::integer(v);
}
[[nodiscard]] auto ln(const Expr& e) -> Expr {
    return Expr::apply("ln", {e});
}
[[nodiscard]] auto negate_expr(const Expr& e) -> Expr {
    return Expr::product({Expr::integer(-1), e});
}
[[nodiscard]] auto inv(const Expr& e) -> Expr {
    return Expr::power(e, Expr::integer(-1));
}
[[nodiscard]] auto one_minus(const Expr& e) -> Expr {
    return Expr::sum({Expr::integer(1), negate_expr(e)});
}

// The score is the derivative of the log-likelihood, computed and not typed in.
[[nodiscard]] auto make_model(std::string parameter, Expr log_likelihood, Expr mle,
                              Expr fisher) -> Result<MleModel> {
    return differentiate(log_likelihood, parameter).transform([&](Expr score) {
        return MleModel{.parameter = std::move(parameter),
                        .log_likelihood = std::move(log_likelihood),
                        .score = std::move(score),
                        .mle = std::move(mle),
                        .fisher_information = std::move(fisher)};
    });
}

[[nodiscard]] auto reciprocal_mean(Sample data) -> Result<Rational> {
    return mean(data).and_then(nonzero).and_then([](const Rational& m) { return one().divide(m); });
}

}  // namespace

// --- Test statistics -----------------------------------------------------------

auto one_sample_t_squared(std::span<const Rational> data, const Rational& mu0)
    -> Result<TestStatistic> {
    if (data.size() < 2) {
        return domain();
    }
    return statistic(variance(data, true).and_then(nonzero).and_then([&](const Rational& s2) { return scaled_deviation(data, mu0, s2); }), std::ssize(data) - 1);
}

auto two_sample_t_squared(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic> {
    if (x.size() < 2 || y.size() < 2) {
        return domain();
    }
    const std::int64_t df = std::ssize(x) + std::ssize(y) - 2;
    const auto weighted = [](Sample s) { return count_of(s.size() - 1) * variance(s, true); };
    const auto pooled = ((weighted(x) + weighted(y)) / Rational::from_int(df)).and_then(nonzero);
    // The square of the standard error of the difference of the means.
    const auto error2 = pooled * (one().divide(count_of(x.size())) + one().divide(count_of(y.size())));
    return statistic(error2.and_then([&](const Rational& e) { return (mean(x) - mean(y)).and_then(square) / e; }), df);
}

auto paired_t_squared(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic> {
    if (x.size() != y.size()) {
        return domain();
    }
    return try_transform(std::views::zip(x, y), [](const auto& pair) { return std::get<0>(pair).subtract(std::get<1>(pair)); }).and_then([](const Values& d) {
        return one_sample_t_squared(d, Rational{});
    });
}

auto z_squared(std::span<const Rational> data, const Rational& mu0, const Rational& pop_variance)
    -> Result<TestStatistic> {
    if (data.empty() || pop_variance.numerator() <= 0) {
        return domain();
    }
    return statistic(scaled_deviation(data, mu0, pop_variance), 1);
}

auto chi_squared_goodness_of_fit(std::span<const Rational> observed,
                                 std::span<const Rational> expected) -> Result<TestStatistic> {
    if (observed.size() != expected.size() || observed.size() < 2) {
        return domain();
    }
    return statistic(chi_squared(observed, expected), std::ssize(observed) - 1);
}

auto chi_squared_independence(const Matrix& table) -> Result<TestStatistic> {
    const std::size_t r = table.rows();
    const std::size_t c = table.cols();
    if (r < 2 || c < 2) {
        return domain();
    }
    const auto sums = [](std::size_t n, const auto& line) { return try_transform(std::views::iota(0UZ, n), [&](std::size_t i) { return rational_sum(line(i)); }); };
    const auto positive = [](const Values& totals) { return std::ranges::all_of(totals, [](const Rational& t) { return t.numerator() > 0; }); };
    const auto value = [&](const Values& rows, const Values& cols, const Rational& all) -> Result<Rational> {
        if (all.numerator() <= 0 || !positive(rows) || !positive(cols)) {
            return domain();
        }
        return try_fold(std::views::iota(0UZ, r), Rational{}, [&](const Rational& sum, std::size_t i) {
            // Row i, and what independence lets expect there.
            return sum + try_transform(cols, [&](const Rational& t) { return rows[i].multiply(t) / all; }).and_then([&](const Values& expected) { return chi_squared(row_of(table, i), expected); });
        });
    };
    return statistic(sums(r, [&](std::size_t i) { return row_of(table, i); }).and_then([&](const Values& rows) {
        return sums(c, [&](std::size_t j) { return column_of(table, j); }).and_then([&](const Values& cols) {
            return rational_sum(rows).and_then([&](const Rational& all) { return value(rows, cols, all); });
        });
    }), static_cast<std::int64_t>((r - 1) * (c - 1)));
}

auto variance_ratio_f(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic> {
    if (x.size() < 2 || y.size() < 2) {
        return domain();
    }
    return statistic(variance(x, true) / variance(y, true).and_then(nonzero), std::ssize(x) - 1, std::ssize(y) - 1);
}

auto one_way_anova_f(const std::vector<std::span<const Rational>>& groups)
    -> Result<TestStatistic> {
    const auto total = std::ranges::fold_left(groups, std::size_t{0}, [](std::size_t n, Sample g) { return n + g.size(); });
    if (groups.size() < 2 || std::ranges::any_of(groups, &Sample::empty) || total <= groups.size()) {
        return domain();
    }
    const auto k = static_cast<std::int64_t>(groups.size());
    const auto df2 = static_cast<std::int64_t>(total) - k;
    // The sums of squares of the group means about the mean of all, and of the values about the mean of their group.
    const auto between = [&](const Values& means, const Rational& all) {
        return try_fold(std::views::zip(groups, means), Rational{}, [&](const Rational& sum, const auto& group) {
            return sum + count_of(std::get<0>(group).size()) * squared_difference(std::get<1>(group), all);
        });
    };
    const auto within = [&](const Values& means) {
        return try_fold(std::views::zip(groups, means), Rational{}, [&](const Rational& sum, const auto& group) {
            return sum + squared_distance(std::get<0>(group), std::views::repeat(std::get<1>(group)));
        });
    };
    return statistic(try_transform(groups, [](Sample g) { return mean(g); }).and_then([&](const Values& means) {
        return (rational_sum(groups | std::views::join) / count_of(total)).and_then([&](const Rational& all) {
            return (between(means, all) / Rational::from_int(k - 1)) / (within(means).and_then(nonzero) / Rational::from_int(df2));
        });
    }), k - 1, df2);
}

auto exceeds(const Rational& statistic, const Rational& critical) -> Result<bool> {
    // Denominators are positive in canonical form, so statistic > critical iff
    // statistic.num * critical.den > critical.num * statistic.den. Overflow-checked.
    std::int64_t lhs = 0;
    std::int64_t rhs = 0;
    if (__builtin_mul_overflow(statistic.numerator(), critical.denominator(), &lhs) ||
        __builtin_mul_overflow(critical.numerator(), statistic.denominator(), &rhs)) {
        return make_error<bool>(MathError::overflow);
    }
    return lhs > rhs;
}

// --- Models for the maximum likelihood ------------------------------------------------

auto bernoulli_mle_model() -> Result<MleModel> {
    const Expr n = sym("n");
    const Expr m = sym("m");
    const Expr p = sym("p");
    // ell = n*m*ln(p) + n*(1-m)*ln(1-p). The (1-m) coefficient is kept in FACTORED
    // form so that substituting p = m folds the second term to n via the like-base
    // rule (1-m)^1 * (1-m)^(-1) -> (1-m)^0 = 1 (single-pass Cohen simplification).
    Expr ll = Expr::sum({Expr::product({n, m, ln(p)}),
                         Expr::product({n, one_minus(m), ln(one_minus(p))})});
    // i(p) = 1/(p(1-p)), written as the product of reciprocals p^(-1) (1-p)^(-1) so that
    // the defining identity i(p) * p * (1-p) = 1 folds by like-base cancellation.
    Expr fisher = Expr::product({inv(p), inv(one_minus(p))});
    return make_model("p", std::move(ll), m, std::move(fisher));
}

auto poisson_mle_model() -> Result<MleModel> {
    const Expr n = sym("n");
    const Expr m = sym("m");
    const Expr lambda = sym("lambda");
    // ell = n*m*ln(lambda) - n*lambda (the -sum ln(x_i!) constant is dropped).
    Expr ll = Expr::sum({Expr::product({n, m, ln(lambda)}),
                         negate_expr(Expr::product({n, lambda}))});
    Expr fisher = inv(lambda);  // 1/lambda
    return make_model("lambda", std::move(ll), m, std::move(fisher));
}

auto exponential_mle_model() -> Result<MleModel> {
    const Expr n = sym("n");
    const Expr m = sym("m");
    const Expr lambda = sym("lambda");
    // ell = n*ln(lambda) - n*m*lambda.
    Expr ll = Expr::sum({Expr::product({n, ln(lambda)}),
                         negate_expr(Expr::product({n, m, lambda}))});
    Expr mle = inv(m);          // lambda-hat = 1/m
    Expr fisher = inv(Expr::power(lambda, intg(2)));  // 1/lambda^2
    return make_model("lambda", std::move(ll), std::move(mle), std::move(fisher));
}

auto normal_mean_mle_model() -> Result<MleModel> {
    const Expr n = sym("n");
    const Expr m = sym("m");
    const Expr v = sym("v");            // mean of squares (1/n) sum x_i^2
    const Expr mu = sym("mu");
    const Expr sigma2 = sym("sigma2");  // known variance
    // sum (x_i - mu)^2 = n*v - 2*n*m*mu + n*mu^2 ; ell = -(1/(2*sigma2)) * that.
    const Expr inner = Expr::sum({Expr::product({n, v}),
                            negate_expr(Expr::product({intg(2), n, m, mu})),
                            Expr::product({n, Expr::power(mu, intg(2))})});
    const Expr prefactor = negate_expr(inv(Expr::product({intg(2), sigma2})));  // -(2*sigma2)^(-1)
    Expr ll = Expr::product({prefactor, inner});
    Expr fisher = inv(sigma2);  // 1/sigma2
    return make_model("mu", std::move(ll), m, std::move(fisher));
}

auto geometric_mle_model() -> Result<MleModel> {
    const Expr n = sym("n");
    const Expr m = sym("m");
    const Expr p = sym("p");
    // ell = n*ln(p) + n*(m-1)*ln(1-p) for support k = 1, 2, ...
    const Expr m_minus_1 = Expr::sum({m, negate_expr(intg(1))});
    Expr ll = Expr::sum({Expr::product({n, ln(p)}),
                         Expr::product({n, m_minus_1, ln(one_minus(p))})});
    Expr mle = inv(m);  // p-hat = 1/m
    // i(p) = 1/(p^2 (1-p)) as p^(-2) (1-p)^(-1).
    Expr fisher = Expr::product({Expr::power(p, intg(-2)), inv(one_minus(p))});
    return make_model("p", std::move(ll), std::move(mle), std::move(fisher));
}

// --- Point estimates -------------------------------------------------------------------

auto bernoulli_mle(std::span<const Rational> data) -> Result<Rational> {
    return mean(data);
}
auto poisson_mle(std::span<const Rational> data) -> Result<Rational> {
    return mean(data);
}
auto normal_mean_mle(std::span<const Rational> data) -> Result<Rational> {
    return mean(data);
}
auto exponential_mle(std::span<const Rational> data) -> Result<Rational> {
    return reciprocal_mean(data);
}
auto geometric_mle(std::span<const Rational> data) -> Result<Rational> {
    return reciprocal_mean(data);
}
auto normal_variance_mle(std::span<const Rational> data) -> Result<Rational> {
    // The MLE of the Normal variance is the POPULATION variance (divide by n).
    return variance(data, false);
}

// --- Wald and score statistics ------------------------------------------------------------

namespace {

// p (1 - p), the variance of one Bernoulli trial, which must not be 0.
[[nodiscard]] auto trial_variance(const Rational& p) -> Result<Rational> { return (p * one().subtract(p)).and_then(nonzero); }

}  // namespace

auto bernoulli_wald_statistic(std::span<const Rational> data, const Rational& p0)
    -> Result<Rational> {
    return mean(data).and_then(trial_variance).and_then([&](const Rational& v) { return scaled_deviation(data, p0, v); });
}

auto bernoulli_score_statistic(std::span<const Rational> data, const Rational& p0)
    -> Result<Rational> {
    if (data.empty()) {
        return domain();
    }
    return trial_variance(p0).and_then([&](const Rational& v) { return scaled_deviation(data, p0, v); });
}

auto poisson_wald_statistic(std::span<const Rational> data, const Rational& lambda0)
    -> Result<Rational> {
    return mean(data).and_then(nonzero).and_then([&](const Rational& m) { return scaled_deviation(data, lambda0, m); });
}

auto poisson_score_statistic(std::span<const Rational> data, const Rational& lambda0)
    -> Result<Rational> {
    return data.empty() || lambda0.is_zero() ? Result<Rational>{domain()} : scaled_deviation(data, lambda0, lambda0);
}

auto log_likelihood_ratio(const MleModel& model, const Expr& theta_hat, const Expr& theta0)
    -> Result<Expr> {
    const Expr theta = Expr::symbol(model.parameter);
    const Expr ll_hat = substitute(model.log_likelihood, theta, theta_hat);
    const Expr ll_0 = substitute(model.log_likelihood, theta, theta0);
    // G^2 = 2 ( ell(theta-hat) - ell(theta0) ), left symbolic (contains ln in general).
    const Expr g = Expr::product({intg(2), Expr::sum({ll_hat, negate_expr(ll_0)})});
    return simplify(g);
}

}  // namespace nimblecas
