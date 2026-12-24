// The multivariate normal, Dirichlet and multinomial distributions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.special;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {

using Rows = std::vector<std::vector<double>>;

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto dot(std::span<const double> a, std::span<const double> b) -> double {
    Accumulator sum;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        sum.add(x * y);
    }
    return sum.total();
}

// The lower triangular factor, row i holding i + 1 numbers; empty if a pivot is not clearly positive.
auto cholesky(const Rows& matrix) -> std::optional<Rows> {
    Rows root;
    for (const auto& [i, row] : std::views::enumerate(matrix)) {
        std::vector<double> next;
        for (const auto& [entry, above] : std::views::zip(row, root)) {
            next.push_back((entry - dot(next, above)) / above.back());
        }
        const double diagonal = row.at(static_cast<std::size_t>(i));
        const double pivot = diagonal - dot(next, next);
        if (!(pivot > 1e-14 * diagonal) || !std::isfinite(pivot)) {
            return std::nullopt;
        }
        next.push_back(std::sqrt(pivot));
        root.push_back(std::move(next));
    }
    return root;
}

auto symmetric(const Rows& matrix) -> bool {
    for (const auto& [i, row] : std::views::enumerate(matrix)) {
        for (const auto& [j, v] : std::views::enumerate(row)) {
            const double mirror = matrix.at(static_cast<std::size_t>(j)).at(static_cast<std::size_t>(i));
            if (std::abs(v - mirror) > 1e-14 * (std::abs(v) + std::abs(mirror))) {
                return false;
            }
        }
    }
    return true;
}

// log P(a <= Z <= b) for a standard normal variable, with the smaller tails.
auto log_normal_interval(double a, double b) -> double {
    if (!(a <= b)) {
        return -kInf;
    }
    if (a > 0.0 || b < 0.0) {
        const double near = std::min(std::abs(a), std::abs(b));
        const double far = std::max(std::abs(a), std::abs(b));
        const double width = far - near;
        if (width * (1.0 + near) < 1e-3) {
            // The tails nearly cancel: the midpoint rule with its second-order term.
            const double m = near + 0.5 * width;
            return -0.5 * m * m - kLogRoot2Pi + std::log(width) + std::log1p((m * m - 1.0) * width * width / 24.0);
        }
        return log_subtract(std::isinf(near) ? -kInf : log_normal_tail(near), std::isinf(far) ? -kInf : log_normal_tail(far));
    }
    const auto from_centre = [](double z) { return 0.5 * std::erf(std::abs(z) / std::numbers::sqrt2); };
    return std::log(from_centre(a) + from_centre(b));
}

// P(a1 <= X <= b1, a2 <= Y <= b2) for standard variables with correlation r, |r| < 1.
auto standard_box(double a1, double b1, double a2, double b2, double r) -> Result<double> {
    const double s = std::sqrt((1.0 - r) * (1.0 + r));
    const auto log_integrand = [=](double x) {
        return -0.5 * x * x - kLogRoot2Pi + log_normal_interval((a2 - r * x) / s, (b2 - r * x) / s);
    };
    // The logarithm of the integrand is concave. Find its top inside the range, scale by it, and put
    // breakpoints around it, so that a narrow peak is seen and a tiny one keeps its digits.
    double low = std::max(a1, -60.0 - (std::isfinite(b1) ? std::max(0.0, -b1) : 0.0));
    double high = std::min(b1, 60.0 + (std::isfinite(a1) ? std::max(0.0, a1) : 0.0));
    const double left = low;
    const double right = high;
    for (int i = 0; i < 200 && high - low > 1e-9 * (1.0 + std::abs(low)); ++i) {
        const double third = (high - low) / 3.0;
        // Where the integrand underflows even as a logarithm, move towards the conditional mean.
        const double u = log_integrand(low + third);
        const double v = log_integrand(high - third);
        if (u == -kInf && v == -kInf) {
            const double x = 0.5 * (low + high);
            const bool above = (a2 - r * x) > 0.0;  // the strip lies above the conditional mean
            ((above == (r > 0.0)) ? low : high) = x;
        } else {
            (u < v ? low : high) = u < v ? low + third : high - third;
        }
    }
    const double top = 0.5 * (low + high);
    const double peak = log_integrand(top);
    if (!std::isfinite(peak)) {
        return 0.0;
    }
    QuadratureOptions options{.absolute = 1e-300, .relative = 1e-12};
    for (const double scale : {s, 1.0 / (1.0 + std::abs(top)), 1.0}) {
        for (const double step : {-6.0, -1.0, 0.0, 1.0, 6.0}) {
            const double point = top + step * scale;
            if (point > left && point < right) {
                options.breakpoints.push_back(point);
            }
        }
    }
    std::ranges::sort(options.breakpoints);
    const auto [first, last] = std::ranges::unique(options.breakpoints);
    options.breakpoints.erase(first, last);
    return integrate_adaptive([&](double x) { return std::exp(log_integrand(x) - peak); }, left, right, options)
        .transform([&](const QuadratureResult& v) { return std::min(1.0, v.value * std::exp(peak)); });
}

auto outer(std::span<const double> mean, double variance_factor, double product_factor) -> Rows {
    // variance_factor * m_i on the diagonal, and product_factor * m_i m_j everywhere.
    Rows rows;
    for (const auto& [i, x] : std::views::enumerate(mean)) {
        rows.push_back(mean | std::views::transform([&](double y) { return product_factor * x * y; }) |
                       std::ranges::to<std::vector>());
        rows.back().at(static_cast<std::size_t>(i)) += variance_factor * x;
    }
    return rows;
}

template <class T>
auto element(const std::vector<T>& v, std::size_t i) -> Result<T> {
    return i < v.size() ? Result<T>{v.at(i)} : make_error<T>(MathError::domain_error);
}

auto exponential_of(double log_value) -> Result<double> { return finite_result(std::exp(log_value)); }

// A density from its logarithm, where domain_error means 0 if the point itself was acceptable.
auto from_logarithm(const Result<double>& log_value, bool valid) -> Result<double> {
    return log_value.and_then(exponential_of).or_else([valid](MathError e) {
        return valid && e == MathError::domain_error ? Result<double>{0.0} : make_error<double>(e);
    });
}

}  // namespace

// --- Normal ---

auto MultivariateNormal::make(std::vector<double> mean, std::vector<std::vector<double>> covariance)
    -> Result<MultivariateNormal> {
    const auto good_row = [&](const std::vector<double>& r) { return r.size() == mean.size() && all_finite(r); };
    if (mean.empty() || covariance.size() != mean.size() || !all_finite(mean) ||
        !std::ranges::all_of(covariance, good_row) || !symmetric(covariance)) {
        return make_error<MultivariateNormal>(MathError::domain_error);
    }
    auto root = cholesky(covariance);
    if (!root) {
        return make_error<MultivariateNormal>(MathError::domain_error);
    }
    MultivariateNormal d;
    d.mean_ = std::move(mean);
    d.covariance_ = std::move(covariance);
    d.root_ = *std::move(root);
    for (const auto& row : d.root_) {
        d.log_determinant_ += 2.0 * std::log(row.back());
    }
    return d;
}
auto MultivariateNormal::mean() const -> std::vector<double> { return mean_; }
auto MultivariateNormal::covariance() const -> std::vector<std::vector<double>> { return covariance_; }

auto MultivariateNormal::mahalanobis_squared(std::span<const double> x) const -> Result<double> {
    if (x.size() != mean_.size() || !all_finite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> z;  // root z = x - mean
    for (const auto& [value, centre, row] : std::views::zip(x, mean_, root_)) {
        z.push_back((value - centre - dot(z, row)) / row.back());
    }
    return finite_result(dot(z, z));
}
auto MultivariateNormal::log_density(std::span<const double> x) const -> Result<double> {
    return mahalanobis_squared(x).transform([&](double square) {
        return -0.5 * (square + log_determinant_) - static_cast<double>(mean_.size()) * kLogRoot2Pi;
    });
}
auto MultivariateNormal::density(std::span<const double> x) const -> Result<double> {
    return log_density(x).and_then(exponential_of);
}
auto MultivariateNormal::entropy() const -> double {
    return static_cast<double>(mean_.size()) * (kLogRoot2Pi + 0.5) + 0.5 * log_determinant_;
}
auto MultivariateNormal::marginal(std::size_t i) const -> Result<Distribution> {
    return element(mean_, i).and_then(
        [&](double m) { return normal_distribution(m, std::sqrt(covariance_.at(i).at(i))); });
}
auto MultivariateNormal::box_probability(std::span<const double> lower, std::span<const double> upper) const
    -> Result<double> {
    const auto is_nan = [](double v) { return std::isnan(v); };
    if (lower.size() != mean_.size() || upper.size() != mean_.size() || std::ranges::any_of(lower, is_nan) ||
        std::ranges::any_of(upper, is_nan)) {
        return make_error<double>(MathError::domain_error);
    }
    if (mean_.size() > 2) {
        return make_error<double>(MathError::not_implemented);
    }
    std::vector<Range> sides;
    for (const auto& [i, m] : std::views::enumerate(mean_)) {
        const auto at = static_cast<std::size_t>(i);
        const double sd = std::sqrt(covariance_.at(at).at(at));
        sides.emplace_back((lower.subspan(at).front() - m) / sd, (upper.subspan(at).front() - m) / sd);
        if (!(sides.back().lower <= sides.back().upper)) {
            return 0.0;
        }
    }
    if (sides.size() == 1) {
        return std::exp(log_normal_interval(sides.front().lower, sides.front().upper));
    }
    const double r = covariance_.front().back() /
                     std::sqrt(covariance_.front().front() * covariance_.back().back());
    return standard_box(sides.front().lower, sides.front().upper, sides.back().lower, sides.back().upper, r);
}
auto MultivariateNormal::sample(Rng& rng) const -> std::vector<double> {
    std::vector<double> z(mean_.size());
    std::ranges::generate(z, [&] { return draw_normal(rng); });
    std::vector<double> x;
    for (const auto& [m, row] : std::views::zip(mean_, root_)) {
        x.push_back(m + dot(row, z));
    }
    return x;
}

// --- Dirichlet ---

auto DirichletDistribution::make(std::vector<double> concentration) -> Result<DirichletDistribution> {
    if (concentration.size() < 2) {
        return make_error<DirichletDistribution>(MathError::domain_error);
    }
    DirichletDistribution d;
    double before = 0.0;
    return try_for_each(concentration, [&](const double a) -> Result<void> {
        return shape(a).transform([&](const auto&) {
            // The constant is a product of beta functions of the partial sums.
            d.log_constant_ -= before > 0.0 ? log_beta(before, a) : 0.0;
            before += a;
        });
    }).and_then([&]() -> Result<DirichletDistribution> {
        d.total_ = before;
        d.concentration_ = std::move(concentration);
        return std::move(d);
    });
}
auto DirichletDistribution::concentration() const -> std::vector<double> { return concentration_; }

auto DirichletDistribution::log_density(std::span<const double> x) const -> Result<double> {
    const double sum = std::ranges::fold_left(x, 0.0, std::plus<>{});
    if (x.size() != concentration_.size() || !(std::abs(sum - 1.0) <= 1e-12)) {
        return make_error<double>(MathError::domain_error);
    }
    Accumulator total;
    bool pole = false;
    for (const auto& [v, a] : std::views::zip(x, concentration_)) {
        if (v < 0.0 || (v == 0.0 && a > 1.0)) {
            return make_error<double>(MathError::domain_error);
        }
        pole = pole || (v == 0.0 && a < 1.0);
        total.add(a == 1.0 || v == 0.0 ? 0.0 : (a - 1.0) * std::log(v));
    }
    return pole ? make_error<double>(MathError::undefined_value) : finite_result(total.total() + log_constant_);
}
auto DirichletDistribution::density(std::span<const double> x) const -> Result<double> {
    const double sum = std::ranges::fold_left(x, 0.0, std::plus<>{});
    return from_logarithm(log_density(x), x.size() == concentration_.size() && std::abs(sum - 1.0) <= 1e-12);
}
auto DirichletDistribution::mean() const -> std::vector<double> {
    return concentration_ | std::views::transform([this](double a) { return a / total_; }) |
           std::ranges::to<std::vector>();
}
auto DirichletDistribution::covariance() const -> std::vector<std::vector<double>> {
    return outer(mean(), 1.0 / (total_ + 1.0), -1.0 / (total_ + 1.0));
}
auto DirichletDistribution::entropy() const -> Result<double> {
    // -log_constant - sum (a_i - 1) (digamma(a_i) - digamma(total))
    return digamma(total_).and_then([this](double whole) -> Result<double> {
        Accumulator sum;
        sum.add(-log_constant_);
        return try_for_each(concentration_, [&](const double a) -> Result<void> {
            return digamma(a).transform([&](const auto& v) { sum.add(-(a - 1.0) * (v - whole)); });
        }).and_then([&]() -> Result<double> { return finite_result(sum.total()); });
    });
}
auto DirichletDistribution::marginal(std::size_t i) const -> Result<Distribution> {
    return element(concentration_, i).and_then([&](double a) {
        double rest = 0.0;
        for (const auto& [j, b] : std::views::enumerate(concentration_)) {
            rest += static_cast<std::size_t>(j) == i ? 0.0 : b;
        }
        return beta_distribution(a, rest);
    });
}
auto DirichletDistribution::sample(Rng& rng) const -> std::vector<double> {
    std::vector<double> logs;
    for (const double a : concentration_) {
        logs.push_back(draw_log_gamma(rng, a));
    }
    // Scaled by the largest, so that tiny concentrations do not end in 0 / 0.
    const double top = std::ranges::max(logs);
    const double sum = std::ranges::fold_left(logs, 0.0, [=](double s, double v) { return s + std::exp(v - top); });
    return logs | std::views::transform([=](double v) { return std::exp(v - top) / sum; }) |
           std::ranges::to<std::vector>();
}

// --- Multinomial ---

auto MultinomialDistribution::make(std::int64_t trials, std::vector<double> probabilities)
    -> Result<MultinomialDistribution> {
    const double sum = std::ranges::fold_left(probabilities, 0.0, std::plus<>{});
    if (trials < 0 || !std::ranges::all_of(probabilities, [](double p) { return p >= 0.0 && p <= 1.0; }) ||
        !(std::abs(sum - 1.0) <= 1e-12)) {
        return make_error<MultinomialDistribution>(MathError::domain_error);
    }
    if (trials > 1'000'000'000) {
        return make_error<MultinomialDistribution>(MathError::not_implemented);
    }
    MultinomialDistribution d;
    d.trials_ = trials;
    d.probabilities_ = std::move(probabilities);
    return d;
}
auto MultinomialDistribution::trials() const -> std::int64_t { return trials_; }
auto MultinomialDistribution::probabilities() const -> std::vector<double> { return probabilities_; }

auto MultinomialDistribution::log_mass(std::span<const std::int64_t> counts) const -> Result<double> {
    if (counts.size() != probabilities_.size() ||
        std::ranges::any_of(counts, [this](std::int64_t c) { return c < 0 || c > trials_; }) ||
        std::ranges::fold_left(counts, 0.0, [](double s, std::int64_t c) { return s + static_cast<double>(c); }) !=
            static_cast<double>(trials_)) {
        return make_error<double>(MathError::domain_error);
    }
    // One binomial at a time: count i of what is left, with the probability among the rest.
    Accumulator total;
    auto left = static_cast<double>(trials_);
    double rest = std::ranges::fold_left(probabilities_, 0.0, std::plus<>{});
    for (const auto& [i, count] : std::views::enumerate(counts)) {
        const auto k = static_cast<double>(count);
        const auto after = static_cast<std::size_t>(i) + 1;
        const double p = probabilities_.at(after - 1);
        const double others = std::ranges::fold_left(probabilities_ | std::views::drop(after), 0.0, std::plus<>{});
        if (left == 0.0) {
            break;
        }
        if (p == 0.0 && k > 0.0) {
            return make_error<double>(MathError::domain_error);
        }
        rest = p + others;
        const UnitPoint at{p / rest, others / rest, std::log(p / rest), std::log(others / rest)};
        total.add(log_binomial_term(k, left - k, at));
        left -= k;
    }
    const double value = total.total();
    return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::domain_error);
}
auto MultinomialDistribution::mass(std::span<const std::int64_t> counts) const -> Result<double> {
    return from_logarithm(log_mass(counts), counts.size() == probabilities_.size());
}
auto MultinomialDistribution::mean() const -> std::vector<double> {
    return probabilities_ | std::views::transform([this](double p) { return static_cast<double>(trials_) * p; }) |
           std::ranges::to<std::vector>();
}
auto MultinomialDistribution::covariance() const -> std::vector<std::vector<double>> {
    const auto n = static_cast<double>(trials_);
    return outer(probabilities_, n, -n);
}
auto MultinomialDistribution::marginal(std::size_t i) const -> Result<Distribution> {
    return element(probabilities_, i).and_then([&](double p) { return binomial_distribution(trials_, p); });
}
auto MultinomialDistribution::sample(Rng& rng) const -> Result<std::vector<std::int64_t>> {
    std::vector<std::int64_t> counts;
    std::int64_t left = trials_;
    return try_for_each(std::views::enumerate(probabilities_), [&](const auto& entry) -> Result<void> {
        const auto& [i, p] = entry;
        const double others = std::ranges::fold_left(
            probabilities_ | std::views::drop(static_cast<std::size_t>(i) + 1), 0.0, std::plus<>{});
        return (others == 0.0 ? Result<double>{p > 0.0 ? static_cast<double>(left) : 0.0}
                                         : binomial_distribution(left, p / (p + others))
                                               .and_then([&](const Distribution& d) { return d.sample(rng); })).transform([&](const auto& drawn) {
            counts.push_back(static_cast<std::int64_t>(drawn));
            left -= counts.back();
        });
    }).and_then([&]() -> Result<std::vector<std::int64_t>> { return std::move(counts); });
}

}  // namespace nimblecas
