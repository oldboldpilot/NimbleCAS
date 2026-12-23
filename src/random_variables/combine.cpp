// Sums, products, ratios and extremes of two independent variables.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.distributions;
import :numeric;

namespace nimblecas {

namespace {

auto close(double a, double b) -> bool { return std::abs(a - b) <= 4.0 * std::numeric_limits<double>::epsilon() * std::abs(a); }

auto none() -> Result<Distribution> { return make_error<Distribution>(MathError::not_implemented); }

// The exponential, Erlang and chi-squared families as gamma distributions.
auto as_gamma(const FamilyName& f) -> std::optional<std::pair<double, double>> {
    if (f.is("gamma")) {
        return std::pair{f.p.front(), f.p.back()};
    }
    if (f.is("exponential")) {
        return std::pair{1.0, 1.0 / f.p.front()};
    }
    if (f.is("chi_squared")) {
        return std::pair{0.5 * f.p.front(), 2.0};
    }
    return std::nullopt;
}
auto as_binomial(const FamilyName& f) -> std::optional<std::pair<std::int64_t, double>> {
    if (f.is("binomial")) {
        return std::pair{static_cast<std::int64_t>(f.p.front()), f.p.back()};
    }
    return f.is("bernoulli") ? std::optional{std::pair{std::int64_t{1}, f.p.front()}} : std::nullopt;
}

auto closed_sum(const FamilyName& a, const FamilyName& b) -> Result<Distribution> {
    if (const auto x = as_gamma(a), y = as_gamma(b); x && y) {
        const double shape = x->first + y->first;
        if (!close(x->second, y->second)) {
            return none();
        }
        return a.is("chi_squared") && b.is("chi_squared") ? chi_squared_distribution(2.0 * shape)
                                                          : gamma_distribution(shape, x->second);
    }
    if (const auto x = as_binomial(a), y = as_binomial(b); x && y) {
        return close(x->second, y->second) ? binomial_distribution(x->first + y->first, x->second) : none();
    }
    if (a.name != b.name) {
        return none();
    }
    const double a1 = a.p.empty() ? kNan : a.p.front();
    const double a2 = a.p.empty() ? kNan : a.p.back();
    const double b1 = b.p.empty() ? kNan : b.p.front();
    const double b2 = b.p.empty() ? kNan : b.p.back();
    if (a.is("normal")) {
        return normal_distribution(a1 + b1, std::hypot(a2, b2));
    }
    if (a.is("cauchy")) {
        return cauchy_distribution(a1 + b1, a2 + b2);
    }
    if (a.is("levy")) {
        return levy_distribution(a1 + b1, std::pow(std::sqrt(a2) + std::sqrt(b2), 2));
    }
    if (a.is("poisson")) {
        return poisson_distribution(a1 + b1);
    }
    if (a.is("skellam")) {
        return skellam_distribution(a1 + b1, a2 + b2);
    }
    if (a.is("noncentral_chi_squared")) {
        return noncentral_chi_squared_distribution(a1 + b1, a2 + b2);
    }
    if (a.is("negative_binomial") && close(a2, b2)) {
        return negative_binomial_distribution(a1 + b1, a2);
    }
    if (a.is("inverse_gaussian") && close(a2 / (a1 * a1), b2 / (b1 * b1))) {
        const double mean = a1 + b1;
        return inverse_gaussian_distribution(mean, a2 / (a1 * a1) * mean * mean);
    }
    return none();
}

auto closed_difference(const FamilyName& a, const FamilyName& b) -> Result<Distribution> {
    if (a.name != b.name) {
        return none();
    }
    if (a.is("normal")) {
        return normal_distribution(a.p.front() - b.p.front(), std::hypot(a.p.back(), b.p.back()));
    }
    if (a.is("cauchy")) {
        return cauchy_distribution(a.p.front() - b.p.front(), a.p.back() + b.p.back());
    }
    if (a.is("poisson")) {
        return skellam_distribution(a.p.front(), b.p.front());
    }
    if (a.is("exponential") && close(a.p.front(), b.p.front())) {
        return laplace_distribution(0.0, 1.0 / a.p.front());
    }
    if (a.is("gumbel") && close(a.p.back(), b.p.back())) {
        return logistic_distribution(a.p.front() - b.p.front(), a.p.back());
    }
    return none();
}

auto closed_ratio(const FamilyName& a, const FamilyName& b) -> Result<Distribution> {
    if (const auto x = as_gamma(a), y = as_gamma(b); x && y) {
        const double scale = x->first * x->second / (y->first * y->second);
        return f_distribution(2.0 * x->first, 2.0 * y->first).and_then([&](const Distribution& f) {
            return close(scale, 1.0) ? Result<Distribution>{f} : affine_distribution(f, scale, 0.0);
        });
    }
    if (a.is("normal") && b.is("normal") && a.p.front() == 0.0 && b.p.front() == 0.0) {
        return cauchy_distribution(0.0, a.p.back() / b.p.back());
    }
    if (a.is("lognormal") && b.is("lognormal")) {
        return lognormal_distribution(a.p.front() - b.p.front(), std::hypot(a.p.back(), b.p.back()));
    }
    return none();
}

auto closed_extreme(const FamilyName& a, const FamilyName& b, bool largest) -> Result<Distribution> {
    if (a.name != b.name) {
        return none();
    }
    if (a.is("bernoulli")) {
        const double p = a.p.front();
        const double q = b.p.front();
        return bernoulli_distribution(largest ? p + q - p * q : p * q);
    }
    if (!largest && a.is("exponential")) {
        return exponential_distribution(a.p.front() + b.p.front());
    }
    if (!largest && a.is("geometric")) {
        const double p = a.p.front();
        const double q = b.p.front();
        return geometric_distribution(p + q - p * q);
    }
    if (!largest && a.is("weibull") && close(a.p.front(), b.p.front())) {
        const double k = a.p.front();
        return weibull_distribution(k, std::pow(std::pow(a.p.back(), -k) + std::pow(b.p.back(), -k), -1.0 / k));
    }
    if (!largest && a.is("pareto") && a.p.front() == b.p.front()) {
        return pareto_distribution(a.p.front(), a.p.back() + b.p.back());
    }
    if (largest && a.is("gumbel") && close(a.p.back(), b.p.back())) {
        const double scale = a.p.back();
        const double shift = (b.p.front() - a.p.front()) / scale;
        return gumbel_distribution(a.p.front() + scale * (std::max(shift, 0.0) + std::log1p(std::exp(-std::abs(shift)))), scale);
    }
    if (largest && a.is("frechet") && close(a.p.front(), b.p.front()) && a.p.back() == b.p.back()) {
        const double k = a.p.front();
        const double s = a.p.at(1);
        const double t = b.p.at(1);
        return frechet_distribution(k, std::pow(std::pow(s, k) + std::pow(t, k), 1.0 / k), a.p.back());
    }
    return none();
}

// Points that divide the range of x into its bulk and its tails, and those where its density is not
// smooth. Cuts at their images let the quadrature see a variable that is narrow against the other.
auto corners(const Distribution& x) -> Result<std::vector<double>> {
    std::vector<double> all;
    const auto keep = [&](const Result<double>& v) {
        if (v) {
            all.push_back(*v);
        }
    };
    for (const double p : {1e-12, 1e-4}) {
        keep(x.quantile(p));
        keep(x.survival_quantile(p));
    }
    const auto [low, high] = x.support();
    for (const std::optional<double>& end : {low, high}) {
        if (end) {
            all.push_back(*end);
        }
    }
    const FamilyName f = family_of(x);
    if (f.is("triangular")) {
        all.push_back(f.p.at(1));
    }
    return x.median().transform([&](double median) {
        all.push_back(median);
        return all;
    });
}
auto has_pole(const Distribution& x) -> bool {
    const auto [low, high] = x.support();
    return std::ranges::any_of(std::array{low, high}, [&](const std::optional<double>& end) {
        const auto f = end.transform([&](double e) { return x.density(e); });
        return !x.is_discrete() && f && !f->has_value() && f->error() == MathError::undefined_value;
    });
}

enum class Part { lower, upper, density };

auto check(double z) -> Result<double> { return std::isnan(z) ? make_error<double>(MathError::domain_error) : Result<double>{z}; }

auto finished(Part part, double v) -> double { return part == Part::density ? std::max(v, 0.0) : std::clamp(v, 0.0, 1.0); }

// X + Y at z as an average over x.
auto sum_over(const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    return corners(y).and_then([&](std::vector<double> cuts) {
        std::ranges::transform(cuts, cuts.begin(), [z](double c) { return z - c; });
        return piecewise_expectation(
            x,
            [&](double v) {
                switch (part) {
                    case Part::lower: return number(y.cdf(z - v));
                    case Part::upper: return number(y.survival(z - v));
                    default: return number(y.density(z - v));
                }
            },
            std::move(cuts));
    });
}
auto sum_part(const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    if (part != Part::density) {
        return x.is_discrete() || !y.is_discrete() ? sum_over(x, y, z, part) : sum_over(y, x, z, part);
    }
    // A density with a pole must be the weight, not the integrand.
    const bool swap = !x.is_discrete() && (y.is_discrete() || has_pole(y));
    if (swap && has_pole(x) && has_pole(y)) {
        return make_error<double>(MathError::not_implemented);
    }
    return swap ? sum_over(y, x, z, part) : sum_over(x, y, z, part);
}

auto product_over(const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    return corners(y).and_then([&](const std::vector<double>& points) {
        std::vector<double> cuts{0.0};
        for (const double c : points) {
            if (c != 0.0) {
                cuts.push_back(z / c);
            }
        }
        return piecewise_expectation(
            x,
            [&](double v) {
                if (v == 0.0) {
                    const bool hit = part == Part::lower ? z >= 0.0 : (part == Part::upper ? z < 0.0 : z == 0.0);
                    return hit ? 1.0 : 0.0;
                }
                const double w = z / v;
                switch (part) {
                    case Part::lower: return number(v > 0.0 ? y.cdf(w) : from(y, w));
                    case Part::upper: return number(v > 0.0 ? y.survival(w) : below(y, w));
                    default: return number(y.density(w)) / (y.is_discrete() ? 1.0 : std::abs(v));
                }
            },
            std::move(cuts));
    });
}
auto product_part(const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    const bool swap = !x.is_discrete() && (y.is_discrete() || (part == Part::density && has_pole(y)));
    const Distribution& weight = swap ? y : x;
    const Distribution& other = swap ? x : y;
    if (part == Part::density && !other.is_discrete()) {
        const bool atom = weight.is_discrete() && weight.density(0.0).value_or(0.0) > 0.0;
        // At z = 0 the density is E[1 / |X|] f(0), which is infinite or needs care.
        if (atom || z == 0.0 || (has_pole(weight) && has_pole(other))) {
            return make_error<double>(MathError::not_implemented);
        }
    }
    return product_over(weight, other, z, part);
}

auto ratio_part(const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    if (y.is_discrete() && y.density(0.0).value_or(0.0) > 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    if (part == Part::density && (x.is_discrete() != y.is_discrete() ? x.is_discrete() : false)) {
        // A discrete X over a continuous Y: the density comes from that of 1 / Y.
        if (z == 0.0 || x.density(0.0).value_or(0.0) > 0.0) {
            return make_error<double>(MathError::not_implemented);
        }
        return x.expectation([&](double v) { return number(y.density(v / z)) * std::abs(v) / (z * z); });
    }
    if (part == Part::density && has_pole(x) && z != 0.0 && x.support().lower.value_or(0.0) != 0.0) {
        return make_error<double>(MathError::not_implemented);
    }
    return corners(x).and_then([&](const std::vector<double>& points) {
        std::vector<double> cuts{0.0};
        for (const double c : points) {
            if (z != 0.0) {
                cuts.push_back(c / z);
            }
        }
        return piecewise_expectation(
            y,
            [&](double v) {
                const double w = z * v;
                switch (part) {
                    case Part::lower: return number(v > 0.0 ? x.cdf(w) : from(x, w));
                    case Part::upper: return number(v > 0.0 ? x.survival(w) : below(x, w));
                    default: return number(x.density(w)) * (x.is_discrete() ? 1.0 : std::abs(v));
                }
            },
            std::move(cuts));
    });
}

auto both(const Result<double>& a, const Result<double>& b, auto f) -> Result<double> {
    return a.and_then([&](double u) { return b.transform([&](double v) { return f(u, v); }); });
}

// The union of two independent events, 1 - (1 - a)(1 - b).
auto either(double a, double b) -> double { return a + b - a * b; }

auto extreme_part(const Distribution& x, const Distribution& y, double z, Part part, bool largest) -> Result<double> {
    const auto times = [](double a, double b) { return a * b; };
    if (part == Part::lower) {
        return largest ? both(x.cdf(z), y.cdf(z), times) : both(x.cdf(z), y.cdf(z), either);
    }
    if (part == Part::upper) {
        return largest ? both(x.survival(z), y.survival(z), either) : both(x.survival(z), y.survival(z), times);
    }
    if (x.is_discrete() != y.is_discrete()) {
        return make_error<double>(MathError::not_implemented);  // atoms and a density together
    }
    // One of them is at z, and the other on the right side of it; both at z counts once.
    const auto second = largest ? y.cdf(z) : y.survival(z).and_then([&](double) { return from(y, z); });
    const auto first = largest ? below(x, z) : x.survival(z);
    return both(both(x.density(z), second, times), both(y.density(z), first, times), std::plus<>{});
}

auto combined(Combination op, const Distribution& x, const Distribution& y, double z, Part part) -> Result<double> {
    return check(z).and_then([&](double) -> Result<double> {
        if (std::isinf(z)) {
            return part == Part::density ? 0.0 : ((z > 0.0) == (part == Part::lower) ? 1.0 : 0.0);
        }
        switch (op) {
            case Combination::sum: return sum_part(x, y, z, part);
            case Combination::difference:
                return affine_distribution(y, -1.0, 0.0).and_then([&](const Distribution& minus) {
                    return sum_part(x, minus, z, part);
                });
            case Combination::product: return product_part(x, y, z, part);
            case Combination::ratio: return ratio_part(x, y, z, part);
            default: return extreme_part(x, y, z, part, op == Combination::maximum);
        }
    }).transform([part](double v) { return finished(part, v); });
}

}  // namespace

auto closed_combination(Combination op, const Distribution& x, const Distribution& y) -> Result<Distribution> {
    const FamilyName a = family_of(x);
    const FamilyName b = family_of(y);
    if (a.p.empty() || b.p.empty()) {
        return none();
    }
    switch (op) {
        case Combination::sum: return closed_sum(a, b);
        case Combination::difference: return closed_difference(a, b);
        case Combination::product:
            if (a.is("lognormal") && b.is("lognormal")) {
                return lognormal_distribution(a.p.front() + b.p.front(), std::hypot(a.p.back(), b.p.back()));
            }
            return a.is("bernoulli") && b.is("bernoulli") ? bernoulli_distribution(a.p.front() * b.p.front()) : none();
        case Combination::ratio: return closed_ratio(a, b);
        case Combination::maximum: return closed_extreme(a, b, true);
        case Combination::minimum: return closed_extreme(a, b, false);
    }
    return none();
}

auto combination_cdf(Combination op, const Distribution& x, const Distribution& y, double z) -> Result<double> {
    return combined(op, x, y, z, Part::lower);
}
auto combination_survival(Combination op, const Distribution& x, const Distribution& y, double z) -> Result<double> {
    return combined(op, x, y, z, Part::upper);
}
auto combination_density(Combination op, const Distribution& x, const Distribution& y, double z) -> Result<double> {
    return combined(op, x, y, z, Part::density);
}

}  // namespace nimblecas
