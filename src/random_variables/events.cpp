// Events, conditioning, joint densities and functions of a variable.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.quadrature;
import :numeric;

namespace nimblecas {

auto interval_mass(const Distribution& x, double lower, double upper) -> Result<double> {
    if (!(lower <= upper)) {
        return 0.0;
    }
    return from(x, lower).and_then([&](double above) {
        return x.cdf(upper).and_then([&](double under) {
            // P(X >= lower) - P(X > upper), the mirror image, or 1 - P(X < lower) - P(X > upper).
            const double larger = above < 0.5 ? above : (under < 0.5 ? under : 1.0);
            const Result<double> left = above < 0.5 ? Result<double>{0.0} : below(x, lower);
            const Result<double> right = above >= 0.5 && under < 0.5 ? Result<double>{0.0} : x.survival(upper);
            return left.and_then([&](double u) {
                return right.and_then([&](double v) -> Result<double> {
                    const double difference = std::max(0.0, larger - u - v);
                    const auto [lowest, highest] = x.support();
                    const double a = std::max(lower, lowest.value_or(-kInf));
                    const double b = std::min(upper, highest.value_or(kInf));
                    if (x.is_discrete() || difference > 1e-5 * larger || !(a < b) || larger == 0.0) {
                        return difference;
                    }
                    return integrate_adaptive([&](double w) { return number(x.density(w)) / larger; }, a, b,
                                              {.absolute = 1e-300, .relative = 1e-12})
                        .transform([&](const QuadratureResult& r) { return r.value * larger; });
                });
            });
        });
    });
}

auto piecewise_expectation(const Distribution& x, const RealFunction& h, std::vector<double> cuts) -> Result<double> {
    const auto [lowest, highest] = x.support();
    const double low = lowest.value_or(-kInf);
    const double high = highest.value_or(kInf);
    std::erase_if(cuts, [&](double c) { return !(c > low && c < high); });
    if (x.is_discrete() || cuts.empty()) {
        return x.expectation(h);
    }
    std::ranges::sort(cuts);
    // Two images of one point may differ by rounding, and no law fits in between.
    const auto close = [](double a, double b) { return b - a <= 1e-13 * std::max(std::abs(a), std::abs(b)); };
    cuts.erase(std::ranges::unique(cuts, close).begin(), cuts.end());
    // Some size of h. A piece where h is negligible against it need not converge to its own scale.
    double size = 0.0;
    for (const auto& [a, b] : std::views::zip(cuts, cuts | std::views::drop(1))) {
        const double v = std::abs(h(std::midpoint(a, b)));
        size = std::isfinite(v) ? std::max(size, v) : size;
    }
    const auto mean_over = [&](const Distribution& part) {
        return part.expectation(h).or_else([&](MathError e) {
            return e == MathError::not_converged && size > 0.0
                       ? part.expectation([&](double v) { return h(v) + size; }).transform([&](double v) { return v - size; })
                       : make_error<double>(e);
        });
    };
    cuts.push_back(high);
    Result<double> total = 0.0;
    double left = low;
    for (const double right : cuts) {
        total = total.and_then([&](double sum) {
            return interval_mass(x, left, right).and_then([&](double mass) -> Result<double> {
                if (mass < 1e-290) {
                    return sum;
                }
                return truncated_distribution(x, left, right)
                    .and_then(mean_over)
                    .transform([=](double mean) { return sum + mass * mean; });
            });
        });
        left = right;
    }
    return total;
}

namespace {

using Intervals = std::vector<ProbabilityInterval>;

// The same event as disjoint intervals in increasing order.
auto disjoint(std::span<const ProbabilityInterval> event) -> Result<Intervals> {
    if (!std::ranges::all_of(event, [](const ProbabilityInterval& i) { return i.lower <= i.upper; })) {
        return make_error<Intervals>(MathError::domain_error);
    }
    Intervals sorted(event.begin(), event.end());
    std::ranges::sort(sorted, {}, &ProbabilityInterval::lower);
    Intervals merged;
    for (const ProbabilityInterval& i : sorted) {
        if (!merged.empty() && i.lower <= merged.back().upper) {
            merged.back().upper = std::max(merged.back().upper, i.upper);
        } else {
            merged.push_back(i);
        }
    }
    return merged;
}

auto common_part(const Intervals& a, const Intervals& b) -> Intervals {
    Intervals both;
    for (const ProbabilityInterval& i : a) {
        for (const ProbabilityInterval& j : b) {
            const ProbabilityInterval c{std::max(i.lower, j.lower), std::min(i.upper, j.upper)};
            if (c.lower <= c.upper) {
                both.push_back(c);
            }
        }
    }
    return both;
}

auto mass_of(const Distribution& x, const Intervals& event) -> Result<double> {
    Result<double> total = 0.0;
    for (const ProbabilityInterval& i : event) {
        total = total.and_then([&](double sum) {
            return interval_mass(x, i.lower, i.upper).transform([sum](double p) { return std::min(1.0, sum + p); });
        });
    }
    return total;
}

auto positive_mass(double p) -> Result<double> {
    return p > 0.0 ? Result<double>{p} : make_error<double>(MathError::domain_error);
}

}  // namespace

auto event_probability(const Distribution& x, std::span<const ProbabilityInterval> event) -> Result<double> {
    return disjoint(event).and_then([&](const Intervals& i) { return mass_of(x, i); });
}

auto conditional_probability(const Distribution& x, std::span<const ProbabilityInterval> event,
                             std::span<const ProbabilityInterval> condition) -> Result<double> {
    return disjoint(event).and_then([&](const Intervals& a) {
        return disjoint(condition).and_then([&](const Intervals& b) {
            return mass_of(x, b).and_then(positive_mass).and_then([&](double whole) {
                return mass_of(x, common_part(a, b)).transform([whole](double part) { return std::min(1.0, part / whole); });
            });
        });
    });
}

auto conditional_expectation(const Distribution& x, const RealFunction& g, std::span<const ProbabilityInterval> condition)
    -> Result<double> {
    return disjoint(condition).and_then([&](const Intervals& pieces) {
        return mass_of(x, pieces).and_then(positive_mass).and_then([&](double whole) {
            Result<double> total = 0.0;
            for (const ProbabilityInterval& i : pieces) {
                total = total.and_then([&](double sum) {
                    return interval_mass(x, i.lower, i.upper).and_then([&](double mass) -> Result<double> {
                        if (mass == 0.0) {
                            return sum;
                        }
                        return truncated_distribution(x, i.lower, i.upper)
                            .and_then([&](const Distribution& part) { return part.expectation(g); })
                            .transform([=](double mean) { return sum + mass / whole * mean; });
                    });
                });
            }
            return total;
        });
    });
}

auto total_mean_and_variance(const Distribution& y, const RealFunction& conditional_mean,
                             const RealFunction& conditional_variance) -> Result<MeanAndVariance> {
    return y.expectation(conditional_mean).and_then([&](double mean) {
        const auto spread = [&](double v) {
            const double d = conditional_mean(v) - mean;
            return conditional_variance(v) + d * d;
        };
        return y.expectation(spread).transform([mean](double variance) { return MeanAndVariance{mean, variance}; });
    });
}

// --- A joint density ---

namespace {

auto over_range(const RealFunction& f, const DensityRange& range, double tolerance) -> Result<double> {
    return integrate_adaptive(f, range.lower, range.upper,
                              {.absolute = tolerance, .relative = 0.0, .max_evaluations = 20'000,
                               .breakpoints = range.breakpoints})
        .transform([](const QuadratureResult& r) { return r.value; });
}

// The double integral of f. The inner tolerance is tighter, or its error would look like noise.
auto over_rectangle(const std::function<double(double, double)>& f, const DensityRange& x, const DensityRange& y)
    -> Result<double> {
    std::optional<MathError> inner;
    return over_range(
               [&](double u) {
                   const auto line = over_range([&](double v) { return f(u, v); }, y, 1e-13);
                   if (!line && !inner) {
                       inner = line.error();
                   }
                   return number(line);
               },
               x, 1e-11)
        .transform_error([&](MathError e) { return inner.value_or(e); });
}

auto clipped(const DensityRange& range, const ProbabilityInterval& to) -> DensityRange {
    return {.lower = std::max(range.lower, to.lower), .upper = std::min(range.upper, to.upper), .breakpoints = range.breakpoints};
}

auto is_range(const DensityRange& r) -> bool {
    return r.lower < r.upper && std::ranges::all_of(r.breakpoints, [](double b) { return std::isfinite(b); });
}

}  // namespace

auto JointDensity::make(std::function<double(double, double)> density, DensityRange x, DensityRange y)
    -> Result<JointDensity> {
    if (!is_range(x) || !is_range(y)) {
        return make_error<JointDensity>(MathError::domain_error);
    }
    return over_rectangle(density, x, y).and_then([&](double total) -> Result<JointDensity> {
        if (!(std::abs(total - 1.0) <= 1e-8)) {
            return make_error<JointDensity>(MathError::domain_error);
        }
        JointDensity joint;
        joint.density_ = std::move(density);
        joint.x_ = std::move(x);
        joint.y_ = std::move(y);
        return joint;
    });
}

auto JointDensity::expectation(const std::function<double(double, double)>& g) const -> Result<double> {
    return over_rectangle([&](double x, double y) {
        const double f = density_(x, y);
        return f == 0.0 ? 0.0 : f * g(x, y);
    }, x_, y_);
}

auto JointDensity::probability(ProbabilityInterval x, ProbabilityInterval y) const -> Result<double> {
    if (!(x.lower <= x.upper) || !(y.lower <= y.upper)) {
        return make_error<double>(MathError::domain_error);
    }
    const DensityRange a = clipped(x_, x);
    const DensityRange b = clipped(y_, y);
    if (!is_range(a) || !is_range(b)) {
        return 0.0;  // outside the rectangle, or without an area
    }
    return over_rectangle(density_, a, b).transform([](double p) { return std::clamp(p, 0.0, 1.0); });
}

auto JointDensity::marginal_x(double x) const -> Result<double> {
    if (std::isnan(x)) {
        return make_error<double>(MathError::domain_error);
    }
    return x < x_.lower || x > x_.upper || std::isinf(x)
               ? Result<double>{0.0}
               : over_range([&](double y) { return density_(x, y); }, y_, 1e-12);
}
auto JointDensity::marginal_y(double y) const -> Result<double> {
    if (std::isnan(y)) {
        return make_error<double>(MathError::domain_error);
    }
    return y < y_.lower || y > y_.upper || std::isinf(y)
               ? Result<double>{0.0}
               : over_range([&](double x) { return density_(x, y); }, x_, 1e-12);
}

auto JointDensity::conditional_y(double y, double x) const -> Result<double> {
    return marginal_x(x).and_then(positive_mass).and_then([&](double f) -> Result<double> {
        if (std::isnan(y)) {
            return make_error<double>(MathError::domain_error);
        }
        return y < y_.lower || y > y_.upper || std::isinf(y) ? Result<double>{0.0}
                                                              : finite_or(density_(x, y) / f, MathError::domain_error);
    });
}
auto JointDensity::conditional_expectation_y(const RealFunction& g, double x) const -> Result<double> {
    return marginal_x(x).and_then(positive_mass).and_then([&](double f) {
        return over_range([&](double y) {
            const double weight = density_(x, y) / f;
            return weight == 0.0 ? 0.0 : weight * g(y);
        }, y_, 1e-11);
    });
}

auto JointDensity::covariance() const -> Result<double> {
    return expectation([](double x, double) { return x; }).and_then([&](double a) {
        return expectation([](double, double y) { return y; }).and_then([&](double b) {
            return expectation([=](double x, double y) { return (x - a) * (y - b); });
        });
    });
}
auto JointDensity::correlation() const -> Result<double> {
    const auto variance = [&](const std::function<double(double, double)>& g) {
        return expectation(g).and_then([&](double m) {
            return expectation([&](double x, double y) { return std::pow(g(x, y) - m, 2); });
        });
    };
    return covariance().and_then([&](double c) {
        return variance([](double x, double) { return x; }).and_then([&](double a) {
            return variance([](double, double y) { return y; }).transform([&](double b) {
                return std::clamp(c / std::sqrt(a * b), -1.0, 1.0);
            });
        });
    });
}
auto JointDensity::mutual_information() const -> Result<double> {
    // H(X) + H(Y) - H(X, Y), so that only the last is a double integral of single evaluations.
    const auto entropy = [](double f) { return f > 0.0 ? -f * std::log(f) : 0.0; };
    const auto line = [&](const DensityRange& range, auto marginal) {
        return over_range([&](double v) { return entropy(number(marginal(v))); }, range, 1e-10);
    };
    return line(x_, [&](double x) { return marginal_x(x); }).and_then([&](double a) {
        return line(y_, [&](double y) { return marginal_y(y); }).and_then([&](double b) {
            return over_rectangle([&](double x, double y) { return entropy(density_(x, y)); }, x_, y_)
                .transform([=](double both) { return std::max(0.0, a + b - both); });
        });
    });
}

// --- A monotone function of a variable ---

namespace {

auto check_image(const Distribution& x, double y) -> Result<double> {
    if (x.is_discrete()) {
        return make_error<double>(MathError::not_implemented);
    }
    return std::isnan(y) ? make_error<double>(MathError::domain_error) : Result<double>{y};
}
auto is_rising(const Distribution& x, const MonotoneMap& map) -> Result<bool> {
    return x.quantile(0.25).and_then([&](double a) {
        return x.quantile(0.75).and_then([&](double b) -> Result<bool> {
            const double u = map.forward(a);
            const double v = map.forward(b);
            return u < v || v < u ? Result<bool>{u < v} : make_error<bool>(MathError::domain_error);
        });
    });
}

}  // namespace

auto image_density(const Distribution& x, const MonotoneMap& map, double y) -> Result<double> {
    return check_image(x, y).and_then([&](double v) { return x.density(map.inverse(v)); }).and_then([&](double f) {
        return f == 0.0 ? Result<double>{0.0} : finite_or(f * std::abs(map.inverse_derivative(y)), MathError::domain_error);
    });
}
auto image_cdf(const Distribution& x, const MonotoneMap& map, double y) -> Result<double> {
    return check_image(x, y).and_then([&](double v) {
        return is_rising(x, map).and_then([&](bool rising) {
            const double back = map.inverse(v);
            return rising ? x.cdf(back) : x.survival(back);
        });
    });
}
auto image_quantile(const Distribution& x, const MonotoneMap& map, double p) -> Result<double> {
    return check_image(x, p)
        .and_then([&](double) { return is_rising(x, map); })
        .and_then([&](bool rising) { return rising ? x.quantile(p) : x.survival_quantile(p); })
        .and_then([&](double v) { return finite_or(map.forward(v), MathError::domain_error); });
}

}  // namespace nimblecas
