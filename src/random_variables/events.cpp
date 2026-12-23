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

// The logarithm of a tail, -infinity where the probability is 0.
auto log_or_nothing(const Result<double>& log_tail) -> Result<double> {
    return log_tail.or_else([](MathError e) { return e == MathError::domain_error ? Result<double>{-kInf} : make_error<double>(e); });
}

// log P(lower <= X <= upper), also where the probability itself underflows.
auto log_interval_mass(const Distribution& x, double lower, double upper) -> Result<double> {
    constexpr double kSmallest = 1e-290;
    return interval_mass(x, lower, upper).and_then([&](double mass) -> Result<double> {
        const auto [lowest, highest] = x.support();
        const double a = std::max(lower, lowest.value_or(-kInf));
        const double b = std::min(upper, highest.value_or(kInf));
        if (mass > kSmallest || !(a <= b)) {
            return std::log(mass);
        }
        // An interval so improbable is in one tail, unless it is very narrow; either tail then serves.
        const double before = x.is_discrete() ? std::nextafter(a, -kInf) : a;
        return x.cdf(b).and_then([&](double under) {
            const bool by_lower = under < 0.5;
            return log_or_nothing(by_lower ? x.log_cdf(b) : x.log_survival(before)).and_then([&](double larger) {
                return log_or_nothing(by_lower ? x.log_cdf(before) : x.log_survival(b)).and_then([&](double smaller) -> Result<double> {
                    const double share = larger == -kInf ? 0.0 : -std::expm1(smaller - larger);
                    if (x.is_discrete() || share > 1e-5 || !(a < b) || larger == -kInf) {
                        return share > 0.0 ? larger + std::log(share) : -kInf;
                    }
                    const auto density = [&](double w) { return std::exp(number(log_or_nothing(x.log_density(w))) - larger); };
                    return integrate_adaptive(density, a, b, {.absolute = 1e-300, .relative = 1e-12})
                        .transform([&](const QuadratureResult& r) { return larger + std::log(r.value); });
                });
            });
        });
    });
}

// The logarithm of the probability of disjoint intervals.
auto log_mass_of(const Distribution& x, const Intervals& event) -> Result<double> {
    Result<double> total = -kInf;
    for (const ProbabilityInterval& i : event) {
        total = total.and_then([&](double sum) {
            return log_interval_mass(x, i.lower, i.upper).transform([sum](double v) {
                const double high = std::max(sum, v);
                return std::isinf(high) ? high : high + std::log1p(std::exp(std::min(sum, v) - high));
            });
        });
    }
    return total;
}

auto possible(double log_p) -> Result<double> {
    return log_p > -kInf ? Result<double>{log_p} : make_error<double>(MathError::domain_error);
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
            return log_mass_of(x, b).and_then(possible).and_then([&](double whole) {
                return log_mass_of(x, common_part(a, b)).transform([whole](double part) { return std::exp(std::min(0.0, part - whole)); });
            });
        });
    });
}

auto conditional_expectation(const Distribution& x, const RealFunction& g, std::span<const ProbabilityInterval> condition)
    -> Result<double> {
    return disjoint(condition).and_then([&](const Intervals& pieces) {
        return log_mass_of(x, pieces).and_then(possible).and_then([&](double whole) {
            Result<double> total = 0.0;
            for (const ProbabilityInterval& i : pieces) {
                total = total.and_then([&](double sum) {
                    return log_interval_mass(x, i.lower, i.upper).and_then([&](double log_mass) -> Result<double> {
                        const double share = std::exp(log_mass - whole);
                        if (share == 0.0) {
                            return sum;
                        }
                        return truncated_distribution(x, i.lower, i.upper)
                            .and_then([&](const Distribution& part) { return part.expectation(g); })
                            .transform([=](double mean) { return sum + share * mean; });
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

// An error of at most max(absolute, relative * |value|).
struct Tolerance {
    double absolute;
    double relative;
};
constexpr double kTiny = 1e-300;  // in place of an absolute tolerance of 0
constexpr double kCrude = 1e-3;

auto over_range(const RealFunction& f, const DensityRange& range, Tolerance tolerance) -> Result<double> {
    return integrate_adaptive(f, range.lower, range.upper,
                              {.absolute = tolerance.absolute, .relative = tolerance.relative, .max_evaluations = 20'000,
                               .breakpoints = range.breakpoints})
        .transform([](const QuadratureResult& r) { return r.value; });
}

struct RectangleIntegral {
    double value;
    double peak;  // the largest integral along a line of constant x
};
// The double integral of f. The inner tolerance has to be tighter, or its error would look like noise. Its absolute part
// is in units of the largest line, for which `peak` is a lower bound: a line in a far tail needs no digits of its own.
auto over_rectangle(const std::function<double(double, double)>& f, const DensityRange& x, const DensityRange& y,
                    Tolerance outer, Tolerance inner, double peak = 0.0) -> Result<RectangleIntegral> {
    std::optional<MathError> first;
    // Below this a line consists of densities that have lost digits to underflow.
    const double width = y.upper - y.lower;
    const double least = std::isfinite(width) ? kTiny * std::max(1.0, width) : kTiny;
    return over_range(
               [&](double u) {
                   const auto line = over_range([&](double v) { return f(u, v); }, y, {std::max(least, inner.absolute * peak), inner.relative});
                   if (!line && !first) {
                       first = line.error();
                   }
                   peak = std::max(peak, std::abs(line.value_or(0.0)));
                   return number(line);
               },
               x, outer)
        .transform([&](double value) { return RectangleIntegral{value, peak}; })
        .transform_error([&](MathError e) { return first.value_or(e); });
}

// The integral of f >= 0 to a relative 1e-11. A crude one first gives the size.
auto positive_integral(const std::function<double(double, double)>& f, const DensityRange& x, const DensityRange& y)
    -> Result<RectangleIntegral> {
    return over_rectangle(f, x, y, {kTiny, kCrude}, {1e-6, kCrude}).and_then([&](const RectangleIntegral& crude) {
        return over_rectangle(f, x, y, {std::max(kTiny, 1e-11 * crude.value), 0.0}, {1e-13, 1e-12}, crude.peak);
    });
}

// The square root of a crude second moment, or 1 if there is none.
auto size_from(const Result<double>& second_moment) -> double {
    const double size = std::sqrt(second_moment.value_or(1.0));
    return size > 0.0 && std::isfinite(size) ? size : 1.0;
}

auto clipped(const DensityRange& range, const ProbabilityInterval& to) -> DensityRange {
    return {.lower = std::max(range.lower, to.lower), .upper = std::min(range.upper, to.upper), .breakpoints = range.breakpoints};
}

struct Sample {
    double at;
    double weight;     // of the piece of the range that it stands for
    double distance;   // from the finite end of an infinite range, or from 0
};
// Points all over a range: even ones, or for an infinite range two in each decade of the distance.
auto scan(const DensityRange& r) -> std::vector<Sample> {
    std::vector<Sample> out;
    if (std::isfinite(r.lower) && std::isfinite(r.upper)) {
        for (int k = 0; k < 40; ++k) {
            out.push_back({std::lerp(r.lower, r.upper, (k + 0.5) / 40.0), 1.0, 0.0});
        }
        return out;
    }
    const double origin = std::isfinite(r.lower) ? r.lower : (std::isfinite(r.upper) ? r.upper : 0.0);
    for (int k = -30; k <= 30; ++k) {
        const double distance = std::pow(10.0, 0.5 * k);
        for (const double p : {origin - distance, origin + distance}) {
            if (p > r.lower && p < r.upper) {
                out.push_back({p, distance, distance});
            }
        }
    }
    return out;
}

// The rule for an infinite range sees by itself what happens at distances near 1. If the density lives on another scale,
// this adds breakpoints that show it.
auto add_scales(const std::function<double(double, double)>& density, DensityRange& x, DensityRange& y) -> void {
    std::map<double, double> by_x;
    std::map<double, double> by_y;
    const auto rows = scan(x);
    const auto columns = scan(y);
    for (const Sample& u : rows) {
        for (const Sample& v : columns) {
            const double mass = density(u.at, v.at) * u.weight * v.weight;
            if (mass > 0.0) {
                by_x[u.distance] += mass;
                by_y[v.distance] += mass;
            }
        }
    }
    const auto show = [](const std::map<double, double>& mass, DensityRange& r) {
        const auto top = std::ranges::max_element(mass, {}, [](const auto& entry) { return entry.second; });
        if (top == mass.end() || top->first == 0.0 || (top->first > 0.2 && top->first < 5.0)) {
            return;
        }
        const double origin = std::isfinite(r.lower) ? r.lower : (std::isfinite(r.upper) ? r.upper : 0.0);
        for (const double p : {origin - 8.0 * top->first, origin, origin + 8.0 * top->first}) {
            if (p > r.lower && p < r.upper) {
                r.breakpoints.push_back(p);
            }
        }
    };
    show(by_x, x);
    show(by_y, y);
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
    add_scales(density, x, y);
    return positive_integral(density, x, y).and_then([&](const RectangleIntegral& total) -> Result<JointDensity> {
        if (!(std::abs(total.value - 1.0) <= 1e-8)) {
            return make_error<JointDensity>(MathError::domain_error);
        }
        JointDensity joint;
        joint.density_ = std::move(density);
        joint.x_ = std::move(x);
        joint.y_ = std::move(y);
        joint.peak_ = total.peak;
        return joint;
    });
}

auto JointDensity::expectation(const std::function<double(double, double)>& g) const -> Result<double> {
    return scaled_expectation(g, size_of(g));
}
auto JointDensity::size_of(const std::function<double(double, double)>& g) const -> double {
    const auto square = [&](double x, double y) {
        const double f = density_(x, y);
        return f == 0.0 ? 0.0 : f * std::pow(g(x, y), 2);
    };
    return size_from(over_rectangle(square, x_, y_, {kTiny, kCrude}, {1e-6, kCrude}).transform([](const RectangleIntegral& r) {
        return r.value;
    }));
}
auto JointDensity::scaled_expectation(const std::function<double(double, double)>& g, double size) const -> Result<double> {
    const auto weighted = [&](double x, double y) {
        const double f = density_(x, y);
        return f == 0.0 ? 0.0 : f * (g(x, y) / size);
    };
    return over_rectangle(weighted, x_, y_, {1e-11, 0.0}, {1e-13, 1e-12}, peak_).and_then([size](const RectangleIntegral& r) {
        return finite_or(r.value * size, MathError::overflow);
    });
}
auto JointDensity::centre(const std::function<double(double, double)>& g) const -> Result<Centre> {
    const double size = size_of(g);
    return scaled_expectation(g, size).and_then([&](double m) -> Result<Centre> {
        const double variance = size * size - m * m;
        if (variance > 0.01 * size * size) {
            return Centre{m, std::sqrt(variance)};
        }
        // The error is relative to the size of g, which here is far larger than its deviation, so correct the mean once.
        const auto rest = [&](double x, double y) { return g(x, y) - m; };
        const double deviation = size_of(rest);
        return scaled_expectation(rest, deviation).transform([&](double shift) { return Centre{m + shift, deviation}; });
    });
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
    return positive_integral(density_, a, b).transform([](const RectangleIntegral& r) { return std::clamp(r.value, 0.0, 1.0); });
}

auto JointDensity::marginal_x(double x) const -> Result<double> {
    if (std::isnan(x)) {
        return make_error<double>(MathError::domain_error);
    }
    return x < x_.lower || x > x_.upper || std::isinf(x)
               ? Result<double>{0.0}
               : over_range([&](double y) { return density_(x, y); }, y_, {kTiny, 1e-12});
}
auto JointDensity::marginal_y(double y) const -> Result<double> {
    if (std::isnan(y)) {
        return make_error<double>(MathError::domain_error);
    }
    return y < y_.lower || y > y_.upper || std::isinf(y)
               ? Result<double>{0.0}
               : over_range([&](double x) { return density_(x, y); }, x_, {kTiny, 1e-12});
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
        const auto weighted = [&](const RealFunction& h) {
            return [this, &g, h, f, x](double y) {
                const double weight = density_(x, y) / f;
                return weight == 0.0 ? 0.0 : weight * h(g(y));
            };
        };
        const double size = size_from(over_range(weighted([](double v) { return v * v; }), y_, {kTiny, kCrude}));
        return over_range(weighted([size](double v) { return v / size; }), y_, {1e-11, 0.0})
            .and_then([size](double v) { return finite_or(v * size, MathError::overflow); });
    });
}

auto JointDensity::covariance() const -> Result<double> {
    return centre([](double x, double) { return x; }).and_then([&](const Centre& a) {
        return centre([](double, double y) { return y; }).and_then([&](const Centre& b) {
            return scaled_expectation([&](double x, double y) { return (x - a.mean) * (y - b.mean); }, a.deviation * b.deviation);
        });
    });
}
auto JointDensity::correlation() const -> Result<double> {
    // The moments of the variables in units of their crude deviations, which are in the range of a double.
    return centre([](double x, double) { return x; }).and_then([&](const Centre& a) {
        return centre([](double, double y) { return y; }).and_then([&](const Centre& b) {
            const auto u = [&](double x) { return (x - a.mean) / a.deviation; };
            const auto v = [&](double y) { return (y - b.mean) / b.deviation; };
            return scaled_expectation([&](double x, double y) { return u(x) * v(y); }, 1.0).and_then([&](double both) {
                return scaled_expectation([&](double x, double) { return u(x) * u(x); }, 1.0).and_then([&](double p) {
                    return scaled_expectation([&](double, double y) { return v(y) * v(y); }, 1.0).transform([&](double q) {
                        return std::clamp(both / std::sqrt(p * q), -1.0, 1.0);
                    });
                });
            });
        });
    });
}
auto JointDensity::mutual_information() const -> Result<double> {
    // H(X) + H(Y) - H(X, Y), so that only the last is a double integral of single evaluations.
    const auto entropy = [](double f) { return f > 0.0 ? -f * std::log(f) : 0.0; };
    const auto line = [&](const DensityRange& range, auto marginal) {
        return over_range([&](double v) { return entropy(number(marginal(v))); }, range, {1e-10, 0.0});
    };
    return line(x_, [&](double x) { return marginal_x(x); }).and_then([&](double a) {
        return line(y_, [&](double y) { return marginal_y(y); }).and_then([&](double b) {
            return over_rectangle([&](double x, double y) { return entropy(density_(x, y)); }, x_, y_, {1e-11, 0.0},
                                  {1e-13, 1e-12}, peak_)
                .transform([=](const RectangleIntegral& both) { return std::max(0.0, a + b - both.value); });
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
