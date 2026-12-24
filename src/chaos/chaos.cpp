// @author Olumuyiwa Oluwasanmi

module nimblecas.chaos;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;
import nimblecas.discrete_maps;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;
using Points = std::vector<Vec>;

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto dot(const Vec& a, const Vec& b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }

// Modified Gram-Schmidt in place, adding the logarithms of the lengths to `sums`.
auto factorise(Points& vectors, Vec& sums) -> Result<void> {
    for (std::size_t i = 0; i < vectors.size(); ++i) {
        Vec& v = vectors[i];
        const double before = std::sqrt(dot(v, v));
        for (std::size_t j = 0; j < i; ++j) {
            const double along = dot(v, vectors[j]);
            std::ranges::transform(v, vectors[j], v.begin(), [along](double a, double b) { return a - along * b; });
        }
        const double size = std::sqrt(dot(v, v));
        if (!(size > 0.0) || !std::isfinite(size)) {
            return make_error<void>(MathError::undefined_value);
        }
        // What is left after so much cancellation is the error of the difference quotients.
        if (i > 0 && size < 1e-10 * before) {
            return make_error<void>(MathError::not_converged);
        }
        for (double& x : v) {
            x /= size;
        }
        sums[i] += std::log(size);
    }
    return {};
}

auto identity(std::size_t n) -> Points {
    Points out(n, Vec(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        out[i][i] = 1.0;
    }
    return out;
}

// The derivative of a function applied to a unit vector v, by a central difference along v. The step suits a function that
// varies over lengths of 1 + |x|; now and then it is compared with a shorter one, and reduced for a function that varies
// faster.
class Directional {
public:
    template <class G>
    auto operator()(const G& g, const Vec& x, const Vec& v) -> Result<Vec> {
        const double widest = 6e-6 * (1.0 + std::sqrt(dot(x, x)));
        if (until_check_ > 0) {
            --until_check_;
            return quotient(g, x, v, widest).transform([](Quotient q) { return std::move(q.value); });
        }
        // Two agreements in a row: with steps far too long the quotients are noise, and may agree once by chance.
        double share = std::min(1.0, 200.0 * share_);
        return quotient(g, x, v, share * widest).and_then([&](Quotient wide) -> Result<Vec> {
            std::optional<Vec> agreed;
            return try_find_first(std::views::iota(0, 40), [&](int cut) -> Result<std::optional<Vec>> {
                return quotient(g, x, v, share * widest / kCut).and_then([&](auto next) -> Result<std::optional<Vec>> {
                    Vec change = wide.value;
                    std::ranges::transform(change, next.value, change.begin(), std::minus{});
                    const double gap = std::sqrt(dot(change, change));
                    if (gap > 1e-4 * std::sqrt(dot(wide.value, wide.value)) && gap * share * widest > 1e-10 * wide.image) {
                        agreed.reset();
                    } else if (agreed) {
                        until_check_ = share_ == 1.0 ? 8 : 0;
                        return std::move(*agreed);
                    } else {
                        agreed = std::move(wide.value);
                        share_ = share;
                    }
                    share /= kCut;
                    wide = std::move(next);
                    return {};
                });
            }).and_then([&](auto decided) -> Result<Vec> {
                if (decided) {
                    return *std::move(decided);
                }
                return make_error<Vec>(MathError::not_converged);
            });
        });
    }

private:
    static constexpr double kCut = 3.7;
    struct Quotient {
        Vec value;
        double image;  // the size of g there
    };
    template <class G>
    static auto quotient(const G& g, const Vec& x, const Vec& v, double h) -> Result<Quotient> {
        Vec high = x;
        Vec low = x;
        for (std::size_t i = 0; i < x.size(); ++i) {
            high[i] += h * v[i];
            low[i] -= h * v[i];
        }
        return g(high).and_then([&](Vec up) {
            return g(low).transform([&](const Vec& down) {
                const double image = std::sqrt(std::max(dot(up, up), dot(down, down)));
                std::ranges::transform(up, down, up.begin(), [h](double a, double b) { return (a - b) / (2.0 * h); });
                return Quotient{std::move(up), image};
            });
        });
    }

    double share_ = 1.0;
    int until_check_ = 0;
};

auto spectrum_of(const Vec& half, double half_length, const Vec& whole, double length) -> LyapunovSpectrum {
    LyapunovSpectrum out{Vec(whole.size()), 0.0};
    for (std::size_t i = 0; i < whole.size(); ++i) {
        out.exponents[i] = whole[i] / length;
        out.drift = std::max(out.drift, std::abs(out.exponents[i] - half[i] / half_length));
    }
    std::ranges::sort(out.exponents, std::greater{});
    return out;
}

// Least squares line through (x, y).
auto fit(const Vec& x, const Vec& y) -> Result<DimensionEstimate> {
    if (x.size() < 2) {
        return make_error<DimensionEstimate>(MathError::domain_error);
    }
    const auto n = static_cast<double>(x.size());
    const double mx = std::accumulate(x.begin(), x.end(), 0.0) / n;
    const double my = std::accumulate(y.begin(), y.end(), 0.0) / n;
    double sxx = 0.0;
    double sxy = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sxx += (x[i] - mx) * (x[i] - mx);
        sxy += (x[i] - mx) * (y[i] - my);
    }
    if (!(sxx > 0.0)) {
        return make_error<DimensionEstimate>(MathError::domain_error);
    }
    const double slope = sxy / sxx;
    double squares = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double miss = y[i] - my - slope * (x[i] - mx);
        squares += miss * miss;
    }
    return DimensionEstimate{slope, std::sqrt(squares / n)};
}

auto usable(const Points& points, double low, double high, std::size_t count) -> Result<void> {
    if (points.size() < 2 || !(low > 0.0) || !(high > low) || !std::isfinite(high) || count < 2 || count > 64) {
        return make_error<void>(MathError::domain_error);
    }
    const std::size_t n = points.front().size();
    if (n == 0 || !std::ranges::all_of(points, [n](const Vec& p) { return p.size() == n && finite(p); })) {
        return make_error<void>(MathError::domain_error);
    }
    if (points.size() > max_chaos_points || n > 32) {
        return make_error<void>(MathError::not_implemented);
    }
    return {};
}

// log(a / b), also where the quotient does not fit in a double. The quotient comes first because a
// common power of two then cancels exactly.
auto log_ratio(double a, double b) -> double {
    const double quotient = a / b;
    return std::isfinite(quotient) && quotient > 0.0 ? std::log(quotient) : std::log(a) - std::log(b);
}

auto radius(double low, double high, std::size_t k, std::size_t count) -> double {
    const double part = static_cast<double>(k) / static_cast<double>(count - 1);
    const double quotient = high / low;
    return std::isfinite(quotient) ? low * std::pow(quotient, part)
                                   : std::clamp(std::exp(std::lerp(std::log(low), std::log(high), part)), low, high);
}

auto distance_between(const Vec& a, const Vec& b) -> double {
    double squares = 0.0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        squares += (x - y) * (x - y);
    }
    if (squares > 1e-280 && std::isfinite(squares)) {
        return std::sqrt(squares);
    }
    // The squares left the range of a double; the distance itself may not have.
    double distance = 0.0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        distance = std::hypot(distance, x - y);
    }
    return distance;
}

// Minus the mean, in units of half the range; a constant or a non-finite series is returned as it is.
auto standardised(std::span<const double> series) -> Vec {
    Vec out(series.begin(), series.end());
    if (out.empty() || !finite(out)) {
        return out;
    }
    const auto [least, most] = std::ranges::minmax(out);
    const double middle = 0.5 * least + 0.5 * most;
    const double reach = 0.5 * most - 0.5 * least;
    if (!(reach > 0.0)) {
        return out;
    }
    for (double& v : out) {
        v = (v - middle) / reach;
    }
    const double mean = std::accumulate(out.begin(), out.end(), 0.0) / static_cast<double>(out.size());
    for (double& v : out) {
        v -= mean;
    }
    return out;
}

auto median(Vec v) -> double {
    std::ranges::sort(v);
    const std::size_t half = v.size() / 2;
    return v.size() % 2 == 1 ? v[half] : 0.5 * (v[half] + *std::ranges::max_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(half)));
}

}  // namespace

auto map_lyapunov_spectrum(const DiscreteMap& f, std::span<const double> x0, std::size_t iterations,
                           std::size_t transient) -> Result<LyapunovSpectrum> {
    using Out = LyapunovSpectrum;
    const std::size_t n = x0.size();
    if (!f || n == 0 || !finite(x0) || iterations < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > 8 || iterations > max_orbit_length || transient > max_orbit_length) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto g = [&f](const Vec& x) -> Result<Vec> {
        Vec out(x.size());
        return f(x, out).and_then([&]() -> Result<Vec> {
            if (!finite(out)) {
                return make_error<Vec>(MathError::undefined_value);
            }
            return out;
        });
    };
    Vec x(x0.begin(), x0.end());
    return try_for_each(std::views::iota(0UZ, transient), [&](std::size_t k) -> Result<void> {
        return g(x).transform(assign_to(x));
    }).and_then([&]() -> Result<LyapunovSpectrum> {
        Directional directional;
        Points tangent = identity(n);
        Vec sums(n, 0.0);
        Vec half(n, 0.0);
        return try_for_each(std::views::iota(0UZ, iterations), [&](std::size_t k) -> Result<void> {
            return try_for_each(tangent, [&](Vec& v) -> Result<void> {
                return directional(g, x, v).transform(assign_to(v));
            }).and_then([&] { return factorise(tangent, sums); }).and_then([&] { return g(x); }).transform([&](auto next) {
                x = std::move(next);
                if (k + 1 == iterations / 2) {
                    half = sums;
                }
            });
        }).and_then([&]() -> Result<LyapunovSpectrum> { return spectrum_of(half, static_cast<double>(iterations / 2), sums, static_cast<double>(iterations)); });
    });
}

auto flow_lyapunov_spectrum(const OdeRhs& f, std::span<const double> x0, double time,
                            const FlowLyapunovOptions& options) -> Result<LyapunovSpectrum> {
    using Out = LyapunovSpectrum;
    const std::size_t n = x0.size();
    if (!f || n == 0 || !finite(x0) || !(time > 0.0) || !(options.step > 0.0) || !(options.transient >= 0.0) ||
        options.renormalise == 0 || !std::isfinite(time) || !std::isfinite(options.step) ||
        !std::isfinite(options.transient)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double steps_wanted = std::ceil(time / options.step);
    const double skipped = std::ceil(options.transient / options.step);
    if (n > 8 || !(steps_wanted + skipped <= 1e7) || steps_wanted < 2) {
        return make_error<Out>(n > 8 || steps_wanted >= 2 ? MathError::not_implemented : MathError::domain_error);
    }
    const double h = options.step;
    double now = 0.0;
    const auto rate = [&](const Vec& x) -> Result<Vec> {
        Vec out(x.size());
        return f(now, x, out).and_then([&]() -> Result<Vec> {
            if (!finite(out)) {
                return make_error<Vec>(MathError::undefined_value);
            }
            return out;
        });
    };
    Directional directional;
    // One Runge-Kutta step of the state and the tangent vectors together.
    const auto advance = [&](Vec& x, Points& tangent) -> Result<void> {
        const double start = now;
        const std::array<double, 4> at{0.0, 0.5, 0.5, 1.0};
        const std::array<double, 4> weight{1.0, 2.0, 2.0, 1.0};
        Vec total = x;
        Points totals = tangent;
        Vec slope(n, 0.0);
        Points slopes(tangent.size(), Vec(n, 0.0));
        return try_for_each(std::views::iota(0UZ, 4UZ), [&](std::size_t stage) -> Result<void> {
            now = start + at.at(stage) * h;
            Vec y = x;
            Points w = tangent;
            for (std::size_t i = 0; i < n; ++i) {
                y[i] += at.at(stage) * h * slope[i];
                for (std::size_t j = 0; j < w.size(); ++j) {
                    w[j][i] += at.at(stage) * h * slopes[j][i];
                }
            }
            return rate(y).and_then([&](auto k) -> Result<void> {
                return try_for_each(std::views::iota(0UZ, w.size()), [&](std::size_t j) -> Result<void> {
                    const double size = std::sqrt(dot(w[j], w[j]));
                    Vec unit = w[j];
                    for (double& v : unit) {
                        v /= size;
                    }
                    return directional(rate, y, unit).transform([&](auto image) {
                        for (double& v : image) {
                            v *= size;
                        }
                        slopes[j] = std::move(image);
                    });
                }).transform([&] {
                    slope = std::move(k);
                    for (std::size_t i = 0; i < n; ++i) {
                        total[i] += weight.at(stage) * h / 6.0 * slope[i];
                        for (std::size_t j = 0; j < w.size(); ++j) {
                            totals[j][i] += weight.at(stage) * h / 6.0 * slopes[j][i];
                        }
                    }
                });
            });
        }).and_then([&]() -> Result<void> {
            now = start + h;
            if (!finite(total)) {
                return make_error<void>(MathError::undefined_value);
            }
            x = std::move(total);
            tangent = std::move(totals);
            return {};
        });
    };
    Vec x(x0.begin(), x0.end());
    Points none;
    return try_for_each(std::views::iota(0UZ, static_cast<std::size_t>(skipped)), [&](std::size_t) -> Result<void> {
        return advance(x, none);
    }).and_then([&]() -> Result<LyapunovSpectrum> {
        const auto steps = static_cast<std::size_t>(steps_wanted);
        Points tangent = identity(n);
        Vec sums(n, 0.0);
        Vec half(n, 0.0);
        double half_time = 0.0;
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, steps + 1)), [&](std::size_t k) -> Result<void> {
            return advance(x, tangent).and_then([&]() -> Result<void> {
                return ((k % options.renormalise == 0 || k == steps || k == steps / 2) ? factorise(tangent, sums) : Result<void>{}).transform([&] {
                    if (k == steps / 2) {
                        half = sums;
                        half_time = static_cast<double>(k) * h;
                    }
                });
            });
        }).and_then([&]() -> Result<LyapunovSpectrum> { return spectrum_of(half, half_time, sums, static_cast<double>(steps) * h); });
    });
}

auto kaplan_yorke_dimension(std::span<const double> exponents) -> Result<double> {
    if (exponents.empty() || !finite(exponents)) {
        return make_error<double>(MathError::domain_error);
    }
    Vec sorted(exponents.begin(), exponents.end());
    std::ranges::sort(sorted, std::greater{});
    double sum = 0.0;
    double count = 0.0;
    for (const double l : sorted) {
        if (sum + l < 0.0) {
            return count + sum / std::abs(l);
        }
        sum += l;
        count += 1.0;
    }
    return count;
}

auto correlation_dimension(const std::vector<std::vector<double>>& points, double low, double high,
                           std::size_t count) -> Result<DimensionEstimate> {
    return usable(points, low, high, count).and_then([&]() -> Result<DimensionEstimate> {
        // Count each pair at the smallest radius that holds it.
        Vec pairs(count, 0.0);
        const double span = log_ratio(high, low);
        for (std::size_t i = 0; i < points.size(); ++i) {
            for (std::size_t j = i + 1; j < points.size(); ++j) {
                const double distance = distance_between(points[i], points[j]);
                if (distance >= high) {
                    continue;
                }
                const double place = distance < low
                                         ? 0.0
                                         : std::floor(log_ratio(distance, low) / span * static_cast<double>(count - 1)) + 1.0;
                const auto bin = static_cast<std::size_t>(std::min(place, static_cast<double>(count) - 1.0));
                pairs[bin] += 1.0;
            }
        }
        Vec x;
        Vec y;
        double total = 0.0;
        for (std::size_t k = 0; k < count; ++k) {
            total += pairs[k];
            if (total > 0.0) {
                x.push_back(std::log(radius(low, high, k, count)));
                y.push_back(std::log(total));
            }
        }
        return fit(x, y);
    });
}

auto box_counting_dimension(const std::vector<std::vector<double>>& points, double low, double high,
                            std::size_t count) -> Result<DimensionEstimate> {
    return usable(points, low, high, count).and_then([&]() -> Result<DimensionEstimate> {
        Vec x;
        Vec y;
        for (std::size_t k = 0; k < count; ++k) {
            const double side = radius(low, high, k, count);
            std::set<Vec> boxes;
            for (const Vec& p : points) {
                Vec box = p;
                for (double& v : box) {
                    v = std::floor(v / side);
                }
                if (!finite(box)) {
                    return make_error<DimensionEstimate>(MathError::overflow);
                }
                boxes.insert(std::move(box));
            }
            x.push_back(-std::log(side));
            y.push_back(std::log(static_cast<double>(boxes.size())));
        }
        return fit(x, y);
    });
}

auto delay_embedding(std::span<const double> series, std::size_t dimension, std::size_t lag)
    -> Result<std::vector<std::vector<double>>> {
    using Out = std::vector<std::vector<double>>;
    if (dimension == 0 || lag == 0 || series.empty() || !finite(series)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (series.size() > max_chaos_points || dimension > 32) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (dimension > 1 && lag > (series.size() - 1) / (dimension - 1)) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t count = series.size() - (dimension - 1) * lag;
    Out out(count);
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t d = 0; d < dimension; ++d) {
            const std::size_t at = i + d * lag;
            out[i].push_back(series[at]);
        }
    }
    return out;
}

auto false_neighbour_fractions(std::span<const double> values, std::size_t max_dimension, std::size_t lag,
                               double ratio) -> Result<std::vector<double>> {
    const Vec series = standardised(values);
    using Out = std::vector<double>;
    if (max_dimension == 0 || lag == 0 || series.empty() || !finite(series) || !(ratio > 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (series.size() > max_chaos_points || max_dimension > 12) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (lag > series.size() / (max_dimension + 1) || series.size() < max_dimension * lag + 3) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    for (std::size_t d = 1; d <= max_dimension; ++d) {
        // Only the points that also have the next coordinate.
        const std::size_t count = series.size() - d * lag;
        double false_ones = 0.0;
        double judged = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            double best = std::numeric_limits<double>::infinity();
            std::size_t nearest = i;
            for (std::size_t j = 0; j < count; ++j) {
                double squares = 0.0;
                for (std::size_t c = 0; c < d && squares < best; ++c) {
                    const std::size_t a = i + c * lag;
                    const std::size_t b = j + c * lag;
                    squares += (series[a] - series[b]) * (series[a] - series[b]);
                }
                if (j != i && squares < best && squares > 0.0) {
                    best = squares;
                    nearest = j;
                }
            }
            if (nearest == i) {
                continue;
            }
            const std::size_t a = i + d * lag;
            const std::size_t b = nearest + d * lag;
            false_ones += std::abs(series[a] - series[b]) > ratio * std::sqrt(best) ? 1.0 : 0.0;
            judged += 1.0;
        }
        if (judged == 0.0) {
            return make_error<Out>(MathError::domain_error);
        }
        out.push_back(false_ones / judged);
    }
    return out;
}

auto zero_one_test(std::span<const double> values) -> Result<double> {
    // The mean only adds an oscillation, but a large one, in which the rest is lost.
    const Vec series = standardised(values);
    if (series.size() < 200 || !finite(series)) {
        return make_error<double>(MathError::domain_error);
    }
    if (series.size() > max_chaos_points) {
        return make_error<double>(MathError::not_implemented);
    }
    const std::size_t n = series.size();
    const std::size_t lags = std::min<std::size_t>(n / 10, 500);
    // A constant series does not move at all.
    if (std::ranges::all_of(series, [&](double v) { return std::abs(v - series.front()) == 0.0; })) {
        return 0.0;
    }
    Vec results;
    for (int k = 0; k < 41; ++k) {
        // Frequencies spread over (pi/5, 4 pi/5), away from the resonances at 0 and pi.
        const double c = std::numbers::pi * (0.2 + 0.6 * std::fmod(0.5 + 0.6180339887498949 * k, 1.0));
        Vec p(n + 1, 0.0);
        Vec q(n + 1, 0.0);
        std::size_t j = 0;
        for (const double v : series) {
            const double angle = c * static_cast<double>(j + 1);
            const std::size_t next = j + 1;
            p[next] = p[j] + v * std::cos(angle);
            q[next] = q[j] + v * std::sin(angle);
            ++j;
        }
        Vec time;
        Vec displacement;
        for (std::size_t lag = 1; lag <= lags; ++lag) {
            const std::size_t terms = n - lags;
            double sum = 0.0;
            for (std::size_t i = 1; i <= terms; ++i) {
                const std::size_t later = i + lag;
                const double dp = p[later] - p[i];
                const double dq = q[later] - q[i];
                sum += dp * dp + dq * dq;
            }
            time.push_back(static_cast<double>(lag));
            displacement.push_back(sum / static_cast<double>(terms));
        }
        const auto count = static_cast<double>(time.size());
        const double mt = std::accumulate(time.begin(), time.end(), 0.0) / count;
        const double md = std::accumulate(displacement.begin(), displacement.end(), 0.0) / count;
        double stt = 0.0;
        double sdd = 0.0;
        double std_ = 0.0;
        for (std::size_t i = 0; i < time.size(); ++i) {
            stt += (time[i] - mt) * (time[i] - mt);
            sdd += (displacement[i] - md) * (displacement[i] - md);
            std_ += (time[i] - mt) * (displacement[i] - md);
        }
        const double correlation = sdd > 0.0 ? std_ / std::sqrt(stt * sdd) : 0.0;
        if (!std::isfinite(correlation)) {
            return make_error<double>(MathError::overflow);
        }
        results.push_back(correlation);
    }
    return median(std::move(results));
}

}  // namespace nimblecas
