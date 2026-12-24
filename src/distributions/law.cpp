// What can be computed for any family from its density and its tails, and the public class.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {
constexpr double kStep = 1e-13;  // how close to a step of a discrete CDF a level counts as on it
}

auto reached(const Tails& t, const Level& level) -> bool {
    const double sign = level.strict ? -1.0 : 1.0;
    if (level.upper || level.p > 0.5) {
        // 1 - p is exact here; half a unit in the last place of p is what p itself does not say.
        const double q = level.upper ? level.p : 1.0 - level.p;
        const double slack = sign * (kStep * q + (level.upper ? 0.0 : 0x1p-54));
        return level.strict ? t.upper < q + slack : t.upper <= q + slack;
    }
    const double least = level.p * (1.0 - sign * kStep);
    return level.strict ? t.lower > least : t.lower >= least;
}

auto well_conditioned(std::span<const double> terms, double size) -> std::optional<double> {
    Accumulator sum;
    double largest = 0.0;
    for (const double t : terms) {
        sum.add(t);
        largest = std::max(largest, std::abs(t));
    }
    const double value = sum.total();
    const double scale = std::max(std::abs(value), size);
    return largest * 1e-14 <= 1e-11 * scale ? std::optional{value} : std::nullopt;
}

namespace {

constexpr int kMaxSummands = 4'000'000;

// The least point of a discrete law that satisfies `level`.
auto discrete_quantile(const Law& law, const Level& level) -> Result<double> {
    const auto [lowest, highest] = law.range();
    double miss = lowest - 1.0;
    double hit = highest;
    double step = 1.0;
    const auto branch = [&]() -> Result<void> {
        if (!std::isfinite(lowest)) {
            return tails_at(law, 0.0).and_then([&](const auto& at_zero) -> Result<void> {
                miss = hit = 0.0;
                const bool falling = reached(at_zero, level);
                bool done = false;
                return try_repeat([&] { return !done && falling; }, [&]() -> Result<void> {
                    miss = hit - step;
                    return tails_at(law, miss).and_then([&](const auto& t) -> Result<void> {
                        if (!reached(t, level)) {
                            done = true;
                            return {};
                        }
                        hit = miss;
                        step *= 2.0;
                        return {};
                    });
                }).transform([&] {
                    if (miss == 0.0) {
                        hit = highest;
                        step = 1.0;
                    }
                });
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<double> {
        // Doubling from below finds a bracket near the answer; then halve it.
        return try_repeat([&] { return hit - miss > 1.0; }, [&]() -> Result<void> {
            const bool galloping = hit == highest && miss + step < hit;
            const double x = galloping ? miss + step : std::floor(std::midpoint(miss, hit));
            if (std::abs(x) > 0x1p53) {
                return make_error<void>(MathError::overflow);
            }
            return tails_at(law, x).transform([&](const auto& t) {
                (reached(t, level) ? hit : miss) = x;
                step *= 2.0;
            });
        }).and_then([&]() -> Result<double> { return std::move(hit); });
    });
}

// The same without a lattice, by halving the doubles between the ends.
auto scattered_quantile(const Law& law, const Level& level) -> Result<double> {
    const auto [lowest, highest] = law.range();
    double miss = std::max(lowest, -std::numeric_limits<double>::max());
    double hit = std::min(highest, std::numeric_limits<double>::max());
    const auto at_lowest = tails_at(law, miss);
    if (!at_lowest || reached(*at_lowest, level)) {
        return at_lowest.transform([=](const Tails&) { return miss; });
    }
    double x = middle(miss, hit);
    return try_repeat([&] { return x > miss && x < hit; }, [&]() -> Result<void> {
        return tails_at(law, x).transform([&](const auto& t) {
            (reached(t, level) ? hit : miss) = x;
            x = middle(miss, hit);
        });
    }).and_then([&]() -> Result<double> { return std::move(hit); });
}

auto continuous_quantile(const Law& law, const Level& level) -> Result<double> {
    const auto [lowest, highest] = law.range();
    const bool by_upper = level.upper || level.p > 0.5;
    const double target = by_upper ? level.log_upper() : level.log_lower();
    const auto excess = [&](double x) {
        return tails_at(law, x).transform(
            [&](const Tails& t) { return by_upper ? target - t.log_upper : t.log_lower - target; });
    };
    constexpr double kLargest = std::numeric_limits<double>::max();
    return bracketed_root(excess, std::max(lowest, -kLargest), std::min(highest, kLargest)).and_then([](double x) {
        return std::abs(x) >= kLargest * (1.0 - 0x1p-49) ? make_error<double>(MathError::overflow) : Result<double>{x};
    });
}

auto binomial(std::size_t n, std::size_t k) -> double {
    double c = 1.0;
    for (std::size_t i = 1; i <= k; ++i) {
        c = c * static_cast<double>(n - k + i) / static_cast<double>(i);
    }
    return std::round(c);
}

// E[(X + shift)^n] from the raw moments; empty if there are none or they cancel.
auto shifted_moment(const Law& law, std::size_t n, double shift, double size) -> Moment {
    std::vector<double> terms;
    for (std::size_t k = 0; k <= n; ++k) {
        const Moment m = k == 0 ? Moment{Result<double>{1.0}} : law.raw(k);
        if (!m || !*m) {
            return m;
        }
        terms.push_back(binomial(n, k) * std::pow(shift, static_cast<double>(n - k)) * **m);
    }
    const auto value = well_conditioned(terms, size);
    return value ? Moment{finite_result(*value)} : std::nullopt;
}

// Moment n from the cumulants, the first of them replaced by `first`.
auto from_cumulants(const Law& law, std::size_t n, double first, double size) -> Moment {
    std::vector<double> cumulants;
    for (std::size_t k = 1; k <= n; ++k) {
        const Moment c = k == 1 ? Moment{Result<double>{first}} : law.cumulant(k);
        if (!c || !*c) {
            return c;
        }
        cumulants.push_back(**c);
    }
    std::vector<double> moments{1.0};
    std::vector<double> terms;
    for (std::size_t m = 1; m <= n; ++m) {
        terms.clear();
        double choose = 1.0;  // binomial(m - 1, k - 1)
        std::size_t k = 1;
        for (const auto& [cumulant, moment] :
             std::views::zip(cumulants | std::views::take(m), moments | std::views::reverse)) {
            terms.push_back(choose * cumulant * moment);
            choose = std::round(choose * static_cast<double>(m - k) / static_cast<double>(k));
            ++k;
        }
        const auto value = well_conditioned(terms, m == n ? size : kInf);
        if (!value) {
            return std::nullopt;
        }
        moments.push_back(*value);
    }
    return finite_result(moments.back());
}

auto check_order(const Law& law, std::size_t n) -> Result<double> {
    if (n > kMaxMomentOrder) {
        return make_error<double>(MathError::not_implemented);
    }
    const auto order = static_cast<double>(n);
    return n == 0 || order < law.moment_limit() ? Result<double>{order}
                                                : make_error<double>(MathError::undefined_value);
}

auto as_density(double log_value) -> Result<double> {
    return log_value == kInf ? make_error<double>(MathError::undefined_value) : finite_result(std::exp(log_value));
}
auto as_logarithm(double log_value) -> Result<double> {
    if (std::isinf(log_value)) {
        return make_error<double>(log_value > 0.0 ? MathError::undefined_value : MathError::domain_error);
    }
    return log_value;
}

// Keeps the first error of a computation inside a callback that can only return a number.
class ErrorNote {
public:
    [[nodiscard]] auto value_of(const Result<double>& r) -> double {
        if (!r && !error_) {
            error_ = r.error();
        }
        return r.value_or(std::numeric_limits<double>::quiet_NaN());
    }
    [[nodiscard]] auto prefer(MathError other) const -> MathError { return error_.value_or(other); }

private:
    std::optional<MathError> error_;
};

// The sum of g(k) P(k) from the median outwards.
auto summed_expectation(const Law& law, const RealFunction& g) -> Result<double> {
    return discrete_quantile(law, {.p = 0.5}).and_then([&](double middle) -> Result<double> {
        const auto [lowest, highest] = law.range();
        Accumulator sum;
        double absolute = 0.0;
        for (const double direction : {1.0, -1.0}) {
            double previous = 0.0;
            double k = direction > 0.0 ? middle : middle - 1.0;
            for (int count = 0; k >= lowest && k <= highest; ++count, k += direction) {
                const auto log_mass = law.log_density(k);
                if (!log_mass) {
                    return log_mass;
                }
                const double mass = std::exp(*log_mass);
                const double value = g(k);
                if (!std::isfinite(value)) {
                    return make_error<double>(MathError::domain_error);
                }
                sum.add(mass * value);
                absolute += mass * std::abs(value);
                // Stop when a geometric series with the last ratio has nothing left to add, also for
                // terms as large as those before.
                const double term = mass * std::max(std::abs(value), absolute > 0.0 ? absolute : 1.0);
                const double ratio = term / previous;
                if (term == 0.0 || (ratio < 1.0 && term * ratio <= 1e-17 * absolute * (1.0 - ratio))) {
                    // Unless this is only a gap, with more probability behind it.
                    const auto t = tails_at(law, k);
                    if (!t || (direction > 0.0 ? t->upper : t->lower - mass) < 1e-15) {
                        break;
                    }
                }
                if (count == kMaxSummands) {
                    return make_error<double>(MathError::not_converged);
                }
                previous = term;
            }
        }
        return finite_result(sum.total());
    });
}

}  // namespace

auto partial_expectation(const Law& law, const RealFunction& g, bool upper, double from, double to) -> Result<double> {
    ErrorNote note;
    const auto at = [&](double p) {
        const auto x = quantile_at(law, {.p = p, .upper = upper}).or_else([&](MathError e) {
            // So far out that only its size matters, and with a weight that no sum can see.
            return e == MathError::overflow && p < 1e-30
                       ? Result<double>{upper ? std::numeric_limits<double>::max() : -std::numeric_limits<double>::max()}
                       : make_error<double>(e);
        });
        return note.value_of(x.transform(g));
    };
    double size = 0.0;
    for (const double share : {0.9, 0.6, 0.2, 0.02, 2e-3}) {
        size += 0.2 * std::abs(at(from + share * (to - from)));
    }
    size *= to - from;
    QuadratureOptions options{.absolute = 5e-13 * size, .relative = 2e-12, .max_evaluations = 1000};
    for (const double k : law.kinks()) {
        const double p = upper ? 1.0 - k : k;
        // A kink within rounding of an end would leave a panel with no doubles in it.
        const double margin = 1e-14 * (to - from);
        if (p - from > margin && to - p > margin) {
            options.breakpoints.push_back(p);
        }
    }
    // Only p = 0 can be singular. Far from it, on the scale of the range, the nodes that crowd at the
    // ends of the double exponential rule would coincide after rounding.
    const bool singular = to - from >= 1e-3 * to;
    const auto integral = [&] {
        return (singular ? integrate_endpoint_singular(at, from, to, options) : integrate_adaptive(at, from, to, options)).transform([](const QuadratureResult& r) { return r.value; });
    };
    return integral()
        .or_else([&](MathError) {
            options.absolute = 2e-10 * size;
            options.relative = 1e-10;
            options.max_evaluations = 20'000;
            return integral();
        })
        .transform_error([&](MathError e) { return note.prefer(e); });
}

auto density_expectation(const Law& law, const RealFunction& g) -> Result<double> {
    const auto at = [&](double p) { return quantile_at(law, {.p = std::min(p, 1.0 - p), .upper = p > 0.5}); };
    return at(0.25).and_then([&](double lower) {
        return at(0.5).and_then([&](double middle) {
            return at(0.75).and_then([&](double upper) -> Result<double> {
                // With x = middle + width sinh(y) an algebraic tail is exponential in y.
                const double width = upper - lower;
                if (!(width > 0.0)) {
                    return finite_result(g(middle));
                }
                const Range range = law.range();
                const auto place = [&](double x) { return std::asinh((x - middle) / width); };
                // An infinite range ends here where the probability beyond is 1e-120.
                const auto end = [&](double bound, bool above) {
                    const auto far = std::isinf(bound) ? quantile_at(law, {.p = 1e-120, .upper = above}) : Result<double>{bound};
                    return place(far.value_or(above ? 1e300 : -1e300));
                };
                const double from = end(range.lower, false);
                const double to = end(range.upper, true);
                ErrorNote note;
                const auto term = [&](double y) {
                    const double x = middle + width * std::sinh(y);
                    return note.value_of(log_density_at(law, x).transform([&](double v) {
                        return v == -kInf ? 0.0 : g(x) * std::exp(v + std::log(width * std::cosh(y)));
                    }));
                };
                const double size = (std::abs(g(lower)) + std::abs(g(middle)) + std::abs(g(upper))) / 3.0;
                QuadratureOptions options{.absolute = 5e-13 * size, .relative = 2e-12, .max_evaluations = 5000};
                const auto cut = [&](double y) {
                    if (y > from && y < to) {
                        options.breakpoints.push_back(y);
                    }
                };
                for (const double y : {-64.0, -16.0, -4.0, -1.0, 0.0, 1.0, 4.0, 16.0, 64.0}) {
                    cut(y);
                }
                for (const double p : law.kinks()) {
                    cut(at(p).transform(place).value_or(from));
                }
                std::ranges::sort(options.breakpoints);
                const auto integral = [&] { return integrate_adaptive(term, from, to, options); };
                return integral()
                    .or_else([&](MathError) {
                        options.absolute = 2e-10 * size;
                        options.relative = 1e-10;
                        return integral();
                    })
                    .transform_error([&](MathError e) { return note.prefer(e); })
                    .and_then([&](const QuadratureResult& r) -> Result<double> {
                        // Unless the integrand is gone where an infinite range was cut, the mean may be infinite.
                        const double left = std::isinf(range.lower) ? std::abs(term(from)) : 0.0;
                        const double right = std::isinf(range.upper) ? std::abs(term(to)) : 0.0;
                        return left + right <= 1e-13 * std::max(size, std::abs(r.value)) ? finite_result(r.value)
                                                                                         : make_error<double>(MathError::not_converged);
                    });
            });
        });
    });
}

auto Law::left_tails(double x) const -> Result<Tails> { return tails(x); }

auto Law::integrated_moment(std::size_t n, double center) const -> Result<double> {
    const std::pair key{n, center};
    {
        const std::scoped_lock guard(memory_lock_);
        if (const auto known = memory_.find(key); known != memory_.end()) {
            return known->second;
        }
    }
    const auto order = static_cast<double>(n);
    const auto value = expectation([=](double x) { return std::pow(x - center, order); });
    const std::scoped_lock guard(memory_lock_);
    memory_.emplace(key, value);
    return value;
}

auto Law::expectation(const RealFunction& g) const -> Result<double> {
    if (discrete()) {
        return lattice() ? summed_expectation(*this, g) : make_error<double>(MathError::not_implemented);
    }
    if (costly_tails()) {
        return density_expectation(*this, g);
    }
    return partial_expectation(*this, g, false, 0.0, 0.5).and_then([&](double low) {
        return partial_expectation(*this, g, true, 0.0, 0.5).and_then([&](double high) { return finite_result(low + high); });
    });
}

auto Law::draw(Rng& rng) const -> Result<double> { return quantile_at(*this, draw_level(rng)); }

auto log_density_at(const Law& law, double x) -> Result<double> {
    if (std::isnan(x)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto [lowest, highest] = law.range();
    if (x < lowest || x > highest || std::isinf(x) || (law.lattice() && x != std::floor(x))) {
        return -kInf;
    }
    return law.log_density(x).and_then([](double v) {
        return std::isnan(v) ? make_error<double>(MathError::not_converged) : Result<double>{v};
    });
}

auto tails_at(const Law& law, double x) -> Result<Tails> {
    if (std::isnan(x)) {
        return make_error<Tails>(MathError::domain_error);
    }
    const auto [lowest, highest] = law.range();
    if (x < lowest || x == -kInf || (x == lowest && !law.discrete())) {
        return from_lower(0.0);
    }
    if (x >= highest) {
        return from_upper(0.0);
    }
    return law.tails(law.lattice() ? std::floor(x) : x).and_then([](const Tails& t) {
        // A family that lost its number must not pass it on.
        return std::isnan(t.lower) || std::isnan(t.upper) ? make_error<Tails>(MathError::not_converged) : Result<Tails>{t};
    });
}

auto left_tails_at(const Law& law, double x) -> Result<Tails> {
    if (!law.discrete() || std::isnan(x) || std::isinf(x)) {
        return tails_at(law, x);
    }
    if (law.lattice()) {
        return tails_at(law, std::ceil(x) - 1.0);
    }
    const auto [lowest, highest] = law.range();
    if (x <= lowest) {
        return from_lower(0.0);
    }
    return x > highest ? Result<Tails>{from_upper(0.0)} : law.left_tails(x);
}

auto quantile_at(const Law& law, const Level& level) -> Result<double> {
    const auto solve = [&] {
        if (const auto closed = law.closed_quantile(level)) {
            return *closed;
        }
        if (law.lattice()) {
            return discrete_quantile(law, level);
        }
        return law.discrete() ? scattered_quantile(law, level) : continuous_quantile(law, level);
    };
    return solve().and_then(finite_result);
}

auto log_interval(const Law& law, double from, double to) -> Result<double> {
    const auto [lowest, highest] = law.range();
    const double lower = std::max(from, lowest);
    const double upper = std::min(to, highest);
    if (!(lower <= upper)) {
        return -kInf;
    }
    return left_tails_at(law, lower).and_then([&](const Tails& below) {
        return tails_at(law, upper).and_then([&](const Tails& at) -> Result<double> {
            double difference = 0.0;
            double larger = 0.0;  // the logarithm of what was subtracted from
            if (below.upper < 0.5) {
                larger = below.log_upper;
                difference = log_subtract(larger, at.log_upper);
            } else if (at.lower < 0.5) {
                larger = at.log_lower;
                difference = log_subtract(larger, below.log_lower);
            } else {
                difference = std::log1p(-std::min(1.0, below.lower + at.upper));
            }
            if (law.discrete() || difference >= larger - 11.0 || lower == upper || larger == -kInf) {
                return difference;
            }
            // The two tails agree in 5 digits or more, so integrate the density instead.
            ErrorNote note;
            const auto density = [&](double x) {
                return note.value_of(log_density_at(law, x).transform([&](double v) { return std::exp(v - larger); }));
            };
            const auto mass = [&](double relative) { return integrate_adaptive(density, lower, upper, {.absolute = 1e-300, .relative = relative}); };
            // Between ends so close that the density hardly changes, the estimate of the error sees the rounding
            // of the density, enlarged up to 2000 times. The value is as good as elsewhere.
            return mass(1e-12)
                .or_else([&](MathError e) { return e == MathError::not_converged ? mass(1e-10) : make_error<QuadratureResult>(e); })
                .transform([&](const QuadratureResult& r) { return larger + std::log(r.value); })
                .transform_error([&](MathError e) { return note.prefer(e); });
        });
    });
}

auto raw_moment_of(const Law& law, std::size_t n) -> Result<double> {
    return check_order(law, n).and_then([&](double order) -> Result<double> {
        if (n == 0) {
            return 1.0;
        }
        if (const Moment m = law.raw(n)) {
            return *m;
        }
        if (const Moment first = law.cumulant(1)) {
            return first->and_then([&](double mean) -> Result<double> {
                // E|X|^n is at least E[X^2]^(n / 2).
                const double second = law.cumulant(2).value_or(0.0).value_or(0.0) + mean * mean;
                if (const Moment m = from_cumulants(law, n, mean, n == 1 ? 0.0 : std::pow(second, 0.5 * order))) {
                    return *m;
                }
                return law.integrated_moment(n, 0.0);
            });
        }
        return law.integrated_moment(n, 0.0);
    });
}

auto central_moment_of(const Law& law, std::size_t n) -> Result<double> {
    return check_order(law, n).and_then([&](double order) -> Result<double> {
        if (n == 0) {
            return 1.0;
        }
        if (n == 1 || (n % 2 == 1 && law.center())) {
            return 0.0;
        }
        if (const Moment m = law.central(n)) {
            return *m;
        }
        const auto rest = [&](double size) -> Result<double> {
            if (const Moment m = from_cumulants(law, n, 0.0, size)) {
                return *m;
            }
            return raw_moment_of(law, 1).and_then([&](double mean) {
                const Moment m = shifted_moment(law, n, -mean, size);
                return m ? *m : law.integrated_moment(n, mean);
            });
        };
        // E|X - mean|^n is at least variance^(n / 2).
        return n == 2 ? rest(0.0) : central_moment_of(law, 2).and_then([&](double variance) {
            return rest(std::pow(variance, 0.5 * order));
        });
    });
}

namespace {

// E[((X - mean) / deviation)^n], also where the moments themselves leave the range of a double.
auto standardized_moment(const Law& law, std::size_t n, double variance) -> Result<double> {
    if (!(variance > 0.0)) {
        return make_error<double>(MathError::undefined_value);
    }
    const double deviation = std::sqrt(variance);
    if (deviation > 1e-70 && deviation < 1e70) {
        return central_moment_of(law, n).and_then([&](double m) {
            return finite_result(n == 3 ? m / variance / deviation : m / variance / variance);
        });
    }
    return check_order(law, n).and_then([&](double order) {
        return raw_moment_of(law, 1).and_then([&](double mean) {
            return law.expectation([=](double x) { return std::pow((x - mean) / deviation, order); });
        });
    });
}

}  // namespace

auto skewness_of(const Law& law) -> Result<double> {
    if (const auto standard = law.standard()) {
        return skewness_of(*standard->law).transform([&](double g) { return standard->mirrored ? 0.0 - g : g; });
    }
    return central_moment_of(law, 2).and_then([&](double v) { return standardized_moment(law, 3, v); });
}

auto excess_kurtosis_of(const Law& law) -> Result<double> {
    if (law.moment_limit() <= 4.0) {
        return make_error<double>(MathError::undefined_value);
    }
    if (const auto standard = law.standard()) {
        return excess_kurtosis_of(*standard->law);
    }
    return central_moment_of(law, 2).and_then([&](double v) -> Result<double> {
        if (const Moment fourth = v > 0.0 ? law.cumulant(4) : Moment{}) {
            return fourth->and_then([=](double c) { return finite_result(c / v / v); });
        }
        return standardized_moment(law, 4, v).transform([](double m) { return m - 3.0; });
    });
}

auto entropy_of(const Law& law) -> Result<double> {
    if (const auto closed = law.closed_entropy()) {
        return *closed;
    }
    ErrorNote note;
    return law
        .expectation([&](double x) {
            // A point with probability 0 adds nothing to the entropy.
            return note.value_of(log_density_at(law, x).transform([](double v) { return v == -kInf ? 0.0 : -v; }));
        })
        .transform_error([&](MathError e) { return note.prefer(e); });
}

namespace {

class LocatedLaw final : public Law {
public:
    LocatedLaw(std::string text, std::vector<double> parameters, LawPtr base, double location, double scale)
        : text_(std::move(text)), parameters_(std::move(parameters)), base_(std::move(base)), location_(location),
          scale_(scale) {}

    [[nodiscard]] auto describe() const -> std::string override { return text_; }
    [[nodiscard]] auto parameters() const -> std::vector<double> override { return parameters_; }
    [[nodiscard]] auto range() const -> Range override {
        const auto [low, high] = base_->range();
        return scale_ > 0.0 ? Range{out(low), out(high)} : Range{out(high), out(low)};
    }
    [[nodiscard]] auto discrete() const -> bool override { return base_->discrete(); }
    [[nodiscard]] auto lattice() const -> bool override {
        return base_->lattice() && scale_ == std::floor(scale_) && location_ == std::floor(location_);
    }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double jacobian = discrete() ? 0.0 : std::log(std::abs(scale_));
        return log_density_at(*base_, in(x)).transform([=](double v) { return v - jacobian; });
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return scale_ > 0.0 ? tails_at(*base_, in(x)) : left_tails_at(*base_, in(x)).transform(swapped);
    }
    [[nodiscard]] auto left_tails(double x) const -> Result<Tails> override {
        return scale_ > 0.0 ? left_tails_at(*base_, in(x)) : tails_at(*base_, in(x)).transform(swapped);
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        // Reflection turns the least point with P(Y <= y) >= p into the least with P(X > x) < p.
        const Level inner = scale_ > 0.0 ? level : Level{level.p, !level.upper, !level.strict};
        return quantile_at(*base_, inner).transform([this](double z) { return out(z); });
    }
    [[nodiscard]] auto moment_limit() const -> double override { return base_->moment_limit(); }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return base_->cumulant(n).transform([&](const Result<double>& c) {
            return c.transform([&](double v) { return power(n) * v + (n == 1 ? location_ : 0.0); });
        });
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        if (n == 1) {
            return raw_moment_of(*base_, 1).transform([this](double m) { return out(m); });
        }
        if (location_ == 0.0) {
            return raw_moment_of(*base_, n).and_then([&](double m) { return finite_result(power(n) * m); });
        }
        const auto size = raw_moment_of(*base_, 2).transform([&](double m) {
            return std::pow(m, 0.5 * static_cast<double>(n));
        });
        return shifted_moment(*base_, n, location_ / scale_, n == 2 ? 0.0 : size.value_or(0.0))
            .transform([&](const Result<double>& m) {
                return m.and_then([&](double v) { return finite_result(power(n) * v); });
            });
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        return central_moment_of(*base_, n).and_then([&](double m) { return finite_result(power(n) * m); });
    }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return base_->center().transform([this](double c) { return out(c); });
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return base_->mode().transform([this](double m) {
            // Of two neighbouring modes the least is wanted, which a reflection swaps.
            const bool swap = scale_ < 0.0 && base_->lattice() &&
                              log_density_at(*base_, m + 1.0).value_or(-kInf) >=
                                  log_density_at(*base_, m).value_or(kInf) - 1e-12;
            return out(swap ? m + 1.0 : m);
        });
    }
    [[nodiscard]] auto one_peak() const -> bool override { return base_->one_peak(); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return base_->closed_entropy().transform(
            [this](double h) { return h + (discrete() ? 0.0 : std::log(std::abs(scale_))); });
    }
    [[nodiscard]] auto kinks() const -> std::vector<double> override {
        auto all = base_->kinks();
        if (scale_ < 0.0) {
            std::ranges::transform(all, all.begin(), [](double p) { return 1.0 - p; });
        }
        return all;
    }
    [[nodiscard]] auto costly_tails() const -> bool override { return base_->costly_tails(); }
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double> override {
        return base_->expectation([&](double z) { return g(out(z)); });
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        return base_->draw(rng).transform([this](double z) { return out(z); }).and_then(finite_result);
    }
    [[nodiscard]] auto standard() const -> std::optional<Standard> override {
        return Standard{base_, scale_ < 0.0};
    }
    // Only where the base has a law of its own for it.
    [[nodiscard]] auto ordered(double k, double n) const -> std::optional<Result<LawPtr>> override {
        const auto inner = base_->ordered(scale_ > 0.0 ? k : n - k + 1.0, n);
        return inner.transform([&](const Result<LawPtr>& law) {
            return law.transform([&](const LawPtr& z) {
                return located(std::format("order_statistic({}, {}, {})", text_, k, n), {}, z, location_, scale_);
            });
        });
    }
    [[nodiscard]] auto affine(double a, double b) const -> std::optional<Result<LawPtr>> override {
        const double location = a * location_ + b;
        const double scale = a * scale_;
        if (!std::isfinite(location) || !std::isfinite(scale) || scale == 0.0) {
            return make_error<LawPtr>(MathError::overflow);
        }
        return located(std::format("affine({}, {}, {})", a, b, text_), {}, base_, location, scale);
    }

private:
    [[nodiscard]] auto out(double z) const -> double { return location_ + scale_ * z; }
    [[nodiscard]] auto in(double x) const -> double {
        // The ends map to the ends exactly, because the density may have a pole there.
        const auto [low, high] = base_->range();
        if (x == out(low) || x == out(high)) {
            return x == out(low) ? low : high;
        }
        const double z = (x - location_) / scale_;
        const double near = std::round(z);
        if (!base_->lattice() || !(std::abs(z - near) < 1e-3)) {
            return z;
        }
        // The division may miss an integer by a rounding error, so compare x with the image.
        const double image = out(near);
        return x == image ? near : near + ((x > image) == (scale_ > 0.0) ? 0.5 : -0.5);
    }
    [[nodiscard]] auto power(std::size_t n) const -> double { return std::pow(scale_, static_cast<double>(n)); }

    std::string text_;
    std::vector<double> parameters_;
    LawPtr base_;
    double location_;
    double scale_;
};

}  // namespace

auto located(std::string text, std::vector<double> parameters, LawPtr base, double location, double scale)
    -> LawPtr {
    return std::make_shared<LocatedLaw>(std::move(text), std::move(parameters), std::move(base), location, scale);
}

auto least_mode(const Law& law, double candidate) -> double {
    return log_density_at(law, candidate - 1.0).value_or(-kInf) >=
                   log_density_at(law, candidate).value_or(kInf) - 1e-12
               ? candidate - 1.0
               : candidate;
}

// --- The public class ---

auto DistributionAccess::make(LawPtr law) -> Distribution { return Distribution{std::move(law)}; }
auto DistributionAccess::law(const Distribution& d) -> LawPtr { return d.law_; }

auto Distribution::to_string() const -> std::string { return law_->describe(); }
auto Distribution::parameters() const -> std::vector<double> { return law_->parameters(); }
auto Distribution::is_discrete() const -> bool { return law_->discrete(); }
auto Distribution::support() const -> DistributionSupport {
    const auto end = [](double v) { return std::isfinite(v) ? std::optional{v} : std::nullopt; };
    const auto [low, high] = law_->range();
    return {end(low), end(high)};
}

auto Distribution::density(double x) const -> Result<double> { return log_density_at(*law_, x).and_then(as_density); }
auto Distribution::log_density(double x) const -> Result<double> {
    return log_density_at(*law_, x).and_then(as_logarithm);
}
auto Distribution::cdf(double x) const -> Result<double> { return tails_at(*law_, x).transform([](const Tails& t) { return t.lower; }); }
auto Distribution::survival(double x) const -> Result<double> { return tails_at(*law_, x).transform([](const Tails& t) { return t.upper; }); }
auto Distribution::log_cdf(double x) const -> Result<double> {
    return tails_at(*law_, x).transform([](const Tails& t) { return t.log_lower; }).and_then(as_logarithm);
}
auto Distribution::log_survival(double x) const -> Result<double> {
    return tails_at(*law_, x).transform([](const Tails& t) { return t.log_upper; }).and_then(as_logarithm);
}

auto Distribution::quantile(double p) const -> Result<double> {
    if (!(p >= 0.0 && p <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto [low, high] = law_->range();
    if (p == 0.0 || p == 1.0) {
        return finite_value(p == 0.0 ? low : high);
    }
    if (p == 0.5 && !law_->discrete() && law_->center()) {
        return *law_->center();
    }
    return quantile_at(*law_, {.p = p});
}
auto Distribution::survival_quantile(double q) const -> Result<double> {
    return q > 0.0 && q < 0.5 ? quantile_at(*law_, {.p = q, .upper = true})
           : q >= 0.5 && q < 1.0 && law_->discrete() ? quantile_at(*law_, {.p = q, .upper = true})
                                                     : quantile(1.0 - q);
}
auto Distribution::median() const -> Result<double> { return quantile(0.5); }

auto Distribution::hazard(double x) const -> Result<double> {
    return left_tails_at(*law_, x).and_then([&](const Tails& t) {
        return t.log_upper == -kInf ? make_error<double>(MathError::domain_error)
                                    : log_density_at(*law_, x)
                                          .transform([&](double v) { return v - t.log_upper; })
                                          .and_then(as_density);
    });
}

auto Distribution::mean() const -> Result<double> { return raw_moment_of(*law_, 1); }
auto Distribution::variance() const -> Result<double> { return central_moment_of(*law_, 2); }
auto Distribution::standard_deviation() const -> Result<double> {
    return variance().transform([](double v) { return std::sqrt(v); });
}
auto Distribution::skewness() const -> Result<double> { return skewness_of(*law_); }
auto Distribution::excess_kurtosis() const -> Result<double> { return excess_kurtosis_of(*law_); }
auto Distribution::kurtosis() const -> Result<double> {
    return excess_kurtosis().transform([](double k) { return 3.0 + k; });
}
auto Distribution::raw_moment(std::size_t n) const -> Result<double> { return raw_moment_of(*law_, n); }
auto Distribution::central_moment(std::size_t n) const -> Result<double> { return central_moment_of(*law_, n); }
auto Distribution::expectation(const RealFunction& g) const -> Result<double> {
    return g ? law_->expectation(g) : make_error<double>(MathError::domain_error);
}
auto Distribution::mode() const -> Result<double> { return law_->mode(); }
auto Distribution::entropy() const -> Result<double> { return entropy_of(*law_); }

auto Distribution::sample(Rng& rng) const -> Result<double> { return law_->draw(rng); }
auto Distribution::samples(std::size_t count, std::uint64_t seed) const -> Result<std::vector<double>> {
    Rng rng = Rng::seeded(seed);
    std::vector<double> all;
    return try_for_each(std::views::iota(0UZ, count), [&](std::size_t i) -> Result<void> {
        return sample(rng).transform([&](const auto& x) { all.push_back(x); });
    }).and_then([&]() -> Result<std::vector<double>> { return std::move(all); });
}

auto Distribution::log_likelihood(std::span<const double> data) const -> Result<double> {
    if (data.empty()) {
        return make_error<double>(MathError::domain_error);
    }
    Accumulator sum;
    return try_for_each(data, [&](const double x) -> Result<void> {
        return log_density(x).transform([&](const auto& v) { sum.add(v); });
    }).and_then([&]() -> Result<double> { return finite_result(sum.total()); });
}

}  // namespace nimblecas
