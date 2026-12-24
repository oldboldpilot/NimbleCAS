// The extrapolations of nimblecas.numerical_limits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numerical_limits;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.extrapolation;

namespace nimblecas {

namespace {

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr std::size_t kWindow = 17;  // partial sums that one extrapolation uses
constexpr std::size_t kSignedFactors = 16;
constexpr int kFarPower = 40;
constexpr double kSafety = 8.0;

auto valid(const LimitOptions& options) -> bool {
    return std::isfinite(options.absolute) && std::isfinite(options.relative) && options.absolute >= 0.0 &&
           options.relative >= 0.0 && options.absolute + options.relative > 0.0 &&
           options.max_terms >= 16 && options.max_terms <= (std::size_t{1} << 20) && options.scale >= 1e-100 &&
           options.scale <= 1e100;
}

struct Candidate {
    double value = 0.0;
    double error = kInf;
};
auto better(const Candidate& a, const Candidate& b) -> Candidate { return b.error < a.error ? b : a; }
auto accurate(const Candidate& c, const LimitOptions& options) -> bool {
    return std::isfinite(c.value) && c.error <= std::max(options.absolute, options.relative * std::abs(c.value));
}

// Wynn's epsilon algorithm on the longest suffix of odd length on which it is defined. It stops being
// defined where two entries are equal, which is where the sequence, or a transform of it, has converged.
auto accelerate(std::span<const double> s) -> double {
    for (std::size_t n = s.size() % 2 == 1 ? s.size() : s.size() - 1; n >= 3; n -= 2) {
        if (const auto e = wynn_epsilon(s.last(n)); e && std::isfinite(*e)) {
            return *e;
        }
    }
    return s.back();
}
// The change of the result when each element changes by its rounding `noise`, in a pattern without a
// period. Extrapolation can multiply rounding by any factor, so it is measured.
auto sensitivity(std::span<const double> s, double value, double noise) -> double {
    double most = 0.0;
    for (const double step : {0.6180339887498949, 0.4142135623730951}) {
        std::vector<double> moved(s.begin(), s.end());
        double phase = 0.0;
        for (double& x : moved) {
            phase = std::fmod(phase + step, 1.0);
            x += noise * (2.0 * phase - 1.0);
        }
        most = std::max(most, std::abs(accelerate(moved) - value));
    }
    return kSafety * most;
}
// The same for a sequence sampled at geometrically growing arguments, with the change since the
// extrapolation without the last sample. Both must be at least three long.
auto accelerate_with_error(std::span<const double> s) -> Candidate {
    const double value = accelerate(s);
    const double size = std::ranges::max(s | std::views::transform([](double x) { return std::abs(x); }));
    return {value, std::abs(value - accelerate(s.first(s.size() - 1))) + sensitivity(s, value, kEpsilon * size)};
}
auto agreed(const Candidate& a, const Candidate& b) -> Candidate {
    if (!std::isfinite(a.error) || !std::isfinite(b.error)) {
        return {};
    }
    return {a.value, std::max({a.error, b.error, kSafety * std::abs(a.value - b.value)})};
}

// Terms and partial sums, with compensation (Neumaier).
class PartialSums {
public:
    // The rounding of a term is relative to its size, or to `least_size` when that is larger.
    explicit PartialSums(double least_size) : least_size_(least_size) {}
    auto add(double term) -> void {
        const double next = total_ + term;
        lost_ += std::abs(total_) >= std::abs(term) ? (total_ - next) + term : (term - next) + total_;
        total_ = next;
        size_ += std::max(std::abs(term), least_size_);
        terms_.push_back(term);
        sums_.push_back(total_ + lost_);
    }
    [[nodiscard]] auto terms() const -> std::span<const double> { return terms_; }
    [[nodiscard]] auto sums() const -> std::span<const double> { return sums_; }
    [[nodiscard]] auto size() const -> double { return size_; }
    // What the rounding of the terms themselves leaves in the total.
    [[nodiscard]] auto rounding() const -> double { return kEpsilon * size_; }

private:
    std::vector<double> terms_;
    std::vector<double> sums_;
    double least_size_;
    double total_ = 0.0;
    double lost_ = 0.0;
    double size_ = 0.0;
};

// Sidi's W algorithm. It takes the remainder of n terms to be n * term(n) times a polynomial in 1/n,
// which holds for terms that behave as a power of n times a series in 1/n, and eliminates that
// polynomial. With numbers of terms that grow geometrically it is stable.
struct Sample {
    double count;
    double sum;
    double term;
};
struct Quotient {
    double inverse;      // of the count
    double numerator;
    double denominator;
    double size;  // the denominator without cancellation, which gives the growth of rounding
};
auto eliminate(std::span<const Sample> samples, double term_sizes) -> Candidate {
    if (samples.size() < 3 || std::ranges::any_of(samples, [](const Sample& s) { return s.term == 0.0; })) {
        return {};
    }
    std::vector<Quotient> row;
    for (const auto& s : samples) {
        const double weight = 1.0 / (s.count * s.term);
        row.push_back({1.0 / s.count, s.sum * weight, weight, std::abs(weight)});
    }
    std::vector<double> latest;
    double growth = 1.0;
    for (std::size_t order = 1; order < samples.size(); ++order) {
        const auto later = std::views::zip(row, row | std::views::drop(1), samples | std::views::drop(order));
        std::vector<Quotient> next;
        for (const auto& [a, b, s] : later) {
            // The counts double, so the gap is 1/count of `a` times a number that depends on the order only. That
            // number cancels in the quotient of the result; its sign cannot matter.
            const double gap = 1.0 / s.count - a.inverse;
            next.push_back({a.inverse, (b.numerator - a.numerator) / gap, (b.denominator - a.denominator) / gap,
                            (b.size + a.size) / std::abs(gap)});
        }
        row = std::move(next);
        latest.push_back(row.back().numerator / row.back().denominator);
        growth = row.back().size / std::abs(row.back().denominator);
    }
    const double value = latest.back();
    const double change = std::abs(value - *std::prev(latest.end(), 2));
    return {value, kSafety * change + 4.0 * kEpsilon * term_sizes * growth};
}

auto largest(std::span<const double> terms) -> double {
    return std::ranges::max(terms | std::views::transform([](double t) { return std::abs(t); }));
}

// The sizes of terms far beyond the computed ones.
struct Probe {
    double distance;  // of the index from the first
    double size;      // of the larger of two terms next to each other; may not be finite
};
auto probe(const TermFunction& term, std::uint64_t first, std::size_t computed) -> std::vector<Probe> {
    std::vector<Probe> probes;
    for (std::uint64_t k = 2 * static_cast<std::uint64_t>(computed); k <= (std::uint64_t{1} << kFarPower); k *= 4) {
        const auto size = [&](std::uint64_t at) {
            const auto t = term(first + at);
            return t && std::isfinite(*t) ? std::abs(*t) : kInf;
        };
        probes.push_back({static_cast<double>(k), std::max(size(k), size(k + 1))});
    }
    return probes;
}

// The sum from the terms up to now. n >= 16 and a power of 2.
// `before` is the extrapolation from half as many terms: what shows only in later terms, such as a ratio
// that drifts, changes it.
auto estimate(const PartialSums& data, const std::vector<Probe>& probes, Candidate& before) -> Candidate {
    const auto terms = data.terms();
    const auto sums = data.sums();
    const std::size_t n = terms.size();
    const double count = static_cast<double>(n);
    const double late = largest(terms.last(n / 4));
    const double earlier = largest(terms.subspan(n / 2, n / 4));

    // Terms that fall fast: what is left is less than n times the latest ones.
    Candidate best;
    const bool fast = late <= 0.25 * earlier;
    if (fast && std::ranges::none_of(probes, [&](const Probe& p) {
            return std::isfinite(p.size) && p.size * p.distance > count * late;
        })) {
        best = {sums.back(), count * late};
    }

    // Terms that fall slowly must be seen to go on falling, or the extrapolation would give a value
    // to a divergent sum, such as 1/2 to 1 - 1 + 1 - ...
    const bool one_sign = std::ranges::all_of(terms.last(n / 4), [](double t) { return t > 0.0; }) ||
                          std::ranges::all_of(terms.last(n / 4), [](double t) { return t < 0.0; });
    const auto weight = [&](double distance) { return one_sign ? distance : 1.0; };
    const double near_size = late * weight(count);
    const bool falling =
        !probes.empty() && probes.back().size * weight(probes.back().distance) < 0.5 * near_size &&
        std::ranges::all_of(probes, [&](const Probe& p) { return p.size * weight(p.distance) <= 2.0 * near_size; });
    if (falling) {
        // Consecutive partial sums, for alternating and geometric behaviour: the last ones, the same
        // with one less, and others that end halfway. All share some error when the ratio is near 1.
        const std::size_t length = std::min(kWindow, n / 2);
        const double end = accelerate(sums.last(length));
        const double shorter = accelerate(sums.last(length - 1));
        const double halfway = accelerate(sums.first(n / 2).last(length));
        // How far beyond the window the value is, in units of what the window covers: small differences
        // in the window are larger out there by that factor.
        const auto [low, high] = std::ranges::minmax(sums.last(length));
        const double reach = high > low ? 1.0 + std::abs(end - sums.back()) / (high - low) : 1.0;
        Candidate far{end, kSafety * reach * std::max(std::abs(end - halfway), std::abs(end - shorter)) +
                                      sensitivity(sums.last(length), end, data.rounding())};

        // Partial sums of n / 2^j and of 3n / 2^(j+2) terms, for algebraic behaviour.
        const auto sampled = [&](std::size_t last) {
            std::vector<Sample> s;
            for (std::size_t k = last; k >= 3; k /= 2) {
                s.push_back({static_cast<double>(k), sums.first(k).back(), terms.first(k).back()});
                if (k % 2 == 1) {
                    break;
                }
            }
            std::ranges::reverse(s);
            return s;
        };
        if (n >= 64) {
            far = better(far, agreed(eliminate(sampled(n), data.size()), eliminate(sampled(n / 4 * 3), data.size())));
        }
        best = better(best, {far.value, far.error + std::abs(far.value - before.value) + (std::isfinite(before.error) ? 0.0 : kInf)});
        before = far;
    }
    best.error += data.rounding();
    return best;
}

// Whether the changes of a sequence fall. The epsilon algorithm gives a growing geometric sequence a
// value too.
auto settles(std::span<const double> s) -> bool {
    const auto change = [](std::span<const double> part) {
        double most = 0.0;
        for (const auto [a, b] : part | std::views::adjacent<2>) {
            most = std::max(most, std::abs(b - a));
        }
        return most;
    };
    return change(s.last(3)) <= std::max(0.9 * change(s.first(s.size() - 2)), 16.0 * kEpsilon * std::abs(s.back()));
}

auto finite(double x) -> Result<double> {
    return std::isfinite(x) ? Result<double>{x} : make_error<double>(MathError::domain_error);
}

// A limit from samples at 2^k times a start, k = 0, 1, ..: two sequences with starts whose ratio is
// not a power of 2, nor simple, so that a periodic function is not hit in one phase only.
// `sample(start, k)` is a Result<double>, `start` being 0.93 or 0.62.
template <class Sample>
auto geometric_limit(const Sample& sample, std::size_t levels, const LimitOptions& options) -> Result<LimitEstimate> {
    std::vector<double> a;
    std::vector<double> b;
    return try_find_first(std::views::iota(0UZ, levels), [&](std::size_t k) -> Result<std::optional<LimitEstimate>> {
        return zip_results(sample(0.9310344827586207, k), sample(0.6180339887498949, k)).and_then([&](const auto& pair) -> Result<std::optional<LimitEstimate>> {
            const auto [u, v] = pair;
            a.push_back(u);
            b.push_back(v);
            if (k < 4) {
                return {};
            }
            if (!settles(a) || !settles(b)) {
                return {};
            }
            const auto recent = [](const std::vector<double>& s) {
                return std::span{s}.last(std::min(s.size(), kWindow));
            };
            auto c = agreed(accelerate_with_error(recent(a)), accelerate_with_error(recent(b)));
            c.error += 4.0 * kEpsilon * std::abs(c.value);
            if (accurate(c, options)) {
                return LimitEstimate{c.value, c.error, 2 * (k + 1)};
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<LimitEstimate> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<LimitEstimate>(MathError::not_converged);
    });
}

struct Terms {
    std::uint64_t first;
    double least_size;  // see PartialSums
};
auto accelerated_sum(const TermFunction& term, const Terms& terms, const LimitOptions& options)
    -> Result<LimitEstimate> {
    const auto first = terms.first;
    PartialSums data{terms.least_size};
    Candidate before;
    std::size_t evaluations = 0;
    std::size_t n = 16;
    std::optional<Result<LimitEstimate>> decided;
    return try_repeat([&] { return !decided && n <= options.max_terms; }, [&]() -> Result<void> {
        return try_for_each(std::views::iota(data.terms().size(), std::max<std::size_t>(data.terms().size(), n)), [&](std::size_t k) -> Result<void> {
            return term(first + k).and_then(finite).transform([&](const auto& t) { data.add(t); });
        }).and_then([&]() -> Result<void> {
            if (!std::isfinite(data.sums().back())) {
                return make_error<void>(MathError::overflow);
            }
            const auto probes = probe(term, first, n);
            evaluations += 2 * probes.size();
            if (const auto c = estimate(data, probes, before); accurate(c, options)) {
                decided = LimitEstimate{c.value, c.error, evaluations + n};
                return {};
            }
            n *= 2;
            return {};
        });
    }).and_then([&]() -> Result<LimitEstimate> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<LimitEstimate>(MathError::not_converged);
    });
}

}  // namespace

auto infinite_sum(const TermFunction& term, std::uint64_t first, const LimitOptions& options)
    -> Result<LimitEstimate> {
    if (!valid(options) || first > (std::uint64_t{1} << 62) || !term) {
        return make_error<LimitEstimate>(MathError::domain_error);
    }
    return accelerated_sum(term, {.first = first, .least_size = 0.0}, options);
}

auto infinite_product(const TermFunction& factor, std::uint64_t first, const LimitOptions& options)
    -> Result<LimitEstimate> {
    if (!valid(options) || first > (std::uint64_t{1} << 61) || !factor) {
        return make_error<LimitEstimate>(MathError::domain_error);
    }
    double head = 1.0;
    return try_for_each(std::views::iota(0UZ, kSignedFactors), [&](std::size_t k) -> Result<void> {
        return factor(first + k).and_then(finite).transform([&](const auto& f) { head *= f; });
    }).and_then([&]() -> Result<LimitEstimate> {
        // The logarithm of a factor near 1 has the rounding of the factor, which is that of 1.
        const auto logarithm = [&](std::uint64_t k) -> Result<double> {
            return factor(k).and_then([&](double f) -> Result<double> {
                if (!(f > 0.0) || !std::isfinite(f)) {
                    return make_error<double>(MathError::domain_error);
                }
                return std::log(f);
            });
        };
        LimitOptions inner = options;
        inner.absolute = std::max(0.25 * options.relative, head == 0.0 ? 0.25 : 0.0);
        inner.relative = 0.0;
        if (inner.absolute == 0.0) {
            inner.absolute = 1e-12;
        }
        return accelerated_sum(logarithm, {.first = first + kSignedFactors, .least_size = 0.25}, inner)
            .and_then([&](const LimitEstimate& s) -> Result<LimitEstimate> {
            const double value = head * std::exp(s.value);
            const double relative = std::expm1(s.error + 20.0 * kEpsilon);
            const Candidate c{value, std::abs(value) * relative};
            if (!std::isfinite(value)) {
                return make_error<LimitEstimate>(MathError::overflow);
            }
            if (value == 0.0 && head != 0.0) {
                return make_error<LimitEstimate>(MathError::not_converged);
            }
            return accurate(c, options) ? Result<LimitEstimate>{LimitEstimate{c.value, c.error, s.evaluations + kSignedFactors}}
                                        : make_error<LimitEstimate>(MathError::not_converged);
        });
    });
}

auto sequence_limit(const TermFunction& element, const LimitOptions& options) -> Result<LimitEstimate> {
    if (!valid(options) || !element) {
        return make_error<LimitEstimate>(MathError::domain_error);
    }
    // One sequence of even indices and one of odd ones, so that alternation is seen.
    const auto sample = [&](double start, std::size_t k) -> Result<double> {
        const std::uint64_t n = start < 0.8 ? (std::uint64_t{11} << k) + 1 : std::uint64_t{13} << k;
        return element(n).and_then(finite);
    };
    return geometric_limit(sample, 18, options);
}

auto function_limit(const LimitFunction& f, double point, LimitSide side, const LimitOptions& options)
    -> Result<LimitEstimate> {
    if (!valid(options) || std::isnan(point) || !f) {
        return make_error<LimitEstimate>(MathError::domain_error);
    }
    constexpr std::size_t kLevels = 40;
    if (std::isinf(point)) {
        return geometric_limit(
            [&](double start, std::size_t k) {
                return finite(f(std::copysign(std::ldexp(options.scale * start, static_cast<int>(k)), point)));
            },
            kLevels, options);
    }
    LimitOptions inner = options;
    const auto from = [&](double sign) {
        return geometric_limit(
            [&](double start, std::size_t k) -> Result<double> {
                const double x = point + sign * std::ldexp(options.scale * start, -static_cast<int>(k));
                // Too close for doubles: nothing that follows is a sample next to the point.
                return x == point ? make_error<double>(MathError::not_converged) : finite(f(x));
            },
            kLevels, inner);
    };
    if (side != LimitSide::both) {
        return from(side == LimitSide::left ? -1.0 : 1.0);
    }
    // Each side with a third of the tolerance, so that the two and their difference meet it.
    inner.absolute /= 3.0;
    inner.relative /= 3.0;
    return zip_results(from(-1.0), from(1.0)).and_then([&](const auto& pair) -> Result<LimitEstimate> {
        const auto& [left, right] = pair;
        const double gap = std::abs(left.value - right.value);
        const double tolerance = std::max(options.absolute, options.relative * std::abs(right.value));
        if (gap > 2.0 * (left.error + right.error + tolerance)) {
            return make_error<LimitEstimate>(MathError::undefined_value);
        }
        const Candidate middle{std::midpoint(left.value, right.value), std::max(left.error, right.error) + 0.5 * gap};
        return accurate(middle, options)
                   ? Result<LimitEstimate>{LimitEstimate{middle.value, middle.error, left.evaluations + right.evaluations}}
                   : make_error<LimitEstimate>(MathError::not_converged);
    });
}

auto numerical_derivative(const LimitFunction& f, double point, const LimitOptions& options)
    -> Result<LimitEstimate> {
    if (!valid(options) || !std::isfinite(point) || !f) {
        return make_error<LimitEstimate>(MathError::domain_error);
    }
    constexpr std::size_t kLevels = 12;
    std::size_t evaluations = 0;
    double size = 0.0;
    const auto counted = [&](double x) {
        ++evaluations;
        const double y = f(x);
        size = std::isfinite(y) ? std::max(size, std::abs(y)) : kInf;
        return y;
    };
    // The diagonal of Richardson's scheme with the least error: truncation shrinks along it, and
    // rounding, which the smallest distance divides, grows.
    const auto from = [&](double start) -> Result<Candidate> {
        const double distance = options.scale * start;
        return richardson_derivative(counted, point, distance, kLevels).and_then([&](const DoubleTableau& t) -> Result<Candidate> {
            Candidate best;
            for (const auto [k, rows] : t.table | std::views::adjacent<2> | std::views::enumerate) {
                const auto& [before, row] = rows;
                const double value = row.back();
                const double step = std::ldexp(distance, -static_cast<int>(k) - 1);
                // Below this the distance itself is lost in the rounding of point + step.
                if (step < 0x1p-40 * std::abs(point)) {
                    break;
                }
                const double rounding = 2.0 * kEpsilon * (size + std::abs(point) * std::abs(value)) / step;
                const double change = std::max(std::abs(value - before.back()), std::abs(value - row.at(row.size() - 2)));
                best = better(best, {value, change + rounding});
            }
            return best;
        });
    };
    return zip_results(from(0.9310344827586207), from(0.6180339887498949)).and_then([&](const auto& pair) -> Result<LimitEstimate> {
        if (!std::isfinite(size)) {
            return make_error<LimitEstimate>(MathError::domain_error);
        }
        const auto c = agreed(std::get<0>(pair), std::get<1>(pair));
        return accurate(c, options) ? Result<LimitEstimate>{LimitEstimate{c.value, c.error, evaluations}}
                                    : make_error<LimitEstimate>(MathError::not_converged);
    });
}

}  // namespace nimblecas
