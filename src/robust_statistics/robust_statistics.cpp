// Location, scale and shape of one sample for nimblecas.robust_statistics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.robust_statistics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

constexpr std::size_t kMostValues = std::size_t{1} << 31U;
constexpr std::size_t kMostMedcouple = 4000;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto finite(double v) -> Result<double> { return std::isfinite(v) ? Result<double>{v} : fail<double>(MathError::overflow); }

// Ascending. domain_error for fewer than `least` values or one that is not finite.
auto ordered(std::span<const double> x, std::size_t least) -> Result<Values> {
    if (x.size() < least || !std::ranges::all_of(x, [](double v) { return std::isfinite(v); })) {
        return fail<Values>();
    }
    Values out(x.begin(), x.end());
    std::ranges::sort(out);
    return out;
}
// The median of an ascending sample that is not empty.
auto middle(const Values& sorted) -> double {
    const std::size_t half = sorted.size() / 2;
    if (sorted.size() % 2 == 1) {
        return sorted[half];
    }
    const std::size_t before = half - 1;
    return 0.5 * sorted[before] + 0.5 * sorted[half];
}

// --- Selection among pairs --------------------------------------------------------------

// The doubles in their order as integers: the bits, with the sign turned.
constexpr std::uint64_t kSign = std::uint64_t{1} << 63U;
auto rank_of(double v) -> std::uint64_t {
    const auto bits = std::bit_cast<std::uint64_t>(v + 0.0);
    return (bits & kSign) != 0 ? ~bits : bits | kSign;
}
auto number_at(std::uint64_t rank) -> double { return std::bit_cast<double>((rank & kSign) != 0 ? rank ^ kSign : ~rank) + 0.0; }

// The k-th smallest (k >= 1) of values between low and high, of which count(t) are at most t. The search runs over all
// doubles and so ends at the value itself.
template <class Count>
auto kth_smallest(double low, double high, std::uint64_t k, Count count) -> double {
    std::uint64_t below = rank_of(low);
    std::uint64_t above = rank_of(high);
    while (below < above) {
        const std::uint64_t mid = below + (above - below) / 2;
        if (count(number_at(mid)) >= k) {
            above = mid;
        } else {
            below = mid + 1;
        }
    }
    return number_at(above);
}
// The median of `total` such values.
template <class Count>
auto median_of(double low, double high, std::uint64_t total, Count count) -> Result<double> {
    if (!std::isfinite(low) || !std::isfinite(high)) {
        return fail<double>(MathError::overflow);
    }
    const double upper = kth_smallest(low, high, total / 2 + 1, count);
    return total % 2 == 1 ? upper : 0.5 * kth_smallest(low, upper, total / 2, count) + 0.5 * upper;
}

// The k-th smallest of the distances of sorted[i] from the other values. Those to each side ascend.
auto kth_distance(const Values& sorted, std::size_t i, std::size_t k) -> double {
    const std::size_t right = sorted.size() - 1 - i;
    const auto to_left = [&](std::size_t a) {
        const std::size_t j = i - 1 - a;
        return sorted[i] - sorted[j];
    };
    const auto to_right = [&](std::size_t a) {
        const std::size_t j = i + 1 + a;
        return sorted[j] - sorted[i];
    };
    std::size_t low = k > right ? k - right : 0;  // how many of the k are to the left
    std::size_t high = std::min(k, i);
    while (low < high) {
        const std::size_t a = low + (high - low) / 2;
        if (to_left(a) < to_right(k - a - 1)) {
            low = a + 1;
        } else {
            high = a;
        }
    }
    return std::max(low > 0 ? to_left(low - 1) : 0.0, k > low ? to_right(k - low - 1) : 0.0);
}

// --- Trimming ------------------------------------------------------------------------------

struct Trim {
    Values winsorized;  // ascending
    double mean{};
    std::size_t cut{};
    std::size_t kept{};
};
auto trim(std::span<const double> x, double proportion) -> Result<Trim> {
    if (!(proportion >= 0.0 && proportion < 0.5)) {
        return fail<Trim>();
    }
    return ordered(x, 2).and_then([&](Values s) {
        const auto cut = static_cast<std::size_t>(std::floor(proportion * static_cast<double>(s.size())));
        const std::size_t kept = s.size() - 2 * cut;
        if (kept < 2) {
            return fail<Trim>();
        }
        const std::span<double> inside = std::span{s}.subspan(cut, kept);
        return real_mean(inside).transform([&](double mean) {
            const double low = inside.front();
            const double high = inside.back();
            std::ranges::transform(s, s.begin(), [&](double v) { return std::clamp(v, low, high); });
            return Trim{.winsorized = std::move(s), .mean = mean, .cut = cut, .kept = kept};
        });
    });
}
// The square of the standard error.
auto squared_error(const Trim& t) -> Result<double> {
    const double kept = static_cast<double>(t.kept);
    return real_variance(t.winsorized).and_then([&](double v) { return finite(v * (static_cast<double>(t.winsorized.size() - 1) / (kept * (kept - 1.0)))); });
}

// --- Proposal 2 of Huber ---------------------------------------------------------------------

struct Estimate {
    double location{};
    double scale{};
};
// The values of the ascending sample z that are not cut.
struct Inside {
    std::size_t first{};
    std::size_t last{};  // one past it
};
auto inside(const Values& z, const Estimate& e, double tuning) -> Inside {
    const auto low = std::ranges::lower_bound(z, e.location - tuning * e.scale);
    const auto high = std::ranges::upper_bound(z, e.location + tuning * e.scale);
    return {.first = static_cast<std::size_t>(low - z.begin()), .last = static_cast<std::size_t>(high - z.begin())};
}
// One step of the iteration: m becomes the mean of the cut values, s^2 the sum of their squares about m over the goal.
auto improved(const Values& z, const Estimate& e, double tuning, double goal) -> Estimate {
    double sum = 0.0;
    double squares = 0.0;
    for (const double v : z) {
        const double cut = std::clamp((v - e.location) / e.scale, -tuning, tuning);
        sum += cut;
        squares += cut * cut;
    }
    return {.location = e.location + e.scale * (sum / static_cast<double>(z.size())), .scale = e.scale * std::sqrt(squares / goal)};
}
// The solution of both equations when these values and no others are inside: with k of them, their mean a and their squares V
// about it, and l and u values cut below and above, m = a + c s (u - l) / k and s^2 (goal - c^2 (u + l) - c^2 (u - l)^2 / k) = V.
// The scale is not a number when there is none. The estimate e serves as the unit.
auto solved(const Values& z, Inside in, const Estimate& e, double tuning, double goal) -> Estimate {
    if (in.last <= in.first) {
        return {.location = e.location, .scale = std::numeric_limits<double>::quiet_NaN()};
    }
    const auto values = std::span{z}.subspan(in.first, in.last - in.first);
    const double k = static_cast<double>(values.size());
    const double origin = values.front();
    const double mean = std::ranges::fold_left(values, 0.0, [&](double sum, double v) { return sum + (v - origin) / e.scale; }) / k;
    const double squares = std::ranges::fold_left(values, 0.0, [&](double sum, double v) {
        const double d = (v - origin) / e.scale - mean;
        return sum + d * d;
    });
    const double below = static_cast<double>(in.first);
    const double above = static_cast<double>(z.size() - in.last);
    const double rest = goal - tuning * tuning * (below + above + (above - below) * (above - below) / k);
    if (!(rest > 0.0)) {
        return {.location = e.location, .scale = std::numeric_limits<double>::quiet_NaN()};
    }
    const double scale = std::sqrt(squares / rest);
    return {.location = origin + e.scale * (mean + tuning * scale * (above - below) / k), .scale = e.scale * scale};
}
// Whether the solution cuts the values from which it was made, up to values at the edge.
auto same_cuts(const Values& z, Inside in, const Estimate& end, double tuning) -> bool {
    if (!std::isfinite(end.scale) || !std::isfinite(end.location) || in.last <= in.first) {
        return false;
    }
    const double reach = tuning * end.scale;
    const double slack = 1e-14 * reach;
    const std::size_t last = in.last - 1;
    const std::size_t before = in.first == 0 ? 0 : in.first - 1;
    const bool all_inside = z[in.first] - end.location >= -reach - slack && z[last] - end.location <= reach + slack;
    const bool cut_below = in.first == 0 || z[before] - end.location <= -reach + slack;
    const bool cut_above = in.last == z.size() || z[in.last] - end.location >= reach - slack;
    return all_inside && cut_below && cut_above;
}

}  // namespace

auto trimmed_mean(std::span<const double> x, double proportion) -> Result<TrimmedMean> {
    return trim(x, proportion).and_then([](const Trim& t) {
        return squared_error(t).transform([&](double square) {
            return TrimmedMean{.mean = t.mean, .standard_error = std::sqrt(square), .degrees_of_freedom = static_cast<double>(t.kept - 1), .trimmed = t.cut};
        });
    });
}

auto winsorized(std::span<const double> x, double proportion) -> Result<std::vector<double>> {
    return trim(x, proportion).transform([&](const Trim& t) {
        Values out(x.begin(), x.end());
        std::ranges::transform(out, out.begin(), [&](double v) { return std::clamp(v, t.winsorized.front(), t.winsorized.back()); });
        return out;
    });
}

auto hodges_lehmann(std::span<const double> x) -> Result<double> {
    if (x.size() > kMostValues) {
        return fail<double>(MathError::not_implemented);
    }
    return ordered(x, 1).and_then([](const Values& s) {
        // Pairs i <= j with an average of at most t: the last such j falls while i rises.
        const auto count = [&](double t) {
            std::uint64_t pairs = 0;
            std::size_t last = s.size();  // one past it
            for (std::size_t i = 0; i < last; ++i) {
                for (; last > i; --last) {
                    const std::size_t j = last - 1;
                    if (0.5 * s[i] + 0.5 * s[j] <= t) {
                        break;
                    }
                }
                pairs += last - i;
            }
            return pairs;
        };
        const std::uint64_t n = s.size();
        return median_of(s.front(), s.back(), n % 2 == 0 ? n / 2 * (n + 1) : (n + 1) / 2 * n, count);
    });
}

auto hodges_lehmann_shift(std::span<const double> x, std::span<const double> y) -> Result<double> {
    if (x.size() > kMostValues || y.size() > kMostValues) {
        return fail<double>(MathError::not_implemented);
    }
    return zip_results(ordered(x, 1), ordered(y, 1)).and_then(unpacked([](const Values& a, const Values& b) {
        // For each a the b with a - b <= t are the last ones, and they become fewer while a rises.
        const auto count = [&](double t) {
            std::uint64_t pairs = 0;
            std::size_t first = 0;
            for (const double v : a) {
                while (first < b.size() && v - b[first] > t) {
                    ++first;
                }
                pairs += b.size() - first;
            }
            return pairs;
        };
        return median_of(a.front() - b.back(), a.back() - b.front(), static_cast<std::uint64_t>(a.size()) * b.size(), count);
    }));
}

auto huber_location_scale(std::span<const double> x, double tuning) -> Result<LocationScale> {
    if (!(tuning > 0.0 && tuning <= 100.0)) {
        return fail<LocationScale>();
    }
    return ordered(x, 2).and_then([&](Values z) {
        const double range = z.back() - z.front();
        if (!std::isfinite(range) || range == 0.0) {
            return fail<LocationScale>(range == 0.0 ? MathError::undefined_value : MathError::overflow);
        }
        const double center = middle(z);
        std::ranges::transform(z, z.begin(), [&](double v) { return (v - center) / range; });
        // E psi(Z)^2 for a standard normal Z.
        const double tail = std::erfc(tuning / std::numbers::sqrt2);
        const double density = std::exp(-0.5 * tuning * tuning) * std::numbers::inv_sqrtpi / std::numbers::sqrt2;
        const double goal = (static_cast<double>(z.size()) - 1.0) * ((1.0 - tail) - 2.0 * tuning * density + tuning * tuning * tail);
        return real_variance(z).and_then([&](double variance) {
            Estimate at{.location = 0.0, .scale = std::sqrt(variance)};
            for (int step = 1; step <= 10'000; ++step) {
                const Inside in = inside(z, at, tuning);
                const Estimate end = solved(z, in, at, tuning, goal);
                const Estimate next = improved(z, at, tuning, goal);
                const bool still = std::abs(next.location - at.location) <= 1e-14 * at.scale && std::abs(next.scale - at.scale) <= 1e-14 * at.scale;
                if (still || same_cuts(z, in, end, tuning)) {
                    const Estimate& found = still ? next : end;
                    return !(found.scale > 0.0) ? fail<LocationScale>(MathError::undefined_value) : finite(found.scale * range).transform([&](double scale) {
                        return LocationScale{.location = center + found.location * range, .scale = scale, .iterations = step};
                    });
                }
                at = next;
            }
            return fail<LocationScale>(MathError::not_converged);
        });
    });
}

auto yuen_test(std::span<const double> x, std::span<const double> y, double proportion) -> Result<YuenTest> {
    return zip_results(trim(x, proportion), trim(y, proportion)).and_then(unpacked([](const Trim& a, const Trim& b) {
        return zip_results(squared_error(a), squared_error(b)).and_then(unpacked([&](double u, double v) {
            const double both = u + v;
            const double difference = a.mean - b.mean;
            if (!std::isfinite(both) || !std::isfinite(difference)) {
                return fail<YuenTest>(MathError::overflow);
            }
            if (both == 0.0) {
                return fail<YuenTest>(MathError::undefined_value);
            }
            const double p = u / both;
            const double q = v / both;
            const double degrees = 1.0 / (p * p / static_cast<double>(a.kept - 1) + q * q / static_cast<double>(b.kept - 1));
            return finite(difference / std::sqrt(both)).and_then([&](double t) {
                return student_t_two_sided(t, degrees).transform([&](double tail) {
                    return YuenTest{.statistic = t, .degrees_of_freedom = degrees, .p_value = tail, .difference = difference};
                });
            });
        }));
    }));
}

auto median_absolute_deviation(std::span<const double> x) -> Result<double> {
    return ordered(x, 1).and_then([](Values s) {
        const double center = middle(s);
        std::ranges::transform(s, s.begin(), [&](double v) { return std::abs(v - center); });
        std::ranges::sort(s);
        return finite(1.4826022185056018 * middle(s));  // 1 / Phi^-1(3/4)
    });
}

auto sn_scale(std::span<const double> x) -> Result<double> {
    return ordered(x, 2).and_then([](const Values& s) {
        // The high median counts the distance 0 of a value from itself: among the others the rank is one less.
        Values inner(s.size());
        for (std::size_t i = 0; i < s.size(); ++i) {
            inner[i] = kth_distance(s, i, s.size() / 2);
        }
        const auto low_median = inner.begin() + static_cast<std::ptrdiff_t>((s.size() - 1) / 2);
        std::ranges::nth_element(inner, low_median);
        // 1 / c with Phi(Phi^-1(3/4) + c) - Phi(Phi^-1(3/4) - c) = 1/2.
        return finite(1.1925985531232089 * *low_median);
    });
}

auto qn_scale(std::span<const double> x) -> Result<double> {
    if (x.size() > kMostValues) {
        return fail<double>(MathError::not_implemented);
    }
    return ordered(x, 2).and_then([](const Values& s) {
        const double range = s.back() - s.front();
        if (!std::isfinite(range)) {
            return fail<double>(MathError::overflow);
        }
        // Pairs i < j with a difference of at most t: the last such j rises with i.
        const auto count = [&](double t) {
            std::uint64_t pairs = 0;
            std::size_t last = 0;  // one past it
            for (std::size_t i = 0; i < s.size(); ++i) {
                while (last < s.size() && s[last] - s[i] <= t) {
                    ++last;
                }
                pairs += last - i - 1;
            }
            return pairs;
        };
        const std::uint64_t h = s.size() / 2 + 1;
        return finite(2.2191444659850757 * kth_smallest(0.0, range, h * (h - 1) / 2, count));  // 1 / (sqrt(2) Phi^-1(5/8))
    });
}

auto medcouple(std::span<const double> x) -> Result<double> {
    if (x.size() > kMostMedcouple) {
        return fail<double>(MathError::not_implemented);
    }
    return ordered(x, 1).and_then([](const Values& s) {
        const double center = middle(s);
        const double range = s.back() - s.front();
        if (!std::isfinite(range)) {
            return fail<double>(MathError::overflow);
        }
        if (range == 0.0) {
            return Result<double>{0.0};
        }
        Values above;  // distances from the median on each side; the values equal to it belong to both sides
        Values below;
        std::size_t equal = 0;
        for (const double v : s) {
            const double z = (v - center) / range;
            if (z > 0.0) {
                above.push_back(z);
            } else if (z < 0.0) {
                below.push_back(-z);
            } else {
                ++equal;
            }
        }
        Values kernel;
        kernel.reserve((above.size() + equal) * (below.size() + equal));
        for (const double a : above) {
            std::ranges::transform(below, std::back_inserter(kernel), [&](double b) { return (a - b) / (a + b); });
        }
        kernel.insert(kernel.end(), above.size() * equal, 1.0);
        kernel.insert(kernel.end(), below.size() * equal, -1.0);
        // Among the values equal to the median the kernel is the sign of i + j - 1 - equal, for i and j from 1 to equal.
        const std::size_t half = equal == 0 ? 0 : equal * (equal - 1) / 2;
        kernel.insert(kernel.end(), half, 1.0);
        kernel.insert(kernel.end(), half, -1.0);
        kernel.insert(kernel.end(), equal, 0.0);
        return sample_median(kernel);
    });
}

}  // namespace nimblecas
