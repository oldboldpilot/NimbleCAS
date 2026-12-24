// Goodness of fit, resampling, density and distribution estimates.
// @author Olumuyiwa Oluwasanmi
module nimblecas.nonparametric;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto finite_values(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double e) { return std::isfinite(e); });
}

[[nodiscard]] auto sorted_copy(std::span<const double> x) -> Values {
    Values s(x.begin(), x.end());
    std::ranges::sort(s);
    return s;
}

// The cdf at the sorted sample, or nothing when it leaves [0, 1].
[[nodiscard]] auto probabilities(std::span<const double> x, const Cdf& cdf)
    -> std::optional<Values> {
    Values u = sorted_copy(x);
    double previous = 0.0;
    for (double& v : u) {
        v = cdf(v);
        if (!(v >= previous - 1e-12 && v <= 1.0)) {
            return std::nullopt;  // not a distribution function
        }
        previous = std::max(v, 0.0);
        v = previous;
    }
    return u;
}

// P(D_n^+ >= d), Birnbaum and Tingey (1951). Every term is positive.
[[nodiscard]] auto one_sided_ks(std::size_t n, double d) -> double {
    if (d <= 0.0) {
        return 1.0;
    }
    if (d >= 1.0) {
        return 0.0;
    }
    const double dn = static_cast<double>(n);
    const auto last = static_cast<std::size_t>(std::floor(dn * (1.0 - d)));
    double sum = 0.0;
    double log_choose = 0.0;
    for (std::size_t j = 0; j <= last; ++j) {
        const double dj = static_cast<double>(j);
        const double up = d + dj / dn;
        const double down = 1.0 - d - dj / dn;
        if (down > 0.0 || j == n) {
            const double tail = j == n ? 0.0 : (dn - dj) * std::log(down);
            sum += std::exp(log_choose + (dj - 1.0) * std::log(up) + tail);
        }
        log_choose += std::log((dn - dj) / (dj + 1.0));
    }
    return std::min(d * sum, 1.0);
}

struct Scaled {
    RealMatrix m;
    int exponent{};  // the matrix is m times 2^exponent
};
[[nodiscard]] auto times(const Scaled& a, const Scaled& b) -> std::optional<Scaled> {
    auto p = real_product(a.m, b.m);
    if (!p) {
        return std::nullopt;
    }
    Scaled out{std::move(*p), a.exponent + b.exponent};
    const std::size_t middle = out.m.rows() / 2;
    const double pivot = out.m.at(middle, middle);
    if (pivot > 0x1p200) {
        for (std::size_t i = 0; i < out.m.rows(); ++i) {
            for (double& v : out.m.row(i)) {
                v = std::ldexp(v, -200);
            }
        }
        out.exponent += 200;
    }
    return out;
}

// P(D_n < d), Marsaglia, Tsang and Wang (2003).
[[nodiscard]] auto kolmogorov_cdf(std::size_t n, double d) -> std::optional<double> {
    const double nd = static_cast<double>(n) * d;
    const auto k = static_cast<std::size_t>(nd) + 1;
    const std::size_t m = 2 * k - 1;
    const double h = static_cast<double>(k) - nd;
    RealMatrix base(m, m);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            base.set(i, j, i + 1 >= j ? 1.0 : 0.0);
        }
    }
    for (std::size_t i = 0; i < m; ++i) {
        const auto first = static_cast<double>(i + 1);
        const auto from_end = static_cast<double>(m - i);
        base.row(i).front() -= std::pow(h, first);
        const std::size_t last = m - 1;
        base.row(last)[i] -= std::pow(h, from_end);
    }
    const std::size_t corner = m - 1;
    if (2.0 * h - 1.0 > 0.0) {
        base.row(corner).front() += std::pow(2.0 * h - 1.0, static_cast<double>(m));
    }
    for (std::size_t i = 0; i < m; ++i) {
        const auto row = base.row(i);
        for (std::size_t j = 0; j <= std::min(i, corner); ++j) {
            for (std::size_t g = 1; g <= i - j + 1; ++g) {
                row[j] /= static_cast<double>(g);
            }
        }
    }
    Scaled power{base, 0};
    Scaled result{RealMatrix(m, m), 0};
    for (std::size_t i = 0; i < m; ++i) {
        result.m.set(i, i, 1.0);
    }
    for (std::size_t remaining = n; remaining > 0; remaining /= 2) {
        if (remaining % 2 == 1) {
            auto next = times(result, power);
            if (!next) {
                return std::nullopt;
            }
            result = std::move(*next);
        }
        if (remaining > 1) {
            auto next = times(power, power);
            if (!next) {
                return std::nullopt;
            }
            power = std::move(*next);
        }
    }
    const std::size_t centre = k - 1;
    double value = result.m.at(centre, centre);
    int exponent = result.exponent;
    for (std::size_t i = 1; i <= n; ++i) {
        value *= static_cast<double>(i) / static_cast<double>(n);
        if (value < 0x1p-200) {
            value = std::ldexp(value, 200);
            exponent -= 200;
        }
    }
    return std::ldexp(value, exponent);
}

// The Kolmogorov limit P(sqrt(n) D > x).
[[nodiscard]] auto kolmogorov_limit(double x) -> double {
    if (x <= 0.0) {
        return 1.0;
    }
    double sum = 0.0;
    if (x < 1.0) {
        // The theta-function form converges quickly for small x.
        const double c = std::numbers::pi * std::numbers::pi / (8.0 * x * x);
        for (int k = 1; k <= 20; ++k) {
            const double odd = 2.0 * k - 1.0;
            sum += std::exp(-odd * odd * c);
        }
        return std::clamp(1.0 - std::sqrt(2.0 * std::numbers::pi) / x * sum, 0.0, 1.0);
    }
    for (int k = 1; k <= 100; ++k) {
        const double term = std::exp(-2.0 * k * k * x * x);
        sum += k % 2 == 1 ? term : -term;
    }
    return std::clamp(2.0 * sum, 0.0, 1.0);
}

// A^2 from the sorted probabilities, which must lie strictly inside (0, 1).
[[nodiscard]] auto anderson_statistic(std::span<const double> u) -> std::optional<double> {
    const std::size_t n = u.size();
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t mirror = n - 1 - i;
        if (!(u[i] > 0.0 && u[i] < 1.0)) {
            return std::nullopt;
        }
        sum += (2.0 * static_cast<double>(i) + 1.0) *
               (std::log(u[i]) + std::log1p(-u[mirror]));
    }
    const double dn = static_cast<double>(n);
    return -dn - sum / dn;
}

[[nodiscard]] auto polynomial_at(std::span<const double> c, double x) -> double {
    double value = 0.0;
    for (const double k : c | std::views::reverse) {
        value = value * x + k;
    }
    return value;
}

// Marsaglia and Marsaglia (2004): P(A_n < z).
[[nodiscard]] auto anderson_cdf(std::size_t n, double z) -> double {
    constexpr std::array<double, 6> low{2.00012,   0.247105, -0.0649821,
                                        0.0347962, -0.011672, 0.00168691};
    constexpr std::array<double, 6> high{1.0776,    -2.30695,  0.43424,
                                         -0.082433, 0.008056, -0.0003146};
    const double limit =
        z < 2.0 ? std::exp(-1.2337141 / z) / std::sqrt(z) * polynomial_at(low, z)
                : std::exp(-std::exp(polynomial_at(high, z)));
    const double x = std::clamp(limit, 0.0, 1.0);
    const double dn = static_cast<double>(n);
    double fix = 0.0;
    if (x > 0.8) {
        constexpr std::array<double, 6> c{-130.2137, 745.2337, -1705.091,
                                          1950.646,  -1116.360, 255.7844};
        fix = polynomial_at(c, x) / dn;
    } else {
        const double boundary = 0.01265 + 0.1757 / dn;
        if (x < boundary) {
            const double v = x / boundary;
            fix = std::sqrt(v) * (1.0 - v) * (49.0 * v - 102.0) *
                  (0.0037 / (dn * dn) + 0.00078 / dn + 0.00006) / dn;
        } else {
            constexpr std::array<double, 6> c{-0.00022633, 6.54034, -14.6538,
                                              14.458,      -8.259,  1.91864};
            fix = polynomial_at(c, (x - boundary) / (0.8 - boundary)) *
                  (0.04213 + 0.01365 / dn) / dn;
        }
    }
    return std::clamp(x + fix, 0.0, 1.0);
}

// Linear interpolation between order statistics (type 7). `s` is sorted and not empty.
[[nodiscard]] auto quantile_of(std::span<const double> s, double q) -> double {
    const double position = q * static_cast<double>(s.size() - 1);
    const auto low = static_cast<std::size_t>(position);
    const std::size_t high = std::min(low + 1, s.size() - 1);
    return std::lerp(s[low], s[high], position - static_cast<double>(low));
}

}  // namespace

auto ks_one_sample(std::span<const double> x, const Cdf& cdf, PValueMethod method)
    -> Result<RankTest> {
    if (x.empty() || !finite_values(x) || !cdf) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto u = probabilities(x, cdf);
    if (!u) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const std::size_t n = x.size();
    const double dn = static_cast<double>(n);
    double d = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        d = std::max({d, static_cast<double>(i + 1) / dn - (*u)[i],
                      (*u)[i] - static_cast<double>(i) / dn});
    }
    if (method == PValueMethod::exact && n > 10000) {
        return make_error<RankTest>(MathError::not_implemented);
    }
    if (method == PValueMethod::asymptotic || n > 10000) {
        return RankTest{d, kolmogorov_limit(std::sqrt(dn) * d), false};
    }
    // From 1/2 the two one-sided events are disjoint. For a small p-value their overlap is of
    // the order of p^4.
    const double twice = std::min(2.0 * one_sided_ks(n, d), 1.0);
    if (d >= 0.5 || twice < 1e-6) {
        return RankTest{d, twice, true};
    }
    if (dn * d > 150.0) {
        // The matrix would be too large; the doubled one-sided tail is good to about p^4.
        if (twice > 0.03) {
            return make_error<RankTest>(MathError::not_implemented);
        }
        return RankTest{d, twice, true};
    }
    const auto below = kolmogorov_cdf(n, d);
    if (!below) {
        return make_error<RankTest>(MathError::overflow);
    }
    return RankTest{d, std::clamp(1.0 - *below, 0.0, 1.0), true};
}

auto ks_two_sample(std::span<const double> x, std::span<const double> y, PValueMethod method)
    -> Result<RankTest> {
    const std::size_t n = x.size();
    const std::size_t m = y.size();
    if (n == 0 || m == 0 || !finite_values(x) || !finite_values(y)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const Values a = sorted_copy(x);
    const Values b = sorted_copy(y);
    // max |i m - j n| over the jumps: D times n m, as an integer.
    std::int64_t most = 0;
    std::size_t i = 0;
    std::size_t j = 0;
    while (i < n || j < m) {
        const double v = i == n ? b[j] : (j == m ? a[i] : std::min(a[i], b[j]));
        while (i < n && a[i] == v) {
            ++i;
        }
        while (j < m && b[j] == v) {
            ++j;
        }
        most = std::max(most, std::abs(static_cast<std::int64_t>(i * m) -
                                       static_cast<std::int64_t>(j * n)));
    }
    const double cells = static_cast<double>(n) * static_cast<double>(m);
    const double d = static_cast<double>(most) / cells;
    const bool small = cells <= 4e6;
    if (method == PValueMethod::exact && !small) {
        return make_error<RankTest>(MathError::not_implemented);
    }
    if (method == PValueMethod::asymptotic || !small) {
        const double size = cells / static_cast<double>(n + m);
        return RankTest{d, kolmogorov_limit(std::sqrt(size) * d), false};
    }
    // left[j]: probability that a random lattice path to (i, j) has reached |i m - j n| >= most.
    Values left(m + 1, 0.0);
    for (std::size_t row = 0; row <= n; ++row) {
        for (std::size_t column = 0; column <= m; ++column) {
            const bool outside =
                most > 0 ? std::abs(static_cast<std::int64_t>(row * m) -
                                    static_cast<std::int64_t>(column * n)) >= most
                         : true;
            double value = 0.0;
            if (outside) {
                value = 1.0;
            } else if (row + column > 0) {
                const double total = static_cast<double>(row + column);
                if (row > 0) {
                    value += static_cast<double>(row) / total * left[column];
                }
                if (column > 0) {
                    const std::size_t previous = column - 1;
                    value += static_cast<double>(column) / total * left[previous];
                }
            }
            left[column] = value;
        }
    }
    return RankTest{d, std::min(left.back(), 1.0), true};
}

auto anderson_darling(std::span<const double> x, const Cdf& cdf) -> Result<RankTest> {
    if (x.empty() || !finite_values(x) || !cdf) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto u = probabilities(x, cdf);
    const auto a = u ? anderson_statistic(*u) : std::nullopt;
    if (!a) {
        return make_error<RankTest>(MathError::domain_error);
    }
    // The fit is for moderate z; beyond 30 the p-value is below 1e-12 in any case.
    return RankTest{*a, 1.0 - anderson_cdf(x.size(), std::min(*a, 30.0)), false};
}

auto anderson_darling_normal(std::span<const double> x) -> Result<RankTest> {
    if (x.size() < 8 || !finite_values(x)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto mean = real_mean(x);
    const auto variance = real_variance(x);
    if (!mean || !variance) {
        return make_error<RankTest>(MathError::overflow);
    }
    if (!(*variance > 0.0)) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    const double sd = std::sqrt(*variance);
    Values s = sorted_copy(x);
    const std::size_t n = s.size();
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t mirror = n - 1 - i;
        // log Phi and log(1 - Phi), accurate in both tails.
        const double low = (s[i] - *mean) / (sd * std::numbers::sqrt2);
        const double high = (s[mirror] - *mean) / (sd * std::numbers::sqrt2);
        sum += (2.0 * static_cast<double>(i) + 1.0) *
               (std::log(0.5 * std::erfc(-low)) + std::log(0.5 * std::erfc(high)));
    }
    const double dn = static_cast<double>(n);
    const double a = -dn - sum / dn;
    if (!std::isfinite(a)) {
        return make_error<RankTest>(MathError::overflow);
    }
    const double z = a * (1.0 + 0.75 / dn + 2.25 / (dn * dn));
    double p = 0.0;
    if (z >= 0.6) {
        const double t = std::min(z, 100.0);
        p = std::exp(1.2937 - 5.709 * t + 0.0186 * t * t);
    } else if (z >= 0.34) {
        p = std::exp(0.9177 - 4.279 * z - 1.38 * z * z);
    } else if (z >= 0.2) {
        p = 1.0 - std::exp(-8.318 + 42.796 * z - 59.938 * z * z);
    } else {
        p = 1.0 - std::exp(-13.436 + 101.14 * z - 223.73 * z * z);
    }
    return RankTest{z, std::clamp(p, 0.0, 1.0), false};
}

auto shapiro_wilk(std::span<const double> x) -> Result<RankTest> {
    const std::size_t n = x.size();
    if (n < 3 || n > 5000 || !finite_values(x)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const Values s = sorted_copy(x);
    if (s.front() == s.back()) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    const double dn = static_cast<double>(n);
    const std::size_t half = n / 2;
    // a[0] belongs to the largest and smallest values.
    Values a(half, std::numbers::sqrt2 / 2.0);
    const auto branch = [&]() -> Result<void> {
        if (n > 3) {
            double squares = 0.0;
            return try_for_each(std::views::iota(0UZ, half), [&](std::size_t i) -> Result<void> {
                return normal_quantile((static_cast<double>(i) + 0.625) / (dn + 0.25)).transform([&](const auto& q) {
                    a[i] = -q;  // positive, decreasing
                    squares += 2.0 * q * q;
                });
            }).transform([&] {
                const double length = std::sqrt(squares);
                const double u = 1.0 / std::sqrt(dn);
                constexpr std::array<double, 6> c1{0.0,       0.221157,  -0.147981,
                                                   -2.071190, 4.434685,  -2.706056};
                constexpr std::array<double, 6> c2{0.0,       0.042981,  -0.293762,
                                                   -1.752461, 5.682633,  -3.582633};
                const double first = polynomial_at(c1, u) + a.front() / length;
                std::size_t outer = 1;
                double removed = 2.0 * a.front() * a.front();
                double weight = 2.0 * first * first;
                double second = 0.0;
                if (n > 5) {
                    const std::size_t one = 1;
                    second = polynomial_at(c2, u) + a[one] / length;
                    removed += 2.0 * a[one] * a[one];
                    weight += 2.0 * second * second;
                    outer = 2;
                }
                const double factor = std::sqrt((squares - removed) / (1.0 - weight));
                for (std::size_t i = outer; i < half; ++i) {
                    a[i] /= factor;
                }
                a.front() = first;
                if (outer == 2) {
                    const std::size_t one = 1;
                    a[one] = second;
                }
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<RankTest> {
        const double range = s.back() - s.front();
        double numerator = 0.0;
        for (std::size_t i = 0; i < half; ++i) {
            const std::size_t mirror = n - 1 - i;
            numerator += a[i] * ((s[mirror] - s[i]) / range);
        }
        Values scaled = s;
        for (double& v : scaled) {
            v = (v - s.front()) / range;
        }
        const auto variance = real_variance(scaled, 0);
        if (!variance || !(*variance > 0.0)) {
            return make_error<RankTest>(MathError::overflow);
        }
        const double w = std::min(numerator * numerator / (*variance * dn), 1.0);
        if (n == 3) {
            const double p = 6.0 / std::numbers::pi *
                             (std::asin(std::sqrt(w)) - std::asin(std::sqrt(0.75)));
            return RankTest{w, std::clamp(p, 0.0, 1.0), true};
        }
        double y = std::log1p(-w);
        double mu = 0.0;
        double sigma = 1.0;
        if (n <= 11) {
            const double gamma = -2.273 + 0.459 * dn;
            if (y >= gamma) {
                return RankTest{w, 0.0, false};
            }
            y = -std::log(gamma - y);
            constexpr std::array<double, 4> c3{0.544, -0.39978, 0.025054, -6.714e-4};
            constexpr std::array<double, 4> c4{1.3822, -0.77857, 0.062767, -0.0020322};
            mu = polynomial_at(c3, dn);
            sigma = std::exp(polynomial_at(c4, dn));
        } else {
            const double logn = std::log(dn);
            constexpr std::array<double, 4> c5{-1.5861, -0.31082, -0.083751, 0.0038915};
            constexpr std::array<double, 3> c6{-0.4803, -0.082676, 0.0030302};
            mu = polynomial_at(c5, logn);
            sigma = std::exp(polynomial_at(c6, logn));
        }
        return RankTest{w, 0.5 * std::erfc((y - mu) / (sigma * std::numbers::sqrt2)), false};
    });
}

auto mean_difference(std::span<const double> x, std::span<const double> y) -> double {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    return real_mean(x).value_or(nan) - real_mean(y).value_or(nan);
}

auto permutation_test(std::span<const double> x, std::span<const double> y,
                      const TwoSampleStatistic& statistic, Alternative alternative,
                      std::size_t resamples, std::uint64_t seed) -> Result<PermutationResult> {
    using Out = PermutationResult;
    if (x.empty() || y.empty() || !finite_values(x) || !finite_values(y) || !statistic ||
        resamples == 0 || resamples > 10'000'000) {
        return make_error<Out>(MathError::domain_error);
    }
    Values pool(x.begin(), x.end());
    pool.insert(pool.end(), y.begin(), y.end());
    const std::size_t k = x.size();
    const std::size_t n = pool.size();
    const double observed = statistic(x, y);
    if (!std::isfinite(observed)) {
        return make_error<Out>(MathError::undefined_value);
    }
    Values seen;
    bool defined = true;
    const auto visit = [&](std::span<const double> first, std::span<const double> second) {
        seen.push_back(statistic(first, second));
        defined = defined && std::isfinite(seen.back());
    };
    double relabellings = 1.0;
    for (std::size_t i = 1; i <= k; ++i) {
        relabellings *= static_cast<double>(n - k + i) / static_cast<double>(i);
    }
    const bool exact = relabellings <= static_cast<double>(resamples) * (1.0 + 1e-9);
    Values first(k);
    Values second(n - k);
    const auto branch = [&]() -> Result<void> {
        if (exact) {
            std::vector<bool> later(n, true);
            std::fill_n(later.begin(), k, false);
            do {
                auto a = first.begin();
                auto b = second.begin();
                for (std::size_t i = 0; i < n; ++i) {
                    *(later[i] ? b++ : a++) = pool[i];
                }
                visit(first, second);
            } while (std::ranges::next_permutation(later).found);
        } else {
            Rng rng = Rng::seeded(seed);
            Values shuffled = pool;
            return try_for_each(std::views::iota(0UZ, resamples), [&](std::size_t r) -> Result<void> {
                // Fisher-Yates up to position k.
                return try_for_each(std::views::iota(0UZ, k), [&](std::size_t i) -> Result<void> {
                    return rng.next_int(static_cast<std::int64_t>(i),
                                                static_cast<std::int64_t>(n - 1)).transform([&](auto j) { std::swap(shuffled[i], shuffled[static_cast<std::size_t>(j)]); });
                }).transform([&] {
                    const std::span<const double> all{shuffled};
                    visit(all.first(k), all.subspan(k));
                });
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<Out> {
        if (!defined) {
            return make_error<Out>(MathError::undefined_value);
        }
        // Equal statistics differ by rounding, which has the scale of the largest ones.
        const double largest = std::ranges::max(seen, {}, [](double v) { return std::abs(v); });
        const double slack = 1e-12 * std::max(std::abs(largest), std::abs(observed));
        const auto count = std::ranges::count_if(seen, [&](double v) {
            return alternative == Alternative::two_sided ? std::abs(v) >= std::abs(observed) - slack
                   : alternative == Alternative::greater ? v >= observed - slack
                                                         : v <= observed + slack;
        });
        const std::size_t total = seen.size();
        const double p = exact ? static_cast<double>(count) / static_cast<double>(total)
                               : static_cast<double>(count + 1) / static_cast<double>(total + 1);
        return Out{observed, p, exact, total};
    });
}

auto bootstrap_interval(std::span<const double> x, const Statistic& statistic, std::uint64_t seed,
                        double confidence, BootstrapMethod method, std::size_t resamples)
    -> Result<BootstrapInterval> {
    using Out = BootstrapInterval;
    const std::size_t n = x.size();
    if (n < 2 || n > 1'000'000 || !finite_values(x) || !statistic ||
        !(confidence > 0.0 && confidence < 1.0) || resamples < 100 || resamples > 1'000'000) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    out.estimate = statistic(x);
    if (!std::isfinite(out.estimate)) {
        return make_error<Out>(MathError::undefined_value);
    }
    Rng rng = Rng::seeded(seed);
    Values draw(n);
    Values values(resamples);
    return try_for_each(values, [&](double& v) -> Result<void> {
        return try_for_each(draw, [&](double& e) -> Result<void> {
            return rng.next_int(0, static_cast<std::int64_t>(n - 1)).transform([&](const auto& i) { e = x[static_cast<std::size_t>(i)]; });
        }).and_then([&]() -> Result<void> {
            v = statistic(draw);
            if (!std::isfinite(v)) {
                return make_error<void>(MathError::undefined_value);
            }
            return {};
        });
    }).and_then([&]() -> Result<Out> {
        std::ranges::sort(values);
        const auto variance = real_variance(values);
        if (!variance) {
            return make_error<Out>(MathError::overflow);
        }
        out.standard_error = std::sqrt(*variance);
        const double alpha = 0.5 * (1.0 - confidence);
        double low = alpha;
        double high = 1.0 - alpha;
        if (method == BootstrapMethod::bca) {
            const auto below = std::ranges::lower_bound(values, out.estimate) - values.begin();
            const auto through = std::ranges::upper_bound(values, out.estimate) - values.begin();
            const double share =
                static_cast<double>(below + through) / (2.0 * static_cast<double>(resamples));
            const auto z0 = normal_quantile(share);
            if (!(share > 0.0 && share < 1.0) || !z0) {
                return make_error<Out>(MathError::undefined_value);
            }
            out.bias_correction = *z0;
            Values jackknife;
            Values rest(x.begin() + 1, x.end());
            for (std::size_t i = 0; i < n; ++i) {
                jackknife.push_back(statistic(rest));
                if (i + 1 < n) {
                    rest[i] = x[i];
                }
            }
            const auto mean = real_mean(jackknife);
            if (!mean) {
                return make_error<Out>(MathError::undefined_value);
            }
            double cubes = 0.0;
            double squares = 0.0;
            for (const double v : jackknife) {
                const double d = *mean - v;
                cubes += d * d * d;
                squares += d * d;
            }
            out.acceleration = squares > 0.0 ? cubes / (6.0 * std::pow(squares, 1.5)) : 0.0;
            const auto adjust = [&](double p) -> std::optional<double> {
                const auto z = normal_quantile(p);
                if (!z) {
                    return std::nullopt;
                }
                const double sum = out.bias_correction + *z;
                const double denominator = 1.0 - out.acceleration * sum;
                if (!(denominator > 0.0)) {
                    return std::nullopt;
                }
                return 0.5 * std::erfc(-(out.bias_correction + sum / denominator) /
                                       std::numbers::sqrt2);
            };
            const auto a = adjust(alpha);
            const auto b = adjust(1.0 - alpha);
            if (!a || !b) {
                return make_error<Out>(MathError::undefined_value);
            }
            low = *a;
            high = *b;
        }
        out.lower = quantile_of(values, low);
        out.upper = quantile_of(values, high);
        if (method == BootstrapMethod::basic) {
            const double reflected_low = 2.0 * out.estimate - out.upper;
            out.upper = 2.0 * out.estimate - out.lower;
            out.lower = reflected_low;
        }
        if (!std::isfinite(out.lower) || !std::isfinite(out.upper) ||
            !std::isfinite(out.standard_error) || !std::isfinite(out.acceleration)) {
            return make_error<Out>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto kernel_bandwidth(std::span<const double> x, BandwidthRule rule) -> Result<double> {
    if (x.size() < 2 || !finite_values(x) ||
        (rule == BandwidthRule::cross_validation && x.size() > 5000)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto variance = real_variance(x);
    if (!variance) {
        return make_error<double>(MathError::overflow);
    }
    if (!(*variance > 0.0)) {
        return make_error<double>(MathError::undefined_value);
    }
    const double sd = std::sqrt(*variance);
    const double n = static_cast<double>(x.size());
    const Values s = sorted_copy(x);
    const double iqr = quantile_of(s, 0.75) - quantile_of(s, 0.25);
    const double silverman =
        0.9 * (iqr > 0.0 ? std::min(sd, iqr / 1.34) : sd) * std::pow(n, -0.2);
    double h = rule == BandwidthRule::scott ? sd * std::pow(n, -0.2) : silverman;
    if (rule == BandwidthRule::cross_validation) {
        // int f^2 - 2 mean of the leave-one-out density, both Gaussian sums over pairs.
        const auto score = [&](double width) {
            double squared = 0.0;
            double left_out = 0.0;
            for (std::size_t i = 0; i < s.size(); ++i) {
                for (std::size_t j = i + 1; j < s.size(); ++j) {
                    const double u = (s[j] - s[i]) / width;
                    squared += std::exp(-0.25 * u * u);
                    left_out += std::exp(-0.5 * u * u);
                }
            }
            const double root = std::sqrt(2.0 * std::numbers::pi);
            return (n + 2.0 * squared) / (n * n * width * root * std::numbers::sqrt2) -
                   4.0 * left_out / (n * (n - 1.0) * width * root);
        };
        const double step = std::pow(60.0, 1.0 / 40.0);
        double best = 0.05 * silverman;
        double best_score = score(best);
        double candidate = best;
        for (int i = 1; i <= 40; ++i) {
            candidate *= step;
            if (const double v = score(candidate); v < best_score) {
                best = candidate;
                best_score = v;
            }
        }
        // Golden section between the neighbours of the best grid point.
        double lo = best / step;
        double hi = best * step;
        constexpr double ratio = 1.0 / std::numbers::phi;
        for (int i = 0; i < 40; ++i) {
            const double a = hi - ratio * (hi - lo);
            const double b = lo + ratio * (hi - lo);
            if (score(a) < score(b)) {
                hi = b;
            } else {
                lo = a;
            }
        }
        h = std::midpoint(lo, hi);
    }
    if (!(h > 0.0) || !std::isfinite(h)) {
        return make_error<double>(MathError::overflow);
    }
    return h;
}

auto kernel_density(std::span<const double> x, std::span<const double> at, double bandwidth)
    -> Result<std::vector<double>> {
    if (x.empty() || !finite_values(x) || !finite_values(at) ||
        !(bandwidth > 0.0 && std::isfinite(bandwidth))) {
        return make_error<Values>(MathError::domain_error);
    }
    const double scale = static_cast<double>(x.size()) * bandwidth *
                         std::sqrt(2.0 * std::numbers::pi);
    Values out;
    out.reserve(at.size());
    for (const double point : at) {
        double sum = 0.0;
        for (const double v : x) {
            const double u = (point - v) / bandwidth;
            sum += std::exp(-0.5 * u * u);
        }
        const double density = sum / scale;
        if (!std::isfinite(density)) {
            return make_error<Values>(MathError::overflow);
        }
        out.push_back(density);
    }
    return out;
}

auto empirical_distribution(std::span<const double> x, double confidence)
    -> Result<EmpiricalDistribution> {
    if (x.empty() || !finite_values(x) || !(confidence > 0.0 && confidence < 1.0)) {
        return make_error<EmpiricalDistribution>(MathError::domain_error);
    }
    const Values s = sorted_copy(x);
    const double n = static_cast<double>(s.size());
    EmpiricalDistribution out;
    out.half_width = std::sqrt(std::log(2.0 / (1.0 - confidence)) / (2.0 * n));
    for (std::size_t i = 0; i < s.size(); ++i) {
        const std::size_t next = i + 1;
        if (next < s.size() && s[next] == s[i]) {
            continue;
        }
        const double f = static_cast<double>(next) / n;
        out.points.push_back(s[i]);
        out.cdf.push_back(f);
        out.lower.push_back(std::max(f - out.half_width, 0.0));
        out.upper.push_back(std::min(f + out.half_width, 1.0));
    }
    return out;
}

}  // namespace nimblecas
