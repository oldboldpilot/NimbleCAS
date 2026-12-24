// Location tests, rank correlation and tests for tables.
// @author Olumuyiwa Oluwasanmi
module nimblecas.nonparametric;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto finite_values(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double e) { return std::isfinite(e); });
}

[[nodiscard]] auto normal_upper(double z) -> double {
    return 0.5 * std::erfc(z / std::numbers::sqrt2);
}

// A p-value from the two one-sided tails of a discrete or symmetric null distribution.
[[nodiscard]] auto choose_tail(Alternative alternative, double lower, double upper) -> double {
    switch (alternative) {
        case Alternative::less: return std::min(lower, 1.0);
        case Alternative::greater: return std::min(upper, 1.0);
        case Alternative::two_sided: break;
    }
    return std::min(2.0 * std::min(lower, upper), 1.0);
}

[[nodiscard]] auto normal_test(double statistic, double excess, double variance,
                               Alternative alternative, double correction) -> Result<RankTest> {
    if (!(variance > 0.0)) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    const double sd = std::sqrt(variance);
    const double p = choose_tail(alternative, normal_upper((-excess - correction) / sd),
                                 normal_upper((excess - correction) / sd));
    return RankTest{statistic, p, false};
}

// Sum of t^3 - t over the groups of tied values.
[[nodiscard]] auto tie_term(std::span<const double> x) -> double {
    Values s(x.begin(), x.end());
    std::ranges::sort(s);
    double total = 0.0;
    for (std::size_t first = 0; first < s.size();) {
        std::size_t last = first + 1;
        while (last < s.size() && s[last] == s[first]) {
            ++last;
        }
        const double t = static_cast<double>(last - first);
        total += t * t * t - t;
        first = last;
    }
    return total;
}

// Midranks doubled, which makes them integers.
[[nodiscard]] auto doubled(std::span<const double> ranks) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (const double r : ranks) {
        out.push_back(static_cast<std::size_t>(std::llround(2.0 * r)));
    }
    return out;
}

// The tails P(S <= s) and P(S >= s) of a distribution given by counts or probabilities.
[[nodiscard]] auto tails(std::span<const double> weight, std::size_t s)
    -> std::pair<double, double> {
    double below = 0.0;
    double at = 0.0;
    double above = 0.0;
    for (std::size_t i = 0; i < weight.size(); ++i) {
        (i < s ? below : (i == s ? at : above)) += weight[i];
    }
    const double total = below + at + above;
    return {(below + at) / total, (above + at) / total};
}

[[nodiscard]] auto binomial_half_tails(std::int64_t successes, std::int64_t n)
    -> std::optional<std::pair<double, double>> {
    const double k = static_cast<double>(successes);
    const double m = static_cast<double>(n);
    double lower = 1.0;
    double upper = 1.0;
    if (successes < n) {
        const auto v = betainc(m - k, k + 1.0, 0.5);
        if (!v) {
            return std::nullopt;
        }
        lower = *v;
    }
    if (successes > 0) {
        const auto v = betainc(k, m - k + 1.0, 0.5);
        if (!v) {
            return std::nullopt;
        }
        upper = *v;
    }
    return std::pair{lower, upper};
}

// The number of distinct ways to deal n items into groups of the given sizes, or infinity.
[[nodiscard]] auto multinomial(std::span<const std::size_t> sizes) -> double {
    double total = 1.0;
    double used = 0.0;
    for (const std::size_t s : sizes) {
        for (std::size_t i = 1; i <= s; ++i) {
            used += 1.0;
            total *= used / static_cast<double>(i);
        }
    }
    return total;
}

[[nodiscard]] auto pearson(std::span<const double> a, std::span<const double> b)
    -> std::optional<double> {
    const double n = static_cast<double>(a.size());
    const double ma = std::accumulate(a.begin(), a.end(), 0.0) / n;
    const double mb = std::accumulate(b.begin(), b.end(), 0.0) / n;
    double sab = 0.0;
    double saa = 0.0;
    double sbb = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma) * (a[i] - ma);
        sbb += (b[i] - mb) * (b[i] - mb);
    }
    if (!(saa > 0.0 && sbb > 0.0)) {
        return std::nullopt;
    }
    return std::clamp(sab / std::sqrt(saa * sbb), -1.0, 1.0);
}

// The p-value of `observed` among score(permutation of y) over all permutations.
template <class Score>
[[nodiscard]] auto all_pairings(Values y, double observed, Alternative alternative, Score score)
    -> double {
    std::vector<std::size_t> order(y.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    Values shuffled(y.size());
    double count = 0.0;
    double total = 0.0;
    const double slack = 1e-9 * std::max(1.0, std::abs(observed));
    do {
        for (std::size_t i = 0; i < y.size(); ++i) {
            shuffled[i] = y[order[i]];
        }
        const double s = score(shuffled);
        const bool extreme = alternative == Alternative::two_sided
                                 ? std::abs(s) >= std::abs(observed) - slack
                             : alternative == Alternative::greater ? s >= observed - slack
                                                                   : s <= observed + slack;
        count += extreme ? 1.0 : 0.0;
        total += 1.0;
    } while (std::ranges::next_permutation(order).found);
    return count / total;
}

[[nodiscard]] auto kendall_score(std::span<const double> x, std::span<const double> y) -> double {
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = i + 1; j < x.size(); ++j) {
            if (x[i] != x[j] && y[i] != y[j]) {
                s += (x[i] < x[j]) == (y[i] < y[j]) ? 1.0 : -1.0;
            }
        }
    }
    return s;
}

struct Ties {
    double pairs{};   // sum t (t - 1) / 2
    double triple{};  // sum t (t - 1) (t - 2)
    double variance{};  // sum t (t - 1) (2 t + 5)
};
[[nodiscard]] auto ties_of(std::span<const double> x) -> Ties {
    Values s(x.begin(), x.end());
    std::ranges::sort(s);
    Ties out;
    for (std::size_t first = 0; first < s.size();) {
        std::size_t last = first + 1;
        while (last < s.size() && s[last] == s[first]) {
            ++last;
        }
        const double t = static_cast<double>(last - first);
        out.pairs += t * (t - 1.0) / 2.0;
        out.triple += t * (t - 1.0) * (t - 2.0);
        out.variance += t * (t - 1.0) * (2.0 * t + 5.0);
        first = last;
    }
    return out;
}

[[nodiscard]] auto log_factorial(std::int64_t n) -> double {
    return std::lgamma(static_cast<double>(n) + 1.0);
}

}  // namespace

auto mann_whitney(std::span<const double> x, std::span<const double> y, Alternative alternative,
                  PValueMethod method) -> Result<RankTest> {
    const std::size_t n1 = x.size();
    const std::size_t n2 = y.size();
    if (n1 == 0 || n2 == 0 || !finite_values(x) || !finite_values(y)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    Values all(x.begin(), x.end());
    all.insert(all.end(), y.begin(), y.end());
    return average_ranks(all).and_then([&](const auto& ranks) -> Result<RankTest> {
        const double a = static_cast<double>(n1);
        const double b = static_cast<double>(n2);
        const double rank_sum = std::accumulate(ranks.begin(),
                                                ranks.begin() + static_cast<std::ptrdiff_t>(n1), 0.0);
        const double u = rank_sum - a * (a + 1.0) / 2.0;
        const bool small = n1 * n2 <= 2500 && n1 + n2 <= 600;
        if (method == PValueMethod::exact && !small) {
            return make_error<RankTest>(MathError::not_implemented);
        }
        if (method == PValueMethod::exact || (method == PValueMethod::automatic && small)) {
            // count(k, s): subsets of k of the doubled midranks with sum s.
            const auto items = doubled(ranks);
            std::vector<std::size_t> sorted = items;
            std::ranges::sort(sorted, std::greater{});
            std::size_t largest = 0;
            for (std::size_t i = 0; i < n1; ++i) {
                largest += sorted[i];
            }
            std::vector<Values> count(n1 + 1, Values(largest + 1, 0.0));
            count.front().front() = 1.0;
            std::size_t seen = 0;
            for (const std::size_t r : items) {
                ++seen;
                for (std::size_t k = std::min(n1, seen); k >= 1; --k) {
                    const std::size_t below = k - 1;
                    const Values& from = count[below];
                    Values& to = count[k];
                    for (std::size_t s = r; s <= largest; ++s) {
                        const std::size_t rest = s - r;
                        to[s] += from[rest];
                    }
                }
            }
            const auto [lower, upper] =
                tails(count.back(), static_cast<std::size_t>(std::llround(2.0 * rank_sum)));
            return RankTest{u, choose_tail(alternative, lower, upper), true};
        }
        const double n = a + b;
        const double variance = a * b / 12.0 * (n + 1.0 - tie_term(all) / (n * (n - 1.0)));
        return normal_test(u, u - a * b / 2.0, variance, alternative, 0.5);
    });
}

auto wilcoxon_signed_rank(std::span<const double> x, Alternative alternative, PValueMethod method)
    -> Result<RankTest> {
    if (x.empty() || !finite_values(x)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    Values magnitudes;
    std::vector<bool> positive;
    for (const double v : x) {
        if (v != 0.0) {
            magnitudes.push_back(std::abs(v));
            positive.push_back(v > 0.0);
        }
    }
    if (magnitudes.empty()) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    return average_ranks(magnitudes).and_then([&](const auto& ranks) -> Result<RankTest> {
        double w = 0.0;
        for (std::size_t i = 0; i < ranks.size(); ++i) {
            w += positive[i] ? ranks[i] : 0.0;
        }
        const std::size_t n = magnitudes.size();
        const bool small = n <= 500;
        if (method == PValueMethod::exact && !small) {
            return make_error<RankTest>(MathError::not_implemented);
        }
        if (method == PValueMethod::exact || (method == PValueMethod::automatic && n <= 100)) {
            // Each sign is positive with probability 1/2: the distribution of the sum.
            Values probability(n * (n + 1) + 1, 0.0);
            probability.front() = 1.0;
            std::size_t reach = 0;
            for (const std::size_t r : doubled(ranks)) {
                reach += r;
                for (std::size_t s = reach + 1; s-- > 0;) {
                    double value = 0.5 * probability[s];
                    if (s >= r) {
                        const std::size_t rest = s - r;
                        value += 0.5 * probability[rest];
                    }
                    probability[s] = value;
                }
            }
            const auto [lower, upper] =
                tails(probability, static_cast<std::size_t>(std::llround(2.0 * w)));
            return RankTest{w, choose_tail(alternative, lower, upper), true};
        }
        const double m = static_cast<double>(n);
        const double variance =
            m * (m + 1.0) * (2.0 * m + 1.0) / 24.0 - tie_term(magnitudes) / 48.0;
        return normal_test(w, w - m * (m + 1.0) / 4.0, variance, alternative, 0.0);
    });
}

auto sign_test(std::span<const double> x, Alternative alternative) -> Result<RankTest> {
    if (x.empty() || !finite_values(x)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto plus = std::ranges::count_if(x, [](double v) { return v > 0.0; });
    const auto minus = std::ranges::count_if(x, [](double v) { return v < 0.0; });
    if (plus + minus == 0) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    const auto t = binomial_half_tails(plus, plus + minus);
    if (!t) {
        return make_error<RankTest>(MathError::not_converged);
    }
    return RankTest{static_cast<double>(plus), choose_tail(alternative, t->first, t->second), true};
}

auto kruskal_wallis(const std::vector<std::vector<double>>& groups, PValueMethod method)
    -> Result<RankTest> {
    Values all;
    std::vector<std::size_t> sizes;
    for (const auto& g : groups) {
        if (g.empty() || !finite_values(g)) {
            return make_error<RankTest>(MathError::domain_error);
        }
        all.insert(all.end(), g.begin(), g.end());
        sizes.push_back(g.size());
    }
    if (groups.size() < 2 || all.size() <= groups.size()) {
        return make_error<RankTest>(MathError::domain_error);
    }
    return average_ranks(all).and_then([&](const auto& ranks) -> Result<RankTest> {
        const double n = static_cast<double>(all.size());
        const double correction = 1.0 - tie_term(all) / (n * n * n - n);
        if (!(correction > 1e-12)) {
            return make_error<RankTest>(MathError::undefined_value);
        }
        // H as a function of the assignment of ranks to groups.
        std::vector<std::size_t> label;
        for (std::size_t g = 0; g < sizes.size(); ++g) {
            label.insert(label.end(), sizes[g], g);
        }
        Values sum(sizes.size());
        const auto h_of = [&](std::span<const std::size_t> assignment) {
            std::ranges::fill(sum, 0.0);
            for (std::size_t i = 0; i < assignment.size(); ++i) {
                sum[assignment[i]] += ranks[i];
            }
            double total = 0.0;
            for (std::size_t g = 0; g < sizes.size(); ++g) {
                const double d = sum[g] / static_cast<double>(sizes[g]) - (n + 1.0) / 2.0;
                total += static_cast<double>(sizes[g]) * d * d;
            }
            return 12.0 / (n * (n + 1.0)) * total / correction;
        };
        const double h = h_of(label);
        const bool small = multinomial(sizes) <= 2e6;
        if (method == PValueMethod::exact && !small) {
            return make_error<RankTest>(MathError::not_implemented);
        }
        if (method == PValueMethod::exact || (method == PValueMethod::automatic && small)) {
            double count = 0.0;
            double total = 0.0;
            do {
                count += h_of(label) >= h - 1e-9 * std::max(1.0, h) ? 1.0 : 0.0;
                total += 1.0;
            } while (std::ranges::next_permutation(label).found);
            return RankTest{h, count / total, true};
        }
        return chi_square_sf(h, static_cast<double>(groups.size() - 1)).and_then([&](const auto& p) -> Result<RankTest> { return RankTest{h, p, false}; });
    });
}

auto friedman(const RealMatrix& blocks, PValueMethod method) -> Result<RankTest> {
    const std::size_t n = blocks.rows();
    const std::size_t k = blocks.cols();
    if (n < 2 || k < 2 || k > 1000 || !blocks.finite()) {
        return make_error<RankTest>(MathError::domain_error);
    }
    std::vector<Values> ranks;
    double ties = 0.0;
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return average_ranks(blocks.row(i)).transform([&](const auto& r) {
            ranks.push_back(r);
            ties += tie_term(blocks.row(i));
        });
    }).and_then([&]() -> Result<RankTest> {
        const double dn = static_cast<double>(n);
        const double dk = static_cast<double>(k);
        const double correction = 1.0 - ties / (dn * (dk * dk * dk - dk));
        if (!(correction > 1e-12)) {
            return make_error<RankTest>(MathError::undefined_value);
        }
        const auto statistic = [&](std::span<const double> column_sums) {
            double total = 0.0;
            for (const double s : column_sums) {
                const double d = s - dn * (dk + 1.0) / 2.0;
                total += d * d;
            }
            return 12.0 / (dn * dk * (dk + 1.0)) * total / correction;
        };
        Values sums(k, 0.0);
        for (const Values& r : ranks) {
            for (std::size_t j = 0; j < k; ++j) {
                sums[j] += r[j];
            }
        }
        const double q = statistic(sums);
        double factorial = 1.0;
        for (std::size_t j = 2; j <= std::min<std::size_t>(k, 20); ++j) {
            factorial *= static_cast<double>(j);
        }
        const bool small = k <= 9 && std::pow(factorial, dn) <= 2e6;
        if (method == PValueMethod::exact && !small) {
            return make_error<RankTest>(MathError::not_implemented);
        }
        if (method == PValueMethod::exact || (method == PValueMethod::automatic && small)) {
            // Every within-block permutation, block by block.
            std::vector<std::vector<Values>> orders;
            for (Values r : ranks) {
                std::vector<std::size_t> order(k);
                std::iota(order.begin(), order.end(), std::size_t{0});
                std::vector<Values> all;
                do {
                    Values permuted(k);
                    for (std::size_t j = 0; j < k; ++j) {
                        permuted[j] = r[order[j]];
                    }
                    all.push_back(std::move(permuted));
                } while (std::ranges::next_permutation(order).found);
                orders.push_back(std::move(all));
            }
            double count = 0.0;
            double total = 0.0;
            Values running(k, 0.0);
            const auto visit = [&](auto&& self, std::size_t block) -> void {
                if (block == n) {
                    count += statistic(running) >= q - 1e-9 * std::max(1.0, q) ? 1.0 : 0.0;
                    total += 1.0;
                    return;
                }
                for (const Values& r : orders[block]) {
                    for (std::size_t j = 0; j < k; ++j) {
                        running[j] += r[j];
                    }
                    self(self, block + 1);
                    for (std::size_t j = 0; j < k; ++j) {
                        running[j] -= r[j];
                    }
                }
            };
            visit(visit, 0);
            return RankTest{q, count / total, true};
        }
        return chi_square_sf(q, dk - 1.0).and_then([&](const auto& p) -> Result<RankTest> { return RankTest{q, p, false}; });
    });
}

auto runs_test(std::span<const double> x, double threshold, Alternative alternative,
               PValueMethod method) -> Result<RankTest> {
    if (x.size() > 100000 || !finite_values(x) || !std::isfinite(threshold)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    std::int64_t above = 0;
    std::int64_t below = 0;
    std::int64_t runs = 0;
    int last = 0;
    for (const double v : x) {
        if (v == threshold) {
            continue;
        }
        const int side = v > threshold ? 1 : -1;
        (side > 0 ? above : below) += 1;
        runs += side != last ? 1 : 0;
        last = side;
    }
    if (above == 0 || below == 0) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const double n1 = static_cast<double>(above);
    const double n2 = static_cast<double>(below);
    const double n = n1 + n2;
    if (method != PValueMethod::asymptotic) {
        const double log_total =
            log_factorial(above + below) - log_factorial(above) - log_factorial(below);
        const auto choose = [](std::int64_t m, std::int64_t k) {
            return log_factorial(m) - log_factorial(k) - log_factorial(m - k);
        };
        double lower = 0.0;
        double upper = 0.0;
        const std::int64_t most = 2 * std::min(above, below) + (above != below ? 1 : 0);
        for (std::int64_t r = 2; r <= most; ++r) {
            const std::int64_t half = r / 2;
            double p = 0.0;
            if (r % 2 == 0) {
                p = 2.0 * std::exp(choose(above - 1, half - 1) + choose(below - 1, half - 1) -
                                   log_total);
            } else {
                if (half <= above - 1 && half - 1 <= below - 1) {
                    p += std::exp(choose(above - 1, half) + choose(below - 1, half - 1) -
                                  log_total);
                }
                if (half <= below - 1 && half - 1 <= above - 1) {
                    p += std::exp(choose(below - 1, half) + choose(above - 1, half - 1) -
                                  log_total);
                }
            }
            lower += r <= runs ? p : 0.0;
            upper += r >= runs ? p : 0.0;
        }
        return RankTest{static_cast<double>(runs), choose_tail(alternative, lower, upper), true};
    }
    const double mean = 2.0 * n1 * n2 / n + 1.0;
    const double variance = 2.0 * n1 * n2 * (2.0 * n1 * n2 - n) / (n * n * (n - 1.0));
    return normal_test(static_cast<double>(runs), static_cast<double>(runs) - mean, variance,
                       alternative, 0.0);
}

auto spearman(std::span<const double> x, std::span<const double> y, Alternative alternative,
              PValueMethod method) -> Result<RankTest> {
    const std::size_t n = x.size();
    if (n < 3 || y.size() != n || !finite_values(x) || !finite_values(y)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto rx = average_ranks(x);
    const auto ry = average_ranks(y);
    if (!rx || !ry) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const auto rho = pearson(*rx, *ry);
    if (!rho) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    if (method == PValueMethod::exact && n > 10) {
        return make_error<RankTest>(MathError::not_implemented);
    }
    if (method == PValueMethod::exact || (method == PValueMethod::automatic && n <= 9)) {
        const double p = all_pairings(*ry, *rho, alternative, [&](const Values& permuted) {
            return pearson(*rx, permuted).value_or(0.0);
        });
        return RankTest{*rho, p, true};
    }
    const double df = static_cast<double>(n - 2);
    const double rest = (1.0 - *rho) * (1.0 + *rho);
    const double t = rest > 0.0 ? *rho * std::sqrt(df / rest)
                                : std::copysign(std::numeric_limits<double>::infinity(), *rho);
    return student_t_two_sided(t, df).and_then([&](const auto& two) -> Result<RankTest> {
        if (alternative == Alternative::two_sided) {
            return RankTest{*rho, two, false};
        }
        // The small tail lies on the side of the sign of t.
        const bool small = (t >= 0.0) == (alternative == Alternative::greater);
        return RankTest{*rho, small ? 0.5 * two : 1.0 - 0.5 * two, false};
    });
}

auto kendall(std::span<const double> x, std::span<const double> y, Alternative alternative,
             PValueMethod method) -> Result<RankTest> {
    const std::size_t n = x.size();
    if (n < 2 || n > 20000 || y.size() != n || !finite_values(x) || !finite_values(y)) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const Ties tx = ties_of(x);
    const Ties ty = ties_of(y);
    const double m = static_cast<double>(n);
    const double pairs = m * (m - 1.0) / 2.0;
    if (!(tx.pairs < pairs && ty.pairs < pairs)) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    const double s = kendall_score(x, y);
    const double tau =
        std::clamp(s / std::sqrt((pairs - tx.pairs) * (pairs - ty.pairs)), -1.0, 1.0);
    const bool untied = tx.pairs == 0.0 && ty.pairs == 0.0;
    const bool small = untied ? n <= 500 : n <= 10;
    if (method == PValueMethod::exact && !small) {
        return make_error<RankTest>(MathError::not_implemented);
    }
    if (method == PValueMethod::exact ||
        (method == PValueMethod::automatic && (untied ? n <= 100 : n <= 9))) {
        if (!untied) {
            const Values ys(y.begin(), y.end());
            const double p = all_pairings(ys, s, alternative, [&](const Values& permuted) {
                return kendall_score(x, permuted);
            });
            return RankTest{tau, p, true};
        }
        // The number of inversions of a random permutation (Mahonian distribution), built by
        // inserting one element at a time.
        const std::size_t most = n * (n - 1) / 2;
        Values probability(most + 1, 0.0);
        probability.front() = 1.0;
        for (std::size_t size = 2; size <= n; ++size) {
            Values next(most + 1, 0.0);
            double window = 0.0;
            for (std::size_t inversions = 0; inversions <= most; ++inversions) {
                window += probability[inversions];
                if (inversions >= size) {
                    const std::size_t leaving = inversions - size;
                    window -= probability[leaving];
                }
                next[inversions] = window / static_cast<double>(size);
            }
            probability = std::move(next);
        }
        // The sliding window loses relative accuracy in the upper half; the law is symmetric.
        for (std::size_t i = 0; 2 * i < most; ++i) {
            const std::size_t mirror = most - i;
            probability[mirror] = probability[i];
        }
        const auto concordant = static_cast<std::size_t>(std::llround((pairs + s) / 2.0));
        const auto [lower, upper] = tails(probability, concordant);
        return RankTest{tau, choose_tail(alternative, lower, upper), true};
    }
    if (n < 3) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const double v0 = m * (m - 1.0) * (2.0 * m + 5.0);
    const double variance = (v0 - tx.variance - ty.variance) / 18.0 +
                            tx.triple * ty.triple / (9.0 * m * (m - 1.0) * (m - 2.0)) +
                            2.0 * tx.pairs * ty.pairs / (m * (m - 1.0));
    return normal_test(tau, s, variance, alternative, 0.0);
}

auto fisher_exact(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d,
                  Alternative alternative) -> Result<RankTest> {
    constexpr std::int64_t limit = 10'000'000;
    if (a < 0 || b < 0 || c < 0 || d < 0 || a > limit || b > limit || c > limit || d > limit ||
        a + b + c + d > limit || a + b + c + d == 0) {
        return make_error<RankTest>(MathError::domain_error);
    }
    const std::int64_t row = a + b;
    const std::int64_t column = a + c;
    const std::int64_t n = a + b + c + d;
    const std::int64_t lo = std::max<std::int64_t>(0, row + column - n);
    const std::int64_t hi = std::min(row, column);
    // Probabilities relative to the observed table, by the ratio of neighbours.
    const auto up = [&](std::int64_t k) {
        return static_cast<double>(row - k) * static_cast<double>(column - k) /
               (static_cast<double>(k + 1) * static_cast<double>(n - row - column + k + 1));
    };
    const std::int64_t mode = std::clamp<std::int64_t>(
        static_cast<std::int64_t>((static_cast<double>(row) + 1.0) *
                                  (static_cast<double>(column) + 1.0) /
                                  (static_cast<double>(n) + 2.0)),
        lo, hi);
    const auto log_probability = [&](std::int64_t k) {
        return log_factorial(row) - log_factorial(k) - log_factorial(row - k) +
               log_factorial(n - row) - log_factorial(column - k) -
               log_factorial(n - row - column + k) - log_factorial(n) + log_factorial(column) +
               log_factorial(n - column);
    };
    double total = 0.0;
    double lower = 0.0;
    double upper = 0.0;
    double no_more_likely = 0.0;
    // log p(k) - log p(mode), accumulated outwards from the mode.
    double observed = 0.0;
    for (std::int64_t k = mode; k < a; ++k) {
        observed += std::log(up(k));
    }
    for (std::int64_t k = mode; k > a; --k) {
        observed -= std::log(up(k - 1));
    }
    const double at_mode = std::exp(log_probability(mode));
    const auto add = [&](std::int64_t k, double relative_log) {
        const double p = std::exp(relative_log);
        total += p;
        lower += k <= a ? p : 0.0;
        upper += k >= a ? p : 0.0;
        no_more_likely += relative_log <= observed + 1e-7 ? p : 0.0;
    };
    add(mode, 0.0);
    double running = 0.0;
    for (std::int64_t k = mode; k < hi; ++k) {
        running += std::log(up(k));
        add(k + 1, running);
    }
    running = 0.0;
    for (std::int64_t k = mode; k > lo; --k) {
        running -= std::log(up(k - 1));
        add(k - 1, running);
    }
    if (!std::isfinite(total) || !(at_mode >= 0.0)) {
        return make_error<RankTest>(MathError::overflow);
    }
    const double p = alternative == Alternative::less      ? lower / total
                     : alternative == Alternative::greater ? upper / total
                                                           : no_more_likely / total;
    const double numerator = static_cast<double>(a) * static_cast<double>(d);
    const double denominator = static_cast<double>(b) * static_cast<double>(c);
    if (numerator == 0.0 && denominator == 0.0) {
        // A zero margin: only one table, and no odds ratio.
        return make_error<RankTest>(MathError::undefined_value);
    }
    const double odds = denominator > 0.0 ? numerator / denominator
                                          : std::numeric_limits<double>::max();
    return RankTest{odds, std::min(p, 1.0), true};
}

auto fisher_exact_table(const CountTable& table) -> Result<RankTest> {
    const auto bad = [] { return make_error<RankTest>(MathError::domain_error); };
    const std::size_t r = table.size();
    const std::size_t c = r == 0 ? 0 : table.front().size();
    if (r < 2 || c < 2 || r > 20 || c > 20) {
        return bad();
    }
    std::vector<std::int64_t> row(r, 0);
    std::vector<std::int64_t> column(c, 0);
    std::int64_t n = 0;
    for (std::size_t i = 0; i < r; ++i) {
        if (table[i].size() != c) {
            return bad();
        }
        for (std::size_t j = 0; j < c; ++j) {
            const std::int64_t v = table[i][j];
            if (v < 0 || v > 100000) {
                return bad();
            }
            row[i] += v;
            column[j] += v;
            n += v;
        }
    }
    if (n == 0) {
        return bad();
    }
    // log P(table) = constant - sum log cell!.
    double constant = -log_factorial(n);
    for (const auto v : row) {
        constant += log_factorial(v);
    }
    for (const auto v : column) {
        constant += log_factorial(v);
    }
    double observed = constant;
    for (const auto& line : table) {
        for (const auto v : line) {
            observed -= log_factorial(v);
        }
    }
    double p = 0.0;
    std::size_t steps = 0;
    std::vector<std::int64_t> left = column;  // what remains of each column
    // Fills cell (i, j); `need` is what row i still has to place.
    const auto fill = [&](auto&& self, std::size_t i, std::size_t j, std::int64_t need,
                          double log_p) -> bool {
        if (++steps > 5'000'000) {
            return false;
        }
        if (i + 1 == r) {
            // The last row is what is left of the columns.
            for (const auto v : left) {
                log_p -= log_factorial(v);
            }
            if (log_p <= observed + 1e-7) {
                p += std::exp(log_p);
            }
            return true;
        }
        if (j + 1 == c) {
            if (need > left[j]) {
                return true;
            }
            left[j] -= need;
            const std::size_t next = i + 1;
            const bool ok = self(self, next, 0, row[next], log_p - log_factorial(need));
            left[j] += need;
            return ok;
        }
        const std::size_t after = j + 1;
        std::int64_t room = 0;
        for (std::size_t k = after; k < c; ++k) {
            room += left[k];
        }
        const std::int64_t least = std::max<std::int64_t>(0, need - room);
        const std::int64_t most = std::min(need, left[j]);
        for (std::int64_t v = least; v <= most; ++v) {
            left[j] -= v;
            const bool ok = self(self, i, after, need - v, log_p - log_factorial(v));
            left[j] += v;
            if (!ok) {
                return false;
            }
        }
        return true;
    };
    if (!fill(fill, 0, 0, row.front(), constant)) {
        return make_error<RankTest>(MathError::not_implemented);
    }
    return RankTest{std::exp(observed), std::min(p, 1.0), true};
}

auto mcnemar(std::int64_t b, std::int64_t c, PValueMethod method, bool continuity_correction)
    -> Result<RankTest> {
    if (b < 0 || c < 0 || b > 1'000'000'000 || c > 1'000'000'000) {
        return make_error<RankTest>(MathError::domain_error);
    }
    if (b + c == 0) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    if (method == PValueMethod::exact ||
        (method == PValueMethod::automatic && b + c <= 1000)) {
        const std::int64_t low = std::min(b, c);
        const auto t = binomial_half_tails(low, b + c);
        if (!t) {
            return make_error<RankTest>(MathError::not_converged);
        }
        return RankTest{static_cast<double>(low), std::min(2.0 * t->first, 1.0), true};
    }
    const double difference = std::max(
        std::abs(static_cast<double>(b - c)) - (continuity_correction ? 1.0 : 0.0), 0.0);
    const double statistic = difference * difference / static_cast<double>(b + c);
    return chi_square_sf(statistic, 1.0).and_then([&](const auto& p) -> Result<RankTest> { return RankTest{statistic, p, false}; });
}

auto cochran_q(const std::vector<std::vector<int>>& outcomes) -> Result<RankTest> {
    const auto bad = [] { return make_error<RankTest>(MathError::domain_error); };
    const std::size_t n = outcomes.size();
    const std::size_t k = n == 0 ? 0 : outcomes.front().size();
    if (n < 2 || k < 2) {
        return bad();
    }
    Values column(k, 0.0);
    double total = 0.0;
    double row_squares = 0.0;
    for (const auto& line : outcomes) {
        if (line.size() != k) {
            return bad();
        }
        double sum = 0.0;
        for (std::size_t j = 0; j < k; ++j) {
            if (line[j] != 0 && line[j] != 1) {
                return bad();
            }
            column[j] += line[j];
            sum += line[j];
        }
        total += sum;
        row_squares += sum * sum;
    }
    const double dk = static_cast<double>(k);
    const double denominator = dk * total - row_squares;
    if (!(denominator > 0.0)) {
        return make_error<RankTest>(MathError::undefined_value);
    }
    double spread = 0.0;
    for (const double v : column) {
        const double d = v - total / dk;
        spread += d * d;
    }
    const double q = dk * (dk - 1.0) * spread / denominator;
    return chi_square_sf(q, dk - 1.0).and_then([&](const auto& p) -> Result<RankTest> { return RankTest{q, p, false}; });
}

}  // namespace nimblecas
