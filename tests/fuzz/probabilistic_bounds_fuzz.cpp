// Fuzz tests for nimblecas.probabilistic_bounds (Code Policy Rule 76): each bound against the exact number, by enumeration.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.fuzz;
import nimblecas.probabilistic_bounds;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

// Six variables; each code is an event of one to three of them, in base 7 with a digit 6 for none.
auto events_of(const Codes& codes, const Codes& chances, bool absent) -> ProductEvents {
    ProductEvents e;
    for (const std::int64_t c : chances) {
        e.probabilities.push_back(q(c, 8));
    }
    for (const std::int64_t code : codes) {
        std::map<std::size_t, bool> event;
        for (const std::int64_t place : {1, 7, 49}) {
            const auto i = static_cast<std::size_t>(code / place % 7);
            if (i < 6) {
                event.emplace(i, !absent || (code / 343 + static_cast<std::int64_t>(i)) % 2 == 0);
            }
        }
        CylinderEvent out;
        for (const auto& [i, value] : event) {
            (value ? out.present : out.absent).push_back(i);
        }
        e.events.push_back(out);
    }
    return e;
}
struct Exact {
    double none = 0.0;
    std::vector<double> count = std::vector<double>(16, 0.0);  // P(k events)
};
auto enumerate(const ProductEvents& e) -> Exact {
    Exact out;
    for (std::uint32_t bits = 0; bits < 64; ++bits) {
        const auto is_true = [&](std::size_t i) { return (bits >> i & 1U) != 0; };
        double weight = 1.0;
        for (std::size_t i = 0; i < 6; ++i) {
            const double p = e.probabilities.at(i).to_double();
            weight *= is_true(i) ? p : 1.0 - p;
        }
        const auto happened = std::ranges::count_if(e.events, [&](const CylinderEvent& a) { return std::ranges::all_of(a.present, is_true) && std::ranges::none_of(a.absent, is_true); });
        out.count.at(static_cast<std::size_t>(happened)) += weight;
    }
    out.none = out.count.front();
    return out;
}

auto janson(const Codes& codes, const Codes& chances, double share) -> Verdict {
    const ProductEvents e = events_of(codes, chances, false);
    const Exact exact = enumerate(e);
    const auto b = janson_bounds(e);
    const auto s = event_sums(e);
    const auto none = exact_avoidance(e);
    if (!b || !s || !none) {
        return "refused";
    }
    if (std::abs(none->to_double() - exact.none) > 1e-14) {
        return "exact_avoidance";
    }
    if (*none < b->lower || none->to_double() > b->upper) {
        return std::format("{} is not in [{}, {}]", exact.none, b->lower.to_double(), b->upper);
    }
    const double mean = s->mean.to_double();
    const auto tail = janson_tail({mean, s->pairs.to_double(), share * mean});
    double below = 0.0;
    for (const auto& [k, p] : std::views::enumerate(exact.count)) {
        below += static_cast<double>(k) <= mean * (1.0 - share) - 1e-12 ? p : 0.0;
    }
    return tail && below <= *tail * (1.0 + 1e-13) ? fuzz::pass() : Verdict{std::format("the tail {} is above {}", below, tail.value_or(0.0))};
}
auto suen(const Codes& codes, const Codes& chances) -> Verdict {
    const ProductEvents e = events_of(codes, chances, true);
    const Exact exact = enumerate(e);
    const auto bound = suen_avoidance(e);
    const auto none = exact_avoidance(e);
    if (!bound || !none || std::abs(none->to_double() - exact.none) > 1e-14) {
        return "exact_avoidance, or refused";
    }
    return exact.none <= *bound * (1.0 + 1e-13) ? fuzz::pass() : Verdict{std::format("{} is above {}", exact.none, *bound)};
}
// The sums by their definition, from the probabilities that enumeration gives.
auto sums(const Codes& codes, const Codes& chances) -> Verdict {
    const ProductEvents e = events_of(codes, chances, true);
    const auto s = event_sums(e);
    if (!s) {
        return "refused";
    }
    const auto chance = [&](std::vector<CylinderEvent> some) { return enumerate({e.probabilities, some}); };
    double mean = 0.0;
    double pairs = 0.0;
    double most = 0.0;
    for (const auto& [i, a] : std::views::enumerate(e.events)) {
        mean += chance({a}).count.at(1);
        double around = 0.0;
        for (const auto& [j, b] : std::views::enumerate(e.events)) {
            const auto shares = [&](std::size_t v) { return std::ranges::contains(b.present, v) || std::ranges::contains(b.absent, v); };
            if (i != j && (std::ranges::any_of(a.present, shares) || std::ranges::any_of(a.absent, shares))) {
                around += chance({b}).count.at(1);
                pairs += 0.5 * chance({a, b}).count.at(2);
            }
        }
        most = std::max(most, around);
    }
    return std::abs(mean - s->mean.to_double()) + std::abs(pairs - s->pairs.to_double()) + std::abs(most - s->neighbours.to_double()) < 1e-12 ? fuzz::pass() : Verdict{"the sums"};
}

// A graph on n vertices from the bits of a number.
auto graph_of(std::int64_t bits, std::size_t n) -> std::pair<Graph, std::vector<std::size_t>> {
    std::vector<Edge> edges;
    std::vector<std::size_t> degrees(n, 0);
    for (std::size_t j = 1; j < n; ++j) {
        for (std::size_t i = 0; i < j; ++i) {
            if (bits % 2 == 1) {
                edges.push_back({static_cast<Vertex>(i), static_cast<Vertex>(j)});
                ++degrees.at(i);
                ++degrees.at(j);
            }
            bits /= 2;
        }
    }
    return Graph::make(n, edges).transform([&](const auto& value) -> std::pair<Graph, std::vector<std::size_t>> { return {value, degrees}; }).value_or(std::pair<Graph, std::vector<std::size_t>>{});
}
auto graphs(std::int64_t bits, std::int64_t size) -> Verdict {
    const auto n = static_cast<std::size_t>(size);
    const auto [g, degrees] = graph_of(bits, n);
    const auto independent = maximum_independent_set(g);
    const auto dominating = minimum_dominating_set(g);
    const auto turan = hypergraph_independent_bound({n, g.edge_count(), 2});
    const auto cover = dominating_set_bound({n, std::ranges::min(degrees)});
    if (!independent || !dominating || !turan || !cover) {
        return "refused";
    }
    if (caro_wei_bound(degrees) > q(static_cast<std::int64_t>(independent->vertices.size())) || *turan > static_cast<double>(independent->vertices.size())) {
        return "an independent set";
    }
    return static_cast<double>(dominating->vertices.size()) <= *cover ? fuzz::pass() : Verdict{"a dominating set"};
}
// Circulant graphs are regular.
auto regular(std::int64_t n, std::int64_t step) -> Verdict {
    const auto size = static_cast<std::size_t>(n);
    std::vector<std::uint32_t> around(size, 0);
    for (std::size_t i = 0; i < size; ++i) {
        for (const std::size_t s : {std::size_t{1}, static_cast<std::size_t>(step)}) {
            const std::size_t j = (i + s) % size;
            around.at(i) |= 1U << j;
            around.at(j) |= 1U << i;
        }
    }
    const auto degree = static_cast<std::size_t>(std::popcount(around.front()));
    std::size_t count = 0;
    for (std::uint32_t set = 0; set < 1U << size; ++set) {
        bool good = true;
        for (std::size_t i = 0; i < size; ++i) {
            good = good && ((set >> i & 1U) == 0 || (set & around.at(i)) == 0);
        }
        count += good ? 1 : 0;
    }
    const auto bound = independent_sets_log2_bound({size, degree});
    return bound && std::log2(static_cast<double>(count)) <= *bound ? fuzz::pass() : Verdict{std::format("{} independent sets", count)};
}

// R(3, 3) = 6, R(3, 4) = 9, R(3, 5) = 14, R(3, 6) = 18, R(4, 4) = 18, R(4, 5) = 25.
auto ramsey(std::int64_t which, std::int64_t n, std::int64_t p) -> Verdict {
    const std::array known{std::array{3UZ, 3UZ, 6UZ}, std::array{3UZ, 4UZ, 9UZ}, std::array{5UZ, 3UZ, 14UZ}, std::array{3UZ, 6UZ, 18UZ}, std::array{4UZ, 4UZ, 18UZ}, std::array{4UZ, 5UZ, 25UZ}};
    const auto [red, blue, number] = known.at(static_cast<std::size_t>(which));
    const auto one = ramsey_alteration({red, blue, static_cast<std::size_t>(n), q(p, 16)});
    const auto turned = ramsey_alteration({blue, red, static_cast<std::size_t>(n), q(16 - p, 16)});
    const auto best = ramsey_alteration_bound({red, blue, static_cast<std::size_t>(n)});
    if (!one || one != turned || !best) {
        return "refused, or not symmetric";
    }
    if (*one > q(static_cast<std::int64_t>(number) - 1) || best->vertices >= number) {
        return "above the Ramsey number";
    }
    // 1/16 is on the grid of the search.
    return p == 0 || p == 16 || *one <= q(static_cast<std::int64_t>(best->vertices)) ? fuzz::pass() : Verdict{"not the best"};
}

auto permanent(const std::vector<std::uint32_t>& rows, std::size_t row, std::uint32_t used) -> std::size_t {
    if (row == rows.size()) {
        return 1;
    }
    std::size_t sum = 0;
    for (std::size_t j = 0; j < rows.size(); ++j) {
        sum += (rows.at(row) & ~used) >> j & 1U ? permanent(rows, row + 1, used | 1U << j) : 0;
    }
    return sum;
}
auto permanents(const Codes& codes) -> Verdict {
    std::vector<std::uint32_t> rows;
    std::vector<std::size_t> row_sums;
    for (const std::int64_t c : codes) {
        rows.push_back(static_cast<std::uint32_t>(c) & ((1U << codes.size()) - 1U));
        row_sums.push_back(static_cast<std::size_t>(std::popcount(rows.back())));
    }
    const double bound = bregman_bound(row_sums);
    return static_cast<double>(permanent(rows, 0, 0)) <= bound ? fuzz::pass() : Verdict{std::format("the permanent is above {}", bound)};
}
// A family of subsets of five elements against its traces on sets of three neighbours in a circle.
auto traces(const Codes& family) -> Verdict {
    const std::set<std::int64_t> members(family.begin(), family.end());
    TraceSizes t{.n = 5, .sets = {}, .traces = {}};
    for (std::size_t i = 0; i < 5; ++i) {
        t.sets.push_back({i, (i + 1) % 5, (i + 2) % 5});
        std::set<std::int64_t> seen;
        const std::int64_t mask = std::ranges::fold_left(t.sets.back(), std::int64_t{0}, [](std::int64_t m, std::size_t k) { return m | std::int64_t{1} << k; });
        for (const std::int64_t m : members) {
            seen.insert(m & mask);
        }
        t.traces.push_back(BigInt::from_u64(seen.size()));
    }
    const auto bound = shearer_bound(t);
    return bound && bound->cover == 3 && BigInt::from_u64(members.size()) <= bound->size ? fuzz::pass() : Verdict{"more members"};
}

// P(X = k) for a binomial X.
auto binomial_law(std::int64_t n, double p) -> std::vector<double> {
    std::vector<double> out{1.0};
    for (std::int64_t i = 0; i < n; ++i) {
        out.push_back(0.0);
        for (std::size_t k = out.size() - 1; k > 0; --k) {
            out.at(k) = out.at(k) * (1.0 - p) + out.at(k - 1) * p;
        }
        out.front() *= 1.0 - p;
    }
    return out;
}
auto successes(std::int64_t n, double p, std::int64_t k) -> Verdict {
    const auto law = binomial_law(n, p);
    const double mean = static_cast<double>(n) * p;
    const auto level = static_cast<double>(std::min(k, n));
    double from = 0.0;
    double to = 0.0;
    for (const auto& [i, w] : std::views::enumerate(law)) {
        from += static_cast<double>(i) >= level ? w : 0.0;
        to += static_cast<double>(i) <= level ? w : 0.0;
    }
    const bool up = level >= mean;
    const double exact = (up ? from : to) * (1.0 - 1e-12);
    const auto chernoff = relative_entropy_tail({static_cast<std::size_t>(n), p, level / static_cast<double>(n)});
    const auto entropy = self_bounding_tails({mean, std::abs(level - mean)});
    // The number of successes less its mean is a martingale with steps of at most max(p, 1 - p), as is its negative.
    const auto freedman = freedman_bound({std::abs(level - mean), mean * (1.0 - p), std::max(p, 1.0 - p)});
    const double median = [&] {
        double sum = 0.0;
        for (const auto& [i, w] : std::views::enumerate(law)) {
            sum += w;
            if (sum >= 0.5) {
                return static_cast<double>(i);
            }
        }
        return static_cast<double>(n);
    }();
    if (!chernoff || !entropy || !freedman || exact > *chernoff || exact > (up ? entropy->upper : entropy->lower) || exact > *freedman) {
        return std::format("{} is above one of {}, {}, {}", exact, chernoff.value_or(0.0), entropy ? entropy->upper : 0.0, freedman.value_or(0.0));
    }
    if (median > 0.0) {
        const auto talagrand = talagrand_tails({.median = median, .certificate = 1.0, .change = 1.0, .deviation = std::abs(level - median)});
        const double tail = level >= median ? from : to;
        if (!talagrand || tail * (1.0 - 1e-12) > (level >= median ? talagrand->upper : talagrand->lower)) {
            return "Talagrand";
        }
    }
    const auto small = small_subsets_log2_bound({static_cast<std::size_t>(n), static_cast<std::size_t>(std::min(k, n / 2))});
    double subsets = 0.0;
    for (std::int64_t i = 0; i <= std::min(k, n / 2); ++i) {
        subsets += std::exp(std::lgamma(static_cast<double>(n) + 1.0) - std::lgamma(static_cast<double>(i) + 1.0) - std::lgamma(static_cast<double>(n - i) + 1.0));
    }
    return small && std::log2(subsets) <= *small + 1e-12 ? fuzz::pass() : Verdict{"small subsets"};
}
// The walk with steps of 1 and -1: its largest value, by the law of the walk that stops at `level`.
auto walks(std::int64_t n, std::int64_t level) -> Verdict {
    std::map<std::int64_t, double> law{{0, 1.0}};
    double reached = 0.0;
    for (std::int64_t i = 0; i < n; ++i) {
        std::map<std::int64_t, double> next;
        for (const auto& [at, w] : law) {
            const std::int64_t down = at - 1;
            const std::int64_t up = at + 1;
            next[down] += 0.5 * w;
            (up == level ? reached : next[up]) += 0.5 * w;
        }
        law = std::move(next);
    }
    const auto freedman = freedman_bound({static_cast<double>(level), static_cast<double>(n), 1.0});
    // E S_n^2 = n.
    const auto doob = doob_maximal_bound({q(n), q(level), 2});
    return freedman && doob && reached <= *freedman && reached <= doob->to_double() ? fuzz::pass() : Verdict{std::format("{}", reached)};
}
auto variances(const Codes& weights) -> Verdict {
    // |the sum of w_i s_i| for signs s_i: it changes by at most 2 w_i with s_i.
    double mean = 0.0;
    double square = 0.0;
    const std::size_t count = 1UZ << weights.size();
    std::vector<BigRational> changes;
    std::ranges::transform(weights, std::back_inserter(changes), [](std::int64_t w) { return q(2 * w); });
    for (std::size_t bits = 0; bits < count; ++bits) {
        std::int64_t sum = 0;
        for (const auto& [i, w] : std::views::enumerate(weights)) {
            sum += (bits >> static_cast<std::size_t>(i) & 1U) != 0 ? w : -w;
        }
        mean += std::abs(static_cast<double>(sum)) / static_cast<double>(count);
        square += static_cast<double>(sum * sum) / static_cast<double>(count);
    }
    const auto bound = efron_stein_variance(changes);
    return bound && square - mean * mean <= bound->to_double() + 1e-9 ? fuzz::pass() : Verdict{"the variance"};
}
// With one normal variable and f = L x the tail is known.
// n independent events of probability j / 64 are all avoided with probability (1 - j / 64)^n exactly, also where that has few
// digits as a double or none. Such a bound is a whole multiple of the least double, 2^-1074, and is compared in these units.
auto many_events(std::int64_t n, std::int64_t j) -> Verdict {
    ProductEvents e;
    for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) {
        e.probabilities.push_back(BigRational::make(BigInt::from_i64(j), BigInt::from_i64(64)).value_or(BigRational::from_int(-987654321)));
        e.events.push_back({{i}, {}});
    }
    const auto holds = zip_results(janson_bounds(e), BigRational::from_int(2).pow(1074)).transform([](const auto& parts) {
        const auto& [bounds, unit] = parts;
        const double steps = std::ldexp(bounds.upper, 1074);
        return steps >= 0x1p62 || bounds.lower.multiply(unit) <= BigRational::from_int(static_cast<std::int64_t>(steps));
    });
    return holds.value_or(false) ? fuzz::pass() : Verdict{"below the exact probability"};
}
auto normal(double l, double t) -> Verdict {
    const auto bound = gaussian_lipschitz_tail({l, t});
    return bound && 0.5 * std::erfc(t / l / std::numbers::sqrt2) <= *bound ? fuzz::pass() : Verdict{"the normal tail"};
}
// The two parts of the bound, computed one by one with products instead of gamma functions.
auto girths(std::int64_t n, std::int64_t girth, std::int64_t colours, double p) -> Verdict {
    const auto bound = girth_chromatic_failure({static_cast<std::size_t>(n), static_cast<std::size_t>(girth), static_cast<std::size_t>(colours), p});
    double cycles = 0.0;
    for (std::int64_t i = 3; i <= girth; ++i) {
        double ways = 1.0;
        for (std::int64_t k = 0; k < i; ++k) {
            ways *= static_cast<double>(std::max<std::int64_t>(n - k, 0)) * p;
        }
        cycles += ways / static_cast<double>(2 * i);
    }
    const std::int64_t s = (n + 2 * colours - 1) / (2 * colours);
    double log = 0.5 * static_cast<double>(s * (s - 1)) * std::log(1.0 - p);
    for (std::int64_t k = 0; k < s; ++k) {
        log += std::log(static_cast<double>(n - k) / static_cast<double>(k + 1));
    }
    const double want = std::min(1.0, 2.0 * cycles / static_cast<double>(n) + std::exp(log));
    return bound && *bound >= want * (1.0 - 1e-9) && *bound <= want * (1.0 + 1e-7) + 1e-300 ? fuzz::pass() : Verdict{std::format("{} is not {}", bound.value_or(0.0), want)};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 685), 1, 9);
    const auto chances = fuzz::vectors_of(fuzz::integers(0, 8), 6, 6);
    return fuzz::Suite("probabilistic_bounds", 60)
        .function("janson_bounds", janson, codes, chances, fuzz::reals(0.0, 1.0))
        .law("janson_bounds of many independent events", many_events, fuzz::integers(300, 1000), fuzz::integers(20, 40))
        .function("suen_avoidance", suen, codes, chances)
        .function("event_sums", sums, codes, chances)
        .function("exact_avoidance", suen, fuzz::vectors_of(fuzz::integers(0, 685), 0, 3), chances)
        .function("janson_tail", [](double m, double d, double s) { return janson_tail({m, d, s * m}); }, fuzz::reals(0.0, 50.0), fuzz::reals(0.0, 50.0), fuzz::reals(0.0, 1.0))
        .function("caro_wei_bound", graphs, fuzz::integers(0, (1LL << 28) - 1), fuzz::integers(1, 8))
        .function("hypergraph_independent_bound", graphs, fuzz::integers(0, (1LL << 21) - 1), fuzz::integers(3, 7))
        .function("dominating_set_bound", graphs, fuzz::integers(0, (1LL << 36) - 1), fuzz::integers(5, 9))
        .function("independent_sets_log2_bound", regular, fuzz::integers(3, 12), fuzz::integers(1, 5))
        .function("ramsey_alteration", ramsey, fuzz::integers(0, 5), fuzz::integers(1, 60), fuzz::integers(0, 16))
        .function("ramsey_alteration_bound", ramsey, fuzz::integers(0, 5), fuzz::integers(1, 40), fuzz::integers(1, 15))
        .function("bregman_bound", permanents, fuzz::vectors_of(fuzz::integers(0, 63), 1, 6))
        .function("shearer_bound", traces, fuzz::vectors_of(fuzz::integers(0, 31), 1, 30))
        .function("relative_entropy_tail", successes, fuzz::integers(1, 60), fuzz::reals(0.02, 0.98), fuzz::integers(0, 60))
        .function("self_bounding_tails", successes, fuzz::integers(1, 30), fuzz::reals(0.01, 0.2), fuzz::integers(0, 12))
        .function("talagrand_tails", successes, fuzz::integers(10, 80), fuzz::reals(0.3, 0.7), fuzz::integers(0, 80))
        .function("small_subsets_log2_bound", successes, fuzz::integers(1, 100), fuzz::reals(0.4, 0.6), fuzz::integers(0, 50))
        .function("freedman_bound", walks, fuzz::integers(1, 60), fuzz::integers(1, 30))
        .function("doob_maximal_bound", walks, fuzz::integers(1, 40), fuzz::integers(1, 10))
        .function("efron_stein_variance", variances, fuzz::vectors_of(fuzz::integers(0, 9), 1, 8))
        .function("gaussian_lipschitz_tail", normal, fuzz::reals(0.1, 5.0), fuzz::reals(0.0, 20.0))
        .function("girth_chromatic_failure", girths, fuzz::integers(1, 20000), fuzz::integers(3, 6), fuzz::integers(1, 5), fuzz::reals(1e-5, 0.02))
        .function("chromatic_number_tail", [](std::int64_t n, double t) { return chromatic_number_tail({static_cast<std::size_t>(n), t}); }, fuzz::integers(0, 100), fuzz::reals(0.0, 50.0))
        .run();
}
