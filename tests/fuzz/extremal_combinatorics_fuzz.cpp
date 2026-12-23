// Fuzz tests for nimblecas.extremal_combinatorics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.extremal_combinatorics;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::extremal_combinatorics;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
auto set_of(std::size_t mask) -> Set {
    Set out;
    for (std::size_t x = 0; mask >> x != 0; ++x) {
        if ((mask >> x & 1) != 0) {
            out.insert(out.begin(), x);
        }
    }
    return out;
}
auto masks_of(const Numbers& raw) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (const i64 r : raw) {
        if (!std::ranges::contains(out, size(r))) {
            out.push_back(size(r));
        }
    }
    return out;
}
auto family_of(const std::vector<std::size_t>& masks) -> Family { return masks | std::views::transform(set_of) | std::ranges::to<Family>(); }
auto count(std::size_t mask) -> i64 { return std::popcount(mask); }
auto choose(i64 n, i64 k) -> i64 {
    i64 out = k > n ? 0 : 1;
    for (i64 i = 1; i <= k && out > 0; ++i) {
        out = out * (n - i + 1) / i;
    }
    return out;
}

auto turan(i64 n, i64 r) -> fuzz::Verdict {
    const auto g = turan_graph(size(n), size(r));
    if (r == 0) {
        return holds(!g && !turan_number(static_cast<std::uint64_t>(n), 0), "no parts");
    }
    // The bound by leaving out one vertex of the least degree, and no larger clique.
    std::vector<std::size_t> degree(size(n));
    for (const Edge& e : g->edges()) {
        ++degree[e.from];
        ++degree[e.to];
    }
    const auto clique = maximum_clique(*g);
    const auto edges = static_cast<i64>(g->edge_count());
    const auto less = n == 0 ? Result<BigInt>{big(0)} : turan_number(static_cast<std::uint64_t>(n - 1), static_cast<std::uint64_t>(r));
    return holds(turan_number(static_cast<std::uint64_t>(n), static_cast<std::uint64_t>(r)) == big(edges) && clique->vertices.size() == size(std::min(n, r)) && (n == 0 || (*less + big(static_cast<i64>(std::ranges::min(degree))) == big(edges) && std::ranges::max(degree) - std::ranges::min(degree) <= 1)), "Turan");
}
// The most edges of all graphs with few vertices.
auto turan_best(i64 n, i64 r) -> fuzz::Verdict {
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t a = 0; a < size(n); ++a) {
        for (std::size_t b = a + 1; b < size(n); ++b) {
            pairs.emplace_back(a, b);
        }
    }
    i64 best = 0;
    for (std::size_t g = 0; g >> pairs.size() == 0; ++g) {
        bool good = count(g) > best;
        for (std::size_t s = 0; good && s >> size(n) == 0; ++s) {
            bool full = count(s) == r + 1;
            for (std::size_t e = 0; full && e < pairs.size(); ++e) {
                full = (s >> pairs[e].first & 1) == 0 || (s >> pairs[e].second & 1) == 0 || (g >> e & 1) != 0;
            }
            good = !full;
        }
        best = good ? count(g) : best;
    }
    return holds(turan_number(static_cast<std::uint64_t>(n), static_cast<std::uint64_t>(r)) == big(best), "not the most edges");
}
auto ramsey(const Numbers& sizes) -> fuzz::Verdict {
    const auto s = sizes | std::views::transform(size) | std::ranges::to<std::vector<std::size_t>>();
    const auto bound = ramsey_upper_bound(s);
    if (s.empty() || std::ranges::contains(s, 0U)) {
        return holds(!bound, "no size");
    }
    // In any order; a 2 more changes nothing; for two colours at most a binomial coefficient, and at least
    // (s - 1)(t - 1) + 1.
    auto other = s;
    std::ranges::sort(other);
    other.push_back(2);
    if (ramsey_upper_bound(other) != (std::ranges::contains(s, 1U) ? Result<BigInt>{big(1)} : bound)) {
        return "order";
    }
    return holds(s.size() != 2 || (*bound <= big(choose(sizes[0] + sizes[1] - 2, sizes[0] - 1)) && *bound >= big((sizes[0] - 1) * (sizes[1] - 1) + 1)), "two colours");
}
// The numbers that are known (Radziszowski's survey) are not above the bound.
auto known_numbers(i64 which) -> fuzz::Verdict {
    constexpr std::array<std::array<i64, 3>, 9> kKnown{{{3, 3, 6}, {3, 4, 9}, {3, 5, 14}, {3, 6, 18}, {3, 7, 23}, {3, 8, 28}, {3, 9, 36}, {4, 4, 18}, {4, 5, 25}}};
    const auto [s, t, r] = kKnown.at(size(which));
    return holds(*ramsey_upper_bound(std::vector<std::size_t>{size(s), size(t)}) >= big(r), "too small");
}
auto shadows(i64 k, const Numbers& raw) -> fuzz::Verdict {
    // Any sets of k numbers below 7.
    std::vector<std::size_t> masks;
    for (const std::size_t m : masks_of(raw)) {
        if (count(m) == k) {
            masks.push_back(m);
        }
    }
    std::set<Set> want;
    for (const std::size_t m : masks) {
        for (const std::size_t x : set_of(m)) {
            Set s = set_of(m ^ std::size_t{1} << x);
            std::ranges::sort(s);
            want.insert(s);
        }
    }
    const auto got = shadow(family_of(masks));
    const auto m = static_cast<std::uint64_t>(masks.size());
    const auto kk = static_cast<std::uint64_t>(k);
    const auto first = compressed_family(m, kk);
    return holds(*got == Family(want.begin(), want.end()) && *least_shadow(m, kk) <= big(static_cast<i64>(want.size())) && first->size() == m && std::ranges::all_of(*first, [&](const Set& s) { return s.size() == size(k) && std::ranges::is_sorted(s); }) && BigInt::from_u64(shadow(*first)->size()) == *least_shadow(m, kk), "shadow");
}
auto cascade(i64 m, i64 k) -> fuzz::Verdict {
    const auto a = binomial_cascade(static_cast<std::uint64_t>(m), static_cast<std::uint64_t>(k));
    BigInt sum = big(0);
    i64 i = k;
    for (const std::uint64_t x : *a) {
        if (i < 1 || static_cast<i64>(x) < i) {
            return "terms";
        }
        sum = sum + big(choose(static_cast<i64>(x), i--));
    }
    return holds(sum == big(m) && std::ranges::adjacent_find(*a, std::less_equal{}) == a->end(), "cascade");
}
auto families(const Numbers& raw) -> fuzz::Verdict {
    const auto masks = masks_of(raw);
    const Family f = family_of(masks);
    bool antichain = true;
    bool meet = true;
    BigRational sum = BigRational::from_int(0);
    for (const std::size_t a : masks) {
        for (const std::size_t b : masks) {
            antichain = antichain && (a == b || (a & b) != a);
            meet = meet && (a == b || (a & b) != 0);
        }
        sum = sum.add(*BigRational::make(big(1), big(choose(7, count(a)))));
    }
    Family twice = f;
    twice.append_range(f);
    return holds(is_antichain(f) == antichain && is_intersecting(f) == meet && lubell_sum(f, 7) == sum && (!antichain || sum <= BigRational::from_int(1)) && (f.empty() || !is_antichain(twice)), "family");
}
auto intersecting(i64 n, i64 k) -> fuzz::Verdict {
    const auto got = largest_intersecting(static_cast<std::uint64_t>(n), static_cast<std::uint64_t>(k));
    if (k == 0 || k > n) {
        return holds(!got, "accepted");
    }
    // The largest clique of the graph whose vertices are the sets.
    std::vector<std::size_t> sets;
    std::vector<Edge> edges;
    for (std::size_t s = 0; s >> size(n) == 0; ++s) {
        if (count(s) == k) {
            for (std::size_t i = 0; i < sets.size(); ++i) {
                if ((sets[i] & s) != 0) {
                    edges.push_back({.from = i, .to = sets.size()});
                }
            }
            sets.push_back(s);
        }
    }
    const auto clique = maximum_clique(*Graph::make(sets.size(), edges));
    return holds(*got == big(static_cast<i64>(clique->vertices.size())), "largest");
}
auto sunflowers(i64 k, i64 petals, const Numbers& raw) -> fuzz::Verdict {
    std::vector<std::size_t> masks = masks_of(raw);
    const bool uniform = k > 0;
    if (uniform) {
        std::erase_if(masks, [&](std::size_t m) { return count(m) != k; });
    }
    const Family f = family_of(masks);
    const auto got = find_sunflower(f, size(petals));
    const auto bound = sunflower_bound(static_cast<std::uint64_t>(k), static_cast<std::uint64_t>(petals));
    if (!*got) {
        return holds(!uniform || BigInt::from_u64(f.size()) <= *bound, "there must be one");
    }
    const Sunflower& s = **got;
    std::size_t kernel = 0;
    std::ranges::for_each(s.kernel, [&](std::size_t x) { kernel |= std::size_t{1} << x; });
    for (const std::size_t a : s.petals) {
        for (const std::size_t b : s.petals) {
            if (a != b && (masks.at(a) & masks.at(b)) != kernel) {
                return "kernel";
            }
        }
    }
    return holds(s.petals.size() == size(petals) && std::ranges::adjacent_find(s.petals, std::greater_equal{}) == s.petals.end() && std::ranges::is_sorted(s.kernel), "petals");
}
auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    use(turan_number(a, b));
    use(turan_graph(n, k));
    use(ramsey_upper_bound(std::vector<std::size_t>{n % 30, k}));
    use(ramsey_upper_bound(std::vector<std::size_t>(n % 10, 2 + k % 2)));
    const auto cascade = binomial_cascade(a, b);
    use(cascade);
    use(least_shadow(a, b));
    use(least_shadow(a, b % 70));
    use(compressed_family(a, b));
    use(shadow({Set{n, k}}));
    use(shadow(Family(n % 3, Set{k})));
    use(lubell_sum({Set{n, k}}, 2000));
    use(lubell_sum({Set{0}}, n));
    use(largest_intersecting(a, b));
    use(sunflower_bound(a, b));
    use(find_sunflower({Set{n}, Set{k}, Set{}}, n));
    if (cascade && b < 60) {
        BigInt sum = big(0);
        for (std::uint64_t i = b; const std::uint64_t x : *cascade) {
            BigInt c = big(1);
            for (std::uint64_t j = 1; j <= i; ++j) {
                c = *(c * BigInt::from_u64(x - j + 1)).divide(BigInt::from_u64(j));
            }
            sum = sum + c;
            --i;
        }
        some += sum == BigInt::from_u64(a) ? 0 : 1000;
    }
    return holds(some < 100, "cascade of a large number");
}

}  // namespace

auto main() -> int {
    const auto sets = fuzz::vectors_of(fuzz::integers(0, 127), 0, 20);
    const auto any = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 400), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.extremal_combinatorics", 500)
        .function("turan_graph", turan, fuzz::integers(0, 14), fuzz::integers(0, 6))
        .function("turan_number", turan_best, fuzz::integers(0, 5), fuzz::integers(1, 4))
        .function("ramsey_upper_bound", ramsey, fuzz::vectors_of(fuzz::integers(0, 7), 0, 4))
        .law("ramsey_known", known_numbers, fuzz::integers(0, 8))
        .function("binomial_cascade", cascade, fuzz::integers(0, 5000), fuzz::integers(1, 9))
        .function("least_shadow", shadows, fuzz::integers(1, 5), fuzz::vectors_of(fuzz::integers(0, 127), 0, 60))
        .function("compressed_family", shadows, fuzz::integers(2, 4), fuzz::vectors_of(fuzz::integers(0, 127), 30, 100))
        .function("shadow", shadows, fuzz::integers(1, 7), sets)
        .function("is_antichain", families, fuzz::vectors_of(fuzz::integers(0, 127), 0, 5))
        .function("is_intersecting", families, fuzz::vectors_of(fuzz::integers(0, 127), 0, 4))
        .function("lubell_sum", families, sets)
        .function("largest_intersecting", intersecting, fuzz::integers(0, 7), fuzz::integers(0, 7))
        .function("find_sunflower", sunflowers, fuzz::integers(0, 3), fuzz::integers(2, 4), fuzz::vectors_of(fuzz::integers(0, 127), 0, 80))
        .function("sunflower_bound", sunflowers, fuzz::integers(1, 2), fuzz::integers(2, 3), fuzz::vectors_of(fuzz::integers(0, 127), 40, 80))
        .law("any_size", any_size, any, any)
        .run();
}
