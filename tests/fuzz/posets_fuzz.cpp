// Fuzz tests for nimblecas.posets (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Orders of at most seven elements, compared with the definitions: all subsets, all permutations.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.posets;

using namespace nimblecas;
using namespace nimblecas::posets;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto pairs_of(i64 n, const Numbers& raw) -> std::vector<Pair> {
    std::vector<Pair> out;
    for (const i64 r : raw) {
        out.emplace_back(size(r) % size(n), size(r / 16) % size(n));
    }
    return out;
}
// Without circles: from the lesser to the greater place of a shuffled list.
auto order_of(i64 n, const Numbers& raw) -> Poset {
    auto pairs = n == 0 ? std::vector<Pair>{} : pairs_of(n, raw);
    for (auto& [a, b] : pairs) {
        const auto place = [&](std::size_t x) { return (x * 5 + 3) % 7; };
        if (place(a) > place(b)) {
            std::swap(a, b);
        }
    }
    return *Poset::from_relations(size(n), pairs);
}
auto le(const Poset& p, std::size_t a, std::size_t b) -> bool { return *p.at_most(a, b); }
auto elements(const Poset& p) -> Elements { return std::views::iota(std::size_t{0}, p.size()) | std::ranges::to<Elements>(); }
auto those(const Poset& p, auto rule) -> Elements { return elements(p) | std::views::filter(rule) | std::ranges::to<Elements>(); }
auto members(std::uint32_t mask) -> Elements {
    Elements out;
    for (std::size_t i = 0; i < 32; ++i) {
        if ((mask >> i & 1) != 0) {
            out.push_back(i);
        }
    }
    return out;
}
auto is_chain(const Poset& p, const Elements& s) -> bool {
    return std::ranges::all_of(s, [&](std::size_t a) { return std::ranges::all_of(s, [&](std::size_t b) { return *p.comparable(a, b); }); });
}
auto is_antichain(const Poset& p, const Elements& s) -> bool {
    return std::ranges::all_of(s, [&](std::size_t a) { return std::ranges::all_of(s, [&](std::size_t b) { return a == b || !*p.comparable(a, b); }); });
}
auto extensions(const Poset& p) -> std::set<Elements> {
    std::set<Elements> out;
    Elements order = elements(p);
    do {
        bool right = true;
        for (std::size_t i = 0; i < order.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                right = right && !le(p, order[i], order[j]);
            }
        }
        if (right) {
            out.insert(order);
        }
    } while (std::ranges::next_permutation(order).found);
    return out;
}

auto relation(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const auto pairs = n == 0 ? std::vector<Pair>{} : pairs_of(n, raw);
    const auto p = Poset::from_relations(size(n), pairs);
    // Closure in the manner of Warshall.
    std::vector<std::vector<bool>> r(size(n), std::vector<bool>(size(n)));
    for (const auto& [a, b] : pairs) {
        r[a][b] = true;
    }
    for (std::size_t k = 0; k < size(n); ++k) {
        r[k][k] = true;
        for (std::size_t a = 0; a < size(n); ++a) {
            for (std::size_t b = 0; b < size(n); ++b) {
                r[a][b] = r[a][b] || (r[a][k] && r[k][b]);
            }
        }
    }
    std::vector<Pair> covers;
    for (std::size_t a = 0; a < size(n); ++a) {
        for (std::size_t b = 0; b < size(n); ++b) {
            if (a != b && r[a][b] && r[b][a]) {
                return holds(!p, "accepted a circle");
            }
            if (p && *p->at_most(a, b) != r[a][b]) {
                return "closure";
            }
            auto between = std::views::iota(std::size_t{0}, size(n)) | std::views::filter([&](std::size_t c) { return r[a][c] && r[c][b]; });
            if (a != b && r[a][b] && std::ranges::distance(between) == 2) {
                covers.emplace_back(a, b);
            }
        }
    }
    if (!p || p->covers() != covers || *Poset::from_relations(size(n), covers) != *p || p->dual().dual() != *p) {
        return "covers or dual";
    }
    for (std::size_t a = 0; a < size(n); ++a) {
        for (std::size_t b = 0; b < size(n); ++b) {
            if (p->comparable(a, b) != (r[a][b] || r[b][a]) || *p->dual().at_most(a, b) != r[b][a] || p->interval(a, b) != those(*p, [&](std::size_t x) { return r[a][x] && r[x][b]; })) {
                return "interval";
            }
        }
        if (p->up_set(a) != those(*p, [&](std::size_t x) { return r[a][x]; }) || p->down_set(a) != those(*p, [&](std::size_t x) { return r[x][a]; })) {
            return "up or down";
        }
    }
    const auto all = extensions(*p);
    return holds(all.contains(p->linear_extension()) && count_linear_extensions(*p) == big(static_cast<i64>(all.size())) && p->minimal() == those(*p, [&](std::size_t x) { return p->down_set(x)->size() == 1; }) &&
                     p->maximal() == those(*p, [&](std::size_t x) { return p->up_set(x)->size() == 1; }) && !p->up_set(size(n)) && !p->interval(0, size(n)), "extensions or ends");
}
auto chains(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    std::vector<i64> counts(size(n) + 1);
    std::size_t longest = 0;
    std::size_t widest = 0;
    for (std::uint32_t mask = 0; mask < 1U << n; ++mask) {
        const Elements s = members(mask);
        if (is_chain(p, s)) {
            ++counts.at(s.size());
            longest = std::max(longest, s.size());
        }
        widest = std::max(widest, is_antichain(p, s) ? s.size() : 0);
    }
    counts.resize(longest + 1);
    const Elements chain = longest_chain(p);
    const auto ascends = [&](const Elements& c) { return is_chain(p, c) && std::ranges::is_sorted(c, [&](std::size_t a, std::size_t b) { return a != b && le(p, a, b); }); };
    if (chain.size() != longest || !ascends(chain) || chain_counts(p) != (counts | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>())) {
        return "chains";
    }
    const auto parts = chain_decomposition(p);
    Elements all;
    std::ranges::for_each(parts.chains, [&](const Elements& c) { all.append_range(c); });
    std::ranges::sort(all);
    if (parts.antichain.size() != widest || parts.chains.size() != widest || !is_antichain(p, parts.antichain) || all != elements(p) || !std::ranges::all_of(parts.chains, ascends)) {
        return "Dilworth";
    }
    const auto level = levels(p);
    all.clear();
    std::vector<std::size_t> of(size(n));
    for (std::size_t k = 0; k < level.size(); ++k) {
        for (const std::size_t x : level[k]) {
            all.push_back(x);
            of.at(x) = k;
        }
        if (!is_antichain(p, level[k])) {
            return "a level is not an antichain";
        }
    }
    std::ranges::sort(all);
    const bool graded = std::ranges::all_of(p.covers(), [&](const Pair& r) { return of.at(r.second) == of.at(r.first) + 1; });
    const auto rank = rank_function(p);
    return holds(all == elements(p) && level.size() == longest && rank.has_value() == graded && (!graded || *rank == of), "levels");
}
auto moebius_values(i64 n, const Numbers& raw, const Numbers& values) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    for (std::size_t a = 0; a < p.size(); ++a) {
        const auto mu = moebius_from(p, a);
        for (std::size_t b = 0; b < p.size(); ++b) {
            BigInt sum = big(0);
            for (const std::size_t x : *p.interval(a, b)) {
                sum = sum + mu->at(x);
            }
            if (sum != big(a == b ? 1 : 0) || moebius(p, a, b) != mu->at(b) || (!le(p, a, b) && !mu->at(b).is_zero())) {
                return "Moebius function";
            }
        }
    }
    const auto f = values | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>();
    const auto g = zeta_transform(p, f);
    if (f.size() != p.size()) {
        return holds(!g && !moebius_transform(p, f) && !moebius(p, 0, p.size()) && !moebius_from(p, p.size()), "accepted");
    }
    for (std::size_t x = 0; x < p.size(); ++x) {
        BigInt sum = big(0);
        for (const std::size_t y : *p.down_set(x)) {
            sum = sum + f.at(y);
        }
        if (g->at(x) != sum) {
            return "sums";
        }
    }
    return holds(moebius_transform(p, *g) == f, "back");
}
auto polynomials(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    const auto zeta = zeta_polynomial(p);
    if (n == 0) {
        return holds(!zeta && !characteristic_polynomial(p), "accepted nothing");
    }
    // The multichains of m - 1 elements are counted by powers of the relation.
    std::vector<BigInt> ways(p.size(), big(1));
    for (i64 m = 2; m < 7; ++m) {
        BigRational value = BigRational::from_int(0);
        for (const BigRational& c : *zeta | std::views::reverse) {
            value = value.multiply(BigRational::from_int(m)).add(c);
        }
        if (value != BigRational::from_bigint(std::ranges::fold_left(ways, big(0), std::plus{}))) {
            return "zeta polynomial";
        }
        ways = *zeta_transform(p, ways);
    }
    const auto characteristic = characteristic_polynomial(p);
    const auto rank = rank_function(p);
    if (p.minimal().size() != 1 || !rank) {
        return holds(!characteristic, "characteristic polynomial of another order");
    }
    // Its value at 2.
    BigInt value = big(0);
    BigInt want = big(0);
    for (const BigInt& c : *characteristic | std::views::reverse) {
        value = value * big(2) + c;
    }
    const std::size_t top = std::ranges::max(*rank);
    for (std::size_t x = 0; x < p.size(); ++x) {
        want = want + *moebius(p, p.minimal().front(), x) * big(i64{1} << (top - rank->at(x)));
    }
    return holds(value == want && characteristic->size() == top + 1, "characteristic polynomial");
}
auto lattice(i64 n, const Numbers& raw, i64 ends) -> fuzz::Verdict {
    // With a least and a greatest element most small orders are lattices.
    Poset p = order_of(n, raw);
    if (ends > 0) {
        p = *ordinal_sum(*chain(1), *ordinal_sum(p, *chain(1)));
    }
    const auto all = elements(p);
    const auto least = [&](const Elements& s, bool up) -> std::optional<std::size_t> {
        const auto found = std::ranges::find_if(s, [&](std::size_t c) { return std::ranges::all_of(s, [&](std::size_t x) { return up ? le(p, c, x) : le(p, x, c); }); });
        return found == s.end() ? std::nullopt : std::optional{*found};
    };
    LatticeReport want{.lattice = !all.empty(), .distributive = false, .modular = false, .complemented = false};
    for (const std::size_t a : all) {
        for (const std::size_t b : all) {
            const auto up = least(those(p, [&](std::size_t x) { return le(p, a, x) && le(p, b, x); }), true);
            const auto down = least(those(p, [&](std::size_t x) { return le(p, x, a) && le(p, x, b); }), false);
            if (*join(p, a, b) != up || *meet(p, a, b) != down) {
                return "join or meet";
            }
            want.lattice = want.lattice && up && down;
        }
    }
    if (want.lattice) {
        const auto j = [&](std::size_t a, std::size_t b) { return **join(p, a, b); };
        const auto m = [&](std::size_t a, std::size_t b) { return **meet(p, a, b); };
        want.distributive = want.modular = want.complemented = true;
        for (const std::size_t a : all) {
            want.complemented = want.complemented && std::ranges::any_of(all, [&](std::size_t b) { return j(a, b) == p.maximal().front() && m(a, b) == p.minimal().front(); });
            for (const std::size_t b : all) {
                for (const std::size_t c : all) {
                    want.distributive = want.distributive && m(a, j(b, c)) == j(m(a, b), m(a, c));
                    want.modular = want.modular && (!le(p, a, c) || j(a, m(b, c)) == m(j(a, b), c));
                }
            }
        }
    }
    if (examine_lattice(p) != want) {
        return "report";
    }
    const auto covers = p.covers();
    return holds(join_irreducible(p) == those(p, [&](std::size_t x) { return std::ranges::count(covers, x, &Pair::second) == 1; }) && !join(p, 0, p.size()) && !meet(p, p.size(), 0), "irreducible elements");
}
auto ideals(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    const auto found = ideal_lattice(p);
    std::vector<Elements> want;
    for (std::uint32_t mask = 0; mask < 1U << n; ++mask) {
        const Elements s = members(mask);
        if (std::ranges::all_of(s, [&](std::size_t x) { return std::ranges::includes(s, *p.down_set(x)); })) {
            want.push_back(s);
        }
    }
    std::ranges::sort(want, {}, [](const Elements& s) { return std::pair{s.size(), s}; });
    if (found->ideals != want) {
        return "down-sets";
    }
    for (std::size_t i = 0; i < want.size(); ++i) {
        for (std::size_t j = 0; j < want.size(); ++j) {
            if (le(found->order, i, j) != std::ranges::includes(want[j], want[i])) {
                return "inclusion";
            }
        }
    }
    // Birkhoff: the join-irreducible down-sets are again the order, here with the same numbers of
    // relations and extensions.
    const auto irreducible = join_irreducible(found->order);
    const auto back = found->order.restricted_to(irreducible);
    return holds(irreducible.size() == p.size() && back->covers().size() == p.covers().size() && count_linear_extensions(*back) == count_linear_extensions(p) && examine_lattice(found->order)->distributive, "not Birkhoff's lattice");
}
auto dimension(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    const auto found = realizer(p);
    const auto places = [&](const Elements& order) {
        std::vector<std::size_t> place(order.size());
        for (std::size_t i = 0; i < order.size(); ++i) {
            place.at(order[i]) = i;
        }
        return place;
    };
    const auto shows = [&](const std::vector<std::vector<std::size_t>>& orders) {
        return std::ranges::all_of(elements(p), [&](std::size_t a) {
            return std::ranges::all_of(elements(p), [&](std::size_t b) { return le(p, a, b) == std::ranges::all_of(orders, [&](const auto& place) { return place.at(a) <= place.at(b); }); });
        });
    };
    if (!shows(*found | std::views::transform(places) | std::ranges::to<std::vector<std::vector<std::size_t>>>())) {
        return "not a realizer";
    }
    // No pair of linear extensions does it if the answer is above 2.
    const auto all = extensions(p) | std::views::transform(places) | std::ranges::to<std::vector<std::vector<std::size_t>>>();
    if (found->size() == 2) {
        return holds(all.size() > 1, "one is enough");
    }
    if (found->size() > 2) {
        for (const auto& a : all) {
            for (const auto& b : all) {
                if (shows({a, b})) {
                    return "two are enough";
                }
            }
        }
    }
    return holds(found->size() == 1 || all.size() > 1, "how many");
}
// What two linear orders have in common has at most the dimension 2, however long the search is.
auto two_orders(i64 n, const Numbers& keys) -> fuzz::Verdict {
    std::vector<Pair> pairs;
    const auto key = [&](std::size_t x) { return std::pair{keys.at(x), x}; };
    for (std::size_t a = 0; a < size(n); ++a) {
        for (std::size_t b = a + 1; b < size(n); ++b) {
            if (key(a) < key(b)) {
                pairs.emplace_back(a, b);
            }
        }
    }
    const auto found = realizer(*Poset::from_relations(size(n), pairs));
    return holds(found.has_value() && found->size() == (pairs.size() == size(n * (n - 1) / 2) ? 1U : 2U), "more orders than two");
}
// The same with three orders; some of these need all three, and a second try for some of the pairs.
auto three_orders(i64 n, const Numbers& first, const Numbers& second) -> fuzz::Verdict {
    std::vector<Pair> pairs;
    const auto key = [&](const Numbers& keys, std::size_t x) { return std::pair{keys.at(x), x}; };
    for (std::size_t a = 0; a < size(n); ++a) {
        for (std::size_t b = a + 1; b < size(n); ++b) {
            if (key(first, a) < key(first, b) && key(second, a) < key(second, b)) {
                pairs.emplace_back(a, b);
            }
        }
    }
    const auto found = realizer(*Poset::from_relations(size(n), pairs));
    return holds(found.has_value() && found->size() <= 3, "more orders than three");
}
auto standard(i64 n, i64 shift) -> fuzz::Verdict {
    // Dimension n for a_i < b_j whenever i != j, under any names.
    std::vector<Pair> pairs;
    const auto name = [&](i64 x) { return size((x + shift) % (2 * n)); };
    for (i64 i = 0; i < n; ++i) {
        for (i64 j = 0; j < n; ++j) {
            if (i != j) {
                pairs.emplace_back(name(i), name(n + j));
            }
        }
    }
    const auto found = realizer(*Poset::from_relations(size(2 * n), pairs));
    return holds(found->size() == size(std::max<i64>(n, 2)), "the standard example");
}
auto sums(i64 n, const Numbers& raw, i64 m, const Numbers& other, const Numbers& chosen) -> fuzz::Verdict {
    const Poset p = order_of(n, raw);
    const Poset q = order_of(m, other);
    const auto beside = disjoint_sum(p, q);
    const auto over = ordinal_sum(p, q);
    const auto both = product(p, q);
    for (std::size_t a = 0; a < p.size() + q.size(); ++a) {
        for (std::size_t b = 0; b < p.size() + q.size(); ++b) {
            const bool low_a = a < p.size();
            const bool low_b = b < p.size();
            const bool same = low_a == low_b && (low_a ? le(p, a, b) : le(q, a - p.size(), b - p.size()));
            if (le(*beside, a, b) != same || le(*over, a, b) != (same || (low_a && !low_b))) {
                return "sum";
            }
        }
    }
    for (std::size_t a = 0; a < both->size(); ++a) {
        for (std::size_t b = 0; b < both->size(); ++b) {
            if (le(*both, a, b) != (le(p, a / q.size(), b / q.size()) && le(q, a % q.size(), b % q.size()))) {
                return "product";
            }
        }
    }
    const auto some = chosen | std::views::transform(size) | std::ranges::to<Elements>();
    const auto part = p.restricted_to(some);
    if (std::set<std::size_t>(some.begin(), some.end()).size() != some.size() || std::ranges::any_of(some, [&](std::size_t x) { return x >= p.size(); })) {
        return holds(!part, "accepted");
    }
    for (std::size_t i = 0; i < some.size(); ++i) {
        for (std::size_t j = 0; j < some.size(); ++j) {
            if (le(*part, i, j) != le(p, some[i], some[j])) {
                return "part";
            }
        }
    }
    return fuzz::pass();
}
auto families(i64 n) -> fuzz::Verdict {
    const auto divisors = divisor_lattice(static_cast<std::uint64_t>(n));
    if (n == 0) {
        return holds(!divisors, "divisors of 0");
    }
    std::vector<i64> d;
    for (i64 i = 1; i <= n; ++i) {
        if (n % i == 0) {
            d.push_back(i);
        }
    }
    bool right = divisors->size() == d.size();
    for (std::size_t i = 0; right && i < d.size(); ++i) {
        for (std::size_t j = 0; j < d.size(); ++j) {
            right = right && le(*divisors, i, j) == (d[j] % d[i] == 0);
        }
    }
    const std::size_t k = size(n % 6);
    const auto cube = subset_lattice(k);
    for (std::size_t s = 0; s < cube->size(); ++s) {
        for (std::size_t t = 0; t < cube->size(); ++t) {
            right = right && le(*cube, s, t) == ((s & t) == s);
        }
    }
    constexpr std::array<std::size_t, 7> kBell{1, 1, 2, 5, 15, 52, 203};
    constexpr std::array<i64, 7> kFactorial{1, 1, 2, 6, 24, 120, 720};
    const auto partitions = partition_lattice(k);
    const auto last = partitions->minimal().front();
    right = right && partitions->size() == kBell.at(k) && moebius(*partitions, last, partitions->maximal().front()) == big(k == 0 ? 1 : (k % 2 == 1 ? 1 : -1) * kFactorial.at(k - 1)) && rank_function(*partitions).has_value();
    return holds(right && chain(size(n))->covers().size() + 1 == size(n) && antichain(size(n))->covers().empty(), "families");
}
auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    if (n > 300) {
        use(chain(n));
        use(antichain(n));
    }
    use(subset_lattice(n > 8 ? n : 3));
    use(partition_lattice(n > 6 ? n : 3));
    use(divisor_lattice(b % 1000000007));
    const Poset p = *chain(3);
    use(p.at_most(n, 1));
    use(p.down_set(n));
    use(p.interval(1, n));
    use(join(p, n, 0));
    use(realizer(*antichain(5), b % 40));
    return holds(some < 20, "never");
}

}  // namespace

auto main() -> int {
    const auto n = fuzz::integers(0, 7);
    const auto raw = fuzz::vectors_of(fuzz::integers(0, 255), 0, 12);
    const auto few = fuzz::vectors_of(fuzz::integers(0, 255), 0, 6);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 6000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.posets", 300)
        .law("Poset", relation, fuzz::integers(0, 6), few)
        .function("longest_chain", chains, n, raw)
        .function("chain_decomposition", chains, n, few)
        .function("levels", chains, n, raw)
        .function("rank_function", chains, n, few)
        .function("chain_counts", chains, n, raw)
        .function("count_linear_extensions", relation, fuzz::integers(0, 6), few)
        .function("moebius", moebius_values, n, raw, fuzz::vectors_of(fuzz::integers(-9, 9), 0, 7))
        .function("moebius_from", moebius_values, n, raw, fuzz::vectors_of(fuzz::integers(-9, 9), 7, 7))
        .function("zeta_transform", moebius_values, fuzz::integers(5, 5), raw, fuzz::vectors_of(fuzz::integers(-9, 9), 5, 5))
        .function("moebius_transform", moebius_values, fuzz::integers(7, 7), raw, fuzz::vectors_of(fuzz::integers(-9, 9), 7, 7))
        .function("zeta_polynomial", polynomials, n, raw)
        .function("characteristic_polynomial", polynomials, n, raw)
        .function("join", lattice, n, raw, fuzz::integers(0, 3))
        .function("meet", lattice, n, raw, fuzz::integers(0, 3))
        .function("examine_lattice", lattice, n, raw, fuzz::integers(1, 1))
        .function("join_irreducible", lattice, n, raw, fuzz::integers(0, 1))
        .function("ideal_lattice", ideals, fuzz::integers(0, 6), raw)
        .function("realizer", dimension, fuzz::integers(0, 5), few)
        .law("two_orders", two_orders, fuzz::integers(1, 10), fuzz::vectors_of(fuzz::integers(0, 99), 10, 10))
        .law("three_orders", three_orders, fuzz::integers(5, 10), fuzz::vectors_of(fuzz::integers(0, 99), 10, 10), fuzz::vectors_of(fuzz::integers(0, 99), 10, 10))
        .law("standard_example", standard, fuzz::integers(1, 5), fuzz::integers(0, 9))
        .function("disjoint_sum", sums, fuzz::integers(0, 5), few, fuzz::integers(0, 4), few, fuzz::vectors_of(fuzz::integers(0, 6), 0, 4))
        .function("ordinal_sum", sums, fuzz::integers(0, 4), few, fuzz::integers(0, 5), few, fuzz::vectors_of(fuzz::integers(0, 3), 0, 3))
        .function("product", sums, fuzz::integers(1, 4), few, fuzz::integers(1, 5), few, fuzz::vectors_of(fuzz::integers(0, 3), 0, 3))
        .function("divisor_lattice", families, fuzz::integers(0, 400))
        .function("subset_lattice", families, fuzz::integers(1, 100))
        .function("partition_lattice", families, fuzz::integers(1, 100))
        .function("chain", families, fuzz::integers(1, 100))
        .function("antichain", families, fuzz::integers(1, 100))
        .law("any_size", any_size, sizes, sizes)
        .run();
}
