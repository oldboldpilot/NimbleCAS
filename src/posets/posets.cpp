// Finite partially ordered sets and lattices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.posets;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.combinatorial_generation;
import nimblecas.integers;

namespace nimblecas::posets {

namespace {

constexpr std::size_t kMostElements = 4096;
using Bits = std::vector<std::uint64_t>;

auto empty_set(std::size_t n) -> Bits { return Bits((n + 63) / 64); }
auto set_bit(Bits& s, std::size_t i) -> void { s.at(i / 64) |= std::uint64_t{1} << (i % 64); }
auto has_bit(const Bits& s, std::size_t i) -> bool { return (s.at(i / 64) >> (i % 64) & 1) != 0; }
auto join_with(Bits& s, const Bits& t) -> void {
    for (auto&& [x, y] : std::views::zip(s, t)) {
        x |= y;
    }
}
auto members(const Bits& s) -> Elements {
    Elements out;
    for (std::size_t w = 0; w < s.size(); ++w) {
        for (std::uint64_t rest = s[w]; rest != 0; rest &= rest - 1) {
            out.push_back(64 * w + static_cast<std::size_t>(std::countr_zero(rest)));
        }
    }
    return out;
}
auto numbers(std::size_t n) -> Elements { return std::views::iota(std::size_t{0}, n) | std::ranges::to<Elements>(); }
auto big(std::uint64_t x) -> BigInt { return BigInt::from_u64(x); }

// The elements strictly below each one, and those directly below.
auto all_below(const Poset& p) -> std::vector<Elements> {
    std::vector<Elements> out(p.size());
    for (std::size_t a = 0; a < p.size(); ++a) {
        out[a] = *p.down_set(a);  // a exists
        std::erase(out[a], a);
    }
    return out;
}
auto directly_below(const Poset& p) -> std::vector<Elements> {
    std::vector<Elements> out(p.size());
    for (const auto& [a, b] : p.covers()) {
        out.at(b).push_back(a);
    }
    return out;
}
auto level_of(const Poset& p) -> std::vector<std::size_t> {
    const auto below = directly_below(p);
    std::vector<std::size_t> level(p.size());
    for (const std::size_t x : p.linear_extension()) {
        for (const std::size_t y : below.at(x)) {
            level[x] = std::max(level[x], level.at(y) + 1);
        }
    }
    return level;
}

}  // namespace

// ---- The order ---------------------------------------------------------------------------------

auto Poset::from_relations(std::size_t n, std::span<const Pair> relations) -> Result<Poset> {
    if (n > kMostElements) {
        return make_error<Poset>(MathError::overflow);
    }
    if (std::ranges::any_of(relations, [&](const Pair& r) { return std::max(r.first, r.second) >= n; })) {
        return make_error<Poset>(MathError::domain_error);
    }
    std::vector<Elements> after(n);
    std::vector<std::size_t> waits_for(n);
    for (const auto& [a, b] : relations) {
        if (a != b) {
            after[a].push_back(b);
            ++waits_for[b];
        }
    }
    Poset out;
    std::priority_queue<std::size_t, Elements, std::greater<>> ready;
    for (std::size_t i = 0; i < n; ++i) {
        if (waits_for[i] == 0) {
            ready.push(i);
        }
    }
    while (!ready.empty()) {
        const std::size_t a = ready.top();
        ready.pop();
        out.order_.push_back(a);
        for (const std::size_t b : after[a]) {
            if (--waits_for[b] == 0) {
                ready.push(b);
            }
        }
    }
    if (out.order_.size() < n) {
        return make_error<Poset>(MathError::domain_error);
    }
    out.above_.assign(n, empty_set(n));
    for (const std::size_t a : out.order_ | std::views::reverse) {
        for (const std::size_t b : after[a]) {
            if (!has_bit(out.above_[a], b)) {
                join_with(out.above_[a], out.above_[b]);
                set_bit(out.above_[a], b);
            }
        }
    }
    return out;
}
auto Poset::at_most(std::size_t a, std::size_t b) const -> Result<bool> {
    return std::max(a, b) >= size() ? make_error<bool>(MathError::domain_error) : Result<bool>{a == b || less(a, b)};
}
auto Poset::comparable(std::size_t a, std::size_t b) const -> Result<bool> {
    return at_most(a, b).transform([&](bool below) { return below || less(b, a); });
}
auto Poset::covers() const -> std::vector<Pair> {
    std::vector<Pair> out;
    for (std::size_t a = 0; a < size(); ++a) {
        Bits direct = above_[a];
        for (const std::size_t b : members(above_[a])) {
            for (auto&& [x, y] : std::views::zip(direct, above_[b])) {
                x &= ~y;
            }
        }
        out.append_range(members(direct) | std::views::transform([&](std::size_t b) { return Pair{a, b}; }));
    }
    return out;
}
auto Poset::up_set(std::size_t a) const -> Result<Elements> {
    if (a >= size()) {
        return make_error<Elements>(MathError::domain_error);
    }
    Bits s = above_[a];
    set_bit(s, a);
    return members(s);
}
auto Poset::down_set(std::size_t a) const -> Result<Elements> {
    if (a >= size()) {
        return make_error<Elements>(MathError::domain_error);
    }
    return numbers(size()) | std::views::filter([&](std::size_t x) { return x == a || less(x, a); }) | std::ranges::to<Elements>();
}
auto Poset::interval(std::size_t a, std::size_t b) const -> Result<Elements> {
    return at_most(a, b).transform([&](bool) {
        return numbers(size()) | std::views::filter([&](std::size_t x) { return (x == a || less(a, x)) && (x == b || less(x, b)); }) | std::ranges::to<Elements>();
    });
}
auto Poset::minimal() const -> Elements {
    Bits covered = empty_set(size());
    std::ranges::for_each(above_, [&](const Bits& s) { join_with(covered, s); });
    return numbers(size()) | std::views::filter([&](std::size_t x) { return !has_bit(covered, x); }) | std::ranges::to<Elements>();
}
auto Poset::maximal() const -> Elements {
    return numbers(size()) | std::views::filter([&](std::size_t x) { return std::ranges::all_of(above_[x], [](std::uint64_t w) { return w == 0; }); }) | std::ranges::to<Elements>();
}
auto Poset::dual() const -> Poset {
    const auto turned = covers() | std::views::transform([](const Pair& r) { return Pair{r.second, r.first}; }) | std::ranges::to<std::vector<Pair>>();
    return *from_relations(size(), turned);  // no circle, and as many elements as here
}
auto Poset::restricted_to(std::span<const std::size_t> elements) const -> Result<Poset> {
    if (elements.size() > size() || std::set<std::size_t>(elements.begin(), elements.end()).size() != elements.size() || std::ranges::any_of(elements, [&](std::size_t x) { return x >= size(); })) {
        return make_error<Poset>(MathError::domain_error);
    }
    std::vector<Pair> relations;
    for (std::size_t i = 0; i < elements.size(); ++i) {
        for (std::size_t j = 0; j < elements.size(); ++j) {
            if (less(elements[i], elements[j])) {
                relations.emplace_back(i, j);
            }
        }
    }
    return from_relations(elements.size(), relations);
}

// ---- Constructions -----------------------------------------------------------------------------

auto chain(std::size_t n) -> Result<Poset> {
    std::vector<Pair> relations;
    for (std::size_t i = 1; i < std::min(n, kMostElements); ++i) {
        relations.emplace_back(i - 1, i);
    }
    return Poset::from_relations(n, relations);
}
auto antichain(std::size_t n) -> Result<Poset> { return Poset::from_relations(n, {}); }
auto subset_lattice(std::size_t n) -> Result<Poset> {
    if (n > 12) {
        return make_error<Poset>(MathError::overflow);
    }
    const std::size_t count = std::size_t{1} << n;
    std::vector<Pair> relations;
    for (std::size_t s = 0; s < count; ++s) {
        for (std::size_t i = 0; i < n; ++i) {
            if ((s >> i & 1) == 0) {
                relations.emplace_back(s, s | std::size_t{1} << i);
            }
        }
    }
    return Poset::from_relations(count, relations);
}
auto divisor_lattice(std::uint64_t n) -> Result<Poset> {
    return integers::all_divisors(big(n)).and_then([](const std::vector<BigInt>& divisors) {
        const auto d = divisors | std::views::transform([](const BigInt& x) { return std::ranges::fold_right(x.limbs(), std::uint64_t{0}, [](std::uint32_t limb, std::uint64_t sum) { return sum << 32 | limb; }); }) |
                       std::ranges::to<std::vector<std::uint64_t>>();
        std::vector<Pair> relations;
        for (std::size_t j = 0; j < std::min(d.size(), kMostElements); ++j) {
            for (std::size_t i = 0; i < j; ++i) {
                if (d[j] % d[i] == 0) {
                    relations.emplace_back(i, j);
                }
            }
        }
        return Poset::from_relations(d.size(), d.size() > kMostElements ? std::vector<Pair>{} : relations);
    });
}
auto partition_lattice(std::size_t n) -> Result<Poset> {
    if (n > 7) {
        return make_error<Poset>(MathError::overflow);
    }
    return generation::set_partitions(n).and_then([](const auto& all) {
        std::map<Elements, std::size_t> index;
        for (const auto& growth : all) {
            index.emplace(growth, index.size());
        }
        // Two blocks that become one cover a partition.
        std::vector<Pair> relations;
        for (const auto& [growth, i] : index) {
            const std::size_t blocks = growth.empty() ? 0 : std::ranges::max(growth) + 1;
            for (std::size_t b = 0; b < blocks; ++b) {
                for (std::size_t a = 0; a < b; ++a) {
                    const auto joined = growth | std::views::transform([&](std::size_t x) { return x == b ? a : x > b ? x - 1 : x; }) | std::ranges::to<Elements>();
                    relations.emplace_back(i, index.at(joined));
                }
            }
        }
        return Poset::from_relations(index.size(), relations);
    });
}
namespace {
auto side_by_side(const Poset& p, const Poset& q) -> std::vector<Pair> {
    auto relations = p.covers();
    relations.append_range(q.covers() | std::views::transform([&](const Pair& r) { return Pair{r.first + p.size(), r.second + p.size()}; }));
    return relations;
}
}  // namespace
auto disjoint_sum(const Poset& p, const Poset& q) -> Result<Poset> { return Poset::from_relations(p.size() + q.size(), side_by_side(p, q)); }
auto ordinal_sum(const Poset& p, const Poset& q) -> Result<Poset> {
    auto relations = side_by_side(p, q);
    for (const std::size_t a : p.maximal()) {
        for (const std::size_t b : q.minimal()) {
            relations.emplace_back(a, b + p.size());
        }
    }
    return Poset::from_relations(p.size() + q.size(), relations);
}
auto product(const Poset& p, const Poset& q) -> Result<Poset> {
    const std::size_t n = p.size() * q.size();
    std::vector<Pair> relations;
    if (n <= kMostElements) {
        for (const auto& [a, b] : p.covers()) {
            for (std::size_t c = 0; c < q.size(); ++c) {
                relations.emplace_back(a * q.size() + c, b * q.size() + c);
            }
        }
        for (const auto& [a, b] : q.covers()) {
            for (std::size_t c = 0; c < p.size(); ++c) {
                relations.emplace_back(c * q.size() + a, c * q.size() + b);
            }
        }
    }
    return Poset::from_relations(n, relations);
}
auto ideal_lattice(const Poset& p) -> Result<IdealLattice> {
    const auto below = directly_below(p);
    std::vector<Elements> ideals;
    std::map<Elements, std::size_t> index;
    std::vector<Pair> relations;
    std::map<Elements, std::vector<std::size_t>> layer{{{}, {}}};  // each with the ones it covers
    while (!layer.empty()) {
        std::map<Elements, std::vector<std::size_t>> next;
        for (const auto& [ideal, covered] : layer) {
            const std::size_t me = ideals.size();
            if (me == kMostElements) {
                return make_error<IdealLattice>(MathError::overflow);
            }
            relations.append_range(covered | std::views::transform([&](std::size_t c) { return Pair{c, me}; }));
            ideals.push_back(ideal);
            for (std::size_t x = 0; x < p.size(); ++x) {
                if (!std::ranges::binary_search(ideal, x) && std::ranges::includes(ideal, below[x])) {
                    Elements larger = ideal;
                    larger.insert(std::ranges::lower_bound(larger, x), x);
                    next[std::move(larger)].push_back(me);
                }
            }
        }
        layer = std::move(next);
    }
    return Poset::from_relations(ideals.size(), relations).transform([&](const Poset& order) { return IdealLattice{.order = order, .ideals = std::move(ideals)}; });
}

// ---- Chains and antichains ---------------------------------------------------------------------

auto longest_chain(const Poset& p) -> Elements {
    if (p.size() == 0) {
        return {};
    }
    const auto level = level_of(p);
    const auto below = directly_below(p);
    Elements out{static_cast<std::size_t>(std::ranges::max_element(level) - level.begin())};
    while (level.at(out.back()) > 0) {
        out.push_back(*std::ranges::find(below.at(out.back()), level.at(out.back()) - 1, [&](std::size_t x) { return level.at(x); }));
    }
    std::ranges::reverse(out);
    return out;
}
auto chain_decomposition(const Poset& p) -> ChainDecomposition {
    // Each pair of a matching x < y says that y comes after x in a chain.
    const std::size_t n = p.size();
    std::vector<std::optional<std::size_t>> after(n);
    std::vector<std::optional<std::size_t>> before(n);
    std::vector<Elements> above;
    for (std::size_t x = 0; x < n; ++x) {
        above.push_back(*p.up_set(x));  // x exists
        std::erase(above.back(), x);
    }
    // The lower elements that alternating paths from these ones reach, and the upper ones. A path to
    // an upper element that is not matched makes the matching larger, if that is wanted.
    const auto search = [&](Elements from, bool improve) {
        std::vector<std::optional<std::size_t>> reached(n);
        std::vector<bool> lower(n);
        std::ranges::for_each(from, [&](std::size_t x) { lower[x] = true; });
        for (std::size_t next = 0; next < from.size(); ++next) {
            const std::size_t x = from[next];
            for (const std::size_t y : above[x]) {
                if (reached[y]) {
                    continue;
                }
                reached[y] = x;
                if (before[y]) {
                    lower[*before[y]] = true;
                    from.push_back(*before[y]);
                } else if (improve) {
                    for (std::optional<std::size_t> up = y; up;) {
                        const std::size_t down = *reached[*up];
                        before[*up] = down;
                        up = std::exchange(after[down], up);
                    }
                    return std::pair{lower, reached};
                }
            }
        }
        return std::pair{lower, reached};
    };
    for (std::size_t x = 0; x < n; ++x) {
        search({x}, true);
    }
    const auto [lower, upper] = search(numbers(n) | std::views::filter([&](std::size_t x) { return !after[x]; }) | std::ranges::to<Elements>(), false);
    ChainDecomposition out;
    for (std::size_t x = 0; x < n; ++x) {
        if (lower[x] && !upper[x]) {
            out.antichain.push_back(x);
        }
        if (!before[x]) {
            out.chains.emplace_back();
            for (std::optional<std::size_t> y = x; y; y = after[*y]) {
                out.chains.back().push_back(*y);
            }
        }
    }
    return out;
}
auto levels(const Poset& p) -> std::vector<Elements> {
    const auto level = level_of(p);
    std::vector<Elements> out(level.empty() ? 0 : std::ranges::max(level) + 1);
    for (std::size_t x = 0; x < level.size(); ++x) {
        out.at(level[x]).push_back(x);
    }
    return out;
}
auto rank_function(const Poset& p) -> std::optional<std::vector<std::size_t>> {
    auto level = level_of(p);
    return std::ranges::all_of(p.covers(), [&](const Pair& r) { return level.at(r.second) == level.at(r.first) + 1; }) ? std::optional{std::move(level)} : std::nullopt;
}
auto chain_counts(const Poset& p) -> Result<std::vector<BigInt>> {
    const auto below = all_below(p);
    const std::size_t pairs = std::ranges::fold_left(below, std::size_t{0}, [](std::size_t sum, const Elements& b) { return sum + b.size(); });
    const std::size_t longest = longest_chain(p).size();
    if (pairs * longest > std::size_t{1} << 26) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    const auto sum = [](const std::vector<BigInt>& v) { return std::ranges::fold_left(v, big(0), std::plus{}); };
    std::vector<BigInt> out{big(1)};
    std::vector<BigInt> ending(p.size(), big(1));  // the chains of k elements with x at the top
    for (std::size_t k = 1; k <= longest; ++k) {
        out.push_back(sum(ending));
        ending = below | std::views::transform([&](const Elements& b) { return sum(b | std::views::transform([&](std::size_t y) { return ending.at(y); }) | std::ranges::to<std::vector<BigInt>>()); }) |
                 std::ranges::to<std::vector<BigInt>>();
    }
    return out;
}
auto count_linear_extensions(const Poset& p) -> Result<BigInt> {
    // The ways to build up each down-set, those with one more element after the others.
    std::vector<Bits> needs(p.size(), empty_set(p.size()));
    for (const auto& [a, b] : p.covers()) {
        set_bit(needs.at(b), a);
    }
    std::map<Bits, BigInt> ways{{empty_set(p.size()), big(1)}};
    std::size_t seen = 1;
    for (std::size_t size = 0; size < p.size(); ++size) {
        std::map<Bits, BigInt> next;
        for (const auto& [set, count] : ways) {
            for (std::size_t x = 0; x < p.size(); ++x) {
                if (has_bit(set, x) || !std::ranges::all_of(std::views::zip(needs[x], set), [](const auto& w) { return (std::get<0>(w) & ~std::get<1>(w)) == 0; })) {
                    continue;
                }
                Bits larger = set;
                set_bit(larger, x);
                const auto [place, fresh] = next.try_emplace(std::move(larger), count);
                if (!fresh) {
                    place->second = place->second + count;
                } else if (++seen > std::size_t{1} << 18) {
                    return make_error<BigInt>(MathError::overflow);
                }
            }
        }
        ways = std::move(next);
    }
    return ways.begin()->second;
}

// ---- Moebius functions -------------------------------------------------------------------------

auto moebius_from(const Poset& p, std::size_t a) -> Result<std::vector<BigInt>> {
    if (a >= p.size()) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    // f with sums that are 1 at a and 0 elsewhere, as its definition says.
    std::vector<BigInt> sums(p.size(), big(0));
    sums[a] = big(1);
    return moebius_transform(p, sums);
}
auto moebius(const Poset& p, std::size_t a, std::size_t b) -> Result<BigInt> {
    return p.at_most(a, b).and_then([&](bool) { return moebius_from(p, a); }).transform([&](const std::vector<BigInt>& mu) { return mu.at(b); });
}
auto zeta_transform(const Poset& p, std::span<const BigInt> f) -> Result<std::vector<BigInt>> {
    if (f.size() != p.size()) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    std::vector<BigInt> g(f.begin(), f.end());
    for (const auto& [sum, below] : std::views::zip(g, all_below(p))) {
        std::ranges::for_each(below, [&](std::size_t y) { sum = sum + f[y]; });
    }
    return g;
}
auto moebius_transform(const Poset& p, std::span<const BigInt> g) -> Result<std::vector<BigInt>> {
    if (g.size() != p.size()) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    std::vector<BigInt> f(g.begin(), g.end());
    const auto below = all_below(p);
    for (const std::size_t x : p.linear_extension()) {
        std::ranges::for_each(below.at(x), [&](std::size_t y) { f[x] = f[x] - f.at(y); });
    }
    return f;
}
auto zeta_polynomial(const Poset& p) -> Result<std::vector<BigRational>> {
    using Polynomial = std::vector<BigRational>;
    if (p.size() == 0) {
        return make_error<Polynomial>(MathError::undefined_value);
    }
    return chain_counts(p).and_then([](const std::vector<BigInt>& counts) {
        if (counts.size() > 65) {
            return make_error<Polynomial>(MathError::overflow);
        }
        // The sum of f_k C(m - 2, k - 1).
        Result<Polynomial> sum = Polynomial(counts.size() - 1, BigRational::from_int(0));
        Polynomial binomial{BigRational::from_int(1)};
        for (std::size_t k = 1; sum && k < counts.size(); ++k) {
            for (auto&& [s, b] : std::views::zip(*sum, binomial)) {
                s = s.add(b.multiply(BigRational::from_bigint(counts[k])));
            }
            // times (m - 1 - k) / k
            Polynomial next(binomial.size() + 1, BigRational::from_int(0));
            for (std::size_t i = 0; i < binomial.size(); ++i) {
                next[i] = next[i].add(binomial[i].multiply(BigRational::from_int(-1 - static_cast<std::int64_t>(k))));
                next.at(i + 1) = binomial[i];
            }
            binomial.clear();
            for (const BigRational& c : next) {
                sum = c.divide(BigRational::from_int(static_cast<std::int64_t>(k))).transform([&](const BigRational& q) {
                    binomial.push_back(q);
                    return *sum;
                });
            }
        }
        return sum;
    });
}
auto characteristic_polynomial(const Poset& p) -> Result<std::vector<BigInt>> {
    const auto least = p.minimal();
    const auto rank = rank_function(p);
    if (least.size() != 1 || !rank) {
        return make_error<std::vector<BigInt>>(MathError::undefined_value);
    }
    return moebius_from(p, least.front()).transform([&](const std::vector<BigInt>& mu) {
        std::vector<BigInt> out(std::ranges::max(*rank) + 1, big(0));
        for (const auto& [m, r] : std::views::zip(mu, *rank)) {
            auto& c = out.at(out.size() - 1 - r);
            c = c + m;
        }
        return out;
    });
}

// ---- Lattices ----------------------------------------------------------------------------------

auto join(const Poset& p, std::size_t a, std::size_t b) -> Result<std::optional<std::size_t>> {
    return p.up_set(a).and_then([&](const Elements& above_a) {
        return p.up_set(b).transform([&](const Elements& above_b) -> std::optional<std::size_t> {
            Elements both;
            std::ranges::set_intersection(above_a, above_b, std::back_inserter(both));
            // The least one is below as many as there are.
            const auto least = std::ranges::find_if(both, [&](std::size_t c) { return p.up_set(c)->size() == both.size(); });
            return least == both.end() ? std::nullopt : std::optional{*least};
        });
    });
}
auto meet(const Poset& p, std::size_t a, std::size_t b) -> Result<std::optional<std::size_t>> {
    return p.down_set(a).and_then([&](const Elements& below_a) {
        return p.down_set(b).transform([&](const Elements& below_b) -> std::optional<std::size_t> {
            Elements both;
            std::ranges::set_intersection(below_a, below_b, std::back_inserter(both));
            const auto greatest = std::ranges::find_if(both, [&](std::size_t c) { return p.down_set(c)->size() == both.size(); });
            return greatest == both.end() ? std::nullopt : std::optional{*greatest};
        });
    });
}
namespace {
// For any two elements the least common element above them, by the sets of those above each; nothing
// if some two have none.
auto join_table(const Poset& p) -> std::optional<std::vector<Elements>> {
    const std::size_t n = p.size();
    std::vector<Bits> above(n, empty_set(n));
    std::map<Bits, std::size_t> owner;
    for (std::size_t a = 0; a < n; ++a) {
        for (const std::size_t b : *p.up_set(a)) {
            set_bit(above[a], b);
        }
        owner.emplace(above[a], a);
    }
    std::vector<Elements> table(n, Elements(n));
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b <= a; ++b) {
            Bits both = above[a];
            for (auto&& [x, y] : std::views::zip(both, above[b])) {
                x &= y;
            }
            // The common ones have a least element when they are just those above some element.
            const auto found = owner.find(both);
            if (found == owner.end()) {
                return std::nullopt;
            }
            table[a][b] = table[b][a] = found->second;
        }
    }
    return table;
}
}  // namespace
auto examine_lattice(const Poset& p) -> Result<LatticeReport> {
    if (p.size() > 512) {
        return make_error<LatticeReport>(MathError::overflow);
    }
    const auto up = join_table(p);
    const auto down = join_table(p.dual());
    if (p.size() == 0 || !up || !down) {
        return LatticeReport{};
    }
    LatticeReport out{.lattice = true, .distributive = true, .modular = true, .complemented = true};
    const auto all = numbers(p.size());
    const std::size_t top = p.maximal().front();
    const std::size_t bottom = p.minimal().front();
    for (const std::size_t a : all) {
        out.complemented = out.complemented && std::ranges::any_of(all, [&](std::size_t b) { return up->at(a).at(b) == top && down->at(a).at(b) == bottom; });
        for (const std::size_t b : all) {
            for (const std::size_t c : all) {
                // a or (b and c) = (a or b) and (a or c), and for a <= c the last is c.
                const bool equal = up->at(a).at(down->at(b).at(c)) == down->at(up->at(a).at(b)).at(up->at(a).at(c));
                out.distributive = out.distributive && equal;
                out.modular = out.modular && (equal || up->at(a).at(c) != c);
            }
        }
    }
    return out;
}
auto join_irreducible(const Poset& p) -> Elements {
    const auto below = directly_below(p);
    return numbers(p.size()) | std::views::filter([&](std::size_t x) { return below[x].size() == 1; }) | std::ranges::to<Elements>();
}

// ---- Dimension ---------------------------------------------------------------------------------

auto realizer(const Poset& p, std::uint64_t budget) -> Result<std::vector<Elements>> {
    using Orders = std::vector<Elements>;
    const std::size_t n = p.size();
    if (n > 128) {
        return make_error<Orders>(MathError::overflow);
    }
    std::vector<Bits> above(n, empty_set(n));
    std::vector<Bits> below(n, empty_set(n));
    for (std::size_t a = 0; a < n; ++a) {
        for (const std::size_t b : *p.up_set(a)) {  // a exists; with a itself
            set_bit(above[a], b);
            set_bit(below[b], a);
        }
    }
    // Linear extensions show the order when each critical pair is turned round in one of them: x and y
    // where all that is below x is below y, and all that is above y is above x (Rabinovitch and Rival).
    const auto within = [](const Bits& s, const Bits& t, std::size_t but) {
        Bits rest = t;
        set_bit(rest, but);
        return std::ranges::all_of(std::views::zip(s, rest), [](const auto& w) { return (std::get<0>(w) & ~std::get<1>(w)) == 0; });
    };
    std::vector<Pair> critical;
    for (std::size_t x = 0; x < n; ++x) {
        for (std::size_t y = 0; y < n; ++y) {
            if (!has_bit(above[x], y) && !has_bit(above[y], x) && within(below[x], below[y], x) && within(above[y], above[x], y)) {
                critical.emplace_back(x, y);
            }
        }
    }
    // Backtracking: pair i goes into one of k orders, in which y comes below x from then on.
    struct Choice {
        std::size_t order;
        std::vector<Bits> before;  // the order as it was
        bool changed;
    };
    for (std::size_t k = 1;; ++k) {
        std::vector<std::vector<Bits>> orders(k, above);
        std::vector<Choice> choices;
        std::vector<std::size_t> used{0};  // the orders that differ from p
        std::size_t next = 0;              // the first order to try for the next pair
        while (choices.size() < critical.size()) {
            if (budget-- == 0) {
                return make_error<Orders>(MathError::overflow);
            }
            const auto [x, y] = critical[choices.size()];
            const bool done = next == 0 && std::ranges::any_of(orders, [&](const auto& o) { return has_bit(o.at(y), x); });
            while (!done && next < std::min(k, used.back() + 1) && has_bit(orders[next].at(x), y)) {
                ++next;
            }
            if (done) {
                choices.push_back({.order = k, .before = {}, .changed = false});
                used.push_back(used.back());
                next = 0;
            } else if (next < std::min(k, used.back() + 1)) {
                auto& o = orders[next];
                choices.push_back({.order = next, .before = o, .changed = true});
                used.push_back(std::max(used.back(), next + 1));
                for (std::size_t u = 0; u < n; ++u) {
                    if (has_bit(o[u], y)) {
                        join_with(o[u], choices.back().before.at(x));
                    }
                }
                next = 0;
            } else {
                // No order takes the pair: back to the last one that was put somewhere.
                while (!choices.empty() && !choices.back().changed) {
                    choices.pop_back();
                    used.pop_back();
                }
                if (choices.empty()) {
                    break;
                }
                next = choices.back().order + 1;
                orders.at(choices.back().order) = std::move(choices.back().before);
                choices.pop_back();
                used.pop_back();
            }
        }
        if (choices.size() == critical.size()) {
            Orders out;
            for (const auto& o : orders) {
                std::vector<Pair> relations;
                for (std::size_t a = 0; a < n; ++a) {
                    relations.append_range(members(o[a]) | std::views::transform([&](std::size_t b) { return Pair{a, b}; }));
                }
                out.push_back(Poset::from_relations(n, relations)->linear_extension());  // the search keeps out circles
            }
            return out;
        }
    }
}

}  // namespace nimblecas::posets
