// Fuzz tests for nimblecas.association_rules (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Against all subsets of six items, each counted in all baskets.

import std;
import nimblecas.core;
import nimblecas.association_rules;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::association;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
constexpr std::array<std::uint64_t, 6> kItems{0, 3, 4, 9, 100, std::numeric_limits<std::uint64_t>::max()};
auto items_of(unsigned set) -> Items {
    Items out;
    for (std::size_t i = 0; i < kItems.size(); ++i) {
        if ((set >> i & 1) != 0) {
            out.push_back(kItems[i]);
        }
    }
    return out;
}
struct World {
    std::vector<Items> baskets;
    std::array<std::uint64_t, 64> counts{};
};
auto world_of(const Numbers& raw) -> World {
    World w;
    for (const i64 x : raw) {
        const auto set = static_cast<unsigned>(x % 64);
        Items basket = items_of(set);
        // In another order, and some items twice.
        std::ranges::rotate(basket, basket.begin() + (basket.empty() ? 0 : x / 64 % std::ssize(basket)));
        if (!basket.empty() && x % 5 == 0) {
            basket.push_back(basket.front());
        }
        w.baskets.push_back(basket);
        for (unsigned s = 0; s < 64; ++s) {
            w.counts[s] += (s & set) == s ? 1U : 0U;
        }
    }
    return w;
}
template <typename Keep>
auto list(const World& w, Keep keep) -> std::vector<ItemSet> {
    std::vector<ItemSet> out;
    for (unsigned s = 1; s < 64; ++s) {
        if (keep(s)) {
            out.push_back({.items = items_of(s), .count = w.counts[s]});
        }
    }
    std::ranges::sort(out, [](const ItemSet& a, const ItemSet& b) { return a.items.size() != b.items.size() ? a.items.size() < b.items.size() : a.items < b.items; });
    return out;
}
auto sets(const Numbers& raw, i64 bound) -> fuzz::Verdict {
    const World w = world_of(raw);
    const auto least = static_cast<std::uint64_t>(bound);
    if (least == 0) {
        return holds(!frequent_sets(w.baskets, 0) && !closed_sets(w.baskets, 0) && !maximal_sets(w.baskets, 0), "none is enough");
    }
    const auto frequent = [&](unsigned s) { return w.counts[s] >= least; };
    const auto larger = [&](unsigned s, auto test) { return std::ranges::any_of(std::views::iota(0U, 64U), [&](unsigned t) { return t != s && (t & s) == s && test(t); }); };
    if (frequent_sets(w.baskets, least) != list(w, frequent)) {
        return "frequent";
    }
    if (closed_sets(w.baskets, least) != list(w, [&](unsigned s) { return frequent(s) && !larger(s, [&](unsigned t) { return w.counts[t] == w.counts[s]; }); })) {
        return "closed";
    }
    return holds(maximal_sets(w.baskets, least) == list(w, [&](unsigned s) { return frequent(s) && !larger(s, frequent); }), "maximal");
}
auto rules(const Numbers& raw, i64 bound, i64 above, i64 below) -> fuzz::Verdict {
    const World w = world_of(raw);
    const auto least = static_cast<std::uint64_t>(bound);
    const auto got = association_rules(w.baskets, least, *BigRational::make(BigInt::from_i64(above), BigInt::from_i64(below)));
    if (least == 0) {
        return holds(!got, "none is enough");
    }
    std::vector<Rule> want;
    for (unsigned a = 1; a < 64; ++a) {
        for (unsigned b = 1; b < 64; ++b) {
            if ((a & b) == 0 && w.counts[a | b] >= least && static_cast<i64>(w.counts[a | b]) * below >= above * static_cast<i64>(w.counts[a])) {
                want.push_back({.premise = items_of(a), .conclusion = items_of(b), .count = w.counts[a | b], .premise_count = w.counts[a], .conclusion_count = w.counts[b]});
            }
        }
    }
    const auto key = [](const Rule& r) {
        Items both = r.premise;
        both.append_range(r.conclusion);
        std::ranges::sort(both);
        const std::size_t n = both.size();
        return std::tuple{n, both, r.premise};
    };
    std::ranges::sort(want, {}, key);
    if (got != want) {
        return "rules";
    }
    for (const Rule& r : *got) {
        const auto sure = r.confidence();
        const auto lift = r.lift(w.baskets.size());
        const auto n = static_cast<i64>(w.baskets.size());
        const auto part = [](std::uint64_t x) { return BigRational::from_int(static_cast<i64>(x)); };
        if (sure->multiply(part(r.premise_count)) != part(r.count) || lift->multiply(part(r.premise_count)).multiply(part(r.conclusion_count)) != part(r.count).multiply(BigRational::from_int(n))) {
            return "measures";
        }
    }
    return fuzz::pass();
}
auto measures(i64 count, i64 premise, i64 conclusion, i64 baskets) -> fuzz::Verdict {
    const Rule r{.premise = {}, .conclusion = {}, .count = static_cast<std::uint64_t>(count), .premise_count = static_cast<std::uint64_t>(premise), .conclusion_count = static_cast<std::uint64_t>(conclusion)};
    return holds(r.confidence().has_value() == (premise != 0) && r.lift(static_cast<std::uint64_t>(baskets)).has_value() == (premise != 0 && conclusion != 0), "when");
}

}  // namespace

auto main() -> int {
    const auto baskets = fuzz::vectors_of(fuzz::integers(0, 639), 0, 14);
    const auto any = fuzz::mixed(fuzz::integers(-1, 2), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.5);
    return fuzz::Suite("fuzz: nimblecas.association_rules", 1000)
        .function("frequent_sets", sets, baskets, fuzz::integers(0, 6))
        .function("closed_sets", sets, baskets, fuzz::integers(1, 4))
        .function("maximal_sets", sets, baskets, fuzz::integers(1, 4))
        .function("association_rules", rules, baskets, fuzz::mixed(fuzz::integers(1, 5), fuzz::integers(0, 9), 0.1), fuzz::integers(-1, 7), fuzz::integers(1, 6))
        .law("Rule_measures", measures, any, any, any, any)
        .run();
}
