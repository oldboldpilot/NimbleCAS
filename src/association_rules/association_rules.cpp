// Which items are often together in many sets of items.
// @author Olumuyiwa Oluwasanmi

module nimblecas.association_rules;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas::association {

namespace {

constexpr std::size_t kMostBaskets = std::size_t{1} << 20;
constexpr std::size_t kMostItems = std::size_t{1} << 24;
constexpr std::size_t kMostSets = std::size_t{1} << 18;

using Places = std::vector<std::uint32_t>;  // baskets, rising
struct Branch {
    std::uint64_t item = 0;
    Places places;
};

// Every set grows at its end by an item that is larger than all others, with the baskets that are left.
class Search {
public:
    explicit Search(std::uint64_t least) : least_(least) {}
    // False if there are too many sets.
    auto extend(const Items& items, std::span<const Branch> branches) -> bool {
        for (std::size_t i = 0; i < branches.size(); ++i) {
            const Branch& first = branches[i];
            Items longer = items;
            longer.push_back(first.item);
            if (found.size() == kMostSets) {
                return false;
            }
            found.push_back({.items = longer, .count = first.places.size()});
            std::vector<Branch> next;
            for (const Branch& other : branches.subspan(i + 1)) {
                Places both;
                std::ranges::set_intersection(first.places, other.places, std::back_inserter(both));
                if (both.size() >= least_) {
                    next.push_back({.item = other.item, .places = std::move(both)});
                }
            }
            if (!extend(longer, next)) {
                return false;
            }
        }
        return true;
    }
    std::vector<ItemSet> found;

private:
    std::uint64_t least_;
};

auto without(const Items& items, std::uint64_t item) -> Items {
    Items out = items;
    std::erase(out, item);
    return out;
}
// The sets of which no set with one item more passes the test.
template <typename Test>
auto on_the_edge(std::vector<ItemSet> sets, Test spoils) -> std::vector<ItemSet> {
    std::map<Items, std::uint64_t> counts;
    for (const ItemSet& s : sets) {
        counts.emplace(s.items, s.count);
    }
    std::set<Items> inside;
    for (const ItemSet& s : sets) {
        for (const std::uint64_t item : s.items) {
            const auto smaller = counts.find(without(s.items, item));
            if (smaller != counts.end() && spoils(smaller->second, s.count)) {
                inside.insert(smaller->first);
            }
        }
    }
    std::erase_if(sets, [&](const ItemSet& s) { return inside.contains(s.items); });
    return sets;
}
auto ratio(const BigInt& a, const BigInt& b) -> Result<BigRational> { return BigRational::make(a, b); }
auto big(std::uint64_t x) -> BigInt { return BigInt::from_u64(x); }

}  // namespace

auto frequent_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>> {
    using Out = std::vector<ItemSet>;
    if (least == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (baskets.size() > kMostBaskets) {
        return make_error<Out>(MathError::overflow);
    }
    std::size_t room = kMostItems;
    std::map<std::uint64_t, Places> where;
    std::uint32_t place = 0;
    for (const Items& basket : baskets) {
        if (basket.size() > room) {
            return make_error<Out>(MathError::overflow);
        }
        room -= basket.size();
        for (const std::uint64_t item : basket) {
            Places& places = where[item];
            if (places.empty() || places.back() != place) {
                places.push_back(place);
            }
        }
        ++place;
    }
    std::vector<Branch> single;
    for (auto& [item, places] : where) {
        if (places.size() >= least) {
            single.push_back({.item = item, .places = std::move(places)});
        }
    }
    Search search{least};
    if (!search.extend({}, single)) {
        return make_error<Out>(MathError::overflow);
    }
    std::ranges::sort(search.found, {}, [](const ItemSet& s) { return std::pair<std::size_t, const Items&>{s.items.size(), s.items}; });
    return std::move(search.found);
}
auto closed_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>> {
    return frequent_sets(baskets, least).transform([](std::vector<ItemSet> all) { return on_the_edge(std::move(all), std::equal_to{}); });
}
auto maximal_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>> {
    return frequent_sets(baskets, least).transform([](std::vector<ItemSet> all) { return on_the_edge(std::move(all), [](std::uint64_t, std::uint64_t) { return true; }); });
}

auto Rule::confidence() const -> Result<BigRational> { return ratio(big(count), big(premise_count)); }
auto Rule::lift(std::uint64_t baskets) const -> Result<BigRational> { return ratio(big(count) * big(baskets), big(premise_count) * big(conclusion_count)); }

auto association_rules(std::span<const Items> baskets, std::uint64_t least, const BigRational& least_confidence) -> Result<std::vector<Rule>> {
    using Out = std::vector<Rule>;
    return frequent_sets(baskets, least).and_then([&](const std::vector<ItemSet>& sets) -> Result<Out> {
        std::map<Items, std::uint64_t> counts;
        for (const ItemSet& s : sets) {
            counts.emplace(s.items, s.count);
        }
        Out out;
        for (const ItemSet& s : sets) {
            // At most 18 items: with 19 there are too many frequent sets.
            const std::uint32_t all = (std::uint32_t{1} << s.items.size()) - 1;
            const std::size_t begin = out.size();
            for (std::uint32_t chosen = 1; chosen < all; ++chosen) {
                Rule rule{.premise = {}, .conclusion = {}, .count = s.count};
                for (std::uint32_t i = 0; i < s.items.size(); ++i) {
                    ((chosen >> i & 1) != 0 ? rule.premise : rule.conclusion).push_back(s.items[i]);
                }
                // Each part of a frequent set is frequent.
                rule.premise_count = counts.at(rule.premise);
                rule.conclusion_count = counts.at(rule.conclusion);
                if (rule.confidence().transform([&](const BigRational& c) { return c >= least_confidence; }).value_or(false)) {
                    if (out.size() == kMostSets) {
                        return make_error<Out>(MathError::overflow);
                    }
                    out.push_back(std::move(rule));
                }
            }
            std::ranges::sort(out.begin() + static_cast<std::ptrdiff_t>(begin), out.end(), {}, &Rule::premise);
        }
        return out;
    });
}

}  // namespace nimblecas::association
