// Fuzz tests for nimblecas.evolutionary_trees (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Random trees with paths found one by one, and small tables with the condition of four points.

import std;
import nimblecas.core;
import nimblecas.evolutionary_trees;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::evolution;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto n(i64 x) -> BigRational { return BigRational::from_int(x); }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }

// A tree with some ancestors, from numbers that are used in turn.
auto tree_of(const Numbers& raw, i64 ancestors, i64 more) -> Tree {
    std::size_t used = 0;
    const auto next = [&](std::size_t bound) {
        const auto r = size(raw.at(used % raw.size())) + used;
        ++used;
        return r % bound;
    };
    const auto length = [&] { return n(static_cast<i64>(next(5))).divide(n(2)).value_or(n(0)); };
    // Ancestors first, with the numbers from 0; leaves are moved to the front at the end.
    const std::size_t inner = size(ancestors);
    std::vector<Branch> branches;
    std::vector<std::size_t> degree(inner);
    for (std::size_t i = 1; i < inner; ++i) {
        const std::size_t to = next(i);
        branches.push_back({.first = to, .second = i, .length = length()});
        ++degree[to];
        ++degree[i];
    }
    std::vector<std::size_t> places;  // of the leaves
    for (std::size_t i = 0; i < inner; ++i) {
        for (; degree[i] < 2; ++degree[i]) {
            places.push_back(i);
        }
    }
    for (i64 k = 0; k < more; ++k) {
        places.push_back(next(inner));
    }
    const std::size_t leaves = places.size();
    for (Branch& b : branches) {
        b.first += leaves;
        b.second += leaves;
    }
    // In another order than the ancestors.
    std::ranges::rotate(places, places.begin() + static_cast<std::ptrdiff_t>(next(leaves)));
    for (const auto [leaf, place] : std::views::enumerate(places)) {
        branches.push_back({.first = size(leaf), .second = place + leaves, .length = length()});
    }
    std::ranges::rotate(branches, branches.begin() + static_cast<std::ptrdiff_t>(next(branches.size())));
    if (next(2) == 0) {
        std::swap(branches.front().first, branches.front().second);
    }
    return {.leaves = leaves, .nodes = leaves + inner, .branches = branches};
}
// The distances of all nodes from one, without one of the branches; nothing where there is no way.
auto from(const Tree& t, std::size_t start, std::optional<std::size_t> cut = {}) -> std::vector<std::optional<BigRational>> {
    std::vector<std::optional<BigRational>> out(t.nodes);
    out.at(start) = n(0);
    for (std::size_t round = 0; round < t.nodes; ++round) {
        for (std::size_t i = 0; i < t.branches.size(); ++i) {
            const Branch& b = t.branches[i];
            if (i == cut) {
                continue;
            }
            if (out[b.first] && !out[b.second]) {
                out[b.second] = out[b.first]->add(b.length);
            } else if (out[b.second] && !out[b.first]) {
                out[b.first] = out[b.second]->add(b.length);
            }
        }
    }
    return out;
}
auto four_points(const Distances& d) -> bool {
    const std::size_t m = d.size();
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            for (std::size_t k = 0; k < m; ++k) {
                for (std::size_t l = 0; l < m; ++l) {
                    if (d[i][j].add(d[k][l]) > std::max(d[i][k].add(d[j][l]), d[i][l].add(d[j][k]))) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}
auto from_trees(const Numbers& raw, i64 ancestors, i64 more) -> fuzz::Verdict {
    const Tree t = tree_of(raw, ancestors, more);
    const auto d = leaf_distances(t);
    if (ancestors > 1) {
        Tree circle = t;
        circle.branches.push_back({.first = t.leaves, .second = t.nodes - 1, .length = n(1)});
        if (leaf_distances(circle) || splits(circle)) {
            return "a circle";
        }
    }
    for (std::size_t i = 0; i < t.leaves; ++i) {
        const auto row = from(t, i);
        for (std::size_t j = 0; j < t.leaves; ++j) {
            if (*row[j] != d->at(i).at(j)) {
                return "leaf_distances";
            }
        }
    }
    const auto joined = neighbour_joining(*d);
    return holds(leaf_distances(*joined) == d && is_tree_metric(*d) == true && std::ranges::none_of(joined->branches, [](const Branch& b) { return b.length.sign() < 0; }), "the tree does not come back");
}
auto from_tables(const Numbers& raw, i64 leaves, i64 change) -> fuzz::Verdict {
    const std::size_t m = size(leaves);
    Distances d(m, std::vector<BigRational>(m, n(0)));
    std::size_t used = 0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            d[i][j] = n(raw.at(used++ % raw.size()));
            d[j][i] = d[i][j];
        }
    }
    const auto joined = neighbour_joining(d);
    if (m == 0) {
        return holds(!joined && !is_tree_metric(d) && !is_ultrametric(d), "empty");
    }
    if (joined->leaves != m || joined->nodes != (m < 3 ? m : 2 * m - 2) || joined->branches.size() + 1 != joined->nodes || !leaf_distances(*joined)) {
        return "the form of the tree";
    }
    // The first pair, by its rule.
    if (m > 2) {
        std::vector<BigRational> sums;
        std::ranges::for_each(d, [&](const auto& row) { sums.push_back(std::ranges::fold_left(row, n(0), [](const BigRational& a, const BigRational& b) { return a.add(b); })); });
        std::vector<std::tuple<BigRational, std::size_t, std::size_t>> all;
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = i + 1; j < m; ++j) {
                all.emplace_back(d[i][j].multiply(n(static_cast<i64>(m) - 2)).subtract(sums[i]).subtract(sums[j]), i, j);
            }
        }
        const auto [q, i, j] = std::ranges::min(all);
        const Branch& a = joined->branches.at(0);
        const Branch& b = joined->branches.at(1);
        if (a.first != i || b.first != j || a.second != m || b.second != m || a.length.add(b.length) != d[i][j]) {
            return "the first pair";
        }
    }
    bool ultrametric = true;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            ultrametric = ultrametric && d[i][j].sign() >= 0;
            for (std::size_t k = 0; k < j; ++k) {
                std::array<BigRational, 3> three{d[i][j], d[i][k], d[j][k]};
                std::ranges::sort(three);
                ultrametric = ultrametric && three[1] == three[2];
            }
        }
    }
    if (is_ultrametric(d) != ultrametric || is_tree_metric(d) != four_points(d)) {
        return "is it one";
    }
    if (change != 0) {
        change == 1 ? d.back().push_back(n(0)) : void(d.back().front() = d.back().front().add(n(1)));
        return holds(!neighbour_joining(d) && !is_tree_metric(d) && !is_ultrametric(d), "a bad table");
    }
    return fuzz::pass();
}
auto changes(const Numbers& raw, i64 ancestors, i64 more, i64 kinds) -> fuzz::Verdict {
    const Tree t = tree_of(raw, ancestors, more);
    std::vector<std::uint64_t> states;
    for (std::size_t i = 0; i < t.leaves; ++i) {
        states.push_back(static_cast<std::uint64_t>(raw.at(i % raw.size()) + static_cast<i64>(i / raw.size())) % static_cast<std::uint64_t>(kinds) * 10);
    }
    const auto count = [&](const std::vector<std::uint64_t>& all) { return static_cast<std::uint64_t>(std::ranges::count_if(t.branches, [&](const Branch& b) { return all.at(b.first) != all.at(b.second); })); };
    // All states of the ancestors.
    std::uint64_t least = t.nodes;
    std::vector<std::uint64_t> all = states;
    all.resize(t.nodes);
    const auto ways = static_cast<std::uint64_t>(std::pow(static_cast<double>(kinds), static_cast<double>(ancestors)));
    for (std::uint64_t w = 0; w < ways; ++w) {
        std::uint64_t rest = w;
        for (std::size_t i = t.leaves; i < t.nodes; ++i) {
            all[i] = rest % static_cast<std::uint64_t>(kinds) * 10;
            rest /= static_cast<std::uint64_t>(kinds);
        }
        least = std::min(least, count(all));
    }
    const auto got = fewest_changes(t, states);
    if (got->changes != least || got->states.size() != t.nodes || count(got->states) != least || !std::ranges::equal(states, got->states | std::views::take(t.leaves))) {
        return "fewest_changes";
    }
    states.push_back(0);
    return holds(!fewest_changes(t, states), "one state too many");
}
auto parts(const Numbers& ra, const Numbers& rb, i64 ancestors, i64 more) -> fuzz::Verdict {
    const std::array<Tree, 2> both{tree_of(ra, ancestors, more), tree_of(rb, ancestors, more)};
    std::array<std::set<std::vector<std::size_t>>, 2> found;
    for (const auto& [t, out] : std::views::zip(both, found)) {
        for (std::size_t i = 0; i < t.branches.size(); ++i) {
            const auto row = from(t, 0, i);
            std::vector<std::size_t> far;
            for (std::size_t leaf = 0; leaf < t.leaves; ++leaf) {
                if (!row[leaf]) {
                    far.push_back(leaf);
                }
            }
            if (far.size() >= 2 && far.size() + 2 <= t.leaves) {
                out.insert(far);
            }
        }
        if (splits(t) != std::vector<std::vector<std::size_t>>(out.begin(), out.end())) {
            return "splits";
        }
    }
    const auto distance = split_distance(both[0], both[1]);
    if (both[0].leaves != both[1].leaves) {
        return holds(!distance, "other leaves");
    }
    const auto only = [](const auto& a, const auto& b) { return static_cast<std::size_t>(std::ranges::count_if(a, [&](const auto& s) { return !b.contains(s); })); };
    return holds(distance == only(found[0], found[1]) + only(found[1], found[0]) && split_distance(both[0], both[0]) == 0, "split_distance");
}
auto any_tree(const Numbers& raw, i64 leaves, i64 nodes) -> fuzz::Verdict {
    Tree t{.leaves = static_cast<std::size_t>(leaves), .nodes = static_cast<std::size_t>(nodes), .branches = {}};
    for (std::size_t i = 0; i + 1 < raw.size(); i += 2) {
        t.branches.push_back({.first = static_cast<std::size_t>(raw[i]), .second = static_cast<std::size_t>(raw.at(i + 1)), .length = n(1)});
    }
    bool good = leaves > 0 && leaves <= nodes && nodes < 20 && t.branches.size() + 1 == t.nodes && std::ranges::all_of(t.branches, [&](const Branch& b) { return b.first < t.nodes && b.second < t.nodes; });
    if (good) {
        std::vector<std::size_t> degree(t.nodes);
        for (const Branch& b : t.branches) {
            ++degree[b.first];
            ++degree[b.second];
        }
        good = std::ranges::all_of(from(t, 0), [](const auto& x) { return x.has_value(); });
        for (std::size_t i = 0; i < t.nodes && t.nodes > 1; ++i) {
            good = good && (i < t.leaves ? degree[i] == 1 : degree[i] > 1);
        }
    }
    const std::vector<std::uint64_t> states(t.leaves < 100 ? t.leaves : 0);
    return holds(leaf_distances(t).has_value() == good && splits(t).has_value() == good && split_distance(t, t).has_value() == good && fewest_changes(t, states).has_value() == good, "which trees");
}

}  // namespace

auto main() -> int {
    const auto raw = fuzz::vectors_of(fuzz::integers(0, 60), 1, 24);
    const auto any = fuzz::mixed(fuzz::integers(-1, 6), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.05);
    const auto small = fuzz::mixed(fuzz::vectors_of(fuzz::integers(1, 3), 1, 15), fuzz::vectors_of(fuzz::integers(-2, 9), 1, 15), 0.3);
    return fuzz::Suite("fuzz: nimblecas.evolutionary_trees", 300)
        .function("neighbour_joining", from_tables, small, fuzz::integers(0, 7), fuzz::integers(0, 2))
        .function("leaf_distances", from_trees, raw, fuzz::integers(1, 7), fuzz::integers(0, 5))
        .function("is_tree_metric", from_tables, small, fuzz::integers(3, 5), fuzz::integers(0, 0))
        .function("is_ultrametric", from_tables, small, fuzz::integers(2, 4), fuzz::integers(0, 2))
        .function("fewest_changes", changes, raw, fuzz::integers(1, 5), fuzz::integers(0, 6), fuzz::integers(1, 4))
        .function("splits", parts, raw, raw, fuzz::integers(1, 6), fuzz::integers(0, 5))
        .function("split_distance", parts, raw, raw, fuzz::integers(1, 4), fuzz::integers(2, 5))
        .law("any_tree", any_tree, fuzz::vectors_of(any, 0, 10), any, any)
        .law("near_trees", any_tree, fuzz::vectors_of(fuzz::integers(0, 3), 6, 6), fuzz::integers(2, 3), fuzz::integers(4, 4))
        .run();
}
