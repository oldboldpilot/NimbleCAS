// Fuzz tests for nimblecas.search_structures (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each structure runs a random program of operations beside a container of the standard library.
// After every step the answers must agree and the invariants must hold.

import std;
import nimblecas.core;
import nimblecas.search_structures;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::structures;

namespace {

using i64 = std::int64_t;
using Program = std::vector<i64>;
using Keys = std::vector<i64>;
using Weights = std::vector<std::uint64_t>;
using Texts = std::vector<std::string>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto weights(const Keys& keys) -> Weights {
    return keys | std::views::transform([](i64 k) { return static_cast<std::uint64_t>(k); }) | std::ranges::to<Weights>();
}

// ---- Searching ---------------------------------------------------------------------------------

auto searches(auto search, auto bound) {
    return [=](Keys keys, i64 value) -> fuzz::Verdict {
        std::ranges::sort(keys);
        const Search got = search(keys, value);
        const bool there = std::ranges::binary_search(keys, value);
        if (got.position.has_value() != there || (there && keys.at(*got.position) != value)) {
            return "wrong position";
        }
        return holds(got.probes <= bound(static_cast<std::size_t>(std::bit_width(keys.size()))), "too many probes");
    };
}

// ---- Sets --------------------------------------------------------------------------------------

// Each step inserts or erases a key; `extra` is asked after it.
auto sets(auto make, bool sorted, auto extra) {
    const auto obeys = [=](auto set, const Program& program) -> fuzz::Verdict {
        std::set<i64> model;
        for (const i64 step : program) {
            const i64 key = step / 2;
            const bool insert = step % 2 == 0;
            const bool changed = insert ? model.insert(key).second : model.erase(key) == 1;
            const Result<bool> did = insert ? Result<bool>{set.insert(key)} : Result<bool>{set.erase(key)};
            if (did != changed) {
                return "a step reports the wrong thing";
            }
            if (!set.valid()) {
                return "an invariant is broken";
            }
            if (set.size() != model.size() || set.contains(key) != insert || set.contains(key + 1) != model.contains(key + 1)) {
                return "size or membership";
            }
            if (const auto verdict = extra(set, model, key)) {
                return verdict;
            }
        }
        auto elements = set.elements();
        if (!sorted) {
            std::ranges::sort(elements);
        }
        // A copy is independent of the original.
        auto copy = set;
        if (!model.empty()) {
            copy.erase(*model.begin());
        }
        return holds(std::ranges::equal(elements, model) && std::ranges::equal(model, [&] {
                         auto again = set.elements();
                         std::ranges::sort(again);
                         return again;
                     }()), "elements");
    };
    return [=](const Program& program) -> fuzz::Verdict {
        auto made = make();
        if constexpr (requires { made.has_value(); }) {
            return made.transform([&](const auto& set) { return obeys(set, program); }).value_or(fuzz::Verdict{"no structure of this order"});
        } else {
            return obeys(std::move(made), program);
        }
    };
}
const auto kNothing = [](auto&, const auto&, i64) { return fuzz::pass(); };

auto avl_extra(auto& tree, const std::set<i64>& model, i64 key) -> fuzz::Verdict {
    if (tree.rank(key) != static_cast<std::size_t>(std::distance(model.begin(), model.lower_bound(key)))) {
        return "rank";
    }
    if (tree.select(tree.size())) {
        return "selected behind the end";
    }
    const std::size_t k = static_cast<std::size_t>(key) % (tree.size() + 1);
    if (k < tree.size() && tree.select(k) != *std::next(model.begin(), static_cast<std::ptrdiff_t>(k))) {
        return "select";
    }
    return holds(static_cast<double>(tree.height()) < 1.4405 * std::log2(static_cast<double>(tree.size()) + 2), "height");
}
auto red_black_extra(auto& tree, const std::set<i64>&, i64) -> fuzz::Verdict {
    return holds(static_cast<double>(tree.height()) <= 2 * std::log2(static_cast<double>(tree.size()) + 1), "height");
}
auto splay_extra(auto& tree, const std::set<i64>& model, i64 key) -> fuzz::Verdict {
    const bool there = tree.access(key + 2);
    if (there != model.contains(key + 2) || !tree.valid() || tree.height() > tree.size()) {
        return "access";
    }
    if (tree.root().has_value() == model.empty()) {
        return "root";
    }
    return holds(!there || tree.root() == key + 2, "the key is not at the root");
}
auto probe_extra(auto& set, const std::set<i64>&, i64 key) -> fuzz::Verdict {
    return holds(set.probes(key) >= 1 && set.probes(key) <= set.capacity() && set.size() <= set.capacity(), "probes");
}

// Balance over longer runs, where the structure has room to go wrong.
auto depth_of_random_structures(i64 n, i64 seed) -> fuzz::Verdict {
    Treap<i64> treap(static_cast<std::uint64_t>(seed));
    SkipList<i64> list(static_cast<std::uint64_t>(seed));
    for (i64 i = 0; i < n; ++i) {
        treap.insert(i);
        list.insert(-i);
    }
    const double lg = std::log2(static_cast<double>(n) + 1);
    return holds(static_cast<double>(treap.height()) < 5 * lg + 8 && static_cast<double>(list.levels()) < lg + 45 &&
                     treap.valid() && list.valid(), "far deeper than random");
}

// ---- Strings -----------------------------------------------------------------------------------

auto text_sets(const Texts& program, const std::string& probe) -> fuzz::Verdict {
    Trie trie;
    PatriciaTree patricia;
    TernarySearchTree ternary;
    std::set<std::string> model;
    for (std::size_t i = 0; i < program.size(); ++i) {
        const std::string& key = program[i];
        const bool insert = i % 3 != 2;
        const bool changed = insert ? model.insert(key).second : model.erase(key) == 1;
        const bool a = insert ? trie.insert(key) : trie.erase(key);
        const bool b = insert ? patricia.insert(key) : patricia.erase(key);
        const bool c = insert ? ternary.insert(key) : ternary.erase(key);
        if (a != changed || b != changed || c != changed) {
            return "a step reports the wrong thing";
        }
        if (!trie.valid() || !patricia.valid() || !ternary.valid()) {
            return "an invariant is broken";
        }
        if (trie.contains(probe) != model.contains(probe) || patricia.contains(probe) != model.contains(probe) ||
            ternary.contains(probe) != model.contains(probe)) {
            return "membership";
        }
        if (trie.size() != model.size() || patricia.size() != model.size() || ternary.size() != model.size()) {
            return "size";
        }
    }
    // std::string compares its characters as unsigned bytes.
    if (!std::ranges::equal(trie.elements(), model) || !std::ranges::equal(patricia.elements(), model) ||
        !std::ranges::equal(ternary.elements(), model)) {
        return "elements";
    }
    const auto with_prefix = model | std::views::filter([&](const auto& k) { return k.starts_with(probe); }) | std::ranges::to<Texts>();
    if (trie.with_prefix(probe) != with_prefix || patricia.with_prefix(probe) != with_prefix) {
        return "prefix";
    }
    std::optional<std::string> longest;
    for (const auto& k : model) {
        if (probe.starts_with(k)) {
            longest = k;
        }
    }
    if (trie.longest_prefix_of(probe) != longest) {
        return "longest prefix";
    }
    const auto agree = [&](const std::string& k) {
        return k.size() == probe.size() && std::ranges::equal(k, probe, [](char x, char p) { return p == '?' || x == p; });
    };
    return holds(ternary.matching(probe) == (model | std::views::filter(agree) | std::ranges::to<Texts>()) &&
                     trie.node_count() >= model.size(), "pattern");
}

// ---- Planned trees -----------------------------------------------------------------------------

auto optimal_tree(const Keys& raw, const Keys& raw_misses) -> fuzz::Verdict {
    const Weights p = weights(raw);
    Weights q = weights(raw_misses);
    if (q.size() != p.size() + 1) {
        if (optimal_search_tree(p, q)) {
            return "accepted a wrong number of misses";
        }
        q.resize(p.size() + 1, 1);
    }
    const auto tree = optimal_search_tree(p, q);
    if (!tree) {
        return "refused";
    }
    // The least cost over all roots, without the bound on where the root can be.
    std::map<std::pair<std::size_t, std::size_t>, std::uint64_t> known;
    const auto best = [&](const auto& self, std::size_t i, std::size_t j) -> std::uint64_t {
        if (i == j) {
            return 0;
        }
        if (const auto k = known.find({i, j}); k != known.end()) {
            return k->second;
        }
        std::uint64_t weight = q[i];
        std::uint64_t least = std::numeric_limits<std::uint64_t>::max();
        for (std::size_t r = i; r < j; ++r) {
            weight += p[r] + q.at(r + 1);
            least = std::min(least, self(self, i, r) + self(self, r + 1, j));
        }
        return known[{i, j}] = least + weight;
    };
    // The cost of the tree returned, and that it is a search tree.
    std::uint64_t cost = 0;
    std::size_t next = 0;
    const auto walk = [&](const auto& self, std::optional<std::size_t> at, std::size_t depth) -> bool {
        if (!at) {
            cost += q.at(next) * depth;
            return true;
        }
        const auto node = tree->nodes.at(*at);
        if (!self(self, node.left, depth + 1) || next != *at) {
            return false;
        }
        cost += p.at(next++) * (depth + 1);
        return self(self, node.right, depth + 1);
    };
    return holds(walk(walk, tree->root, 0) && next == p.size() && cost == tree->cost && cost == best(best, 0, p.size()),
                 "not optimal, or the cost is not that of the tree");
}
auto alphabetic(const Keys& raw) -> fuzz::Verdict {
    const Weights w = weights(raw);
    const auto tree = alphabetic_tree(w);
    if (w.empty()) {
        return holds(!tree, "accepted no leaves");
    }
    // Knuth's method with no hits solves the same problem.
    const auto other = optimal_search_tree(Weights(w.size() - 1), w);
    std::uint64_t cost = 0;
    for (const auto& [weight, level] : std::views::zip(w, tree->levels)) {
        cost += weight * level;
    }
    // The levels belong to a tree: equal neighbours at the deepest level join until one is left.
    std::vector<std::size_t> stack;
    for (const std::size_t level : tree->levels) {
        stack.push_back(level);
        while (stack.size() > 1 && stack.back() == stack.at(stack.size() - 2)) {
            stack.pop_back();
            --stack.back();
        }
    }
    return holds(stack == std::vector<std::size_t>{0} && cost == tree->cost && other && other->cost == cost, "not optimal");
}

// ---- Bloom filters and hashing -------------------------------------------------------------------

auto bloom(const Keys& keys, i64 bits, i64 hashes) -> fuzz::Verdict {
    const BloomPlan plan{.bits = static_cast<std::size_t>(bits), .hashes = static_cast<std::size_t>(hashes)};
    auto filter = BloomFilter<i64>::make(plan);
    const auto estimate = bloom_error_rate(plan, keys.size());
    const auto exact = bloom_error_rate_exact(plan, keys.size());
    if (bits == 0 || hashes == 0) {
        return holds(!filter && !estimate && !exact, "accepted an empty plan");
    }
    for (const i64 k : keys) {
        filter->insert(k);
    }
    if (!std::ranges::all_of(keys, [&](i64 k) { return filter->may_contain(k); })) {
        return "forgot a key";
    }
    if (filter->plan() != plan || filter->bits_set() > std::min(plan.bits, keys.size() * plan.hashes) ||
        (filter->bits_set() == 0) != keys.empty()) {
        return "bits";
    }
    // Jensen: the power of the mean is not above the mean of the powers.
    return holds(estimate && exact && *estimate <= *exact + 1e-12 && *exact <= 1 && (keys.empty() ? *exact == 0 : *exact > 0),
                 "rates");
}
auto plans(i64 keys, double rate) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(keys);
    const auto plan = bloom_plan(n, rate);
    if (!(rate > 0 && rate < 1)) {
        return holds(!plan, "accepted a rate outside (0, 1)");
    }
    if (!plan) {
        return holds(plan == std::unexpected(MathError::overflow), "error");
    }
    const std::size_t inserted = std::max<std::size_t>(n, 1);
    const auto bloom_error_rate_result = bloom_error_rate(*plan, inserted);
    if (!bloom_error_rate_result) { return "bloom_error_rate gives an error"; }
    if (*bloom_error_rate_result > rate * (1 + 1e-9)) {
        return "the plan misses its rate";
    }
    // One bit less is not enough, however many hash functions there are.
    for (std::size_t hashes = 1; plan->bits > 1 && hashes <= 2 * plan->hashes + 2; ++hashes) {
        const auto bloom_error_rate_result_2 = bloom_error_rate({.bits = plan->bits - 1, .hashes = hashes}, inserted);
        if (!bloom_error_rate_result_2) { return "bloom_error_rate gives an error"; }
        if (*bloom_error_rate_result_2 < rate * (1 - 1e-9)) {
            return "a smaller filter would do";
        }
    }
    return fuzz::pass();
}
auto costs(double load) -> fuzz::Verdict {
    const auto linear = linear_probing_cost(load);
    const auto twice = double_hashing_cost(load);
    if (!(load >= 0 && load < 1)) {
        return holds(!linear && !twice, "accepted a load outside [0, 1)");
    }
    return holds(linear && twice && twice->hit >= 1 && linear->hit + 1e-12 >= twice->hit &&
                     linear->miss * (1 + 1e-12) >= twice->miss && twice->miss * (1 + 1e-12) >= twice->hit,
                 "order of the costs");
}

// ---- Disjoint sets and sums ----------------------------------------------------------------------

auto disjoint(i64 n, const Program& program) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    auto sets = DisjointSets::make(size);
    if (!sets) { return "make gives an error"; }
    std::vector<std::size_t> colour(size);
    std::iota(colour.begin(), colour.end(), std::size_t{0});
    for (const i64 step : program) {
        const auto a = static_cast<std::size_t>(step / 20);
        const auto b = static_cast<std::size_t>(step % 20);
        if (a >= size || b >= size) {
            if (sets->unite(a, b) || sets->together(b, a)) {
                return "accepted an element out of range";
            }
            continue;
        }
        const bool apart = colour[a] != colour[b];
        if (sets->together(a, b) == apart || sets->unite(a, b) != apart || !sets->valid()) {
            return "unite";
        }
        std::ranges::replace(colour, std::size_t{colour[a]}, std::size_t{colour[b]});
        if (sets->set_size(a) != static_cast<std::size_t>(std::ranges::count(colour, colour[a])) ||
            sets->representative(a) != sets->representative(b)) {
            return "size or representative";
        }
    }
    std::size_t members = 0;
    for (const auto& set : sets->sets()) {
        members += set.size();
        if (!std::ranges::all_of(set, [&](std::size_t i) { return colour.at(i) == colour.at(set.front()); }) ||
            !std::ranges::is_sorted(set)) {
            return "sets";
        }
    }
    return holds(members == size && sets->sets().size() == sets->set_count() &&
                     std::set<std::size_t>(colour.begin(), colour.end()).size() == sets->set_count(), "count");
}
auto fenwick(const Keys& start, const Program& program) -> fuzz::Verdict {
    auto tree = FenwickTree::from(start);
    if (!tree) {
        return holds(tree == std::unexpected(MathError::overflow), "error");
    }
    Keys values = start;
    const auto exact = [&](std::size_t first, std::size_t last) {
        double sum = 0;
        i64 wrapped = 0;
        for (const i64 v : std::span(values).subspan(first, last - first)) {
            sum += static_cast<double>(v);
            wrapped = static_cast<i64>(static_cast<std::uint64_t>(wrapped) + static_cast<std::uint64_t>(v));
        }
        return std::abs(sum) < 9e18 ? std::optional{wrapped} : std::nullopt;
    };
    for (const i64 step : program) {
        const auto at = static_cast<std::size_t>(step % 13);
        if (at >= values.size()) {
            if (tree->add(at, 1)) {
                return "accepted a position out of range";
            }
            continue;
        }
        if (tree->add(at, step)) {
            values[at] += step;
        }
        const auto got = tree->range_sum(at, values.size());
        if (const auto want = exact(at, values.size()); want && got && *got != *want) {
            return "sum";
        }
    }
    return holds(!tree->prefix_sum(values.size() + 1) && tree->size() == values.size(), "bounds");
}
auto count_reaching(const Keys& values, i64 target) -> fuzz::Verdict {
    const auto tree = FenwickTree::from(values);
    std::size_t want = 0;
    for (i64 sum = 0; want <= values.size() && sum < target; ++want) {
        sum += want < values.size() ? values[want] : 0;
    }
    return holds(tree->count_reaching(target) == std::min(want, values.size() + 1), "count");
}
auto segment(const Texts& start, const Program& program) -> fuzz::Verdict {
    const auto join = [](const std::string& a, const std::string& b) { return a + b; };
    SegmentTree<std::string, decltype(join)> tree(start, "", join);
    Texts values = start;
    for (const i64 step : program) {
        const auto at = static_cast<std::size_t>(step % 17);
        const auto last = static_cast<std::size_t>(step / 17 % 19);
        if (tree.set(at, std::to_string(step)).has_value() != (at < values.size())) {
            return "position misjudged";
        }
        if (at < values.size()) {
            values[at] = std::to_string(step);
        }
        const auto got = tree.product(at, last);
        if (at > last || last > values.size()) {
            if (got) {
                return "accepted a bad range";
            }
            continue;
        }
        std::string want;
        for (const auto& v : std::span(values).subspan(at, last - at)) {
            want += v;
        }
        if (got != want) {
            return "product";
        }
    }
    return holds(tree.size() == start.size(), "size");
}

// ---- Priority queues -----------------------------------------------------------------------------

// Two queues with their models; a step pushes, pops, or merges the second into the first.
template <class Queue>
auto queues(const Program& program) -> fuzz::Verdict {
    std::array<Queue, 2> queue;
    std::array<std::multiset<i64>, 2> model;
    for (const i64 step : program) {
        const auto which = static_cast<std::size_t>(step % 2);
        auto& q = queue.at(which);
        auto& m = model.at(which);
        const i64 key = step / 16;
        switch (step / 2 % 8) {
            case 0: case 1: case 2: case 3:
                q.push(key);
                m.insert(key);
                break;
            case 7:
                q.merge(queue.at(1 - which));
                m.merge(model.at(1 - which));
                break;
            default: {
                const auto top = q.top();
                const auto popped = q.pop();
                if (popped.has_value() == m.empty() || popped != top || (popped && *popped != *m.begin())) {
                    return "pop";
                }
                if (popped) {
                    m.erase(m.begin());
                }
            }
        }
        for (std::size_t i = 0; i < 2; ++i) {
            if (!queue.at(i).valid() || queue.at(i).size() != model.at(i).size()) {
                return "an invariant is broken, or the size";
            }
        }
    }
    Keys rest;
    while (const auto next = queue.front().pop()) {
        rest.push_back(*next);
    }
    return holds(std::ranges::equal(rest, model.front()), "order of the rest");
}
// Keys are {value, serial number}, so that the model knows which element a handle names.
template <template <class, class> class Queue>
auto decreases(const Program& program) -> fuzz::Verdict {
    using Key = std::pair<i64, std::size_t>;
    Queue<Key, std::less<Key>> queue;
    std::set<Key> model;
    std::vector<std::pair<QueueHandle, Key>> handles;
    for (const i64 step : program) {
        const i64 value = step / 8;
        if (step % 8 < 3) {
            const Key key{value, handles.size()};
            handles.emplace_back(queue.push(key), key);
            model.insert(key);
        } else if (step % 8 < 5) {
            const auto popped = queue.pop();
            if (popped.has_value() == model.empty() || (popped && *popped != *model.begin())) {
                return "pop";
            }
            if (popped) {
                model.erase(model.begin());
            }
        } else if (!handles.empty()) {
            auto& [handle, key] = handles.at(static_cast<std::size_t>(value) % handles.size());
            const Key lower{key.first - value % 7 + 1, key.second};
            const bool legal = model.contains(key) && lower <= key;
            if (queue.decrease(handle, lower).has_value() != legal) {
                return "decrease misjudged";
            }
            if (legal) {
                model.erase(key);
                model.insert(lower);
                key = lower;
            }
        }
        if (!queue.valid() || queue.size() != model.size()) {
            return "an invariant is broken, or the size";
        }
    }
    return holds(queue.top().has_value() != model.empty(), "top");
}

// A pop builds deep trees; lowering keys to that of the root, but not below it, then takes the
// grandchildren away. A tree that lost too many without being cut itself has too high a degree.
auto fibonacci_degrees(const std::vector<i64>& order) -> fuzz::Verdict {
    FibonacciHeap<i64> heap;
    std::vector<QueueHandle> handles;
    heap.push(-1);
    for (i64 i = 0; i < 65; ++i) {
        handles.push_back(heap.push(i));
    }
    if (heap.pop() != -1 || !heap.valid()) {
        return "pop";
    }
    for (const i64 i : order) {
        if (!heap.decrease(handles.at(static_cast<std::size_t>(i)), 0) || !heap.valid()) {
            return "too few nodes for the degree";
        }
    }
    return fuzz::pass();
}

// ---- Arguments of any size -----------------------------------------------------------------------

// Keys that agree in many bits, or in few.
auto digital(const Program& program, i64 shift) -> fuzz::Verdict {
    DigitalSearchTree tree;
    std::set<std::uint64_t> model;
    for (const i64 step : program) {
        const std::uint64_t key = std::rotr(static_cast<std::uint64_t>(step / 3), static_cast<int>(shift));
        const bool insert = step % 3 != 0;
        if ((insert ? tree.insert(key) : tree.erase(key)) != (insert ? model.insert(key).second : model.erase(key) == 1)) {
            return "a step reports the wrong thing";
        }
        if (!tree.valid() || tree.size() != model.size() || tree.contains(key) != insert || tree.contains(~key) != model.contains(~key) || tree.probes(key) > std::min<std::size_t>(65, model.size() + 1)) {
            return "an invariant is broken";
        }
    }
    return holds(std::ranges::equal(tree.elements(), model), "elements");
}
auto any_size(std::uint64_t a, std::uint64_t b, i64 change) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    const auto quick = [](std::size_t elements) { return elements > 1000 ? elements | kMostElements << 1 : elements; };
    auto sets = DisjointSets::make(quick(n));
    auto sums = FenwickTree::make(quick(n));
    if (sets.has_value() != (n <= 1000) || sums.has_value() != (n <= 1000)) {
        return "elements";
    }
    if (sets && (sets->representative(k).has_value() != (k < n) || sets->unite(0, k).has_value() != (k < n) || sets->together(k, 0).has_value() != (k < n) || sets->set_size(k).has_value() != (k < n))) {
        return "DisjointSets";
    }
    if (sums && (sums->add(k, change).has_value() != (k < n) || sums->prefix_sum(k).has_value() != (k <= n) || sums->range_sum(k, n).has_value() != (k <= n) ||
                 sums->count_reaching(change) > n + 1)) {
        return "FenwickTree";
    }
    const BloomPlan plan{.bits = n > 100000 ? n | std::size_t{1} << 40 : n, .hashes = k > 100 ? k | std::size_t{1} << 20 : k};
    if (BloomFilter<i64>::make(plan).has_value() != (n > 0 && n <= 100000 && k > 0 && k <= 100)) {
        return "BloomFilter";
    }
    static_cast<void>(bloom_plan(n, 0.01));
    static_cast<void>(bloom_error_rate({.bits = n, .hashes = k}, n));
    if (n > 1000 || k > 1000) {
        static_cast<void>(bloom_error_rate_exact({.bits = n | 1 << 14, .hashes = k | 1 << 14}, 1000));
    }
    if (auto tree = BTree<i64>::make(n)) {
        for (i64 x = 0; x < 50; ++x) {
            tree->insert(x * 7 % 50);
        }
        for (i64 x = 0; x < 50; x += 2) {
            tree->erase(x);
        }
        if (!tree->valid() || tree->size() != 25) {
            return "BTree";
        }
    }
    AvlTree<i64> tree;
    tree.insert(change);
    SegmentTree<i64> products(Keys{1, 2, 3});
    PairingHeap<i64> pairing;
    FibonacciHeap<i64> fibonacci;
    pairing.push(change);
    fibonacci.push(change);
    const QueueHandle nobody{.node = n, .stamp = b | 2};
    return holds(tree.select(n).has_value() == (n == 0) && products.set(n, 1).has_value() == (n < 3) && products.product(n, k).has_value() == (n <= k && k <= 3) &&
                     !pairing.decrease(nobody, change) && !fibonacci.decrease(nobody, change), "positions");
}
// Neighbours that a double cannot tell apart, and differences that do not fit in 64 bits.
auto close_neighbours(i64 start, const Program& steps, std::uint64_t pick) -> fuzz::Verdict {
    Keys v{std::numeric_limits<i64>::min()};
    i64 at = start;
    for (const i64 step : steps) {
        v.push_back(at);
        at = static_cast<i64>(static_cast<std::uint64_t>(at) + static_cast<std::uint64_t>(step));
    }
    std::ranges::sort(v);
    const i64 value = v.at(pick % v.size());
    const auto found = interpolation_search(std::span(v).subspan(pick % 2), value);
    return holds(found.position ? v.at(*found.position + pick % 2) == value : pick % v.size() == 0, "not found");
}
// Keys as long as the text, so that one node follows the other.
auto long_keys(i64 length, const std::string& tail) -> fuzz::Verdict {
    const std::string key = std::string(static_cast<std::size_t>(length), 'q') + tail;
    TernarySearchTree tree;
    const std::set<std::string> want{key, tail, key + "r", key.substr(key.size() / 2)};
    for (const std::string& k : want) {
        tree.insert(k);
    }
    if (!tree.valid() || !std::ranges::equal(tree.elements(), want, [](const auto& x, const auto& y) { return x == y; }) || !std::ranges::contains(tree.matching(std::string(key.size(), '?')), key)) {
        return "keys";
    }
    for (const std::string& k : want) {
        if (!tree.erase(k) || tree.erase(k) || !tree.valid()) {
            return "erase";
        }
    }
    return holds(tree.size() == 0 && tree.elements().empty(), "not empty");
}

}  // namespace

auto main() -> int {
    const auto keys = fuzz::mixed(fuzz::vectors_of(fuzz::integers(-30, 30), 0, 40),
                                  fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 90), 0.4);
    const auto wanted = fuzz::Arbitrary<i64>::make();
    const auto program = fuzz::mixed(fuzz::vectors_of(fuzz::integers(0, 39), 0, 60),
                                     fuzz::vectors_of(fuzz::integers(0, 400), 0, 120), 0.4);
    const auto steps = fuzz::vectors_of(fuzz::integers(0, 639), 0, 90);
    const auto small = fuzz::vectors_of(fuzz::integers(0, 9), 0, 9);
    const auto text = fuzz::mapped(fuzz::vectors_of(fuzz::one_of(std::vector<char>{'a', 'b', '\0', '\xff', '?'}), 0, 5),
                                   [](const std::vector<char>& c) { return std::string(c.begin(), c.end()); });
    const auto texts = fuzz::vectors_of(text, 0, 24);
    const auto lg = [](std::size_t width) { return width; };
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 60), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.6);
    return fuzz::Suite("fuzz: nimblecas.search_structures", 250)
        .function("bisection_search", searches([](const Keys& v, i64 x) { return bisection_search(v, x); }, lg), keys, wanted)
        .function("uniform_search", searches([](const Keys& v, i64 x) { return uniform_search(v, x); }, [](std::size_t w) { return w + 1; }), keys, wanted)
        .function("fibonacci_search", searches([](const Keys& v, i64 x) { return fibonacci_search(v, x); }, [](std::size_t w) { return 3 * w / 2 + 1; }), keys, wanted)
        .function("galloping_search", searches([](const Keys& v, i64 x) { return galloping_search(v, x); }, [](std::size_t w) { return 2 * w + 1; }), keys, wanted)
        .function("interpolation_search", searches([](const Keys& v, i64 x) { return interpolation_search(v, x); }, [](std::size_t w) { return 2 * w + 1; }), keys, wanted)
        .law("AvlTree", sets([] { return AvlTree<i64>{}; }, true, [](auto& t, const auto& m, i64 k) { return avl_extra(t, m, k); }), program)
        .law("RedBlackTree", sets([] { return RedBlackTree<i64>{}; }, true, [](auto& t, const auto& m, i64 k) { return red_black_extra(t, m, k); }), program)
        .law("SplayTree", sets([] { return SplayTree<i64>{}; }, true, [](auto& t, const auto& m, i64 k) { return splay_extra(t, m, k); }), program)
        .law("Treap", sets([] { return Treap<i64>{3}; }, true, kNothing), program)
        .law("SkipList", sets([] { return SkipList<i64>{3}; }, true, kNothing), program)
        .law("depth_of_random_structures", depth_of_random_structures, fuzz::integers(1, 400), fuzz::integers(0, 1000000))
        .law("BTree_3", sets([] { return BTree<i64>::make(3); }, true, kNothing), program)
        .law("BTree_4", sets([] { return BTree<i64>::make(4); }, true, kNothing), program)
        .law("BTree_7", sets([] { return BTree<i64>::make(7); }, true,
                             [](auto& t, const auto&, i64) { return holds(t.order() == 7 && t.height() < 5, "height"); }), program)
        .law("ChainedHashSet", sets([] { return ChainedHashSet<i64>{}; }, false,
                                    [](auto& t, const auto&, i64) { return holds(t.longest_chain() <= t.size(), "chain"); }), program)
        .law("LinearProbingSet", sets([] { return LinearProbingSet<i64>{}; }, false, [](auto& t, const auto& m, i64 k) { return probe_extra(t, m, k); }), program)
        .law("CoalescedHashSet", sets([] { return CoalescedHashSet<i64>{}; }, false, [](auto& t, const auto& m, i64 k) { return probe_extra(t, m, k); }), program)
        .law("DigitalSearchTree", digital, fuzz::vectors_of(fuzz::integers(0, 200), 0, 60), fuzz::integers(0, 63))
        .law("DoubleHashingSet", sets([] { return DoubleHashingSet<i64>{}; }, false, [](auto& t, const auto& m, i64 k) { return probe_extra(t, m, k); }), program)
        .law("RobinHoodSet", sets([] { return RobinHoodSet<i64>{}; }, false, [](auto& t, const auto& m, i64 k) { return probe_extra(t, m, k); }), program)
        .law("CuckooSet", sets([] { return CuckooSet<i64>{}; }, false,
                               [](auto& t, const auto&, i64) { return holds(2 * t.size() <= t.capacity(), "load"); }), program)
        .law("text_sets", text_sets, texts, text)
        .function("optimal_search_tree", optimal_tree, small, small)
        .function("alphabetic_tree", alphabetic, fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 30), fuzz::integers(0, 3), 0.5), 0, 14))
        .law("BloomFilter", bloom, fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 20), fuzz::integers(0, 60), fuzz::integers(0, 5))
        .function("bloom_plan", plans, fuzz::integers(0, 100000), fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.3))
        .function("bloom_error_rate", bloom, small, fuzz::integers(0, 9), fuzz::integers(0, 9))
        .function("bloom_error_rate_exact", bloom, small, fuzz::integers(0, 90), fuzz::integers(0, 3))
        .function("linear_probing_cost", costs, fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.3))
        .function("double_hashing_cost", costs, fuzz::mixed(fuzz::reals(0, 1), fuzz::magnitudes(-300, 0), 0.3))
        .law("DisjointSets", disjoint, fuzz::integers(0, 20), fuzz::vectors_of(fuzz::integers(0, 399), 0, 25))
        .law("FenwickTree", fenwick, fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 14), fuzz::vectors_of(fuzz::integers(0, 1000), 0, 20))
        .law("count_reaching", count_reaching, small, fuzz::integers(-3, 60))
        .law("SegmentTree", segment, fuzz::vectors_of(text, 0, 15), fuzz::vectors_of(fuzz::integers(0, 4000), 0, 20))
        .law("LeftistHeap", queues<LeftistHeap<i64>>, steps)
        .law("BinomialHeap", queues<BinomialHeap<i64>>, steps)
        .law("PairingHeap", queues<PairingHeap<i64>>, steps)
        .law("FibonacciHeap", queues<FibonacciHeap<i64>>, steps)
        .law("fibonacci_degrees", fibonacci_degrees, fuzz::vectors_of(fuzz::integers(1, 64), 0, 90))
        .law("PairingHeap_decrease", decreases<PairingHeap>, steps)
        .law("FibonacciHeap_decrease", decreases<FibonacciHeap>, steps)
        .law("any_size", any_size, size, size, wanted)
        .law("close_neighbours", close_neighbours, wanted, fuzz::vectors_of(fuzz::integers(0, 3), 1, 40), size)
        .law("long_keys", long_keys, fuzz::integers(0, 20000), text)
        .run();
}
