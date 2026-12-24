// Fuzz tests for nimblecas.classic_algorithms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Trees are drawn as random insertions and compared with recursive definitions; isomorphisms are
// checked edge by edge and against all permutations; Huffman codes against the least cost over all
// trees; the storage models against a plain array of words; the rest against direct simulation.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.classic_algorithms;

using namespace nimblecas;
using namespace nimblecas::classic;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;
using List = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto index(i64 x) -> Index { return static_cast<Index>(x); }

// Node i + 1 hangs below a random free link of the nodes before it.
auto tree_of(const List& raw) -> BinaryTree {
    BinaryTree tree{.left = {{}}, .right = {{}}, .root = 0};
    for (const i64 r : raw) {
        const Index fresh = tree.size();
        Index at = index(r) % fresh;
        for (u64 turns = static_cast<u64>(r) / 7;; turns = turns / 2 + 1) {
            Link& link = turns % 2 == 0 ? tree.left[at] : tree.right[at];
            if (!link) {
                link = fresh;
                break;
            }
            at = *link;
        }
        tree.left.emplace_back();
        tree.right.emplace_back();
    }
    return tree;
}
struct Orders {
    Indices pre;
    Indices in;
    Indices post;
    std::map<std::size_t, Indices> level;
    auto visit(const BinaryTree& tree, Link node, std::size_t depth) -> void {
        if (node) {
            pre.push_back(*node);
            level[depth].push_back(*node);
            visit(tree, tree.left[*node], depth + 1);
            in.push_back(*node);
            visit(tree, tree.right[*node], depth + 1);
            post.push_back(*node);
        }
    }
};
auto traversals(const List& raw) -> fuzz::Verdict {
    const auto tree = tree_of(raw);
    Orders want;
    want.visit(tree, tree.root, 0);
    const auto level = want.level | std::views::values | std::views::join | std::ranges::to<Indices>();
    return holds(is_tree(tree) && preorder(tree) == want.pre && inorder(tree) == want.in && postorder(tree) == want.post && level_order(tree) == level &&
                     tree_from_orders(want.pre, want.in) == tree, "orders");
}
auto broken_trees(const List& left, const List& right, i64 root) -> fuzz::Verdict {
    const auto link = [](i64 x) { return x < 0 ? Link{} : Link{index(x)}; };
    const auto links = [&](const List& x) { return x | std::views::transform(link) | std::ranges::to<std::vector<Link>>(); };
    const BinaryTree tree{.left = links(left), .right = links(right), .root = link(root)};
    // A tree has one link to each node, and each node reaches the root by its parents.
    std::map<i64, int> into{{root, 1}};
    std::map<i64, i64> parent;
    for (const List& side : {left, right}) {
        for (std::size_t i = 0; i < side.size(); ++i) {
            ++into[side[i]];
            parent[side[i]] = static_cast<i64>(i);
        }
    }
    const i64 n = std::ssize(left);
    bool good = left.size() == right.size() && (n > 0 || root < 0);
    for (i64 i = 0; i < n; ++i) {
        i64 at = i;
        for (i64 steps = 0; steps <= n && at != root && parent.contains(at); ++steps) {
            at = parent.at(at);
        }
        good = good && into[i] == 1 && at == root;
    }
    good = good && std::ranges::all_of(into, [&](const auto& x) { return x.first < n; });
    return holds(is_tree(tree) == good && inorder(tree).has_value() == good && to_forest(tree).has_value() == good && ThreadedTree::from(tree).has_value() == good && same_shape(tree, tree).has_value() == good, "misjudged");
}
auto two_orders(const List& a, const List& b) -> fuzz::Verdict {
    const auto to_indices = [](const List& x) { return x | std::views::transform(index) | std::ranges::to<Indices>(); };
    const auto pre = to_indices(a);
    const auto in = to_indices(b);
    const auto tree = tree_from_orders(pre, in);
    if (tree) {
        return holds(preorder(*tree) == pre && inorder(*tree) == in, "wrong orders");
    }
    // Recursive test whether a tree exists.
    const auto exists = [](const auto& self, std::span<const Index> p, std::span<const Index> q) -> bool {
        if (p.empty() || p.size() != q.size()) {
            return p.size() == q.size();
        }
        const auto root = std::ranges::find(q, p.front());
        const auto low = static_cast<std::size_t>(root - q.begin());
        return root != q.end() && self(self, p.subspan(1, low), q.first(low)) && self(self, p.subspan(low + 1), q.subspan(low + 1));
    };
    Indices sorted = pre;
    std::ranges::sort(sorted);
    const bool labels = std::ranges::equal(sorted, std::views::iota(Index{0}, sorted.size()));
    return holds(!labels || !exists(exists, pre, in), "missed a tree");
}
auto shapes(const List& a, const List& b, u64 seed) -> fuzz::Verdict {
    const auto x = tree_of(a);
    const auto y = tree_of(b);
    const auto text = [](const auto& self, const BinaryTree& tree, Link node) -> std::string {
        return node ? "(" + self(self, tree, tree.left[*node]) + ")" + self(self, tree, tree.right[*node]) : "";
    };
    // The same tree with other names of the nodes.
    Indices name = std::views::iota(Index{0}, x.size()) | std::ranges::to<Indices>();
    std::mt19937_64 engine(seed);
    std::ranges::shuffle(name, engine);
    BinaryTree renamed = x;
    const auto rename = [&](const Link& l) { return l.transform([&](Index i) { return name[i]; }); };
    for (std::size_t i = 0; i < x.size(); ++i) {
        renamed.left[name[i]] = rename(x.left[i]);
        renamed.right[name[i]] = rename(x.right[i]);
    }
    renamed.root = rename(x.root);
    // A tree that differs in the place of one node.
    auto near = a;
    if (!near.empty() && !b.empty()) {
        near.back() = b.front();
    }
    const auto z = tree_of(near);
    if (same_shape(x, z) != (text(text, x, x.root) == text(text, z, z.root))) {
        return "shape of a near tree";
    }
    return holds(same_shape(x, y) == (text(text, x, x.root) == text(text, y, y.root)) && same_shape(x, renamed) == true, "shape");
}
auto threads(const List& raw, const List& more) -> fuzz::Verdict {
    const auto tree = tree_of(raw);
    auto threaded = ThreadedTree::from(tree);
    auto order = inorder(tree);
    if (!threaded || !order) { return "from or inorder gives an error"; }
    if (threaded->to_tree() != tree) {
        return "links";
    }
    const auto agrees = [&] {
        if (threaded->first() != Link{order->front()} || inorder(threaded->to_tree()) != *order || threaded->size() != order->size()) {
            return false;
        }
        for (std::size_t i = 0; i < order->size(); ++i) {
            const Link after = i + 1 < order->size() ? Link{order->at(i + 1)} : Link{};
            const Link before = i > 0 ? Link{order->at(i - 1)} : Link{};
            if (threaded->next(order->at(i)) != Result<Link>{after} || threaded->previous(order->at(i)) != Result<Link>{before}) {
                return false;
            }
        }
        return true;
    };
    for (const i64 m : more) {
        const Index node = index(m / 2) % order->size();
        const auto fresh = m % 2 == 0 ? threaded->insert_left(node) : threaded->insert_right(node);
        if (!fresh) { return "fresh gives an error"; }
        order->insert(std::ranges::find(*order, node) + m % 2, *fresh);
        if (!agrees()) {
            return "after an insertion";
        }
    }
    return holds(agrees() && !threaded->next(order->size()) && !threaded->insert_left(order->size()), "threads");
}

// ---- Forests -------------------------------------------------------------------------------------

// The parent of node i is below i, or there is none.
auto forest_of(const List& raw) -> Forest {
    Forest forest{.roots = {}, .children = std::vector<Indices>(raw.size())};
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const Index parent = index(raw[i]) % (i + 1);
        (parent == 0 ? forest.roots : forest.children.at(parent - 1)).push_back(i);
    }
    return forest;
}
auto correspondence(const List& raw) -> fuzz::Verdict {
    const auto forest = forest_of(raw);
    Indices pre;
    Indices post;
    const auto visit = [&](const auto& self, const Indices& nodes) -> void {
        for (const Index node : nodes) {
            pre.push_back(node);
            self(self, forest.children[node]);
            post.push_back(node);
        }
    };
    visit(visit, forest.roots);
    auto broken = forest;
    broken.roots.push_back(0);
    const auto tree = to_binary_tree(forest);
    return holds(tree && is_tree(*tree) && to_forest(*tree) == forest && preorder(forest) == pre && postorder(forest) == post && !to_binary_tree(broken) && !forest_isomorphism(broken, broken), "correspondence");
}
auto shuffled_names(std::size_t n, u64 seed) -> Indices {
    Indices name = std::views::iota(Index{0}, n) | std::ranges::to<Indices>();
    std::mt19937_64 engine(seed);
    std::ranges::shuffle(name, engine);
    return name;
}
auto parents(const Forest& forest) -> std::vector<Link> {
    std::vector<Link> out(forest.children.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
        for (const Index child : forest.children[i]) {
            out[child] = i;
        }
    }
    return out;
}
auto isomorphic_forests(const List& a, const List& b, u64 seed) -> fuzz::Verdict {
    const auto keeps = [](const Forest& x, const Forest& y, const Indices& map) {
        const auto p = parents(x);
        const auto q = parents(y);
        return std::ranges::all_of(std::views::iota(std::size_t{0}, p.size()), [&](std::size_t i) { return q[map[i]] == p[i].transform([&](Index j) { return map[j]; }); });
    };
    const auto is_map = [](Indices map) {
        std::ranges::sort(map);
        return std::ranges::equal(map, std::views::iota(Index{0}, map.size()));
    };
    const auto x = forest_of(a);
    const auto y = forest_of(b);
    // Other names and another order of siblings.
    const auto name = shuffled_names(a.size(), seed);
    Forest z{.roots = {}, .children = std::vector<Indices>(a.size())};
    for (const Index i : shuffled_names(a.size(), seed + 1)) {
        const auto parent = parents(x)[i];
        (parent ? z.children[name[*parent]] : z.roots).push_back(name[i]);
    }
    const auto map = forest_isomorphism(x, z);
    if (!map) { return "forest_isomorphism gives an error"; }
    if (!*map || !is_map(**map) || !keeps(x, z, **map)) {
        return "missed a copy";
    }
    const auto other = forest_isomorphism(x, y);
    if (!other) { return "forest_isomorphism gives an error"; }
    if (*other) {
        return holds(a.size() == b.size() && is_map(**other) && keeps(x, y, **other), "no isomorphism");
    }
    Indices any = std::views::iota(Index{0}, a.size()) | std::ranges::to<Indices>();
    bool found = false;
    do {
        found = found || (a.size() == b.size() && keeps(x, y, any));
    } while (!found && std::ranges::next_permutation(any).found);
    return holds(!found, "missed an isomorphism");
}
auto isomorphic_trees(const List& a, const List& b, u64 seed) -> fuzz::Verdict {
    const auto edges = [](const List& raw) {
        Edges out;
        for (std::size_t i = 0; i < raw.size(); ++i) {
            out.emplace_back(index(raw[i]) % (i + 1), i + 1);
        }
        return out;
    };
    const auto normal = [](Edges e, const Indices& map) {
        for (auto& [i, j] : e) {
            std::tie(i, j) = std::minmax({map[i], map[j]});
        }
        std::ranges::sort(e);
        return e;
    };
    const std::size_t n = a.size() + 1;
    Indices same = std::views::iota(Index{0}, n) | std::ranges::to<Indices>();
    const auto x = edges(a);
    const auto z = normal(x, shuffled_names(n, seed));
    const auto map = free_tree_isomorphism(n, x, z);
    if (!map) { return "free_tree_isomorphism gives an error"; }
    if (!*map || normal(x, **map) != z) {
        return "missed a copy";
    }
    auto cyclic = x;
    if (!cyclic.empty()) {
        cyclic.back() = cyclic.front();
    }
    if (n > 2 && free_tree_isomorphism(n, cyclic, x)) {
        return "accepted a double edge";
    }
    if (b.size() != a.size()) {
        return holds(!free_tree_isomorphism(n, x, edges(b)), "accepted a wrong number of edges");
    }
    const auto y = normal(edges(b), same);
    const auto free_tree_isomorphism_result = free_tree_isomorphism(n, x, y);
    if (!free_tree_isomorphism_result) { return "free_tree_isomorphism gives an error"; }
    if (const auto other = *free_tree_isomorphism_result) {
        return holds(normal(x, *other) == y, "no isomorphism");
    }
    bool found = false;
    do {
        found = normal(x, same) == y;
    } while (!found && std::ranges::next_permutation(same).found);
    return holds(!found, "missed an isomorphism");
}

auto any_edges(i64 n, const std::vector<std::pair<i64, i64>>& raw) -> fuzz::Verdict {
    const auto edges = raw | std::views::transform([](const auto& e) { return std::pair{index(e.first), index(e.second)}; }) | std::ranges::to<Edges>();
    // A tree joins two parts with every edge, until one is left.
    Indices part = std::views::iota(Index{0}, index(n)) | std::ranges::to<Indices>();
    bool good = n > 0 && std::ssize(raw) == n - 1;
    for (const auto& [a, b] : edges) {
        good = good && a < part.size() && b < part.size() && part[a] != part[b];
        if (good) {
            std::ranges::replace(part, Index{part[a]}, Index{part[b]});
        }
    }
    return holds(free_tree_isomorphism(index(n), edges, edges).has_value() == good, "tree misjudged");
}

// ---- Codes --------------------------------------------------------------------------------------------

// The least cost of a tree with these weights, by the choice of the first union among all.
auto least_cost(std::vector<u64> weights, std::size_t radix) -> u64 {
    std::map<std::vector<u64>, u64> known;
    const auto best = [&](const auto& self, std::vector<u64> w) -> u64 {
        if (w.size() == 1) {
            return 0;
        }
        std::ranges::sort(w);
        if (const auto k = known.find(w); k != known.end()) {
            return k->second;
        }
        u64 least = ~u64{0};
        for (u64 mask = 1; mask < u64{1} << w.size(); ++mask) {
            const auto count = static_cast<std::size_t>(std::popcount(mask));
            if (count < 2 || count > radix) {
                continue;
            }
            u64 sum = 0;
            std::vector<u64> rest;
            for (std::size_t i = 0; i < w.size(); ++i) {
                if ((mask >> i & 1) != 0) {
                    sum += w[i];
                } else {
                    rest.push_back(w[i]);
                }
            }
            rest.push_back(sum);
            least = std::min(least, sum + self(self, rest));
        }
        known.emplace(w, least);
        return least;
    };
    return best(best, std::move(weights));
}
auto huffman(const std::vector<i64>& raw, i64 radix, const List& message) -> fuzz::Verdict {
    const auto weights = raw | std::views::transform([](i64 w) { return static_cast<u64>(w); }) | std::ranges::to<std::vector<u64>>();
    const auto code = huffman_code(weights, index(radix));
    if (raw.empty() || radix < 2) {
        return holds(!code, "accepted nothing");
    }
    u64 cost = 0;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        cost += weights[i] * code->words[i].size();
    }
    if (code->cost != cost || (raw.size() <= 6 && cost != least_cost(weights, index(radix)))) {
        return "cost";
    }
    const auto symbols = message | std::views::transform([&](i64 m) { return index(m) % raw.size(); }) | std::ranges::to<Indices>();
    const auto digits = encode(*code, symbols);
    if (raw.size() == 1) {
        return holds(!digits && !decode(*code, {}), "accepted the empty word");
    }
    if (!digits || std::ranges::any_of(*digits, [&](Index d) { return d >= index(radix); }) || decode(*code, *digits) != symbols) {
        return "round trip";
    }
    // Canonical: sorted by length and symbol the words ascend.
    std::vector<std::tuple<std::size_t, std::size_t, Indices>> sorted;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        sorted.emplace_back(code->words[i].size(), i, code->words[i]);
    }
    std::ranges::sort(sorted);
    auto wrong = *code;
    wrong.words.front() = wrong.words.back();
    return holds(std::ranges::is_sorted(sorted, {}, [](const auto& x) { return std::get<2>(x); }) && !encode(wrong, {}) && !encode(*code, Indices{raw.size()}), "canonical");
}
auto decoding(const std::vector<List>& raw, const List& digits) -> fuzz::Verdict {
    PrefixCode code;
    for (const List& w : raw) {
        code.words.push_back(w | std::views::transform(index) | std::ranges::to<Indices>());
    }
    bool good = true;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        good = good && !raw[i].empty();
        for (std::size_t j = 0; j < raw.size(); ++j) {
            good = good && (i == j || !std::ranges::starts_with(raw[i], raw[j]));
        }
    }
    const auto text = digits | std::views::transform(index) | std::ranges::to<Indices>();
    const auto got = decode(code, text);
    if (!good) {
        return holds(!got, "accepted a code with prefixes");
    }
    // Greedy: at each place at most one word fits.
    Indices want;
    std::span<const Index> rest(text);
    while (!rest.empty()) {
        const auto word = std::ranges::find_if(code.words, [&](const Indices& w) { return std::ranges::starts_with(rest, w); });
        if (word == code.words.end()) {
            return holds(!got, "decoded nonsense");
        }
        want.push_back(static_cast<Index>(word - code.words.begin()));
        rest = rest.subspan(word->size());
    }
    return holds(got == want, "decoded wrongly");
}

// ---- Storage ----------------------------------------------------------------------------------------

auto fits(const List& requests, i64 capacity, i64 kind) -> fuzz::Verdict {
    const auto policy = static_cast<FitPolicy>(kind);
    FitPool pool(index(capacity), policy);
    std::vector<bool> used(index(capacity));
    std::map<std::size_t, std::size_t> blocks;
    std::size_t rover = 0;
    for (const i64 r : requests) {
        // Holes from the plain array.
        std::vector<Block> holes;
        for (std::size_t i = 0; i < used.size(); ++i) {
            if (used[i]) {
                continue;
            }
            if (!holes.empty() && holes.back().start + holes.back().size == i) {
                ++holes.back().size;
            } else {
                holes.push_back({.start = i, .size = 1});
            }
        }
        if (pool.holes() != holes || !pool.valid() || pool.in_use() != static_cast<std::size_t>(std::ranges::count(used, true))) {
            return "holes";
        }
        if (r % 3 == 0 && !blocks.empty()) {
            const auto [start, size] = *std::next(blocks.begin(), r % std::ssize(blocks));
            blocks.erase(start);
            std::fill_n(used.begin() + static_cast<std::ptrdiff_t>(start), size, false);
            if (!pool.release(start) || pool.release(start)) {
                return "release";
            }
            continue;
        }
        const auto size = index(r / 3) % 12;
        std::vector<Block> good = holes | std::views::filter([&](const Block& b) { return b.size >= size; }) | std::ranges::to<std::vector<Block>>();
        const auto got = pool.allocate(size);
        if (size == 0 || good.empty()) {
            if (got) {
                return "allocated nothing";
            }
            continue;
        }
        const auto want = policy == FitPolicy::first_fit  ? good.begin()
                          : policy == FitPolicy::best_fit ? std::ranges::min_element(good, {}, &Block::size)
                          : policy == FitPolicy::worst_fit ? std::ranges::max_element(good, {}, &Block::size)
                                                           : std::ranges::min_element(good, {}, [&](const Block& b) { return std::pair{b.start < rover, b.start}; });
        if (got != want->start) {
            return "another hole";
        }
        std::fill_n(used.begin() + static_cast<std::ptrdiff_t>(*got), size, true);
        blocks.emplace(*got, size);
        rover = *got + size;
    }
    return fuzz::pass();
}
auto buddies(const List& requests, i64 order) -> fuzz::Verdict {
    auto pool = BuddyPool::make(index(order));
    if (!pool) { return "make gives an error"; }
    const std::size_t capacity = std::size_t{1} << order;
    std::map<std::size_t, std::size_t> blocks;
    for (const i64 r : requests) {
        if (r % 3 == 0 && !blocks.empty()) {
            const auto start = std::next(blocks.begin(), r % std::ssize(blocks))->first;
            blocks.erase(start);
            if (!pool->release(start) || pool->release(start)) {
                return "release";
            }
        } else {
            const std::size_t size = index(r / 3) % (capacity + 2);
            const auto rounded = std::bit_ceil(size);
            // A free aligned place of that size exists just if the pool finds one.
            const auto clear = [&](std::size_t start) { return std::ranges::none_of(blocks, [&](const auto& b) { return b.first < start + rounded && start < b.first + b.second; }); };
            bool any = false;
            for (std::size_t start = 0; size > 0 && start + rounded <= capacity; start += rounded) {
                any = any || clear(start);
            }
            const auto got = pool->allocate(size);
            if (got.has_value() != any || (got && (got->size != rounded || got->start % rounded != 0 || !clear(got->start)))) {
                return "allocate";
            }
            if (got) {
                blocks.emplace(got->start, got->size);
            }
        }
        std::size_t sum = 0;
        for (const Block& hole : pool->holes()) {
            sum += hole.size;
        }
        if (!pool->valid() || pool->in_use() + sum != capacity || pool->in_use() != std::ranges::fold_left(blocks | std::views::values, std::size_t{0}, std::plus{})) {
            return "state";
        }
    }
    for (const std::size_t start : blocks | std::views::keys) {
        (void)pool->release(start);
    }
    return holds(pool->holes() == std::vector<Block>{{.start = 0, .size = capacity}}, "not joined at the end");
}

// ---- Circles, decks, cycles ------------------------------------------------------------------------------

auto josephus(i64 n, i64 m) -> fuzz::Verdict {
    const auto order = josephus_order(index(n), static_cast<u64>(m));
    const auto last = josephus_survivor(static_cast<u64>(n), static_cast<u64>(m));
    if (m == 0) {
        return holds(!order && !last, "accepted 0");
    }
    std::deque<Index> circle(std::from_range, std::views::iota(Index{0}, index(n)));
    Indices want;
    while (!circle.empty()) {
        for (i64 i = 0; i < (m - 1) % std::ssize(circle); ++i) {
            circle.push_back(circle.front());
            circle.pop_front();
        }
        want.push_back(circle.front());
        circle.pop_front();
    }
    return holds(order == want && (n == 0 ? !last : last == want.back()), "order");
}
auto decks(i64 cards, bool in, i64 place) -> fuzz::Verdict {
    const auto kind = in ? Shuffle::in : Shuffle::out;
    const auto n = index(cards);
    const auto shuffle = perfect_shuffle(n, kind);
    const auto order = shuffle_order(n, kind);
    if (cards % 2 != 0) {
        return holds(!shuffle && !order && !shuffles_to_place(n, 0), "accepted an odd deck");
    }
    const auto apply = [](const Indices& deck, const Indices& from) { return from | std::views::transform([&](Index i) { return deck[i]; }) | std::ranges::to<Indices>(); };
    const auto fresh = std::views::iota(Index{0}, n) | std::ranges::to<Indices>();
    // The halves alternate.
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t half = (i % 2 == 0) == in ? n / 2 : 0;
        if (shuffle->at(i) != half + i / 2) {
            return "shuffle";
        }
    }
    auto deck = *shuffle;
    u64 count = 1;
    for (; deck != fresh; ++count) {
        deck = apply(deck, *shuffle);
    }
    if (order != count) {
        return "order";
    }
    const auto way = shuffles_to_place(n, index(place));
    if (place >= cards) {
        return holds(!way, "accepted a place outside");
    }
    deck = fresh;
    for (const Shuffle s : *way) {
        const auto perfect_shuffle_result = perfect_shuffle(n, s);
        if (!perfect_shuffle_result) { return "perfect_shuffle gives an error"; }
        deck = apply(deck, *perfect_shuffle_result);
    }
    return holds(deck.at(index(place)) == 0, "the top card is elsewhere");
}
auto cycles(const List& raw, i64 start) -> fuzz::Verdict {
    const i64 n = std::ssize(raw);
    const auto f = [&](i64 x) { return raw[index(x)] % n; };
    std::map<i64, u64> seen;
    i64 x = start % n;
    for (u64 i = 0; seen.emplace(x, i).second; ++i) {
        x = f(x);
    }
    const u64 first = seen.at(x);
    const u64 length = seen.size() - first;
    u64 calls = 0;
    const auto counted = [&](i64 y) {
        ++calls;
        return f(y);
    };
    const auto floyd = floyd_cycle(start % n, counted);
    if (!floyd) { return "floyd_cycle gives an error"; }
    const bool floyd_count = floyd->evaluations == calls;
    calls = 0;
    const auto brent = brent_cycle(start % n, counted);
    if (!brent) { return "brent_cycle gives an error"; }
    const auto good = [&](const Cycle& c) { return c.start == first && c.length == length; };
    return holds(good(*floyd) && good(*brent) && floyd_count && brent->evaluations == calls &&
                     brent_cycle(start % n, f, brent->evaluations - 1).error_or(MathError::overflow) == MathError::not_converged, "cycle");
}

// ---- Squares -----------------------------------------------------------------------------------------

auto magic(i64 n) -> fuzz::Verdict {
    const auto square = magic_square(index(n));
    if (n == 0 || n == 2) {
        return holds(!square, "there is none");
    }
    auto broken = *square;
    if (n > 1) {
        std::swap(broken.front().front(), broken.back().front());
    }
    return holds(is_magic_square(*square) && square->size() == index(n) && (n == 1 || !is_magic_square(broken)), "not magic");
}
// Rows and columns of a magic square may be exchanged, but the diagonals suffer.
auto half_magic(i64 n, u64 seed) -> fuzz::Verdict {
    const auto square = magic_square(index(n));
    if (!square) { return "magic_square gives an error"; }
    const auto rows = shuffled_names(index(n), seed);
    const auto columns = shuffled_names(index(n), seed + 1);
    Square mixed = *square;
    u64 down = 0;
    u64 up = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (std::size_t j = 0; j < rows.size(); ++j) {
            mixed[i][j] = (*square)[rows[i]][columns[j]];
            down += i == j ? mixed[i][j] : 0;
            up += i + j + 1 == rows.size() ? mixed[i][j] : 0;
        }
    }
    const auto sum = static_cast<u64>(n * (n * n + 1) / 2);
    return holds(is_magic_square(mixed) == (down == sum && up == sum), "a diagonal is wrong");
}
// The square of a random isotope of the cyclic group, and after some intercalates have been turned.
auto latin_square(std::size_t n, u64 seed) -> Square {
    const auto rows = shuffled_names(n, seed);
    const auto columns = shuffled_names(n, seed + 1);
    const auto symbols = shuffled_names(n, seed + 2);
    Square s(n, std::vector<u64>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            s[i][j] = symbols[(rows[i] + columns[j]) % n];
        }
    }
    std::mt19937_64 engine(seed);
    for (int tries = 0; n > 1 && tries < 60; ++tries) {
        const auto a = engine() % n;
        const auto b = engine() % n;
        const auto c = engine() % n;
        const auto d = engine() % n;
        if (a != b && c != d && s[a][c] == s[b][d] && s[a][d] == s[b][c]) {
            std::swap(s[a][c], s[a][d]);
            std::swap(s[b][c], s[b][d]);
        }
    }
    return s;
}
// Cell by cell.
auto has_mate(const Square& s) -> bool {
    const std::size_t n = s.size();
    std::set<std::tuple<int, u64, u64>> used;
    const auto fill = [&](const auto& self, std::size_t cell) -> bool {
        if (cell == n * n) {
            return true;
        }
        const std::size_t i = cell / n;
        const std::size_t j = cell % n;
        for (u64 x = 0; x < n; ++x) {
            const std::array keys{std::tuple{0, u64{i}, x}, std::tuple{1, u64{j}, x}, std::tuple{2, s[i][j], x}};
            if (std::ranges::any_of(keys, [&](const auto& k) { return used.contains(k); }) || (i == 0 && x != j)) {
                continue;
            }
            used.insert_range(keys);
            if (self(self, cell + 1)) {
                return true;
            }
            std::ranges::for_each(keys, [&](const auto& k) { used.erase(k); });
        }
        return false;
    };
    return fill(fill, 0);
}
auto latin(i64 n, u64 seed) -> fuzz::Verdict {
    const auto s = latin_square(index(n), seed);
    if (!is_latin(s)) {
        return "Latin";
    }
    auto broken = s;
    if (n > 1) {
        broken.back().front() = (broken.back().front() + 1 + seed % static_cast<u64>(n - 1)) % static_cast<u64>(n);
        if (is_latin(broken) || are_orthogonal(broken, s) || orthogonal_mate(broken)) {
            return "accepted a broken square";
        }
        auto turned = s;  // each row is still right
        std::swap(turned.back().front(), turned.back().back());
        if (is_latin(turned)) {
            return "accepted broken columns";
        }
    }
    const auto mate = orthogonal_mate(s, 3000000);
    if (!mate) {
        return n < 7 ? "should be quick" : fuzz::skip();
    }
    if (n == 2 || n == 6) {
        return holds(!*mate, "a mate of order 2 or 6");
    }
    return holds(*mate ? are_orthogonal(s, **mate) == true : n > 5 || !has_mate(s), "mate");
}
auto odd_cyclic(i64 half) -> fuzz::Verdict {
    const std::size_t n = 2 * index(half) + 1;
    Square s(n, std::vector<u64>(n));
    Square t = s;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            s[i][j] = (i + j) % n;
            t[i][j] = (2 * i + j) % n;
        }
    }
    return holds(are_orthogonal(s, t) == true && are_orthogonal(s, s) == (n == 1) && (n > 7 || orthogonal_mate(s).transform([](const auto& mate) { return mate.has_value(); }).value_or(false)), "cyclic squares of odd order");
}
// Rows, columns and numbers of a square with a mate in any other order: there is still a mate.
auto mixed_up(i64 order, u64 seed) -> fuzz::Verdict {
    const auto squares = orthogonal_latin_squares(index(order));
    if (!squares) { return "orthogonal_latin_squares gives an error"; }
    std::mt19937_64 engine(seed);
    const auto some = [&] {
        Indices p = std::views::iota(Index{0}, index(order)) | std::ranges::to<Indices>();
        std::ranges::shuffle(p, engine);
        return p;
    };
    const auto rows = some();
    const auto columns = some();
    const auto names = some();
    Square s = squares->front();
    for (std::size_t i = 0; i < s.size(); ++i) {
        for (std::size_t j = 0; j < s.size(); ++j) {
            s[i][j] = names.at(squares->front().at(rows[i]).at(columns[j]));
        }
    }
    const auto mate = orthogonal_mate(s);
    return holds(mate && *mate && are_orthogonal(s, **mate) == true, "the mate is lost");
}
// Arguments of any size.
auto any_size(u64 a, u64 b, const Indices& raw) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto m = static_cast<std::size_t>(b);
    const std::size_t quick = n > 1000 ? n | std::size_t{1} << 40 : n;
    const bool good = n <= 1000;
    if (josephus_order(quick, b).has_value() != (good && b > 0)) {
        return "josephus_order";
    }
    if (const auto last = josephus_survivor(a >> 2, b % 1000); last && *last >= a >> 2) {
        return "josephus_survivor";
    }
    static_cast<void>(josephus_survivor(quick, b % 5000));
    for (const Shuffle kind : {Shuffle::in, Shuffle::out}) {
        if (perfect_shuffle(quick, kind).has_value() != (good && n % 2 == 0) || shuffle_order(quick, kind).has_value() != (good && n % 2 == 0)) {
            return "decks";
        }
    }
    const auto shuffles = shuffles_to_place(n, m);
    if (shuffles.has_value() != (n % 2 == 0 && m < n)) {
        return "shuffles_to_place";
    }
    if (magic_square(quick).has_value() != (good && n != 2 && n != 0) && n < 100) {
        return "magic_square";
    }
    if (BuddyPool::make(n).has_value() != (n <= 40)) {
        return "BuddyPool::make";
    }
    auto buddies = BuddyPool::make(6);
    if (!buddies) { return "make gives an error"; }
    if (buddies->allocate(n).has_value() != (n > 0 && n <= 64) || buddies->release(m).has_value() != (m == 0 && n > 0 && n <= 64)) {
        return "BuddyPool";
    }
    for (const FitPolicy policy : {FitPolicy::first_fit, FitPolicy::next_fit, FitPolicy::best_fit, FitPolicy::worst_fit}) {
        FitPool pool(n, policy);
        if (pool.allocate(m).has_value() != (m > 0 && m <= n) || pool.in_use() != (m > 0 && m <= n ? m : 0) || !pool.valid()) {
            return "FitPool";
        }
        static_cast<void>(pool.allocate(n - m));
        static_cast<void>(pool.release(m));
        if (!pool.valid()) {
            return "FitPool after another one";
        }
    }
    // Links, edges, digits and entries that lead anywhere.
    BinaryTree tree{.left = std::vector<Link>(raw.begin(), raw.end()), .right = std::vector<Link>(raw.size()), .root = n};
    static_cast<void>(is_tree(tree));
    static_cast<void>(level_order(tree));
    static_cast<void>(to_forest(tree));
    static_cast<void>(tree_from_orders(raw, raw));
    const Forest forest{.roots = raw, .children = {raw, {}}};
    static_cast<void>(to_binary_tree(forest));
    static_cast<void>(postorder(forest));
    static_cast<void>(forest_isomorphism(forest, forest));
    const Edges edges{{n, m}};
    if (free_tree_isomorphism(n, edges, edges) || free_tree_isomorphism(2, edges, edges).has_value() != (n < 2 && m < 2 && n != m)) {
        return "free_tree_isomorphism";
    }
    auto threads = ThreadedTree::from(BinaryTree{});
    if (!threads) { return "from gives an error"; }
    if (!threads->insert_left(n) || threads->next(m).has_value() != (m == 0) || threads->previous(m).has_value() != (m == 0) || threads->insert_right(m).has_value() != (m == 0)) {
        return "ThreadedTree";
    }
    const std::vector<u64> weights(raw.begin(), raw.end());
    const auto code = huffman_code(weights, m);
    if (code && (m < 2 || weights.empty() || code->words.size() != weights.size())) {
        return "huffman_code";
    }
    static_cast<void>(decode({.words = {raw, {n}}}, Indices{n, m}));
    static_cast<void>(encode({.words = {raw}}, Indices{n}));
    if (orthogonal_latin_squares(n | 129)) {
        return "orthogonal_latin_squares";
    }
    const Square strange{{a, b}, weights};
    static_cast<void>(is_magic_square(strange));
    return holds(!is_latin(strange) || std::max(a, b) == 1, "is_latin");
}
auto families(i64 q) -> fuzz::Verdict {
    const auto squares = orthogonal_latin_squares(index(q));
    i64 rest = q;
    for (i64 p = 2; p <= q && rest == q; ++p) {
        while (rest % p == 0) {
            rest /= p;
        }
    }
    if (q < 2 || rest != 1) {
        return holds(!squares, "not a prime power");
    }
    if (squares->size() != index(q) - 1) {
        return "number of squares";
    }
    for (std::size_t i = 0; i < squares->size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (are_orthogonal(squares->at(i), squares->at(j)) != true) {
                return "not orthogonal";
            }
        }
    }
    return holds(std::ranges::all_of(*squares, is_latin), "not Latin");
}

}  // namespace

auto main() -> int {
    const auto word = fuzz::Arbitrary<u64>::make();
    const auto coin = fuzz::Arbitrary<bool>::make();
    const auto raw = fuzz::vectors_of(fuzz::integers(0, 100000), 0, 25);
    const auto few = fuzz::vectors_of(fuzz::integers(0, 100000), 0, 6);
    const auto small = fuzz::integers(-1, 4);
    const auto size = fuzz::mixed(fuzz::mapped(word, [](u64 x) { return static_cast<Index>(x); }), fuzz::mapped(fuzz::integers(0, 70), [](i64 x) { return static_cast<Index>(x); }), 0.5);
    return fuzz::Suite("fuzz: nimblecas.classic_algorithms", 600)
        .function("is_tree", broken_trees, fuzz::vectors_of(small, 0, 4), fuzz::vectors_of(small, 0, 4), small)
        .function("preorder", traversals, raw)
        .function("inorder", traversals, raw)
        .function("postorder", traversals, raw)
        .function("level_order", traversals, raw)
        .function("tree_from_orders", two_orders, fuzz::vectors_of(fuzz::integers(0, 3), 0, 4), fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .function("same_shape", shapes, few, few, word)
        .law("ThreadedTree", threads, raw, few)
        .function("to_binary_tree", correspondence, fuzz::vectors_of(fuzz::integers(0, 100000), 1, 25))
        .function("to_forest", correspondence, fuzz::vectors_of(fuzz::integers(0, 3), 1, 25))
        .function("forest_isomorphism", isomorphic_forests, fuzz::vectors_of(fuzz::integers(0, 99), 0, 6), fuzz::vectors_of(fuzz::integers(0, 99), 0, 6), word)
        .function("free_tree_isomorphism", isomorphic_trees, fuzz::vectors_of(fuzz::integers(0, 99), 0, 5), fuzz::vectors_of(fuzz::integers(0, 99), 0, 5), word)
        .law("any_edges", any_edges, fuzz::integers(0, 5), fuzz::mapped(fuzz::vectors_of(fuzz::integers(0, 29), 0, 5), [](const List& x) {
                 return x | std::views::transform([](i64 e) { return std::pair{e / 5, e % 5}; }) | std::ranges::to<std::vector<std::pair<i64, i64>>>();
             }))
        .function("huffman_code", huffman, fuzz::vectors_of(fuzz::integers(0, 20), 0, 9), fuzz::integers(1, 5), raw)
        .function("encode", huffman, fuzz::vectors_of(fuzz::integers(0, 1000000), 0, 40), fuzz::integers(2, 9), raw)
        .function("decode", decoding, fuzz::vectors_of(fuzz::vectors_of(fuzz::integers(0, 2), 0, 3), 0, 4), fuzz::vectors_of(fuzz::integers(0, 2), 0, 8))
        .law("FitPool", fits, fuzz::vectors_of(fuzz::integers(0, 100000), 0, 60), fuzz::integers(0, 80), fuzz::integers(0, 3))
        .law("BuddyPool", buddies, fuzz::vectors_of(fuzz::integers(0, 100000), 0, 50), fuzz::integers(0, 6))
        .function("josephus_order", josephus, fuzz::integers(0, 70), fuzz::integers(0, 200))
        .function("josephus_survivor", josephus, fuzz::integers(0, 200), fuzz::integers(0, 9))
        .function("perfect_shuffle", decks, fuzz::integers(0, 70), coin, fuzz::integers(0, 70))
        .function("shuffle_order", decks, fuzz::integers(0, 200), coin, fuzz::integers(0, 200))
        .function("shuffles_to_place", decks, fuzz::integers(0, 40), coin, fuzz::integers(0, 40))
        .function("floyd_cycle", cycles, fuzz::vectors_of(fuzz::integers(0, 100000), 1, 60), fuzz::integers(0, 1000))
        .function("brent_cycle", cycles, fuzz::vectors_of(fuzz::integers(0, 100000), 1, 9), fuzz::integers(0, 1000))
        .function("magic_square", magic, fuzz::integers(0, 40))
        .function("is_magic_square", magic, fuzz::integers(0, 12))
        .law("half_magic", half_magic, fuzz::integers(3, 5), word)
        .function("is_latin", latin, fuzz::integers(0, 7), word)
        .function("orthogonal_mate", latin, fuzz::integers(3, 6), word)
        .function("are_orthogonal", odd_cyclic, fuzz::integers(0, 12))
        .function("orthogonal_latin_squares", families, fuzz::integers(0, 13))
        .law("mixed_up", mixed_up, fuzz::one_of(std::vector<i64>{3, 4, 5, 7}), word)
        .law("any_size", any_size, size, size, fuzz::vectors_of(size, 0, 4))
        .run();
}
