// Planned trees, digital trees, disjoint sets, prefix sums and the analysis of hashing.
// @author Olumuyiwa Oluwasanmi

module nimblecas.search_structures;

import std;
import nimblecas.core;

namespace nimblecas::structures {

namespace {

constexpr std::size_t kNil = detail::kNil;
constexpr std::uint64_t kMost = std::numeric_limits<std::uint64_t>::max();

auto checked_sum(std::uint64_t a, std::uint64_t b) -> Result<std::uint64_t> {
    return a > kMost - b ? make_error<std::uint64_t>(MathError::overflow) : Result<std::uint64_t>{a + b};
}
auto checked_total(std::span<const std::uint64_t> values) -> Result<std::uint64_t> {
    Result<std::uint64_t> total = 0;
    for (const std::uint64_t v : values) {
        total = total.and_then([v](std::uint64_t t) { return checked_sum(t, v); });
    }
    return total;
}

auto byte(char c) -> unsigned char { return static_cast<unsigned char>(c); }

}  // namespace

auto interpolation_search(std::span<const std::int64_t> sorted, std::int64_t value) -> Search {
    Search state;
    std::size_t low = 0;
    std::size_t high = sorted.size();
    for (bool halve = false; low < high; halve = !halve) {
        std::size_t probe = low + (high - low) / 2;
        const std::int64_t least = sorted[low];
        const std::int64_t most = sorted.first(high).back();
        if (!halve && least < most && value >= least && value <= most) {
            // The estimate only chooses where to look, so rounding costs a probe at worst.
            const auto above = [&](std::int64_t x) {  // exact, and not 0 for the greatest one
                return static_cast<double>(static_cast<std::uint64_t>(x) - static_cast<std::uint64_t>(least));
            };
            const double part = above(value) / above(most);
            const auto reach = static_cast<double>(high - low - 1);
            probe = std::min(high - 1, low + static_cast<std::size_t>(std::clamp(part, 0.0, 1.0) * reach));
        }
        ++state.probes;
        if (sorted[probe] == value) {
            state.position = probe;
            break;
        }
        (value < sorted[probe] ? high : low) = value < sorted[probe] ? probe : probe + 1;
    }
    return state;
}

// ---- Trees for known frequencies -------------------------------------------------------------

auto optimal_search_tree(std::span<const std::uint64_t> hits, std::span<const std::uint64_t> misses)
    -> Result<PlannedTree> {
    const std::size_t n = hits.size();
    if (misses.size() != n + 1) {
        return make_error<PlannedTree>(MathError::domain_error);
    }
    if (n > 5000) {
        return make_error<PlannedTree>(MathError::overflow);
    }
    // No cost exceeds the whole weight times n, so one check covers every sum below.
    const auto whole = checked_total(hits).and_then([&](std::uint64_t h) {
        return checked_total(misses).and_then([h](std::uint64_t m) { return checked_sum(h, m); });
    });
    if (!whole || (n > 0 && *whole > kMost / (n + 1))) {
        return make_error<PlannedTree>(MathError::overflow);
    }
    // Row i, entry d: the tree for keys i .. i+d-1.
    struct Best {
        std::uint64_t cost = 0;
        std::uint64_t weight = 0;
        std::size_t root = 0;
    };
    std::vector<std::vector<Best>> table(n + 1);
    for (std::size_t i = 0; i <= n; ++i) {
        table[i].reserve(n + 1 - i);
        table[i].push_back({.cost = 0, .weight = misses[i], .root = i});
    }
    for (std::size_t d = 1; d <= n; ++d) {
        for (std::size_t i = 0; i + d <= n; ++i) {
            const std::uint64_t weight = table[i].back().weight + hits.subspan(i + d - 1).front() +
                                         misses.subspan(i + d).front();
            // The root moves monotonically with the ends of the interval, so the trees one key
            // shorter bound it; the bounds of a diagonal add up to O(n).
            const std::size_t from = d == 1 ? i : table[i].back().root;
            const std::size_t to = d == 1 ? i : table.at(i + 1).at(d - 1).root;
            Best best{.cost = kMost, .weight = weight, .root = from};
            for (std::size_t r = from; r <= to; ++r) {
                const std::uint64_t cost =
                    table[i].at(r - i).cost + table.at(r + 1).at(i + d - r - 1).cost;
                if (cost < best.cost) {
                    best.cost = cost;
                    best.root = r;
                }
            }
            best.cost += weight;
            table[i].push_back(best);
        }
    }
    PlannedTree tree{.root = std::nullopt, .nodes = std::vector<PlannedTree::Children>(n),
                     .cost = table.front().back().cost};
    const auto build = [&](const auto& self, std::size_t i, std::size_t d) -> std::optional<std::size_t> {
        if (d == 0) {
            return std::nullopt;
        }
        const std::size_t r = table.at(i).at(d).root;
        tree.nodes.at(r) = {.left = self(self, i, r - i), .right = self(self, r + 1, i + d - r - 1)};
        return r;
    };
    tree.root = build(build, 0, n);
    return tree;
}

auto alphabetic_tree(std::span<const std::uint64_t> weights) -> Result<AlphabeticTree> {
    if (weights.empty()) {
        return make_error<AlphabeticTree>(MathError::domain_error);
    }
    if (const auto total = checked_total(weights); !total || *total == kMost) {
        return make_error<AlphabeticTree>(MathError::overflow);
    }
    struct Node {
        std::size_t left = kNil;
        std::size_t right = kNil;
    };
    std::vector<Node> nodes(weights.size());
    std::vector<std::pair<std::uint64_t, std::size_t>> list;  // weight, node
    for (std::size_t i = 0; i < weights.size(); ++i) {
        list.emplace_back(weights[i], i);
    }
    Result<std::uint64_t> cost = 0;
    while (list.size() > 1) {
        // The first two neighbours x, y that are followed by z >= x, with infinity at the end.
        auto x = list.begin();
        while (x + 2 != list.end() && x->first > (x + 2)->first) {
            ++x;
        }
        const std::uint64_t sum = x->first + (x + 1)->first;
        cost = cost.and_then([sum](std::uint64_t c) { return checked_sum(c, sum); });
        nodes.push_back({.left = x->second, .right = (x + 1)->second});
        const auto rest = list.erase(x, x + 2);
        // It goes back behind the last earlier weight that is not less than it.
        auto place = rest;
        while (place != list.begin() && std::prev(place)->first < sum) {
            --place;
        }
        list.insert(place, {sum, nodes.size() - 1});
    }
    // The depths in this tree are those of a tree with the leaves in their given order.
    std::vector<std::size_t> depth(nodes.size());
    for (std::size_t i = nodes.size(); i-- > weights.size();) {
        depth.at(nodes[i].left) = depth[i] + 1;
        depth.at(nodes[i].right) = depth[i] + 1;
    }
    depth.resize(weights.size());
    return cost.transform([&](std::uint64_t c) {
        return AlphabeticTree{.levels = std::move(depth), .cost = c};
    });
}

// ---- Trie ------------------------------------------------------------------------------------

auto Trie::with_root() -> detail::Pool<Node> {
    detail::Pool<Node> nodes;
    static_cast<void>(nodes.make({}));
    return nodes;
}

auto Trie::walk(std::string_view key) const -> std::size_t {
    std::size_t at = 0;
    for (const char c : key) {
        const auto child = nodes_[at].children.find(byte(c));
        if (child == nodes_[at].children.end()) {
            return kNil;
        }
        at = child->second;
    }
    return at;
}

auto Trie::insert(std::string_view key) -> bool {
    std::size_t at = 0;
    for (const char c : key) {
        const auto child = nodes_[at].children.find(byte(c));
        if (child != nodes_[at].children.end()) {
            at = child->second;
            continue;
        }
        const std::size_t made = nodes_.make({});
        nodes_[at].children.emplace(byte(c), made);
        at = made;
    }
    const bool fresh = !std::exchange(nodes_[at].ends, true);
    count_ += fresh ? 1 : 0;
    return fresh;
}

auto Trie::erase(std::string_view key) -> bool {
    std::vector<std::size_t> path{0};
    for (const char c : key) {
        const auto& children = nodes_[path.back()].children;
        const auto child = children.find(byte(c));
        if (child == children.end()) {
            return false;
        }
        path.push_back(child->second);
    }
    if (!std::exchange(nodes_[path.back()].ends, false)) {
        return false;
    }
    --count_;
    // Prefixes of no other key go.
    for (const char c : key | std::views::reverse) {
        const std::size_t at = path.back();
        path.pop_back();
        if (nodes_[at].ends || !nodes_[at].children.empty()) {
            break;
        }
        nodes_[path.back()].children.erase(byte(c));
        nodes_.release(at);
    }
    return true;
}

auto Trie::contains(std::string_view key) const -> bool {
    const std::size_t at = walk(key);
    return at != kNil && nodes_[at].ends;
}

auto Trie::with_prefix(std::string_view prefix) const -> std::vector<std::string> {
    std::vector<std::string> out;
    const std::size_t start = walk(prefix);
    if (start == kNil) {
        return out;
    }
    // Depth first with the children pushed from the last to the first, so that they come in order.
    std::vector<std::pair<std::size_t, std::string>> todo{{start, std::string{prefix}}};
    while (!todo.empty()) {
        const auto [at, key] = std::move(todo.back());
        todo.pop_back();
        if (nodes_[at].ends) {
            out.push_back(key);
        }
        for (const auto& [b, child] : nodes_[at].children | std::views::reverse) {
            todo.emplace_back(child, key + static_cast<char>(b));
        }
    }
    return out;
}

auto Trie::longest_prefix_of(std::string_view text) const -> std::optional<std::string> {
    std::optional<std::string> best;
    std::size_t at = 0;
    for (std::size_t length = 0;; ++length) {
        if (nodes_[at].ends) {
            best = text.substr(0, length);
        }
        if (length == text.size()) {
            return best;
        }
        const auto child = nodes_[at].children.find(byte(text[length]));
        if (child == nodes_[at].children.end()) {
            return best;
        }
        at = child->second;
    }
}

auto Trie::valid() const -> bool {
    std::size_t seen = 0;
    std::size_t ends = 0;
    std::vector<std::size_t> todo{0};
    while (!todo.empty()) {
        const std::size_t at = todo.back();
        todo.pop_back();
        ++seen;
        ends += nodes_[at].ends ? 1 : 0;
        if (at != 0 && !nodes_[at].ends && nodes_[at].children.empty()) {
            return false;  // a prefix of no key
        }
        todo.append_range(nodes_[at].children | std::views::values);
    }
    return seen == nodes_.in_use() && ends == count_;
}

// ---- Patricia --------------------------------------------------------------------------------

namespace {

// A key as an endless row of bits: 1 and the eight bits of each byte, then zeros. No key is a
// prefix of another in this form, and its order is the order of the keys.
auto key_bit(std::string_view key, std::size_t bit) -> bool {
    const std::size_t index = bit / 9;
    if (index >= key.size()) {
        return false;
    }
    return bit % 9 == 0 || ((byte(key[index]) >> (8 - bit % 9)) & 1U) != 0;
}
// The first bit where two different keys differ.
auto first_difference(std::string_view a, std::string_view b) -> std::size_t {
    const auto [i, j] = std::ranges::mismatch(a, b);
    std::size_t bit = static_cast<std::size_t>(i - a.begin()) * 9;
    while (key_bit(a, bit) == key_bit(b, bit)) {
        ++bit;
    }
    return bit;
}

}  // namespace

// The leaf reached by looking only at the bits that the branches name: the key itself if it is in
// the tree, otherwise one that shares the longest prefix with it.
auto PatriciaTree::closest(std::string_view key) const -> std::size_t {
    std::size_t at = root_;
    while (!leaf(at)) {
        at = key_bit(key, nodes_[at].bit) ? nodes_[at].one : nodes_[at].zero;
    }
    return at;
}

auto PatriciaTree::insert(std::string_view key) -> bool {
    if (root_ == kNil) {
        root_ = nodes_.make({.key = std::string{key}});
        count_ = 1;
        return true;
    }
    const std::size_t near = closest(key);
    if (nodes_[near].key == key) {
        return false;
    }
    const std::size_t bit = first_difference(nodes_[near].key, key);
    // The new branch goes above the first node that asks about a later bit.
    std::size_t above = kNil;
    std::size_t at = root_;
    while (!leaf(at) && nodes_[at].bit < bit) {
        above = at;
        at = key_bit(key, nodes_[at].bit) ? nodes_[at].one : nodes_[at].zero;
    }
    const std::size_t made = nodes_.make({.key = std::string{key}});
    const bool is_one = key_bit(key, bit);
    const std::size_t branch =
        nodes_.make({.key = {}, .bit = bit, .zero = is_one ? at : made, .one = is_one ? made : at});
    if (above == kNil) {
        root_ = branch;
    } else {
        (key_bit(key, nodes_[above].bit) ? nodes_[above].one : nodes_[above].zero) = branch;
    }
    ++count_;
    return true;
}

auto PatriciaTree::erase(std::string_view key) -> bool {
    if (!contains(key)) {
        return false;
    }
    std::size_t grandparent = kNil;
    std::size_t parent = kNil;
    std::size_t at = root_;
    while (!leaf(at)) {
        grandparent = std::exchange(parent, at);
        at = key_bit(key, nodes_[at].bit) ? nodes_[at].one : nodes_[at].zero;
    }
    if (parent == kNil) {
        root_ = kNil;
    } else {
        // The other side takes the place of the branch.
        const std::size_t other = nodes_[parent].zero == at ? nodes_[parent].one : nodes_[parent].zero;
        if (grandparent == kNil) {
            root_ = other;
        } else {
            (nodes_[grandparent].zero == parent ? nodes_[grandparent].zero : nodes_[grandparent].one) = other;
        }
        nodes_.release(parent);
    }
    nodes_.release(at);
    --count_;
    return true;
}

auto PatriciaTree::contains(std::string_view key) const -> bool {
    return root_ != kNil && nodes_[closest(key)].key == key;
}

auto PatriciaTree::collect(std::size_t start, std::vector<std::string>& out) const -> void {
    std::vector<std::size_t> todo{start};
    while (!todo.empty()) {
        const std::size_t at = todo.back();
        todo.pop_back();
        if (leaf(at)) {
            out.push_back(nodes_[at].key);
        } else {
            todo.push_back(nodes_[at].one);
            todo.push_back(nodes_[at].zero);
        }
    }
}

auto PatriciaTree::elements() const -> std::vector<std::string> {
    std::vector<std::string> out;
    if (root_ != kNil) {
        collect(root_, out);
    }
    return out;
}

auto PatriciaTree::with_prefix(std::string_view prefix) const -> std::vector<std::string> {
    std::vector<std::string> out;
    if (root_ == kNil) {
        return out;
    }
    std::size_t at = root_;
    while (!leaf(at) && nodes_[at].bit < 9 * prefix.size()) {
        at = key_bit(prefix, nodes_[at].bit) ? nodes_[at].one : nodes_[at].zero;
    }
    // The keys below agree on every bit before the next branch, so one of them speaks for all.
    if (nodes_[closest(prefix)].key.starts_with(prefix)) {
        collect(at, out);
    }
    return out;
}

auto PatriciaTree::valid() const -> bool {
    const auto keys = elements();
    if (keys.size() != count_ || nodes_.in_use() != (count_ == 0 ? 0 : 2 * count_ - 1) ||
        std::ranges::adjacent_find(keys, std::ranges::greater_equal{}) != keys.end()) {
        return false;
    }
    // Each branch asks about a later bit than the one above, and its sides answer differently.
    std::vector<std::size_t> todo;
    if (root_ != kNil) {
        todo.push_back(root_);
    }
    while (!todo.empty()) {
        const std::size_t at = todo.back();
        todo.pop_back();
        if (leaf(at)) {
            continue;
        }
        const std::size_t bit = nodes_[at].bit;
        for (const auto& [child, side] : {std::pair{nodes_[at].zero, false}, std::pair{nodes_[at].one, true}}) {
            if (!leaf(child) && nodes_[child].bit <= bit) {
                return false;
            }
            std::vector<std::string> below;
            collect(child, below);
            if (std::ranges::any_of(below, [&](const std::string& k) { return key_bit(k, bit) != side; })) {
                return false;
            }
            todo.push_back(child);
        }
    }
    return true;
}

// ---- Ternary search tree ---------------------------------------------------------------------

auto TernarySearchTree::link(std::size_t at, Side side) -> std::size_t& {
    if (at == kNil) {
        return root_;
    }
    Node& node = nodes_[at];
    return side == Side::less ? node.less : side == Side::equal ? node.equal : node.greater;
}

auto TernarySearchTree::insert(std::string_view key) -> bool {
    if (key.empty()) {
        const bool fresh = !std::exchange(empty_key_, true);
        count_ += fresh ? 1 : 0;
        return fresh;
    }
    std::size_t above = kNil;
    Side side = Side::equal;
    while (true) {
        const unsigned char b = byte(key.front());
        if (link(above, side) == kNil) {
            const std::size_t made = nodes_.make({.byte = b});  // may move the nodes
            link(above, side) = made;
        }
        above = link(above, side);
        Node& node = nodes_[above];
        if (b != node.byte) {
            side = b < node.byte ? Side::less : Side::greater;
        } else if (key.size() > 1) {
            side = Side::equal;
            key.remove_prefix(1);
        } else {
            const bool fresh = !std::exchange(node.ends, true);
            count_ += fresh ? 1 : 0;
            return fresh;
        }
    }
}

auto TernarySearchTree::erase(std::string_view key) -> bool {
    if (!contains(key)) {
        return false;
    }
    --count_;
    if (key.empty()) {
        empty_key_ = false;
        return true;
    }
    std::vector<std::pair<std::size_t, Side>> path{{kNil, Side::equal}};  // the links that lead to the key
    while (true) {
        const std::size_t at = link(path.back().first, path.back().second);
        Node& node = nodes_[at];
        const unsigned char b = byte(key.front());
        if (b == node.byte && key.size() == 1) {
            node.ends = false;
            break;
        }
        path.emplace_back(at, b < node.byte ? Side::less : b > node.byte ? Side::greater : Side::equal);
        key.remove_prefix(b == node.byte ? 1 : 0);
    }
    // Upwards, as long as no key goes through the node any more: one side goes below the other.
    for (const auto& [above, side] : path | std::views::reverse) {
        std::size_t& to = link(above, side);
        const Node node = nodes_[to];
        if (node.ends || node.equal != kNil) {
            break;
        }
        nodes_.release(to);
        to = node.less == kNil ? node.greater : node.less;
        if (node.less != kNil) {
            std::size_t last = node.less;
            while (nodes_[last].greater != kNil) {
                last = nodes_[last].greater;
            }
            nodes_[last].greater = node.greater;
        }
    }
    return true;
}

auto TernarySearchTree::contains(std::string_view key) const -> bool {
    if (key.empty()) {
        return empty_key_;
    }
    std::size_t at = root_;
    while (at != kNil) {
        const Node& node = nodes_[at];
        const unsigned char b = byte(key.front());
        if (b < node.byte) {
            at = node.less;
        } else if (b > node.byte) {
            at = node.greater;
        } else if (key.size() == 1) {
            return node.ends;
        } else {
            key.remove_prefix(1);
            at = node.equal;
        }
    }
    return false;
}

auto TernarySearchTree::keys(std::optional<std::string_view> pattern) const -> std::vector<std::string> {
    std::vector<std::string> out;
    if (empty_key_ && (!pattern || pattern->empty())) {
        out.emplace_back();
    }
    // In order: the lesser bytes, the keys through this node, the greater bytes.
    struct Visit {
        std::size_t at;
        std::size_t depth;  // the length of the prefix above
        Side next = Side::less;
    };
    std::vector<Visit> path;
    const auto enter = [&](std::size_t at, std::size_t depth) {
        if (at != kNil && (!pattern || depth < pattern->size())) {
            path.push_back({.at = at, .depth = depth});
        }
    };
    enter(root_, 0);
    std::string prefix;
    while (!path.empty()) {
        const auto [at, depth, turn] = path.back();
        const Node& node = nodes_[at];
        const std::optional<unsigned char> wanted =
            pattern.and_then([&](std::string_view p) { return p[depth] == '?' ? std::nullopt : std::optional{byte(p[depth])}; });
        prefix.resize(depth);
        switch (turn) {
            case Side::less:
                path.back().next = Side::equal;
                if (!wanted || *wanted < node.byte) {
                    enter(node.less, depth);
                }
                break;
            case Side::equal:
                path.back().next = Side::greater;
                if (!wanted || *wanted == node.byte) {
                    prefix.push_back(static_cast<char>(node.byte));
                    if (node.ends && (!pattern || prefix.size() == pattern->size())) {
                        out.push_back(prefix);
                    }
                    enter(node.equal, depth + 1);
                }
                break;
            case Side::greater:
                path.pop_back();
                if (!wanted || *wanted > node.byte) {
                    enter(node.greater, depth);
                }
                break;
        }
    }
    return out;
}

auto TernarySearchTree::elements() const -> std::vector<std::string> { return keys(std::nullopt); }
auto TernarySearchTree::matching(std::string_view pattern) const -> std::vector<std::string> { return keys(pattern); }

auto TernarySearchTree::valid() const -> bool {
    // Bytes of siblings lie strictly between the bounds; no node is without a key.
    struct Visit {
        std::size_t at;
        int low;
        int high;
    };
    std::size_t seen = 0;
    std::vector<Visit> todo{{.at = root_, .low = -1, .high = 256}};
    while (!todo.empty()) {
        const auto [at, low, high] = todo.back();
        todo.pop_back();
        if (at == kNil) {
            continue;
        }
        ++seen;
        const Node& node = nodes_[at];
        const int b = node.byte;
        if (b <= low || b >= high || (!node.ends && node.equal == kNil)) {
            return false;
        }
        todo.push_back({.at = node.less, .low = low, .high = b});
        todo.push_back({.at = node.greater, .low = b, .high = high});
        todo.push_back({.at = node.equal, .low = -1, .high = 256});
    }
    return seen == nodes_.in_use() && elements().size() == count_;
}

auto DigitalSearchTree::insert(std::uint64_t key) -> bool {
    std::size_t above = detail::kNil;
    std::size_t at = root_;
    std::size_t depth = 0;
    for (; at != detail::kNil; ++depth) {
        if (nodes_[at].key == key) {
            return false;
        }
        above = std::exchange(at, nodes_[at].below.at(side(key, depth)));
    }
    const std::size_t made = nodes_.make({.key = key});
    (above == detail::kNil ? root_ : nodes_[above].below.at(side(key, depth - 1))) = made;
    return true;
}
auto DigitalSearchTree::erase(std::uint64_t key) -> bool {
    std::size_t above = detail::kNil;
    std::size_t at = root_;
    std::size_t turn = 0;
    for (std::size_t depth = 0; at != detail::kNil && nodes_[at].key != key; ++depth) {
        turn = side(key, depth);
        above = std::exchange(at, nodes_[at].below.at(turn));
    }
    if (at == detail::kNil) {
        return false;
    }
    // Any leaf below may take its place: it agrees with the path as far as here.
    std::size_t leaf = at;
    while (true) {
        const auto [zero, one] = nodes_[leaf].below;
        if (zero == detail::kNil && one == detail::kNil) {
            break;
        }
        turn = zero == detail::kNil ? 1 : 0;
        above = std::exchange(leaf, turn == 0 ? zero : one);
    }
    nodes_[at].key = nodes_[leaf].key;
    (above == detail::kNil ? root_ : nodes_[above].below.at(turn)) = detail::kNil;
    nodes_.release(leaf);
    return true;
}
auto DigitalSearchTree::contains(std::uint64_t key) const -> bool {
    std::size_t at = root_;
    for (std::size_t depth = 0; at != detail::kNil && nodes_[at].key != key; ++depth) {
        at = nodes_[at].below.at(side(key, depth));
    }
    return at != detail::kNil;
}
auto DigitalSearchTree::probes(std::uint64_t key) const -> std::size_t {
    std::size_t looked = 0;
    for (std::size_t at = root_; at != detail::kNil; at = nodes_[at].below.at(side(key, looked - 1))) {
        ++looked;
        if (nodes_[at].key == key) {
            break;
        }
    }
    return looked;
}
auto DigitalSearchTree::elements() const -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> out;
    std::vector<std::size_t> todo{root_};
    while (!todo.empty()) {
        const std::size_t at = todo.back();
        todo.pop_back();
        if (at != detail::kNil) {
            out.push_back(nodes_[at].key);
            todo.append_range(nodes_[at].below);
        }
    }
    std::ranges::sort(out);
    return out;
}
auto DigitalSearchTree::valid() const -> bool {
    // Every key is found, and there are as many different ones as nodes.
    const auto all = elements();
    return all.size() == size() && std::ranges::adjacent_find(all) == all.end() && std::ranges::all_of(all, [&](std::uint64_t k) { return contains(k); });
}

// ---- Costs of hashing ------------------------------------------------------------------------

auto linear_probing_cost(double load) -> Result<ProbeCost> {
    if (!(load >= 0 && load < 1)) {
        return make_error<ProbeCost>(MathError::domain_error);
    }
    const double r = 1 / (1 - load);
    return ProbeCost{.hit = (1 + r) / 2, .miss = (1 + r * r) / 2};
}

auto double_hashing_cost(double load) -> Result<ProbeCost> {
    if (!(load >= 0 && load < 1)) {
        return make_error<ProbeCost>(MathError::domain_error);
    }
    // The quotient of a tiny load can round to just below 1.
    const double hit = load == 0 ? 1 : std::max(1.0, -std::log1p(-load) / load);
    return ProbeCost{.hit = hit, .miss = 1 / (1 - load)};
}

auto bloom_plan(std::size_t keys, double rate) -> Result<BloomPlan> {
    if (!(rate > 0 && rate < 1)) {
        return make_error<BloomPlan>(MathError::domain_error);
    }
    // With k hash functions the rate is met from 1 / (1 - (1 - rate^(1/k))^(1/(k keys))) bits on, which
    // is least at one of the two whole numbers next to k = lg(1 / rate).
    const std::size_t inserted = std::max<std::size_t>(keys, 1);
    const double best = -std::log2(rate);
    BloomPlan plan;
    for (const double hashes : {std::max(1.0, std::floor(best)), std::max(1.0, std::ceil(best))}) {
        const double clear = std::log1p(-std::pow(rate, 1 / hashes)) / (hashes * static_cast<double>(inserted));
        const double needed = std::max(2.0, std::ceil(-1 / std::expm1(clear)));
        // Where std::size_t has 32 bits it is the narrower limit.
        if (needed > std::min(std::ldexp(1.0, 40), static_cast<double>(std::numeric_limits<std::size_t>::max()))) {
            return make_error<BloomPlan>(MathError::overflow);
        }
        BloomPlan next{.bits = static_cast<std::size_t>(needed), .hashes = static_cast<std::size_t>(hashes)};
        // Rounding can have led one too far.
        const BloomPlan less{.bits = next.bits - 1, .hashes = next.hashes};
        if (less.bits > 1 && bloom_error_rate(less, inserted).transform([&](double r) { return r <= rate; }).value_or(false)) {
            next = less;
        }
        if (plan.bits == 0 || next.bits < plan.bits) {
            plan = next;
        }
    }
    return plan;
}

auto bloom_error_rate(const BloomPlan& plan, std::size_t keys) -> Result<double> {
    if (plan.bits == 0 || plan.hashes == 0) {
        return make_error<double>(MathError::domain_error);
    }
    const double throws = static_cast<double>(plan.hashes) * static_cast<double>(keys);
    // One bit is always the same bit, and log1p(-1) is not finite.
    const double set = plan.bits == 1 ? (keys > 0 ? 1.0 : 0.0)
                                      : -std::expm1(throws * std::log1p(-1 / static_cast<double>(plan.bits)));
    return std::pow(set, static_cast<double>(plan.hashes));
}

auto bloom_error_rate_exact(const BloomPlan& plan, std::size_t keys) -> Result<double> {
    constexpr std::size_t kMaxSteps = 100'000'000;
    if (plan.bits == 0 || plan.hashes == 0) {
        return make_error<double>(MathError::domain_error);
    }
    if (plan.hashes > kMaxSteps || keys > kMaxSteps || plan.bits > kMaxSteps ||
        (keys > 0 && plan.hashes * keys > kMaxSteps / plan.bits)) {
        return make_error<double>(MathError::overflow);
    }
    // chance[i]: that exactly i bits are set after the hash values so far.
    const auto m = static_cast<double>(plan.bits);
    std::vector<double> chance(plan.bits + 1);
    chance.front() = 1;
    for (std::size_t t = 0; t < plan.hashes * keys; ++t) {
        for (std::size_t i = std::min(t + 1, plan.bits); i > 0; --i) {
            const auto x = static_cast<double>(i);
            chance[i] = chance[i] * (x / m) + chance.at(i - 1) * ((m - x + 1) / m);
        }
        chance.front() = 0;
    }
    double rate = 0;
    for (std::size_t i = 0; i < chance.size(); ++i) {
        rate += chance[i] * std::pow(static_cast<double>(i) / m, static_cast<double>(plan.hashes));
    }
    return std::min(rate, 1.0);
}

// ---- Disjoint sets ---------------------------------------------------------------------------

auto DisjointSets::make(std::size_t n) -> Result<DisjointSets> {
    return n > kMostElements ? make_error<DisjointSets>(MathError::overflow) : Result<DisjointSets>{DisjointSets(n)};
}

DisjointSets::DisjointSets(std::size_t n) : parent_(n), size_(n, 1), sets_(n) {
    std::iota(parent_.begin(), parent_.end(), std::size_t{0});
}

auto DisjointSets::root(std::size_t element) const -> std::size_t {
    while (parent_[element] != element) {
        element = parent_[element];
    }
    return element;
}

auto DisjointSets::representative(std::size_t element) -> Result<std::size_t> {
    if (element >= parent_.size()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    while (parent_[element] != element) {
        parent_[element] = parent_.at(parent_[element]);  // every second link skips a generation
        element = parent_[element];
    }
    return element;
}

auto DisjointSets::unite(std::size_t a, std::size_t b) -> Result<bool> {
    return representative(a).and_then([&](std::size_t x) {
        return representative(b).transform([&](std::size_t y) {
            if (x == y) {
                return false;
            }
            if (size_[x] < size_[y]) {
                std::swap(x, y);
            }
            parent_[y] = x;
            size_[x] += size_[y];
            --sets_;
            return true;
        });
    });
}

auto DisjointSets::together(std::size_t a, std::size_t b) -> Result<bool> {
    return representative(a).and_then(
        [&](std::size_t x) { return representative(b).transform([x](std::size_t y) { return x == y; }); });
}

auto DisjointSets::set_size(std::size_t element) -> Result<std::size_t> {
    return representative(element).transform([&](std::size_t r) { return size_[r]; });
}

auto DisjointSets::sets() const -> std::vector<std::vector<std::size_t>> {
    std::vector<std::vector<std::size_t>> out;
    std::map<std::size_t, std::size_t> place;  // by root
    for (std::size_t i = 0; i < parent_.size(); ++i) {
        const auto [at, fresh] = place.try_emplace(root(i), out.size());
        if (fresh) {
            out.emplace_back();
        }
        out.at(at->second).push_back(i);
    }
    return out;
}

auto DisjointSets::valid() const -> bool {
    std::map<std::size_t, std::size_t> members;
    for (std::size_t i = 0; i < parent_.size(); ++i) {
        std::size_t at = i;
        std::size_t steps = 0;
        for (; parent_.at(at) != at; at = parent_[at]) {
            if (++steps > static_cast<std::size_t>(std::bit_width(parent_.size()))) {
                return false;  // a cycle, or deeper than lg n
            }
        }
        ++members[at];
    }
    return members.size() == sets_ &&
           std::ranges::all_of(members, [&](const auto& m) { return size_[m.first] == m.second; });
}

// ---- Prefix sums -----------------------------------------------------------------------------

namespace {

auto add(std::int64_t a, std::int64_t b) -> Result<std::int64_t> {
    std::int64_t sum = 0;
    return __builtin_add_overflow(a, b, std::addressof(sum)) ? make_error<std::int64_t>(MathError::overflow)
                                                            : Result<std::int64_t>{sum};
}
// Position i, counted from 1, stores the sum of the lowbit(i) values that end with value i.
auto lowbit(std::size_t i) -> std::size_t { return i & (~i + 1); }

}  // namespace

auto FenwickTree::make(std::size_t n) -> Result<FenwickTree> {
    return n > kMostElements ? make_error<FenwickTree>(MathError::overflow) : Result<FenwickTree>{FenwickTree(n)};
}

auto FenwickTree::from(std::span<const std::int64_t> values) -> Result<FenwickTree> {
    FenwickTree tree(values.size());
    Result<void> done;
    for (std::size_t i = 0; done && i < values.size(); ++i) {
        done = tree.add(i, values[i]);
    }
    return done.transform([&] { return std::move(tree); });
}

auto FenwickTree::add(std::size_t at, std::int64_t change) -> Result<void> {
    if (at >= sums_.size()) {
        return make_error<void>(MathError::domain_error);
    }
    for (std::size_t i = at + 1; i <= sums_.size(); i += lowbit(i)) {
        if (!structures::add(sums_.at(i - 1), change)) {
            return make_error<void>(MathError::overflow);
        }
    }
    for (std::size_t i = at + 1; i <= sums_.size(); i += lowbit(i)) {
        sums_.at(i - 1) += change;
    }
    return {};
}

auto FenwickTree::prefix_sum(std::size_t count) const -> Result<std::int64_t> {
    if (count > sums_.size()) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    Result<std::int64_t> sum = 0;
    for (std::size_t i = count; i > 0; i -= lowbit(i)) {
        sum = sum.and_then([&](std::int64_t s) { return structures::add(s, sums_.at(i - 1)); });
    }
    return sum;
}

auto FenwickTree::range_sum(std::size_t first, std::size_t last) const -> Result<std::int64_t> {
    if (first > last) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    return prefix_sum(last).and_then([&](std::int64_t high) {
        return prefix_sum(first).and_then([&](std::int64_t low) -> Result<std::int64_t> {
            std::int64_t difference = 0;
            return __builtin_sub_overflow(high, low, std::addressof(difference))
                       ? make_error<std::int64_t>(MathError::overflow)
                       : Result<std::int64_t>{difference};
        });
    });
}

auto FenwickTree::count_reaching(std::int64_t target) const -> std::size_t {
    if (target <= 0) {
        return 0;
    }
    std::size_t at = 0;
    for (std::size_t step = std::bit_floor(sums_.size()); step > 0; step /= 2) {
        if (at + step <= sums_.size() && sums_.at(at + step - 1) < target) {
            at += step;
            // Values that are negative after all must not lead out of the range.
            if (__builtin_sub_overflow(target, sums_.at(at - 1), std::addressof(target))) {
                target = std::numeric_limits<std::int64_t>::max();
            }
        }
    }
    return at + 1;
}

}  // namespace nimblecas::structures
