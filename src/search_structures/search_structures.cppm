// NimbleCAS search structures: ordered search, balanced trees, tries, hashing, priority queues.
// @author Olumuyiwa Oluwasanmi
//
// Every structure is a value: it copies, moves and compares nothing but what it holds, and its
// nodes are indices into its own vectors. The trees and hash tables are sets with one interface
// (insert, erase, contains, size, elements), and valid() checks every invariant of the structure,
// so a test can call it after each operation. A map is a set of pairs with an order or a hash of
// the first member.
//
// The order must be a strict weak order. Knuth, The Art of Computer Programming, volume 3,
// chapter 6 and section 5.2.3.

export module nimblecas.search_structures;

import std;
import nimblecas.core;

namespace nimblecas::structures::detail {

inline constexpr std::size_t kNil = std::numeric_limits<std::size_t>::max();

// Nodes by index, with the released ones reused.
template <class Node>
class Pool {
public:
    [[nodiscard]] auto make(Node node) -> std::size_t {
        if (free_.empty()) {
            nodes_.push_back(std::move(node));
            return nodes_.size() - 1;
        }
        const std::size_t at = free_.back();
        free_.pop_back();
        nodes_.at(at) = std::move(node);
        return at;
    }
    auto release(std::size_t at) -> void { free_.push_back(at); }
    [[nodiscard]] auto operator[](std::size_t at) -> Node& { return nodes_.at(at); }
    [[nodiscard]] auto operator[](std::size_t at) const -> const Node& { return nodes_.at(at); }
    // Takes over the nodes of another pool, corrects each with relink(node, shift), and returns the
    // shift of their indices.
    auto absorb(Pool& other, const auto& relink) -> std::size_t {
        const std::size_t shift = nodes_.size();
        for (Node& node : other.nodes_) {
            relink(node, shift);
            nodes_.push_back(std::move(node));
        }
        for (const std::size_t at : other.free_) {
            free_.push_back(at + shift);
        }
        other.nodes_.clear();
        other.free_.clear();
        return shift;
    }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.size(); }  // released ones too
    [[nodiscard]] auto in_use() const -> std::size_t { return nodes_.size() - free_.size(); }

private:
    std::vector<Node> nodes_;
    std::vector<std::size_t> free_;
};

template <class Key, class Extra>
struct BinaryNode {
    Key key;
    std::size_t left = kNil;
    std::size_t right = kNil;
    Extra extra{};
};

// What the binary search trees have in common: everything but their balance.
template <class Key, class Extra, class Less>
struct BinaryTree {
    Pool<BinaryNode<Key, Extra>> nodes;
    std::size_t root = kNil;
    std::size_t count = 0;
    Less less;

    [[nodiscard]] auto make(Key key, Extra extra = {}) -> std::size_t {
        ++count;
        return nodes.make({.key = std::move(key), .extra = extra});
    }
    auto release(std::size_t at) -> void {
        --count;
        nodes.release(at);
    }
    [[nodiscard]] auto find(const Key& key) const -> std::size_t {
        std::size_t at = root;
        while (at != kNil) {
            const auto& node = nodes[at];
            if (less(key, node.key)) {
                at = node.left;
            } else if (less(node.key, key)) {
                at = node.right;
            } else {
                break;
            }
        }
        return at;
    }
    // Calls visit(node index, depth) from left to right, without recursion: a splay tree can be
    // a path as long as its size.
    auto in_order(const auto& visit) const -> void {
        std::vector<std::pair<std::size_t, std::size_t>> path;
        std::size_t at = root;
        std::size_t depth = 1;
        while (at != kNil || !path.empty()) {
            for (; at != kNil; at = nodes[at].left) {
                path.emplace_back(at, depth++);
            }
            std::tie(at, depth) = path.back();
            path.pop_back();
            visit(at, depth++);
            at = nodes[at].right;
        }
    }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        out.reserve(count);
        in_order([&](std::size_t at, std::size_t) { out.push_back(nodes[at].key); });
        return out;
    }
    [[nodiscard]] auto height() const -> std::size_t {
        std::size_t most = 0;
        in_order([&](std::size_t, std::size_t depth) { most = std::max(most, depth); });
        return most;
    }
    [[nodiscard]] auto ordered() const -> bool {
        const auto keys = elements();
        return keys.size() == count && nodes.in_use() == count &&
               std::ranges::adjacent_find(keys, [&](const Key& a, const Key& b) {
                   return !less(a, b);
               }) == keys.end();
    }
    // Each returns the new top of the subtree.
    [[nodiscard]] auto rotate_left(std::size_t at) -> std::size_t {
        const std::size_t up = nodes[at].right;
        nodes[at].right = std::exchange(nodes[up].left, at);
        return up;
    }
    [[nodiscard]] auto rotate_right(std::size_t at) -> std::size_t {
        const std::size_t up = nodes[at].left;
        nodes[at].left = std::exchange(nodes[up].right, at);
        return up;
    }
};

// -1, 0 or 1: how the value compares with the element at `at`; counts the probe in a Search.
template <class R, class T, class Less>
[[nodiscard]] auto side(R& range, std::size_t at, const T& value, Less& less, auto& state) -> int {
    ++state.probes;
    const auto place =
        std::ranges::begin(range) + static_cast<std::ranges::range_difference_t<R>>(at);
    if (less(value, *place)) {
        return -1;
    }
    if (less(*place, value)) {
        return 1;
    }
    state.position = at;
    return 0;
}

// An index into a pool that was appended to another one.
[[nodiscard]] constexpr auto shifted(std::size_t at, std::size_t shift) -> std::size_t {
    return at == kNil ? kNil : at + shift;
}

// SplitMix64: std::hash may be the identity, which open addressing cannot use as it is.
[[nodiscard]] constexpr auto scramble(std::uint64_t x) -> std::uint64_t {
    x += 0x9E3779B97F4A7C15U;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9U;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBU;
    return x ^ (x >> 31);
}

}  // namespace nimblecas::structures::detail

export namespace nimblecas::structures {

// ---- Searching a sorted range (6.2.1) --------------------------------------------------------

struct Search {
    std::optional<std::size_t> position;  // of some equal element
    std::size_t probes{};                 // elements looked at
    auto operator==(const Search&) const -> bool = default;
};

template <class R, class T, class Less>
concept Searchable = std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
                     std::predicate<Less&, std::ranges::range_reference_t<R>, const T&> &&
                     std::predicate<Less&, const T&, std::ranges::range_reference_t<R>>;

// Each searches a range sorted by `less` for an element equal to the value. On an unsorted range
// the answer may be a miss, and no access is out of range.

// Halving; at most floor(lg n) + 1 probes.
template <class R, class T, class Less = std::ranges::less>
    requires Searchable<R, T, Less>
[[nodiscard]] auto bisection_search(R&& range, const T& value, Less less = {}) -> Search {
    Search state;
    std::size_t low = 0;
    auto high = static_cast<std::size_t>(std::ranges::distance(range));
    while (low < high) {
        const std::size_t middle = low + (high - low) / 2;
        const int side = detail::side(range, middle, value, less, state);
        if (side == 0) {
            break;
        }
        (side < 0 ? high : low) = side < 0 ? middle : middle + 1;
    }
    return state;
}

// Halving with one variable besides the step, whose lengths depend on n only.
template <class R, class T, class Less = std::ranges::less>
    requires Searchable<R, T, Less>
[[nodiscard]] auto uniform_search(R&& range, const T& value, Less less = {}) -> Search {
    Search state;
    const auto n = static_cast<std::size_t>(std::ranges::distance(range));
    // Step j is n / 2^j rounded to the nearest integer. Position 0 stands before the first element.
    std::size_t at = (n + 1) / 2;
    std::size_t step = 0;
    for (int j = 2; at <= n; ++j) {
        const int side =
            at == 0 ? 1 : detail::side(range, at - 1, value, less, state);
        step = j < 64 ? (n >> j) + ((n >> (j - 1)) & 1U) : 0;
        if (side == 0 || step == 0) {
            break;
        }
        if (side < 0) {
            at -= std::min(at, step);
        } else {
            at += step;
        }
    }
    return state;
}

// Fibonaccian search: the steps are Fibonacci numbers, so only additions and subtractions occur.
template <class R, class T, class Less = std::ranges::less>
    requires Searchable<R, T, Less>
[[nodiscard]] auto fibonacci_search(R&& range, const T& value, Less less = {}) -> Search {
    Search state;
    const auto n = static_cast<std::size_t>(std::ranges::distance(range));
    // The smaller + larger - 1 places from `base` on are open; those beyond the end count as
    // greater than everything.
    std::size_t smaller = 0;
    std::size_t larger = 1;
    while (smaller + larger <= n) {
        smaller = std::exchange(larger, smaller + larger);
    }
    std::size_t base = 0;
    while (smaller + larger > 1) {
        const std::size_t probe = base + larger - 1;
        const int side = probe < n ? detail::side(range, probe, value, less, state) : -1;
        if (side == 0) {
            break;
        }
        const std::size_t least = larger - smaller;
        if (side < 0) {
            larger = std::exchange(smaller, least);  // one Fibonacci number down
        } else {
            base = probe + 1;
            larger = least;  // two down
            smaller -= least;
        }
    }
    return state;
}

// Doubles the step from the front, then halves: about 2 lg p probes for an element at position p.
template <class R, class T, class Less = std::ranges::less>
    requires Searchable<R, T, Less>
[[nodiscard]] auto galloping_search(R&& range, const T& value, Less less = {}) -> Search {
    Search state;
    const auto n = static_cast<std::size_t>(std::ranges::distance(range));
    std::size_t low = 0;
    std::size_t high = n;
    for (std::size_t probe = 0; probe < n; probe = 2 * probe + 1) {
        const int side = detail::side(range, probe, value, less, state);
        if (side == 0) {
            return state;
        }
        if (side < 0) {
            high = probe;
            break;
        }
        low = probe + 1;
    }
    const auto first = std::ranges::begin(range);
    using D = std::ranges::range_difference_t<R>;
    const auto rest = bisection_search(
        std::ranges::subrange(first + static_cast<D>(low), first + static_cast<D>(high)), value, less);
    state.probes += rest.probes;
    state.position = rest.position.transform([&](std::size_t p) { return p + low; });
    return state;
}

// Interpolation: probes where the value would be if the elements were evenly spaced, about
// lg lg n times for uniform data. Every second probe halves the interval, so that the worst case
// is 2 lg n rather than n.
[[nodiscard]] auto interpolation_search(std::span<const std::int64_t> sorted, std::int64_t value)
    -> Search;

// ---- Trees for known frequencies (6.2.2) -----------------------------------------------------

struct PlannedTree {
    struct Children {
        std::optional<std::size_t> left;
        std::optional<std::size_t> right;
        auto operator==(const Children&) const -> bool = default;
    };
    std::optional<std::size_t> root;
    std::vector<Children> nodes;  // by key
    std::uint64_t cost{};         // the sum of frequency times comparisons
};
// The binary search tree for keys 0 .. n-1 of least cost, where key i is asked for hits[i] times
// and a value between keys i-1 and i is asked for misses[i] times. A miss costs the comparisons on
// its path. Knuth's method, O(n^2) time and space. domain_error unless there is one more miss than
// hits; overflow when n > 5000 or a cost does not fit.
[[nodiscard]] auto optimal_search_tree(std::span<const std::uint64_t> hits,
                                       std::span<const std::uint64_t> misses)
    -> Result<PlannedTree>;

struct AlphabeticTree {
    std::vector<std::size_t> levels;  // the depth of each leaf, from left to right
    std::uint64_t cost{};             // the sum of weight times depth
};
// The binary tree of least cost whose leaves have the weights in the given order, by the method
// of Garsia and Wachs. domain_error without weights; overflow when a sum does not fit.
[[nodiscard]] auto alphabetic_tree(std::span<const std::uint64_t> weights)
    -> Result<AlphabeticTree>;

// ---- Balanced trees (6.2.2 to 6.2.4) ---------------------------------------------------------

// Heights of the two subtrees of a node differ by at most one, so the height is below
// 1.4405 lg(n + 2). Each node knows the size of its subtree, for access by position.
template <class Key, class Less = std::less<Key>>
class AvlTree {
public:
    explicit AvlTree(Less less = {}) { tree_.less = std::move(less); }

    auto insert(Key key) -> bool {  // false: it was there already
        const std::size_t before = tree_.count;
        tree_.root = insert_at(tree_.root, key);
        return tree_.count != before;
    }
    auto erase(const Key& key) -> bool {  // false: it was not there
        const std::size_t before = tree_.count;
        tree_.root = erase_at(tree_.root, key);
        return tree_.count != before;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return tree_.find(key) != kNil; }
    [[nodiscard]] auto size() const -> std::size_t { return tree_.count; }
    [[nodiscard]] auto elements() const -> std::vector<Key> { return tree_.elements(); }  // sorted
    [[nodiscard]] auto height() const -> std::size_t { return tree_.height(); }
    // The number of elements less than the key.
    [[nodiscard]] auto rank(const Key& key) const -> std::size_t {
        std::size_t before = 0;
        for (std::size_t at = tree_.root; at != kNil;) {
            const auto& node = tree_.nodes[at];
            if (tree_.less(node.key, key)) {
                before += size_of(node.left) + 1;
                at = node.right;
            } else {
                at = node.left;
            }
        }
        return before;
    }
    // The element with k lesser ones. domain_error unless k < size().
    [[nodiscard]] auto select(std::size_t k) const -> Result<Key> {
        if (k >= size()) {
            return make_error<Key>(MathError::domain_error);
        }
        std::size_t at = tree_.root;
        while (true) {
            const auto& node = tree_.nodes[at];
            const std::size_t left = size_of(node.left);
            if (k == left) {
                return node.key;
            }
            at = k < left ? node.left : node.right;
            k -= k < left ? 0 : left + 1;
        }
    }
    [[nodiscard]] auto valid() const -> bool {
        bool balanced = true;
        tree_.in_order([&](std::size_t at, std::size_t) {
            const auto& node = tree_.nodes[at];
            const int left = height_of(node.left);
            const int right = height_of(node.right);
            balanced = balanced && std::abs(left - right) <= 1 &&
                       node.extra.height == std::max(left, right) + 1 &&
                       node.extra.size == size_of(node.left) + size_of(node.right) + 1;
        });
        return balanced && tree_.ordered();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Extra {
        int height = 1;
        std::size_t size = 1;
    };
    [[nodiscard]] auto height_of(std::size_t at) const -> int {
        return at == kNil ? 0 : tree_.nodes[at].extra.height;
    }
    [[nodiscard]] auto size_of(std::size_t at) const -> std::size_t {
        return at == kNil ? 0 : tree_.nodes[at].extra.size;
    }
    auto update(std::size_t at) -> void {
        auto& node = tree_.nodes[at];
        node.extra = {.height = std::max(height_of(node.left), height_of(node.right)) + 1,
                      .size = size_of(node.left) + size_of(node.right) + 1};
    }
    [[nodiscard]] auto turn_left(std::size_t at) -> std::size_t {
        const std::size_t up = tree_.rotate_left(at);
        update(at);
        update(up);
        return up;
    }
    [[nodiscard]] auto turn_right(std::size_t at) -> std::size_t {
        const std::size_t up = tree_.rotate_right(at);
        update(at);
        update(up);
        return up;
    }
    [[nodiscard]] auto balance(std::size_t at) -> std::size_t {
        update(at);
        const std::size_t left = tree_.nodes[at].left;
        const std::size_t right = tree_.nodes[at].right;
        if (height_of(left) > height_of(right) + 1) {
            if (height_of(tree_.nodes[left].left) < height_of(tree_.nodes[left].right)) {
                const std::size_t turned = turn_left(left);
                tree_.nodes[at].left = turned;
            }
            return turn_right(at);
        }
        if (height_of(right) > height_of(left) + 1) {
            if (height_of(tree_.nodes[right].right) < height_of(tree_.nodes[right].left)) {
                const std::size_t turned = turn_right(right);
                tree_.nodes[at].right = turned;
            }
            return turn_left(at);
        }
        return at;
    }
    [[nodiscard]] auto insert_at(std::size_t at, Key& key) -> std::size_t {
        if (at == kNil) {
            return tree_.make(std::move(key));
        }
        // The pool may move while the subtree grows, so no reference is kept across the call.
        if (tree_.less(key, tree_.nodes[at].key)) {
            const std::size_t child = insert_at(tree_.nodes[at].left, key);
            tree_.nodes[at].left = child;
        } else if (tree_.less(tree_.nodes[at].key, key)) {
            const std::size_t child = insert_at(tree_.nodes[at].right, key);
            tree_.nodes[at].right = child;
        } else {
            return at;
        }
        return balance(at);
    }
    // Takes the least node out of the subtree; returns {new top, that node}.
    [[nodiscard]] auto take_least(std::size_t at) -> std::pair<std::size_t, std::size_t> {
        if (tree_.nodes[at].left == kNil) {
            return {tree_.nodes[at].right, at};
        }
        const auto [child, least] = take_least(tree_.nodes[at].left);
        tree_.nodes[at].left = child;
        return {balance(at), least};
    }
    [[nodiscard]] auto erase_at(std::size_t at, const Key& key) -> std::size_t {
        if (at == kNil) {
            return at;
        }
        auto& node = tree_.nodes[at];
        if (tree_.less(key, node.key)) {
            node.left = erase_at(node.left, key);
        } else if (tree_.less(node.key, key)) {
            node.right = erase_at(node.right, key);
        } else {
            const std::size_t left = node.left;
            const std::size_t right = node.right;
            tree_.release(at);
            if (left == kNil || right == kNil) {
                return left == kNil ? right : left;
            }
            const auto [rest, least] = take_least(right);
            tree_.nodes[least].left = left;
            tree_.nodes[least].right = rest;
            at = least;
        }
        return balance(at);
    }

    detail::BinaryTree<Key, Extra, Less> tree_;
};

// A 2-3 tree as a binary tree: a red node belongs to its parent, red nodes are left children, and
// every path down has the same number of black nodes (Sedgewick's left-leaning form). The height
// is at most 2 lg(n + 1).
template <class Key, class Less = std::less<Key>>
class RedBlackTree {
public:
    explicit RedBlackTree(Less less = {}) { tree_.less = std::move(less); }

    auto insert(Key key) -> bool {
        const std::size_t before = tree_.count;
        tree_.root = insert_at(tree_.root, key);
        paint(tree_.root, false);
        return tree_.count != before;
    }
    auto erase(const Key& key) -> bool {
        if (!contains(key)) {
            return false;
        }
        // On the way down every node visited is made part of a node with a key to spare.
        if (!red(left(tree_.root)) && !red(right(tree_.root))) {
            paint(tree_.root, true);
        }
        tree_.root = erase_at(tree_.root, key);
        if (tree_.root != kNil) {
            paint(tree_.root, false);
        }
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return tree_.find(key) != kNil; }
    [[nodiscard]] auto size() const -> std::size_t { return tree_.count; }
    [[nodiscard]] auto elements() const -> std::vector<Key> { return tree_.elements(); }
    [[nodiscard]] auto height() const -> std::size_t { return tree_.height(); }
    [[nodiscard]] auto valid() const -> bool {
        return !red(tree_.root) && black_height(tree_.root).has_value() && tree_.ordered();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Extra {
        bool red = true;
    };
    [[nodiscard]] auto red(std::size_t at) const -> bool {
        return at != kNil && tree_.nodes[at].extra.red;
    }
    [[nodiscard]] auto left(std::size_t at) const -> std::size_t { return tree_.nodes[at].left; }
    [[nodiscard]] auto right(std::size_t at) const -> std::size_t { return tree_.nodes[at].right; }
    auto paint(std::size_t at, bool colour) -> void { tree_.nodes[at].extra.red = colour; }
    // Black nodes on every path below, or nothing when a rule is broken.
    [[nodiscard]] auto black_height(std::size_t at) const -> std::optional<std::size_t> {
        if (at == kNil) {
            return 0;
        }
        const auto l = black_height(left(at));
        const auto r = black_height(right(at));
        if (!l || l != r || red(right(at)) || (red(at) && red(left(at)))) {
            return std::nullopt;
        }
        return *l + (red(at) ? 0 : 1);
    }
    [[nodiscard]] auto turn_left(std::size_t at) -> std::size_t {
        const std::size_t up = tree_.rotate_left(at);
        paint(up, red(at));
        paint(at, true);
        return up;
    }
    [[nodiscard]] auto turn_right(std::size_t at) -> std::size_t {
        const std::size_t up = tree_.rotate_right(at);
        paint(up, red(at));
        paint(at, true);
        return up;
    }
    auto flip(std::size_t at) -> void {
        for (const std::size_t i : {at, left(at), right(at)}) {
            paint(i, !red(i));
        }
    }
    [[nodiscard]] auto repair(std::size_t at) -> std::size_t {
        if (red(right(at)) && !red(left(at))) {
            at = turn_left(at);
        }
        if (red(left(at)) && red(left(left(at)))) {
            at = turn_right(at);
        }
        if (red(left(at)) && red(right(at))) {
            flip(at);
        }
        return at;
    }
    [[nodiscard]] auto insert_at(std::size_t at, Key& key) -> std::size_t {
        if (at == kNil) {
            return tree_.make(std::move(key));
        }
        if (tree_.less(key, tree_.nodes[at].key)) {
            const std::size_t child = insert_at(left(at), key);
            tree_.nodes[at].left = child;
        } else if (tree_.less(tree_.nodes[at].key, key)) {
            const std::size_t child = insert_at(right(at), key);
            tree_.nodes[at].right = child;
        }
        return repair(at);
    }
    // Makes the left child of a red node, or one of that child's children, red; or the right one.
    [[nodiscard]] auto lend_left(std::size_t at) -> std::size_t {
        flip(at);
        if (red(left(right(at)))) {
            const std::size_t turned = turn_right(right(at));
            tree_.nodes[at].right = turned;
            at = turn_left(at);
            flip(at);
        }
        return at;
    }
    [[nodiscard]] auto lend_right(std::size_t at) -> std::size_t {
        flip(at);
        if (red(left(left(at)))) {
            at = turn_right(at);
            flip(at);
        }
        return at;
    }
    [[nodiscard]] auto poor(std::size_t child) const -> bool {
        return !red(child) && (child == kNil || !red(left(child)));
    }
    [[nodiscard]] auto erase_least(std::size_t at) -> std::size_t {
        if (left(at) == kNil) {
            tree_.release(at);
            return kNil;
        }
        if (poor(left(at))) {
            at = lend_left(at);
        }
        const std::size_t child = erase_least(left(at));
        tree_.nodes[at].left = child;
        return repair(at);
    }
    // The key is in the subtree.
    [[nodiscard]] auto erase_at(std::size_t at, const Key& key) -> std::size_t {
        if (tree_.less(key, tree_.nodes[at].key)) {
            if (poor(left(at))) {
                at = lend_left(at);
            }
            const std::size_t child = erase_at(left(at), key);
            tree_.nodes[at].left = child;
            return repair(at);
        }
        if (red(left(at))) {
            at = turn_right(at);
        }
        if (right(at) == kNil) {  // then this is the key, and a leaf
            tree_.release(at);
            return kNil;
        }
        if (poor(right(at))) {
            at = lend_right(at);
        }
        if (!tree_.less(tree_.nodes[at].key, key)) {
            std::size_t least = right(at);
            while (left(least) != kNil) {
                least = left(least);
            }
            tree_.nodes[at].key = tree_.nodes[least].key;
            const std::size_t child = erase_least(right(at));
            tree_.nodes[at].right = child;
        } else {
            const std::size_t child = erase_at(right(at), key);
            tree_.nodes[at].right = child;
        }
        return repair(at);
    }

    detail::BinaryTree<Key, Extra, Less> tree_;
};

// Moves each key it touches to the root (Sleator and Tarjan). No balance is stored: a sequence of m
// operations takes O(m lg n) steps, though a single one can take n.
template <class Key, class Less = std::less<Key>>
class SplayTree {
public:
    explicit SplayTree(Less less = {}) { tree_.less = std::move(less); }

    auto insert(Key key) -> bool {
        if (tree_.root != kNil) {
            splay(key);
            if (equal_to_root(key)) {
                return false;
            }
        }
        const std::size_t old = tree_.root;
        const std::size_t at = tree_.make(std::move(key));
        if (old != kNil) {
            if (tree_.less(tree_.nodes[at].key, tree_.nodes[old].key)) {
                tree_.nodes[at].left = std::exchange(tree_.nodes[old].left, kNil);
                tree_.nodes[at].right = old;
            } else {
                tree_.nodes[at].right = std::exchange(tree_.nodes[old].right, kNil);
                tree_.nodes[at].left = old;
            }
        }
        tree_.root = at;
        return true;
    }
    auto erase(const Key& key) -> bool {
        if (!access(key)) {
            return false;
        }
        const std::size_t old = tree_.root;
        const std::size_t right = tree_.nodes[old].right;
        tree_.root = tree_.nodes[old].left;
        if (tree_.root == kNil) {
            tree_.root = right;
        } else {
            splay(key);  // brings up the greatest key of the left part, which has no right child
            tree_.nodes[tree_.root].right = right;
        }
        tree_.release(old);
        return true;
    }
    // Whether the key is there; moves it, or a neighbour in the order, to the root.
    auto access(const Key& key) -> bool {
        if (tree_.root == kNil) {
            return false;
        }
        splay(key);
        return equal_to_root(key);
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return tree_.find(key) != kNil; }
    // domain_error for the empty tree.
    [[nodiscard]] auto root() const -> Result<Key> {
        return tree_.root == kNil ? make_error<Key>(MathError::domain_error)
                                  : Result<Key>{tree_.nodes[tree_.root].key};
    }
    [[nodiscard]] auto size() const -> std::size_t { return tree_.count; }
    [[nodiscard]] auto elements() const -> std::vector<Key> { return tree_.elements(); }
    [[nodiscard]] auto height() const -> std::size_t { return tree_.height(); }
    [[nodiscard]] auto valid() const -> bool { return tree_.ordered(); }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Extra {};
    [[nodiscard]] auto equal_to_root(const Key& key) const -> bool {
        const Key& top = tree_.nodes[tree_.root].key;
        return !tree_.less(key, top) && !tree_.less(top, key);
    }
    // From the top down: what lies to the left of the path is hung together in one tree, what
    // lies to the right in another.
    auto splay(const Key& key) -> void {
        auto& nodes = tree_.nodes;
        const auto goes_left = [&](std::size_t at) { return tree_.less(key, nodes[at].key); };
        const auto goes_right = [&](std::size_t at) { return tree_.less(nodes[at].key, key); };
        std::size_t at = tree_.root;
        std::size_t lesser = kNil;
        std::size_t lesser_end = kNil;  // its greatest node
        std::size_t greater = kNil;
        std::size_t greater_end = kNil;  // its least node
        while (true) {
            if (goes_left(at)) {
                if (nodes[at].left != kNil && goes_left(nodes[at].left)) {
                    at = tree_.rotate_right(at);
                }
                if (nodes[at].left == kNil) {
                    break;
                }
                (greater == kNil ? greater : nodes[greater_end].left) = at;
                greater_end = at;
                at = nodes[at].left;
            } else if (goes_right(at)) {
                if (nodes[at].right != kNil && goes_right(nodes[at].right)) {
                    at = tree_.rotate_left(at);
                }
                if (nodes[at].right == kNil) {
                    break;
                }
                (lesser == kNil ? lesser : nodes[lesser_end].right) = at;
                lesser_end = at;
                at = nodes[at].right;
            } else {
                break;
            }
        }
        (lesser == kNil ? lesser : nodes[lesser_end].right) = nodes[at].left;
        (greater == kNil ? greater : nodes[greater_end].left) = nodes[at].right;
        nodes[at].left = lesser;
        nodes[at].right = greater;
        tree_.root = at;
    }

    detail::BinaryTree<Key, Extra, Less> tree_;
};

// A search tree on the keys that is a heap on random priorities (Seidel and Aragon): the shape is
// that of a tree built in random order, whatever the order of insertion. Depth O(lg n) expected.
template <class Key, class Less = std::less<Key>>
class Treap {
public:
    explicit Treap(std::uint64_t seed = 1, Less less = {}) : random_(seed) {
        tree_.less = std::move(less);
    }

    auto insert(Key key) -> bool {
        if (contains(key)) {
            return false;
        }
        const auto [before, after] = split(tree_.root, key);
        const std::size_t at = tree_.make(std::move(key), Extra{random_()});
        tree_.root = join(join(before, at), after);
        return true;
    }
    auto erase(const Key& key) -> bool {
        if (!contains(key)) {
            return false;
        }
        tree_.root = erase_at(tree_.root, key);
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return tree_.find(key) != kNil; }
    [[nodiscard]] auto size() const -> std::size_t { return tree_.count; }
    [[nodiscard]] auto elements() const -> std::vector<Key> { return tree_.elements(); }
    [[nodiscard]] auto height() const -> std::size_t { return tree_.height(); }
    [[nodiscard]] auto valid() const -> bool {
        bool heap = true;
        tree_.in_order([&](std::size_t at, std::size_t) {
            for (const std::size_t child : {tree_.nodes[at].left, tree_.nodes[at].right}) {
                heap = heap && (child == kNil || priority(child) <= priority(at));
            }
        });
        return heap && tree_.ordered();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Extra {
        std::uint64_t priority = 0;
    };
    [[nodiscard]] auto priority(std::size_t at) const -> std::uint64_t {
        return tree_.nodes[at].extra.priority;
    }
    // {keys less than the key, the others}
    [[nodiscard]] auto split(std::size_t at, const Key& key)
        -> std::pair<std::size_t, std::size_t> {
        if (at == kNil) {
            return {kNil, kNil};
        }
        auto& node = tree_.nodes[at];
        if (tree_.less(node.key, key)) {
            const auto [before, after] = split(node.right, key);
            node.right = before;
            return {at, after};
        }
        const auto [before, after] = split(node.left, key);
        node.left = after;
        return {before, at};
    }
    // Every key of a is less than every key of b.
    [[nodiscard]] auto join(std::size_t a, std::size_t b) -> std::size_t {
        if (a == kNil || b == kNil) {
            return a == kNil ? b : a;
        }
        if (priority(a) >= priority(b)) {
            tree_.nodes[a].right = join(tree_.nodes[a].right, b);
            return a;
        }
        tree_.nodes[b].left = join(a, tree_.nodes[b].left);
        return b;
    }
    [[nodiscard]] auto erase_at(std::size_t at, const Key& key) -> std::size_t {
        auto& node = tree_.nodes[at];
        if (tree_.less(key, node.key)) {
            node.left = erase_at(node.left, key);
        } else if (tree_.less(node.key, key)) {
            node.right = erase_at(node.right, key);
        } else {
            const std::size_t rest = join(node.left, node.right);
            tree_.release(at);
            return rest;
        }
        return at;
    }

    detail::BinaryTree<Key, Extra, Less> tree_;
    std::mt19937_64 random_;
};

// Linked lists over linked lists (Pugh): each element is in every higher list with probability 1/2.
// O(lg n) expected.
template <class Key, class Less = std::less<Key>>
class SkipList {
public:
    explicit SkipList(std::uint64_t seed = 1, Less less = {})
        : less_(std::move(less)), random_(seed), heads_(1, kNil) {}

    auto insert(Key key) -> bool {
        auto before = predecessors(key);
        if (matches(next(before.front(), 0), key)) {
            return false;
        }
        const auto levels =
            std::min<std::size_t>(kMaxLevels, 1 + static_cast<std::size_t>(std::countr_zero(random_())));
        if (levels > heads_.size()) {
            heads_.resize(levels, kNil);
            before.resize(levels, kNil);
        }
        const std::size_t at = nodes_.make({.key = std::move(key), .next = {}});
        for (std::size_t level = 0; level < levels; ++level) {
            nodes_[at].next.push_back(next(before[level], level));
            next(before[level], level) = at;
        }
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        const auto before = predecessors(key);
        const std::size_t at = next(before.front(), 0);
        if (!matches(at, key)) {
            return false;
        }
        for (std::size_t level = 0; level < nodes_[at].next.size(); ++level) {
            next(before[level], level) = nodes_[at].next[level];
        }
        while (heads_.size() > 1 && heads_.back() == kNil) {
            heads_.pop_back();
        }
        nodes_.release(at);
        --count_;
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        return matches(next(predecessors(key).front(), 0), key);
    }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto levels() const -> std::size_t { return heads_.size(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> { return list(0); }
    [[nodiscard]] auto valid() const -> bool {
        const auto increasing = [&](const std::vector<Key>& keys) {
            return std::ranges::adjacent_find(keys, [&](const Key& a, const Key& b) {
                       return !less_(a, b);
                   }) == keys.end();
        };
        auto lower = list(0);
        if (lower.size() != count_ || nodes_.in_use() != count_ || !increasing(lower)) {
            return false;
        }
        for (std::size_t level = 1; level < heads_.size(); ++level) {
            auto upper = list(level);
            if (!increasing(upper) || !std::ranges::includes(lower, upper, less_)) {
                return false;
            }
            lower = std::move(upper);
        }
        return true;
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    static constexpr std::size_t kMaxLevels = 40;
    struct Node {
        Key key;
        std::vector<std::size_t> next;
    };
    // The link that leaves a node, or the head for kNil, on a level.
    [[nodiscard]] auto next(this auto& self, std::size_t at, std::size_t level) -> auto& {
        return at == kNil ? self.heads_.at(level) : self.nodes_[at].next.at(level);
    }
    [[nodiscard]] auto matches(std::size_t at, const Key& key) const -> bool {
        return at != kNil && !less_(key, nodes_[at].key) && !less_(nodes_[at].key, key);
    }
    // On each level the last node before the key.
    [[nodiscard]] auto predecessors(const Key& key) const -> std::vector<std::size_t> {
        std::vector<std::size_t> before(heads_.size(), kNil);
        std::size_t at = kNil;
        for (std::size_t level = heads_.size(); level-- > 0;) {
            for (std::size_t to = next(at, level); to != kNil && less_(nodes_[to].key, key);
                 to = next(at, level)) {
                at = to;
            }
            before[level] = at;
        }
        return before;
    }
    [[nodiscard]] auto list(std::size_t level) const -> std::vector<Key> {
        std::vector<Key> out;
        for (std::size_t at = heads_.at(level); at != kNil; at = nodes_[at].next.at(level)) {
            out.push_back(nodes_[at].key);
        }
        return out;
    }

    Less less_;
    std::mt19937_64 random_;
    std::vector<std::size_t> heads_;
    detail::Pool<Node> nodes_;
    std::size_t count_ = 0;
};

// The multiway tree of Bayer and McCreight (6.2.4): at most `order` children, at least half as many
// except at the root, and every leaf on the same level.
template <class Key, class Less = std::less<Key>>
class BTree {
public:
    // domain_error for an order below 3.
    [[nodiscard]] static auto make(std::size_t order, Less less = {}) -> Result<BTree> {
        return order < 3 ? make_error<BTree>(MathError::domain_error)
                         : Result<BTree>{BTree(order, std::move(less))};
    }

    auto insert(Key key) -> bool {
        const std::size_t before = count_;
        if (auto split = insert_at(root_, key)) {
            root_ = nodes_.make({.keys = {std::move(split->key)}, .children = {root_, split->right}});
        }
        return count_ != before;
    }
    auto erase(const Key& key) -> bool {
        const std::size_t before = count_;
        erase_at(root_, key);
        if (nodes_[root_].keys.empty() && !leaf(root_)) {
            const std::size_t only = nodes_[root_].children.front();
            nodes_.release(std::exchange(root_, only));
        }
        return count_ != before;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        for (std::size_t at = root_;;) {
            const auto [i, found] = locate(at, key);
            if (found || leaf(at)) {
                return found;
            }
            at = nodes_[at].children.at(i);
        }
    }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto order() const -> std::size_t { return order_; }
    [[nodiscard]] auto height() const -> std::size_t {  // levels of nodes
        std::size_t levels = 1;
        for (std::size_t at = root_; !leaf(at); at = nodes_[at].children.front()) {
            ++levels;
        }
        return levels;
    }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        collect(root_, out);
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        const auto keys = elements();
        std::size_t nodes = 0;
        return keys.size() == count_ && shaped(root_, height(), nodes) && nodes == nodes_.in_use() &&
               std::ranges::adjacent_find(keys, [&](const Key& a, const Key& b) {
                   return !less_(a, b);
               }) == keys.end();
    }

private:
    struct Node {
        std::vector<Key> keys;
        std::vector<std::size_t> children;  // empty in a leaf, one more than the keys elsewhere
    };
    struct Split {
        Key key;
        std::size_t right;
    };
    BTree(std::size_t order, Less less) : order_(order), less_(std::move(less)) {
        root_ = nodes_.make({});
    }
    [[nodiscard]] auto leaf(std::size_t at) const -> bool { return nodes_[at].children.empty(); }
    [[nodiscard]] auto fewest() const -> std::size_t { return order_ / 2 + order_ % 2 - 1; }  // keys
    // The first key not less than the given one, and whether it is equal.
    [[nodiscard]] auto locate(std::size_t at, const Key& key) const -> std::pair<std::size_t, bool> {
        const auto& keys = nodes_[at].keys;
        const auto place = std::ranges::lower_bound(keys, key, less_);
        return {static_cast<std::size_t>(place - keys.begin()),
                place != keys.end() && !less_(key, *place)};
    }
    static auto offset(std::size_t i) -> std::ptrdiff_t { return static_cast<std::ptrdiff_t>(i); }

    auto insert_at(std::size_t at, Key& key) -> std::optional<Split> {
        const auto [i, found] = locate(at, key);
        if (found) {
            return std::nullopt;
        }
        if (leaf(at)) {
            auto& keys = nodes_[at].keys;
            keys.insert(keys.begin() + offset(i), std::move(key));
            ++count_;
        } else if (auto split = insert_at(nodes_[at].children.at(i), key)) {
            auto& [keys, children] = nodes_[at];
            keys.insert(keys.begin() + offset(i), std::move(split->key));
            children.insert(children.begin() + offset(i) + 1, split->right);
        }
        if (nodes_[at].keys.size() < order_) {
            return std::nullopt;
        }
        // One key too many: the middle one goes up, and those behind it to a new node.
        auto& [keys, children] = nodes_[at];
        const std::size_t middle = order_ / 2;
        Node right;
        right.keys.assign(std::make_move_iterator(keys.begin() + offset(middle) + 1),
                          std::make_move_iterator(keys.end()));
        Split split{.key = std::move(keys.at(middle)), .right = 0};
        keys.erase(keys.begin() + offset(middle), keys.end());
        if (!children.empty()) {
            right.children.assign(children.begin() + offset(middle) + 1, children.end());
            children.erase(children.begin() + offset(middle) + 1, children.end());
        }
        split.right = nodes_.make(std::move(right));
        return split;
    }
    [[nodiscard]] auto take_greatest(std::size_t at) -> Key {
        if (leaf(at)) {
            Key key = std::move(nodes_[at].keys.back());
            nodes_[at].keys.pop_back();
            return key;
        }
        Key key = take_greatest(nodes_[at].children.back());
        refill(at, nodes_[at].children.size() - 1);
        return key;
    }
    auto erase_at(std::size_t at, const Key& key) -> void {
        const auto [i, found] = locate(at, key);
        if (leaf(at)) {
            if (found) {
                auto& keys = nodes_[at].keys;
                keys.erase(keys.begin() + offset(i));
                --count_;
            }
            return;
        }
        if (found) {
            nodes_[at].keys.at(i) = take_greatest(nodes_[at].children.at(i));
            --count_;
        } else {
            erase_at(nodes_[at].children.at(i), key);
        }
        refill(at, i);
    }
    // Child i may lack one key: it gets one from a neighbour that can spare it, or joins it.
    auto refill(std::size_t at, std::size_t i) -> void {
        auto& [keys, children] = nodes_[at];
        auto& child = nodes_[children.at(i)];
        if (child.keys.size() >= fewest()) {
            return;
        }
        const auto spares = [&](std::size_t sibling) { return nodes_[sibling].keys.size() > fewest(); };
        if (i > 0 && spares(children.at(i - 1))) {
            const std::size_t before = children.at(i - 1);
            auto& from = nodes_[before];
            child.keys.insert(child.keys.begin(),
                              std::exchange(keys.at(i - 1), std::move(from.keys.back())));
            from.keys.pop_back();
            if (!from.children.empty()) {
                child.children.insert(child.children.begin(), from.children.back());
                from.children.pop_back();
            }
            return;
        }
        if (i + 1 < children.size() && spares(children.at(i + 1))) {
            const std::size_t after = children.at(i + 1);
            auto& from = nodes_[after];
            child.keys.push_back(std::exchange(keys.at(i), std::move(from.keys.front())));
            from.keys.erase(from.keys.begin());
            if (!from.children.empty()) {
                child.children.push_back(from.children.front());
                from.children.erase(from.children.begin());
            }
            return;
        }
        const std::size_t left = i > 0 ? i - 1 : i;
        auto& into = nodes_[children.at(left)];
        const std::size_t gone = children.at(left + 1);
        auto& from = nodes_[gone];
        into.keys.push_back(std::move(keys.at(left)));
        std::ranges::move(from.keys, std::back_inserter(into.keys));
        std::ranges::copy(from.children, std::back_inserter(into.children));
        keys.erase(keys.begin() + offset(left));
        children.erase(children.begin() + offset(left) + 1);
        nodes_.release(gone);
    }
    auto collect(std::size_t at, std::vector<Key>& out) const -> void {
        const auto& [keys, children] = nodes_[at];
        for (std::size_t i = 0; i <= keys.size(); ++i) {
            if (!children.empty()) {
                collect(children.at(i), out);
            }
            if (i < keys.size()) {
                out.push_back(keys[i]);
            }
        }
    }
    [[nodiscard]] auto shaped(std::size_t at, std::size_t levels, std::size_t& nodes) const -> bool {
        ++nodes;
        const auto& [keys, children] = nodes_[at];
        if (keys.size() >= order_ || (at != root_ && keys.size() < fewest()) ||
            children.empty() != (levels == 1) ||
            (!children.empty() && children.size() != keys.size() + 1)) {
            return false;
        }
        return std::ranges::all_of(
            children, [&](std::size_t child) { return shaped(child, levels - 1, nodes); });
    }

    std::size_t order_;
    Less less_;
    detail::Pool<Node> nodes_;
    std::size_t root_ = 0;
    std::size_t count_ = 0;
};

// ---- Digital searching (6.3) -----------------------------------------------------------------
// Sets of strings of bytes, the empty string included. elements() is in the order of the bytes as
// unsigned numbers, a prefix before its extensions.

// One node for each prefix of a key.
class Trie {
public:
    auto insert(std::string_view key) -> bool;
    auto erase(std::string_view key) -> bool;
    [[nodiscard]] auto contains(std::string_view key) const -> bool;
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto elements() const -> std::vector<std::string> { return with_prefix(""); }
    [[nodiscard]] auto with_prefix(std::string_view prefix) const -> std::vector<std::string>;
    // The longest key that is a prefix of the text.
    [[nodiscard]] auto longest_prefix_of(std::string_view text) const -> std::optional<std::string>;
    [[nodiscard]] auto node_count() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto valid() const -> bool;

private:
    struct Node {
        std::map<unsigned char, std::size_t> children;
        bool ends = false;
    };
    [[nodiscard]] auto walk(std::string_view key) const -> std::size_t;
    [[nodiscard]] static auto with_root() -> detail::Pool<Node>;
    detail::Pool<Node> nodes_ = with_root();  // node 0 is the empty prefix
    std::size_t count_ = 0;
};

// A binary trie on the bits of the keys without nodes of one child (Morrison): n keys take exactly
// n leaves and n - 1 branches, each naming the first bit where its two sides differ.
class PatriciaTree {
public:
    auto insert(std::string_view key) -> bool;
    auto erase(std::string_view key) -> bool;
    [[nodiscard]] auto contains(std::string_view key) const -> bool;
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto elements() const -> std::vector<std::string>;
    [[nodiscard]] auto with_prefix(std::string_view prefix) const -> std::vector<std::string>;
    [[nodiscard]] auto valid() const -> bool;

private:
    struct Node {
        std::string key;           // of a leaf
        std::size_t bit = 0;       // of a branch
        std::size_t zero = detail::kNil;
        std::size_t one = detail::kNil;
    };
    [[nodiscard]] auto leaf(std::size_t at) const -> bool { return nodes_[at].zero == detail::kNil; }
    [[nodiscard]] auto closest(std::string_view key) const -> std::size_t;
    auto collect(std::size_t at, std::vector<std::string>& out) const -> void;
    detail::Pool<Node> nodes_;
    std::size_t root_ = detail::kNil;
    std::size_t count_ = 0;
};

// A trie whose nodes hold one byte and three links: less, equal and greater (Bentley, Sedgewick).
class TernarySearchTree {
public:
    auto insert(std::string_view key) -> bool;
    auto erase(std::string_view key) -> bool;
    [[nodiscard]] auto contains(std::string_view key) const -> bool;
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto elements() const -> std::vector<std::string>;
    // Keys of the pattern's length that agree with it wherever it does not have '?'.
    [[nodiscard]] auto matching(std::string_view pattern) const -> std::vector<std::string>;
    [[nodiscard]] auto valid() const -> bool;

private:
    struct Node {
        unsigned char byte = 0;
        bool ends = false;
        std::size_t less = detail::kNil;
        std::size_t equal = detail::kNil;
        std::size_t greater = detail::kNil;
    };
    enum class Side : std::uint8_t { less, equal, greater };
    // The link out of a node, or the root for kNil.
    [[nodiscard]] auto link(std::size_t at, Side side) -> std::size_t&;
    // The keys, or those that agree with a pattern. No function recurses: a key can be long.
    [[nodiscard]] auto keys(std::optional<std::string_view> pattern) const -> std::vector<std::string>;
    detail::Pool<Node> nodes_;
    std::size_t root_ = detail::kNil;
    std::size_t count_ = 0;
    bool empty_key_ = false;
};

// Numbers of 64 bits; every node has a key, and the bit at its depth, from the top, says where a key
// goes on (6.3, Coffman and Eve). The path to n random keys is about lg n long, and never above 64.
class DigitalSearchTree {
public:
    auto insert(std::uint64_t key) -> bool;
    auto erase(std::uint64_t key) -> bool;
    [[nodiscard]] auto contains(std::uint64_t key) const -> bool;
    // Nodes looked at to find the key or to see that it is missing.
    [[nodiscard]] auto probes(std::uint64_t key) const -> std::size_t;
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto elements() const -> std::vector<std::uint64_t>;  // sorted
    [[nodiscard]] auto valid() const -> bool;

private:
    struct Node {
        std::uint64_t key = 0;
        std::array<std::size_t, 2> below{detail::kNil, detail::kNil};
    };
    [[nodiscard]] static auto side(std::uint64_t key, std::size_t depth) -> std::size_t {
        return depth < 64 ? static_cast<std::size_t>(key >> (63 - depth) & 1) : 0;
    }
    detail::Pool<Node> nodes_;
    std::size_t root_ = detail::kNil;
};

// ---- Hashing (6.4) ---------------------------------------------------------------------------
// The value of the hash function is scrambled before use, so std::hash of an integer will do. The
// tables grow by themselves; elements() is in no particular order.

// Lists of the elements with the same address; at most one element for each list on average.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class ChainedHashSet {
public:
    auto insert(Key key) -> bool {
        if (contains(key)) {
            return false;
        }
        if (count_ == heads_.size()) {
            rebuild(2 * heads_.size());
        }
        std::size_t& head = heads_[address(key)];
        head = nodes_.make({.key = std::move(key), .next = head});
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        const std::size_t a = address(key);
        std::size_t before = kNil;
        for (std::size_t at = heads_[a]; at != kNil; before = std::exchange(at, nodes_[at].next)) {
            if (equal_(nodes_[at].key, key)) {
                (before == kNil ? heads_[a] : nodes_[before].next) = nodes_[at].next;
                nodes_.release(at);
                --count_;
                return true;
            }
        }
        return false;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        std::size_t at = heads_[address(key)];
        while (at != kNil && !equal_(nodes_[at].key, key)) {
            at = nodes_[at].next;
        }
        return at != kNil;
    }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const std::size_t head : heads_) {
            for (std::size_t at = head; at != kNil; at = nodes_[at].next) {
                out.push_back(nodes_[at].key);
            }
        }
        return out;
    }
    [[nodiscard]] auto longest_chain() const -> std::size_t {
        std::size_t most = 0;
        for (const std::size_t head : heads_) {
            std::size_t length = 0;
            for (std::size_t at = head; at != kNil; at = nodes_[at].next) {
                ++length;
            }
            most = std::max(most, length);
        }
        return most;
    }
    [[nodiscard]] auto valid() const -> bool {
        for (std::size_t a = 0; a < heads_.size(); ++a) {
            for (std::size_t at = heads_[a]; at != kNil; at = nodes_[at].next) {
                if (address(nodes_[at].key) != a) {
                    return false;
                }
            }
        }
        return elements().size() == count_ && nodes_.in_use() == count_ && count_ <= heads_.size();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Node {
        Key key;
        std::size_t next;
    };
    [[nodiscard]] auto address(const Key& key) const -> std::size_t {
        return detail::scramble(hash_(key)) & (heads_.size() - 1);
    }
    auto rebuild(std::size_t size) -> void {
        const auto old = std::exchange(heads_, std::vector<std::size_t>(size, kNil));
        for (const std::size_t head : old) {
            for (std::size_t at = head; at != kNil;) {
                const std::size_t next = nodes_[at].next;
                std::size_t& to = heads_[address(nodes_[at].key)];
                nodes_[at].next = std::exchange(to, at);
                at = next;
            }
        }
    }

    std::vector<std::size_t> heads_ = std::vector<std::size_t>(8, kNil);
    detail::Pool<Node> nodes_;
    std::size_t count_ = 0;
    Hash hash_;
    Equal equal_;
};

// Lists inside the table: a key whose place is taken goes to the free place with the greatest number
// and is linked to the list there, so that lists can grow together. No address leads to the upper
// 14 per cent of the places, which keeps the lists apart for longer (Williams; Vitter). The table can
// be full.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class CoalescedHashSet {
public:
    auto insert(Key key) -> bool {
        if (contains(key)) {
            return false;
        }
        if (count_ == slots_.size()) {
            const auto old = std::exchange(slots_, std::vector<Slot>(2 * slots_.size()));
            free_ = slots_.size();
            for (const Slot& slot : old) {
                put(*slot.key);
            }
        }
        put(std::move(key));
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        std::size_t before = kNil;
        std::size_t at = address(key);
        while (at != kNil && slots_[at].key && !equal_(*slots_[at].key, key)) {
            before = std::exchange(at, slots_[at].next);
        }
        if (at == kNil || !slots_[at].key) {
            return false;
        }
        // The rest of the list is taken out and put in again: some of it may have come here from
        // addresses behind this place.
        if (before != kNil) {
            slots_[before].next = kNil;
        }
        std::vector<Key> rest;
        for (bool first = true; at != kNil; first = false) {
            Slot slot = std::exchange(slots_[at], Slot{});
            free_ = std::max(free_, at + 1);
            if (!first) {
                rest.push_back(std::move(*slot.key));
            }
            at = slot.next;
        }
        std::ranges::for_each(rest, [&](Key& k) { put(std::move(k)); });
        --count_;
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return look(key).second; }
    // Slots looked at to find the key or to see that it is missing.
    [[nodiscard]] auto probes(const Key& key) const -> std::size_t { return look(key).first; }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto capacity() const -> std::size_t { return slots_.size(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const Slot& slot : slots_) {
            if (slot.key) {
                out.push_back(*slot.key);
            }
        }
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        std::vector<std::size_t> links(slots_.size());
        for (std::size_t at = 0; at < slots_.size(); ++at) {
            const Slot& slot = slots_[at];
            if ((!slot.key && (slot.next != kNil || at >= free_)) || (slot.key && !contains(*slot.key)) ||
                (slot.next != kNil && (!slots_.at(slot.next).key || ++links.at(slot.next) > 1))) {
                return false;
            }
        }
        return elements().size() == count_;
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Slot {
        std::optional<Key> key;
        std::size_t next = kNil;
    };
    [[nodiscard]] auto address(const Key& key) const -> std::size_t {
        return static_cast<std::size_t>(detail::scramble(hash_(key)) % (slots_.size() - slots_.size() / 7));
    }
    [[nodiscard]] auto look(const Key& key) const -> std::pair<std::size_t, bool> {
        std::size_t looked = 0;
        for (std::size_t at = address(key); at != kNil && slots_[at].key; at = slots_[at].next) {
            ++looked;
            if (equal_(*slots_[at].key, key)) {
                return {looked, true};
            }
        }
        return {std::max<std::size_t>(looked, 1), false};
    }
    // The key is not there, and a place is free. All places from free_ on are taken.
    auto put(Key key) -> void {
        std::size_t at = address(key);
        if (slots_[at].key) {
            while (slots_[at].next != kNil) {
                at = slots_[at].next;
            }
            do {
                --free_;
            } while (slots_[free_].key);
            at = slots_[at].next = free_;
        }
        slots_[at].key = std::move(key);
    }

    std::vector<Slot> slots_ = std::vector<Slot>(8);
    std::size_t free_ = 8;
    std::size_t count_ = 0;
    Hash hash_;
    Equal equal_;
};

// The first free place from the address on. An erased element leaves no mark: the ones behind it
// move up. At most three quarters full.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class LinearProbingSet {
public:
    auto insert(Key key) -> bool {
        if (4 * (count_ + 1) > 3 * slots_.size()) {
            const auto old = std::exchange(slots_, std::vector<std::optional<Key>>(2 * slots_.size()));
            for (const auto& slot : old) {
                if (slot) {
                    slots_[place(*slot).first] = slot;
                }
            }
        }
        const std::size_t at = place(key).first;
        if (slots_[at]) {
            return false;
        }
        slots_[at] = std::move(key);
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        std::size_t hole = place(key).first;
        if (!slots_[hole]) {
            return false;
        }
        for (std::size_t at = next(hole); slots_[at]; at = next(at)) {
            // The element may move into the hole unless its address lies behind the hole.
            if (distance(address(*slots_[at]), at) >= distance(hole, at)) {
                slots_[hole] = std::move(slots_[at]);
                hole = at;
            }
        }
        slots_[hole].reset();
        --count_;
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        return slots_[place(key).first].has_value();
    }
    // Slots looked at to find the key or to see that it is missing.
    [[nodiscard]] auto probes(const Key& key) const -> std::size_t { return place(key).second; }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto capacity() const -> std::size_t { return slots_.size(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const auto& slot : slots_) {
            if (slot) {
                out.push_back(*slot);
            }
        }
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        for (std::size_t at = 0; at < slots_.size(); ++at) {
            if (slots_[at] && place(*slots_[at]).first != at) {
                return false;  // a gap or a duplicate hides it
            }
        }
        return elements().size() == count_ && 4 * count_ <= 3 * slots_.size();
    }

private:
    [[nodiscard]] auto next(std::size_t at) const -> std::size_t {
        return (at + 1) & (slots_.size() - 1);
    }
    [[nodiscard]] auto distance(std::size_t from, std::size_t to) const -> std::size_t {
        return (to - from) & (slots_.size() - 1);
    }
    [[nodiscard]] auto address(const Key& key) const -> std::size_t {
        return detail::scramble(hash_(key)) & (slots_.size() - 1);
    }
    // Where the key is or would go, and the slots looked at.
    [[nodiscard]] auto place(const Key& key) const -> std::pair<std::size_t, std::size_t> {
        std::size_t at = address(key);
        std::size_t looked = 1;
        while (slots_[at] && !equal_(*slots_[at], key)) {
            at = next(at);
            ++looked;
        }
        return {at, looked};
    }

    std::vector<std::optional<Key>> slots_ = std::vector<std::optional<Key>>(8);
    std::size_t count_ = 0;
    Hash hash_;
    Equal equal_;
};

// Steps of a length that depends on the key as well, which avoids clusters. An erased element
// leaves a mark that a later insertion can use. At most three quarters full, marks included.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class DoubleHashingSet {
public:
    auto insert(Key key) -> bool {
        if (4 * (used_ + 1) > 3 * slots_.size()) {
            rebuild();
        }
        const Place place = locate(key);
        if (place.found) {
            return false;
        }
        Slot& slot = slots_[place.at];
        used_ += slot.erased ? 0 : 1;
        slot = {.key = std::move(key), .erased = false};
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        const Place place = locate(key);
        if (!place.found) {
            return false;
        }
        slots_[place.at] = {.key = std::nullopt, .erased = true};
        --count_;
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool { return locate(key).found; }
    [[nodiscard]] auto probes(const Key& key) const -> std::size_t { return locate(key).looked; }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto capacity() const -> std::size_t { return slots_.size(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const auto& slot : slots_) {
            if (slot.key) {
                out.push_back(*slot.key);
            }
        }
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        std::size_t used = 0;
        for (std::size_t at = 0; at < slots_.size(); ++at) {
            const Slot& slot = slots_[at];
            used += slot.key || slot.erased ? 1 : 0;
            if (slot.key) {
                const Place place = locate(*slot.key);
                if (!place.found || place.at != at || slot.erased) {
                    return false;
                }
            }
        }
        return elements().size() == count_ && used == used_ && 4 * used_ <= 3 * slots_.size();
    }

private:
    struct Slot {
        std::optional<Key> key;
        bool erased = false;
    };
    struct Place {
        std::size_t at;  // of the key, or of the first slot it can go to
        bool found;
        std::size_t looked;
    };
    [[nodiscard]] auto locate(const Key& key) const -> Place {
        const std::size_t mask = slots_.size() - 1;
        const std::uint64_t h = detail::scramble(hash_(key));
        const std::size_t step = (h >> 32) | 1U;  // odd, so it visits every slot
        std::size_t at = h & mask;
        std::optional<std::size_t> reusable;
        for (std::size_t looked = 1;; ++looked, at = (at + step) & mask) {
            const Slot& slot = slots_[at];
            if (slot.key && equal_(*slot.key, key)) {
                return {at, true, looked};
            }
            if (slot.erased && !reusable) {
                reusable = at;
            }
            if (!slot.key && !slot.erased) {
                return {reusable.value_or(at), false, looked};
            }
        }
    }
    auto rebuild() -> void {
        // Twice the size only when the elements, and not the marks, fill the table.
        const std::size_t size = 2 * count_ >= slots_.size() ? 2 * slots_.size() : slots_.size();
        auto old = std::exchange(slots_, std::vector<Slot>(size));
        used_ = count_;
        for (Slot& slot : old) {
            if (slot.key) {
                slots_[locate(*slot.key).at] = std::move(slot);
            }
        }
    }

    std::vector<Slot> slots_ = std::vector<Slot>(8);
    std::size_t count_ = 0;
    std::size_t used_ = 0;  // with the marks
    Hash hash_;
    Equal equal_;
};

// Linear probing where an element that is farther from its address takes the place of one that is
// nearer (Celis): the distances stay almost equal, and a search stops early.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class RobinHoodSet {
public:
    auto insert(Key key) -> bool {
        if (contains(key)) {
            return false;
        }
        if (8 * (count_ + 1) > 7 * slots_.size()) {
            auto old = std::exchange(slots_, std::vector<std::optional<Key>>(2 * slots_.size()));
            for (auto& slot : old) {
                if (slot) {
                    put(std::move(*slot));
                }
            }
        }
        put(std::move(key));
        ++count_;
        return true;
    }
    auto erase(const Key& key) -> bool {
        const auto [found, looked] = locate(key);
        if (!found) {
            return false;
        }
        std::size_t hole = *found;
        for (std::size_t at = next(hole); slots_[at] && distance(at) > 0; at = next(at)) {
            slots_[hole] = std::move(slots_[at]);
            hole = at;
        }
        slots_[hole].reset();
        --count_;
        return true;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        return locate(key).first.has_value();
    }
    [[nodiscard]] auto probes(const Key& key) const -> std::size_t { return locate(key).second; }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto capacity() const -> std::size_t { return slots_.size(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const auto& slot : slots_) {
            if (slot) {
                out.push_back(*slot);
            }
        }
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        for (std::size_t at = 0; at < slots_.size(); ++at) {
            const std::size_t after = next(at);
            // The distance grows by one at most from a slot to the next, from 0 behind a gap.
            if (slots_[after] && distance(after) > (slots_[at] ? distance(at) + 1 : 0)) {
                return false;
            }
            if (slots_[at] && locate(*slots_[at]).first != at) {
                return false;
            }
        }
        return elements().size() == count_ && 8 * count_ <= 7 * slots_.size();
    }

private:
    [[nodiscard]] auto next(std::size_t at) const -> std::size_t {
        return (at + 1) & (slots_.size() - 1);
    }
    // From the address of the element in a slot to the slot.
    [[nodiscard]] auto distance(std::size_t at) const -> std::size_t {
        return (at - address(*slots_[at])) & (slots_.size() - 1);
    }
    [[nodiscard]] auto address(const Key& key) const -> std::size_t {
        return detail::scramble(hash_(key)) & (slots_.size() - 1);
    }
    [[nodiscard]] auto locate(const Key& key) const
        -> std::pair<std::optional<std::size_t>, std::size_t> {
        std::size_t at = address(key);
        for (std::size_t away = 0;; ++away, at = next(at)) {
            if (!slots_[at] || distance(at) < away) {
                return {std::nullopt, away + 1};  // the key would have taken this place
            }
            if (equal_(*slots_[at], key)) {
                return {at, away + 1};
            }
        }
    }
    auto put(Key key) -> void {
        std::size_t at = address(key);
        for (std::size_t away = 0; slots_[at]; ++away, at = next(at)) {
            if (const std::size_t other = distance(at); other < away) {
                std::swap(*slots_[at], key);
                away = other;
            }
        }
        slots_[at] = std::move(key);
    }

    std::vector<std::optional<Key>> slots_ = std::vector<std::optional<Key>>(8);
    std::size_t count_ = 0;
    Hash hash_;
    Equal equal_;
};

// Two tables and two hash functions (Pagh and Rodler): a search looks at two slots. An insertion
// may push elements to their other places, and rebuilds the tables with new functions when that
// goes round in circles.
template <class Key, class Hash = std::hash<Key>, class Equal = std::equal_to<Key>>
class CuckooSet {
public:
    // not_converged, and no change, when no table of a reasonable size separates the keys, because
    // more than two of them have the same hash.
    auto insert(Key key) -> Result<bool> {
        if (contains(key)) {
            return false;
        }
        if (2 * (count_ + 1) <= size_of_one()) {
            if (auto left = put(tables_, seed_, key)) {
                key = std::move(*left);  // the element that found no place, not always the new one
            } else {
                ++count_;
                return true;
            }
        }
        std::vector<Key> all = elements();
        all.push_back(std::move(key));
        for (int attempt = 0; attempt < kMaxAttempts; ++attempt) {
            // Grow when the load asks for it, and after every fourth failure.
            const bool grow = 2 * all.size() > size_of_one() || attempt % 4 == 3;
            const std::size_t size = (attempt == 0 ? size_of_one() : trial_size_) * (grow ? 2 : 1);
            trial_size_ = size;
            Tables fresh{std::vector<std::optional<Key>>(size), std::vector<std::optional<Key>>(size)};
            const std::uint64_t seed = detail::scramble(seed_ + static_cast<std::uint64_t>(attempt) + 1);
            if (std::ranges::none_of(all, [&](const Key& k) { return put(fresh, seed, k).has_value(); })) {
                tables_ = std::move(fresh);
                seed_ = seed;
                count_ = all.size();
                return true;
            }
        }
        return make_error<bool>(MathError::not_converged);
    }
    auto erase(const Key& key) -> bool {
        for (auto& [table, at] : places(key)) {
            auto& slot = tables_.at(table).at(at);
            if (slot && equal_(*slot, key)) {
                slot.reset();
                --count_;
                return true;
            }
        }
        return false;
    }
    [[nodiscard]] auto contains(const Key& key) const -> bool {
        return std::ranges::any_of(places(key), [&](const auto& place) {
            const auto& slot = tables_.at(place.first).at(place.second);
            return slot && equal_(*slot, key);
        });
    }
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto capacity() const -> std::size_t { return 2 * size_of_one(); }
    [[nodiscard]] auto elements() const -> std::vector<Key> {
        std::vector<Key> out;
        for (const auto& slot : tables_ | std::views::join) {
            if (slot) {
                out.push_back(*slot);
            }
        }
        return out;
    }
    [[nodiscard]] auto valid() const -> bool {
        const auto all = elements();
        return all.size() == count_ &&
               std::ranges::all_of(all, [&](const Key& k) { return contains(k); });
    }

private:
    static constexpr int kMaxAttempts = 24;
    using Tables = std::array<std::vector<std::optional<Key>>, 2>;
    [[nodiscard]] auto size_of_one() const -> std::size_t { return tables_.front().size(); }
    [[nodiscard]] auto address(const Key& key, std::size_t table, std::uint64_t seed,
                               std::size_t size) const -> std::size_t {
        return detail::scramble(hash_(key) ^ detail::scramble(seed + table)) & (size - 1);
    }
    [[nodiscard]] auto places(const Key& key) const
        -> std::array<std::pair<std::size_t, std::size_t>, 2> {
        return {std::pair{std::size_t{0}, address(key, 0, seed_, size_of_one())},
                std::pair{std::size_t{1}, address(key, 1, seed_, size_of_one())}};
    }
    // The element without a place when the pushing went on for too long.
    [[nodiscard]] auto put(Tables& tables, std::uint64_t seed, Key key) const -> std::optional<Key> {
        const std::size_t size = tables.front().size();
        std::size_t table = 0;
        for (int kicks = 0; kicks < 2 * std::bit_width(size) + 16; ++kicks) {
            auto& slot = tables.at(table).at(address(key, table, seed, size));
            if (!slot) {
                slot = std::move(key);
                return std::nullopt;
            }
            std::swap(*slot, key);
            table = 1 - table;
        }
        return key;
    }

    Tables tables_{std::vector<std::optional<Key>>(8), std::vector<std::optional<Key>>(8)};
    std::uint64_t seed_ = 1;
    std::size_t trial_size_ = 8;
    std::size_t count_ = 0;
    Hash hash_;
    Equal equal_;
};

struct ProbeCost {
    double hit{};
    double miss{};
};
// The expected number of probes in a large table at a load of 0 <= load < 1, by Knuth's analysis of
// linear probing, and of uniform probing for double hashing. domain_error for another load.
[[nodiscard]] auto linear_probing_cost(double load) -> Result<ProbeCost>;
[[nodiscard]] auto double_hashing_cost(double load) -> Result<ProbeCost>;

// ---- Bloom filter ----------------------------------------------------------------------------

struct BloomPlan {
    std::size_t bits{};
    std::size_t hashes{};
    auto operator==(const BloomPlan&) const -> bool = default;
};
// The smallest filter for `keys` keys whose bloom_error_rate is not above the given one, but for
// rounding; for one key if there are none. domain_error unless 0 < rate < 1; overflow above 2^40 bits.
[[nodiscard]] auto bloom_plan(std::size_t keys, double rate) -> Result<BloomPlan>;
// The probability that a key never inserted is reported, with independent hash functions:
// (1 - (1 - 1/bits)^(hashes keys))^hashes. It takes the bits as independent, and so is slightly
// low. domain_error unless bits and hashes are positive.
[[nodiscard]] auto bloom_error_rate(const BloomPlan& plan, std::size_t keys) -> Result<double>;
// The same without that assumption, from the distribution of the number of bits set; bits times
// hashes times keys steps. overflow above 10^8 of them.
[[nodiscard]] auto bloom_error_rate_exact(const BloomPlan& plan, std::size_t keys) -> Result<double>;

// A set that forgets details: a key inserted is always reported, another one sometimes.
template <class Key, class Hash = std::hash<Key>>
class BloomFilter {
public:
    // domain_error unless bits and hashes are positive; overflow above 2^33 bits or 2^16 hashes.
    [[nodiscard]] static auto make(const BloomPlan& plan) -> Result<BloomFilter> {
        if (plan.bits == 0 || plan.hashes == 0) {
            return make_error<BloomFilter>(MathError::domain_error);
        }
        return plan.bits > std::uint64_t{1} << 33 || plan.hashes > std::size_t{1} << 16
                   ? make_error<BloomFilter>(MathError::overflow)
                   : Result<BloomFilter>{BloomFilter(plan)};
    }
    auto insert(const Key& key) -> void {
        for (const std::size_t at : positions(key)) {
            bits_[at] = true;
        }
    }
    [[nodiscard]] auto may_contain(const Key& key) const -> bool {
        return std::ranges::all_of(positions(key), [&](std::size_t at) { return bits_[at]; });
    }
    [[nodiscard]] auto plan() const -> BloomPlan { return {bits_.size(), hashes_}; }
    [[nodiscard]] auto bits_set() const -> std::size_t {
        return static_cast<std::size_t>(std::ranges::count(bits_, true));
    }

private:
    explicit BloomFilter(const BloomPlan& plan) : bits_(plan.bits), hashes_(plan.hashes) {}
    [[nodiscard]] auto positions(const Key& key) const -> std::vector<std::size_t> {
        std::vector<std::size_t> out;
        std::uint64_t h = hash_(key);
        for (std::size_t i = 0; i < hashes_; ++i) {
            h = detail::scramble(h + i);
            out.push_back(h % bits_.size());
        }
        return out;
    }
    std::vector<bool> bits_;
    std::size_t hashes_;
    Hash hash_;
};

// ---- Disjoint sets and sums ------------------------------------------------------------------

inline constexpr std::size_t kMostElements = std::size_t{1} << 27;

// The sets of a partition of 0 .. n-1, which can be united but not split: union by size with path
// halving, close to constant time for each operation. domain_error for an element not below n.
class DisjointSets {
public:
    // Each element alone. overflow above kMostElements.
    [[nodiscard]] static auto make(std::size_t n) -> Result<DisjointSets>;
    // Elements of one set, and only they, have the same representative.
    [[nodiscard]] auto representative(std::size_t element) -> Result<std::size_t>;
    auto unite(std::size_t a, std::size_t b) -> Result<bool>;  // false: they were together
    [[nodiscard]] auto together(std::size_t a, std::size_t b) -> Result<bool>;
    [[nodiscard]] auto set_size(std::size_t element) -> Result<std::size_t>;
    [[nodiscard]] auto set_count() const -> std::size_t { return sets_; }
    // The sets by their least elements, each ascending.
    [[nodiscard]] auto sets() const -> std::vector<std::vector<std::size_t>>;
    [[nodiscard]] auto valid() const -> bool;

private:
    explicit DisjointSets(std::size_t n);
    [[nodiscard]] auto root(std::size_t element) const -> std::size_t;
    std::vector<std::size_t> parent_;
    std::vector<std::size_t> size_;
    std::size_t sets_;
};

// Prefix sums under changes of single values, in O(lg n) each (Fenwick). overflow, and no change,
// when a partial sum that it stores does not fit; domain_error for a position out of range.
class FenwickTree {
public:
    // n zeros. overflow above kMostElements.
    [[nodiscard]] static auto make(std::size_t n) -> Result<FenwickTree>;
    [[nodiscard]] static auto from(std::span<const std::int64_t> values) -> Result<FenwickTree>;
    auto add(std::size_t at, std::int64_t change) -> Result<void>;
    [[nodiscard]] auto prefix_sum(std::size_t count) const -> Result<std::int64_t>;  // of the first
    [[nodiscard]] auto range_sum(std::size_t first, std::size_t last) const -> Result<std::int64_t>;
    // The least count whose prefix sum is at least the target, for values that are not negative;
    // size() + 1 when the whole sum is less.
    [[nodiscard]] auto count_reaching(std::int64_t target) const -> std::size_t;
    [[nodiscard]] auto size() const -> std::size_t { return sums_.size(); }

private:
    explicit FenwickTree(std::size_t n) : sums_(n) {}
    std::vector<std::int64_t> sums_;
};

// Products of ranges in an associative operation with an identity, in O(lg n) for each change or
// question. The operation need not be commutative.
template <class T, class Op = std::plus<T>>
class SegmentTree {
public:
    explicit SegmentTree(std::vector<T> values, T identity = {}, Op op = {})
        : leaves_(values.size()), identity_(std::move(identity)), op_(std::move(op)),
          nodes_(2 * leaves_, identity_) {
        std::ranges::move(values, nodes_.begin() + static_cast<std::ptrdiff_t>(leaves_));
        for (std::size_t i = leaves_; i-- > 1;) {
            nodes_[i] = op_(nodes_.at(2 * i), nodes_.at(2 * i + 1));
        }
    }
    // domain_error unless at < size().
    auto set(std::size_t at, T value) -> Result<void> {
        if (at >= leaves_) {
            return make_error<void>(MathError::domain_error);
        }
        std::size_t i = at + leaves_;
        nodes_[i] = std::move(value);
        for (i /= 2; i > 0; i /= 2) {
            nodes_[i] = op_(nodes_.at(2 * i), nodes_.at(2 * i + 1));
        }
        return {};
    }
    // The product of the elements first .. last-1, the identity for none. domain_error unless
    // first <= last <= size().
    [[nodiscard]] auto product(std::size_t first, std::size_t last) const -> Result<T> {
        if (first > last || last > leaves_) {
            return make_error<T>(MathError::domain_error);
        }
        T left = identity_;
        T right = identity_;
        for (first += leaves_, last += leaves_; first < last; first /= 2, last /= 2) {
            if (first % 2 == 1) {
                left = op_(left, nodes_[first++]);
            }
            if (last % 2 == 1) {
                right = op_(nodes_[--last], right);
            }
        }
        return op_(left, right);
    }
    [[nodiscard]] auto size() const -> std::size_t { return leaves_; }

private:
    std::size_t leaves_;
    T identity_;
    Op op_;
    std::vector<T> nodes_;  // node i covers nodes 2i and 2i+1; the leaves start at size()
};

// ---- Priority queues (5.2.3) -----------------------------------------------------------------
// push, top, pop (the least element first) and merge, which empties the other queue. top and pop
// answer domain_error when the queue is empty. merge copies the other queue's nodes, so it takes
// time in proportion to that queue, however few comparisons it needs.

// Names a node of a queue that supports decrease().
struct QueueHandle {
    std::size_t node{};
    std::uint64_t stamp{};
    auto operator==(const QueueHandle&) const -> bool = default;
};

// A binary heap-ordered tree whose shortest way down is always to the right, so that two of them
// merge along their right paths (Crane). O(lg n) for push, pop and merging.
template <class Key, class Less = std::less<Key>>
class LeftistHeap {
public:
    explicit LeftistHeap(Less less = {}) : less_(std::move(less)) {}
    auto push(Key key) -> void {
        root_ = meld(root_, nodes_.make({.key = std::move(key)}));
    }
    [[nodiscard]] auto top() const -> Result<Key> {
        return root_ == kNil ? make_error<Key>(MathError::domain_error)
                             : Result<Key>{nodes_[root_].key};
    }
    auto pop() -> Result<Key> {
        return top().transform([&](Key key) {
            const std::size_t old = root_;
            root_ = meld(nodes_[old].left, nodes_[old].right);
            nodes_.release(old);
            return key;
        });
    }
    auto merge(LeftistHeap& other) -> void {
        if (std::addressof(other) == this) {
            return;
        }
        const std::size_t shift = nodes_.absorb(other.nodes_, [](Node& node, std::size_t by) {
            node.left = detail::shifted(node.left, by);
            node.right = detail::shifted(node.right, by);
        });
        root_ = meld(root_, detail::shifted(std::exchange(other.root_, kNil), shift));
    }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto valid() const -> bool {
        std::size_t seen = 0;
        std::vector<std::size_t> todo;
        if (root_ != kNil) {
            todo.push_back(root_);
        }
        while (!todo.empty()) {
            const Node& node = nodes_[todo.back()];
            todo.pop_back();
            ++seen;
            if (rank(node.left) < rank(node.right) || node.rank != rank(node.right) + 1) {
                return false;
            }
            for (const std::size_t child : {node.left, node.right}) {
                if (child != kNil) {
                    if (less_(nodes_[child].key, node.key)) {
                        return false;
                    }
                    todo.push_back(child);
                }
            }
        }
        return seen == size();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Node {
        Key key;
        std::size_t left = detail::kNil;
        std::size_t right = detail::kNil;
        std::size_t rank = 1;  // nodes on the way down to the right
    };
    [[nodiscard]] auto rank(std::size_t at) const -> std::size_t {
        return at == kNil ? 0 : nodes_[at].rank;
    }
    [[nodiscard]] auto meld(std::size_t a, std::size_t b) -> std::size_t {
        if (a == kNil || b == kNil) {
            return a == kNil ? b : a;
        }
        if (less_(nodes_[b].key, nodes_[a].key)) {
            std::swap(a, b);
        }
        Node& node = nodes_[a];
        node.right = meld(node.right, b);
        if (rank(node.left) < rank(node.right)) {
            std::swap(node.left, node.right);
        }
        node.rank = rank(node.right) + 1;
        return a;
    }

    Less less_;
    detail::Pool<Node> nodes_;
    std::size_t root_ = kNil;
};

// A forest of binomial trees, at most one of each size 2^k, like the binary digits of n
// (Vuillemin). O(lg n) for pop and merging, O(1) on average for push.
template <class Key, class Less = std::less<Key>>
class BinomialHeap {
public:
    explicit BinomialHeap(Less less = {}) : less_(std::move(less)) {}
    auto push(Key key) -> void { carry(nodes_.make({.key = std::move(key), .children = {}})); }
    [[nodiscard]] auto top() const -> Result<Key> {
        return least().transform([&](std::size_t k) { return nodes_[trees_[k]].key; });
    }
    auto pop() -> Result<Key> {
        return least().transform([&](std::size_t k) {
            const std::size_t old = std::exchange(trees_[k], kNil);
            for (const std::size_t child : std::exchange(nodes_[old].children, {})) {
                carry(child);
            }
            nodes_.release(old);
            return nodes_[old].key;
        });
    }
    auto merge(BinomialHeap& other) -> void {
        if (std::addressof(other) == this) {
            return;
        }
        const std::size_t shift = nodes_.absorb(other.nodes_, [](Node& node, std::size_t by) {
            for (std::size_t& child : node.children) {
                child += by;
            }
        });
        for (const std::size_t tree : std::exchange(other.trees_, {})) {
            if (tree != kNil) {
                carry(tree + shift);
            }
        }
    }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto valid() const -> bool {
        for (std::size_t k = 0; k < trees_.size(); ++k) {
            if ((trees_[k] != kNil) != (((size() >> k) & 1U) != 0) ||
                (trees_[k] != kNil && !binomial(trees_[k], k))) {
                return false;
            }
        }
        return trees_.size() >= static_cast<std::size_t>(std::bit_width(size()));
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Node {
        Key key;
        std::vector<std::size_t> children;  // child i is the root of a tree of size 2^i
    };
    [[nodiscard]] auto least() const -> Result<std::size_t> {
        std::size_t best = kNil;
        for (std::size_t k = 0; k < trees_.size(); ++k) {
            if (trees_[k] != kNil &&
                (best == kNil || less_(nodes_[trees_[k]].key, nodes_[trees_[best]].key))) {
                best = k;
            }
        }
        return best == kNil ? make_error<std::size_t>(MathError::domain_error)
                            : Result<std::size_t>{best};
    }
    // Adds a tree as binary addition does: two of one size make one of the next.
    auto carry(std::size_t tree) -> void {
        for (std::size_t k = nodes_[tree].children.size();; ++k) {
            if (k >= trees_.size()) {
                trees_.resize(k + 1, kNil);
            }
            if (trees_[k] == kNil) {
                trees_[k] = tree;
                return;
            }
            std::size_t other = std::exchange(trees_[k], kNil);
            if (less_(nodes_[other].key, nodes_[tree].key)) {
                std::swap(other, tree);
            }
            nodes_[tree].children.push_back(other);
        }
    }
    [[nodiscard]] auto binomial(std::size_t at, std::size_t k) const -> bool {
        const auto& children = nodes_[at].children;
        for (std::size_t i = 0; i < children.size(); ++i) {
            if (less_(nodes_[children[i]].key, nodes_[at].key) || !binomial(children[i], i)) {
                return false;
            }
        }
        return children.size() == k;
    }

    Less less_;
    detail::Pool<Node> nodes_;
    std::vector<std::size_t> trees_;  // by size
};

// One heap-ordered tree of any shape; pop pairs the children up from left to right and then merges
// from right to left (Fredman, Sedgewick, Sleator, Tarjan). O(lg n) amortized.
template <class Key, class Less = std::less<Key>>
class PairingHeap {
public:
    explicit PairingHeap(Less less = {}) : less_(std::move(less)) {}
    auto push(Key key) -> QueueHandle {
        const std::size_t at = nodes_.make({.key = std::move(key), .stamp = ++stamp_});
        root_ = meld(root_, at);
        return {at, stamp_};
    }
    [[nodiscard]] auto top() const -> Result<Key> {
        return root_ == kNil ? make_error<Key>(MathError::domain_error)
                             : Result<Key>{nodes_[root_].key};
    }
    auto pop() -> Result<Key> {
        return top().transform([&](Key key) {
            std::vector<std::size_t> pairs;
            for (std::size_t at = nodes_[root_].child; at != kNil;) {
                const std::size_t mate = nodes_[at].next;
                const std::size_t rest = mate == kNil ? kNil : nodes_[mate].next;
                pairs.push_back(meld(cut(at), mate == kNil ? kNil : cut(mate)));
                at = rest;
            }
            nodes_[root_].stamp = 0;
            nodes_.release(std::exchange(root_, kNil));
            for (const std::size_t tree : pairs | std::views::reverse) {
                root_ = meld(root_, tree);
            }
            return key;
        });
    }
    // Replaces the key of an element by one that is not greater. domain_error when the element has
    // been popped or the key is greater.
    auto decrease(QueueHandle handle, Key key) -> Result<void> {
        if (!alive(handle) || less_(nodes_[handle.node].key, key)) {
            return make_error<void>(MathError::domain_error);
        }
        const std::size_t at = handle.node;
        nodes_[at].key = std::move(key);
        if (at != root_) {
            const std::size_t before = nodes_[at].previous;
            const std::size_t after = nodes_[at].next;
            (nodes_[before].child == at ? nodes_[before].child : nodes_[before].next) = after;
            if (after != kNil) {
                nodes_[after].previous = before;
            }
            root_ = meld(root_, cut(at));
        }
        return {};
    }
    // Handles of the other queue are no longer good for it nor for this one.
    auto merge(PairingHeap& other) -> void {
        if (std::addressof(other) == this) {
            return;
        }
        const std::size_t shift = nodes_.absorb(other.nodes_, [&](Node& node, std::size_t by) {
            node.child = detail::shifted(node.child, by);
            node.next = detail::shifted(node.next, by);
            node.previous = detail::shifted(node.previous, by);
        });
        root_ = meld(root_, detail::shifted(std::exchange(other.root_, kNil), shift));
    }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto valid() const -> bool {
        std::size_t seen = 0;
        std::vector<std::size_t> todo;
        if (root_ != kNil) {
            todo.push_back(root_);
        }
        while (!todo.empty()) {
            const std::size_t at = todo.back();
            todo.pop_back();
            ++seen;
            std::size_t before = at;
            for (std::size_t child = nodes_[at].child; child != kNil; child = nodes_[child].next) {
                if (nodes_[child].previous != before || less_(nodes_[child].key, nodes_[at].key) ||
                    nodes_[child].stamp == 0) {
                    return false;
                }
                todo.push_back(child);
                before = child;
            }
        }
        return seen == size();
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Node {
        Key key;
        std::uint64_t stamp = 0;  // 0 once popped
        std::size_t child = detail::kNil;
        std::size_t next = detail::kNil;      // the next child of the same parent
        std::size_t previous = detail::kNil;  // the child before, or the parent
    };
    [[nodiscard]] auto alive(QueueHandle handle) const -> bool {
        return handle.node < nodes_.size() && handle.stamp != 0 &&
               nodes_[handle.node].stamp == handle.stamp;
    }
    auto cut(std::size_t at) -> std::size_t {
        nodes_[at].next = kNil;
        nodes_[at].previous = kNil;
        return at;
    }
    [[nodiscard]] auto meld(std::size_t a, std::size_t b) -> std::size_t {
        if (a == kNil || b == kNil) {
            return a == kNil ? b : a;
        }
        if (less_(nodes_[b].key, nodes_[a].key)) {
            std::swap(a, b);
        }
        const std::size_t first = nodes_[a].child;
        nodes_[b].next = first;
        nodes_[b].previous = a;
        if (first != kNil) {
            nodes_[first].previous = b;
        }
        nodes_[a].child = b;
        return a;
    }

    Less less_;
    detail::Pool<Node> nodes_;
    std::size_t root_ = kNil;
    std::uint64_t stamp_ = 0;
};

// A forest that is put in order only when an element is popped; a node that loses a second child is
// cut off as well (Fredman and Tarjan). O(1) amortized for push and decrease, O(lg n) for pop.
template <class Key, class Less = std::less<Key>>
class FibonacciHeap {
public:
    explicit FibonacciHeap(Less less = {}) : less_(std::move(less)) {}
    auto push(Key key) -> QueueHandle {
        const std::size_t at = nodes_.make({.key = std::move(key), .stamp = ++stamp_});
        add_root(at);
        return {at, stamp_};
    }
    [[nodiscard]] auto top() const -> Result<Key> {
        return least_ == kNil ? make_error<Key>(MathError::domain_error)
                              : Result<Key>{nodes_[least_].key};
    }
    auto pop() -> Result<Key> {
        return top().transform([&](Key key) {
            const std::size_t old = least_;
            while (nodes_[old].child != kNil) {
                const std::size_t child = nodes_[old].child;
                detach(child, nodes_[old].child);
                nodes_[child].parent = kNil;
                nodes_[child].marked = false;
                attach(child, roots_);
            }
            detach(old, roots_);
            nodes_[old].stamp = 0;
            nodes_.release(old);
            consolidate();
            return key;
        });
    }
    // As for PairingHeap.
    auto decrease(QueueHandle handle, Key key) -> Result<void> {
        const std::size_t at = handle.node;
        if (at >= nodes_.size() || handle.stamp == 0 || nodes_[at].stamp != handle.stamp ||
            less_(nodes_[at].key, key)) {
            return make_error<void>(MathError::domain_error);
        }
        nodes_[at].key = std::move(key);
        const std::size_t parent = nodes_[at].parent;
        if (parent != kNil && less_(nodes_[at].key, nodes_[parent].key)) {
            cut(at);
        }
        if (less_(nodes_[at].key, nodes_[least_].key)) {
            least_ = at;
        }
        return {};
    }
    auto merge(FibonacciHeap& other) -> void {
        if (std::addressof(other) == this) {
            return;
        }
        const std::size_t shift = nodes_.absorb(other.nodes_, [&](Node& node, std::size_t by) {
            node.child = detail::shifted(node.child, by);
            node.next = detail::shifted(node.next, by);
            node.previous = detail::shifted(node.previous, by);
            node.parent = detail::shifted(node.parent, by);
        });
        other.least_ = kNil;
        for (std::size_t at = detail::shifted(std::exchange(other.roots_, kNil), shift);
             at != kNil;) {
            const std::size_t next = nodes_[at].next;
            add_root(at);
            at = next;
        }
    }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.in_use(); }
    [[nodiscard]] auto valid() const -> bool {
        std::size_t seen = 0;
        if (!sound(roots_, kNil, seen) || seen != size() || (least_ == kNil) != (seen == 0)) {
            return false;
        }
        for (std::size_t at = roots_; at != kNil; at = nodes_[at].next) {
            if (less_(nodes_[at].key, nodes_[least_].key)) {
                return false;
            }
        }
        return true;
    }

private:
    static constexpr std::size_t kNil = detail::kNil;
    struct Node {
        Key key;
        std::uint64_t stamp = 0;
        std::size_t parent = detail::kNil;
        std::size_t child = detail::kNil;
        std::size_t next = detail::kNil;
        std::size_t previous = detail::kNil;
        std::size_t degree = 0;
        bool marked = false;  // has lost a child since it got its parent
    };
    auto attach(std::size_t at, std::size_t& list) -> void {
        nodes_[at].previous = kNil;
        nodes_[at].next = list;
        if (list != kNil) {
            nodes_[list].previous = at;
        }
        list = at;
    }
    auto detach(std::size_t at, std::size_t& list) -> void {
        const std::size_t before = nodes_[at].previous;
        const std::size_t after = nodes_[at].next;
        (before == kNil ? list : nodes_[before].next) = after;
        if (after != kNil) {
            nodes_[after].previous = before;
        }
    }
    auto add_root(std::size_t at) -> void {
        attach(at, roots_);
        if (least_ == kNil || less_(nodes_[at].key, nodes_[least_].key)) {
            least_ = at;
        }
    }
    auto cut(std::size_t at) -> void {
        for (std::size_t parent = nodes_[at].parent; parent != kNil; parent = nodes_[at].parent) {
            detach(at, nodes_[parent].child);
            --nodes_[parent].degree;
            nodes_[at].parent = kNil;
            nodes_[at].marked = false;
            attach(at, roots_);
            if (nodes_[parent].parent == kNil) {
                return;
            }
            if (!nodes_[parent].marked) {
                nodes_[parent].marked = true;
                return;
            }
            at = parent;
        }
    }
    // Joins roots of the same degree until all degrees differ.
    auto consolidate() -> void {
        std::vector<std::size_t> by_degree;
        for (std::size_t at = std::exchange(roots_, kNil); at != kNil;) {
            const std::size_t next = nodes_[at].next;
            std::size_t tree = at;
            while (true) {
                const std::size_t degree = nodes_[tree].degree;
                if (degree >= by_degree.size()) {
                    by_degree.resize(degree + 1, kNil);
                }
                if (by_degree[degree] == kNil) {
                    by_degree[degree] = tree;
                    break;
                }
                std::size_t other = std::exchange(by_degree[degree], kNil);
                if (less_(nodes_[other].key, nodes_[tree].key)) {
                    std::swap(other, tree);
                }
                attach(other, nodes_[tree].child);
                nodes_[other].parent = tree;
                nodes_[other].marked = false;
                ++nodes_[tree].degree;
            }
            at = next;
        }
        least_ = kNil;
        for (const std::size_t tree : by_degree) {
            if (tree != kNil) {
                add_root(tree);
            }
        }
    }
    // Order, links and degrees; and that a tree whose root has degree d has at least F(d+2) nodes.
    [[nodiscard]] auto sound(std::size_t list, std::size_t parent, std::size_t& seen) const -> bool {
        std::size_t before = kNil;
        std::size_t children = 0;
        for (std::size_t at = list; at != kNil; before = std::exchange(at, nodes_[at].next)) {
            const Node& node = nodes_[at];
            ++children;
            const std::size_t outside = seen++;
            if (node.parent != parent || node.previous != before || node.stamp == 0 ||
                (parent != kNil && less_(node.key, nodes_[parent].key)) ||
                !sound(node.child, at, seen)) {
                return false;
            }
            std::size_t small = 1;
            std::size_t large = 1;
            for (std::size_t d = 0; d < node.degree; ++d) {
                small = std::exchange(large, small + large);
            }
            if (seen - outside < large) {
                return false;
            }
        }
        return parent == kNil || children == nodes_[parent].degree;
    }

    Less less_;
    detail::Pool<Node> nodes_;
    std::size_t roots_ = kNil;
    std::size_t least_ = kNil;
    std::uint64_t stamp_ = 0;
};

}  // namespace nimblecas::structures
