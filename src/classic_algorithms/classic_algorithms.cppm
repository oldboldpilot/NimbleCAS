// NimbleCAS classic_algorithms: trees on indices, Huffman codes, storage allocation, and some famous
// small algorithms.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.classic_algorithms;

import std;
import nimblecas.core;

export namespace nimblecas::classic {

using Index = std::size_t;
using Link = std::optional<Index>;
using Indices = std::vector<Index>;

// ---- Binary trees (2.3.1) --------------------------------------------------------------------------

// Nodes 0, ..., n-1 with links to their children. In the functions below links that do not form one
// tree with all the nodes are a domain_error. No function recurses, so the depth does not matter.
struct BinaryTree {
    std::vector<Link> left;
    std::vector<Link> right;
    Link root;
    [[nodiscard]] auto size() const -> std::size_t { return left.size(); }
    auto operator==(const BinaryTree&) const -> bool = default;
};
[[nodiscard]] auto is_tree(const BinaryTree& tree) -> bool;
[[nodiscard]] auto preorder(const BinaryTree& tree) -> Result<Indices>;    // node, left, right
[[nodiscard]] auto inorder(const BinaryTree& tree) -> Result<Indices>;     // left, node, right
[[nodiscard]] auto postorder(const BinaryTree& tree) -> Result<Indices>;   // left, right, node
[[nodiscard]] auto level_order(const BinaryTree& tree) -> Result<Indices>;
// The only tree with these orders. domain_error if there is none.
[[nodiscard]] auto tree_from_orders(std::span<const Index> preorder, std::span<const Index> inorder)
    -> Result<BinaryTree>;
// Whether there is a map of the nodes that keeps left and right: the same shape.
[[nodiscard]] auto same_shape(const BinaryTree& a, const BinaryTree& b) -> Result<bool>;

// A tree in which each empty link leads to the neighbour in inorder, so that a walk needs no stack
// (2.3.1, Perlis and Thornton).
class ThreadedTree {
public:
    [[nodiscard]] static auto from(const BinaryTree& tree) -> Result<ThreadedTree>;
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.size(); }
    // Empty at the ends. domain_error for a node that does not exist.
    [[nodiscard]] auto next(Index node) const -> Result<Link>;
    [[nodiscard]] auto previous(Index node) const -> Result<Link>;
    [[nodiscard]] auto first() const -> Link;
    // A new node, with the number size(), as the right or left child of a node; what was there
    // becomes its child on the same side. In an empty tree it is the root, and `node` is not used.
    auto insert_right(Index node) -> Result<Index>;
    auto insert_left(Index node) -> Result<Index>;
    [[nodiscard]] auto to_tree() const -> BinaryTree;

private:
    struct Side {
        Link to;
        bool thread = true;
        auto operator==(const Side&) const -> bool = default;
    };
    struct Node {
        std::array<Side, 2> side;  // left, right
    };
    [[nodiscard]] auto step(Index node, std::size_t direction) const -> Result<Link>;
    auto insert(Index node, std::size_t direction) -> Result<Index>;
    std::vector<Node> nodes_;
    Link root_;
};

// ---- Forests (2.3.2) -------------------------------------------------------------------------------

struct Forest {
    Indices roots;
    std::vector<Indices> children;  // in order
    auto operator==(const Forest&) const -> bool = default;
};
// The natural correspondence: left is the first child, right the next sibling. Preorder is kept, and
// postorder of the forest is inorder of the tree. domain_error if it is no forest.
[[nodiscard]] auto to_binary_tree(const Forest& forest) -> Result<BinaryTree>;
[[nodiscard]] auto to_forest(const BinaryTree& tree) -> Result<Forest>;
[[nodiscard]] auto preorder(const Forest& forest) -> Result<Indices>;
[[nodiscard]] auto postorder(const Forest& forest) -> Result<Indices>;

// A map of the nodes of a on those of b that keeps roots and children, in any order; empty if there
// is none.
[[nodiscard]] auto forest_isomorphism(const Forest& a, const Forest& b) -> Result<std::optional<Indices>>;
// The same for trees without a root on the nodes 0, ..., n-1, given by their n - 1 edges.
// domain_error if they are not trees.
using Edges = std::vector<std::pair<Index, Index>>;
[[nodiscard]] auto free_tree_isomorphism(std::size_t n, const Edges& a, const Edges& b)
    -> Result<std::optional<Indices>>;

// ---- Huffman codes (2.3.4.5) -------------------------------------------------------------------------

struct PrefixCode {
    std::vector<Indices> words;   // digits below the radix, for each symbol
    std::uint64_t cost{};         // the sum of weight times length
    auto operator==(const PrefixCode&) const -> bool = default;
};
// A prefix code of least cost for these weights. Words of the same length are in the order of their
// symbols, and shorter ones come first (canonical). A single symbol has the empty word. domain_error
// for no weights or a radix below 2, overflow if the cost does not fit.
[[nodiscard]] auto huffman_code(std::span<const std::uint64_t> weights, std::size_t radix = 2)
    -> Result<PrefixCode>;
// domain_error for a symbol out of range; for digits that are no sequence of words; and for a code
// that is not free of prefixes or has an empty word.
[[nodiscard]] auto encode(const PrefixCode& code, std::span<const Index> symbols) -> Result<Indices>;
[[nodiscard]] auto decode(const PrefixCode& code, std::span<const Index> digits) -> Result<Indices>;

// ---- Dynamic storage allocation (2.5), as models that hold no storage ----------------------------------

enum class FitPolicy : std::uint8_t { first_fit, next_fit, best_fit, worst_fit };
struct Block {
    std::size_t start{};
    std::size_t size{};
    auto operator<=>(const Block&) const = default;
};
class FitPool {
public:
    FitPool(std::size_t capacity, FitPolicy policy);
    // The start of the block: from the first hole that is large enough; the first one behind the
    // last allocation, and around; the smallest; or the greatest. domain_error for size 0, overflow
    // if no hole is large enough.
    auto allocate(std::size_t size) -> Result<std::size_t>;
    auto release(std::size_t start) -> Result<void>;  // domain_error if no block starts there
    [[nodiscard]] auto holes() const -> std::vector<Block>;  // ascending; no two touch
    [[nodiscard]] auto in_use() const -> std::size_t;
    [[nodiscard]] auto valid() const -> bool;

private:
    std::size_t capacity_;
    FitPolicy policy_;
    std::map<std::size_t, std::size_t> free_;  // start and size
    std::map<std::size_t, std::size_t> used_;
    std::size_t rover_ = 0;
};
// Blocks of 2^k words at multiples of their size. A block that is released joins its buddy.
class BuddyPool {
public:
    // 2^order words. domain_error above order 40.
    [[nodiscard]] static auto make(std::size_t order) -> Result<BuddyPool>;
    // Rounds up to a power of two. The hole used is the lowest of the smallest that are large enough.
    auto allocate(std::size_t size) -> Result<Block>;
    auto release(std::size_t start) -> Result<void>;
    [[nodiscard]] auto holes() const -> std::vector<Block>;  // ascending
    [[nodiscard]] auto in_use() const -> std::size_t;
    [[nodiscard]] auto valid() const -> bool;

private:
    explicit BuddyPool(std::size_t order) : free_(order + 1) { free_.back().insert(0); }
    std::vector<std::set<std::size_t>> free_;   // the starts of the holes of 2^k words
    std::map<std::size_t, std::size_t> used_;   // start and order
};

// ---- Permutations of a deck, a circle and a sequence -----------------------------------------------------

// The order in which each m-th of n people in a circle leaves it, numbered from 0 (1.3.2). O(n lg n).
// domain_error for m = 0, overflow for more than 2^26 people.
[[nodiscard]] auto josephus_order(std::size_t n, std::uint64_t m) -> Result<Indices>;
// The last one, in time O(m lg n) for small m and never more than O(n). domain_error for n = 0 or
// m = 0; overflow for n above 2^62; not_converged after 2^26 steps, which needs a large m.
[[nodiscard]] auto josephus_survivor(std::uint64_t n, std::uint64_t m) -> Result<std::uint64_t>;

enum class Shuffle : std::uint8_t { out, in };  // whether the top card stays on top
// A perfect shuffle: entry i of the answer is the old place of the card at place i. domain_error for
// an odd number of cards, overflow above kMostCards.
inline constexpr std::size_t kMostCards = std::size_t{1} << 26;
[[nodiscard]] auto perfect_shuffle(std::size_t cards, Shuffle kind) -> Result<Indices>;
// The number of shuffles that restore the deck, in time O(cards). domain_error for an odd number of
// cards; overflow above kMostCards.
[[nodiscard]] auto shuffle_order(std::size_t cards, Shuffle kind) -> Result<std::uint64_t>;
// The shuffles that bring the top card to a place (Elmsley). domain_error unless place < cards.
[[nodiscard]] auto shuffles_to_place(std::size_t cards, std::size_t place) -> Result<std::vector<Shuffle>>;

struct Cycle {
    std::uint64_t start{};        // the first index that belongs to the cycle
    std::uint64_t length{};
    std::uint64_t evaluations{};  // of the function
    auto operator==(const Cycle&) const -> bool = default;
};
// The cycle of x, f(x), f(f(x)), ... in constant space (3.1). not_converged if `budget`
// evaluations are not enough. Floyd's method has two walkers of speeds 1 and 2.
template <std::equality_comparable T, class F>
[[nodiscard]] auto floyd_cycle(const T& x, F f, std::uint64_t budget = 100000000) -> Result<Cycle>;
// Brent's keeps the value at the last power of two; it mostly needs fewer evaluations.
template <std::equality_comparable T, class F>
[[nodiscard]] auto brent_cycle(const T& x, F f, std::uint64_t budget = 100000000) -> Result<Cycle>;

// ---- Squares ---------------------------------------------------------------------------------------------

using Square = std::vector<std::vector<std::uint64_t>>;
// The numbers 1 to n^2 with equal sums of rows, columns and both diagonals: the Siamese method for
// odd n, complements for multiples of 4, and Conway's method for the rest. domain_error for n = 2 and
// n = 0, overflow above 4000.
[[nodiscard]] auto magic_square(std::size_t n) -> Result<Square>;
[[nodiscard]] auto is_magic_square(const Square& square) -> bool;

// Each number from 0 to n - 1 once in each row and column.
[[nodiscard]] auto is_latin(const Square& square) -> bool;
// Whether every pair of numbers occurs in some cell. domain_error unless both are Latin and of the
// same size.
[[nodiscard]] auto are_orthogonal(const Square& a, const Square& b) -> Result<bool>;
// q - 1 Latin squares, each two of them orthogonal, from the field of q elements. domain_error unless
// q is a prime power, overflow above 128.
[[nodiscard]] auto orthogonal_latin_squares(std::size_t q) -> Result<std::vector<Square>>;
// A square orthogonal to this one, from disjoint transversals (Parker), or none if none exists.
// not_converged after `budget` steps of the search; quick up to order 7. domain_error if
// the square is not Latin, overflow above order 64.
[[nodiscard]] auto orthogonal_mate(const Square& square, std::size_t budget = 10000000)
    -> Result<std::optional<Square>>;

// ---- Definitions of the templates --------------------------------------------------------------------------

namespace detail {

// The first index of the cycle, from its length, and the evaluations so far.
template <class T, class F>
[[nodiscard]] auto finish_cycle(const T& x, F& f, std::uint64_t length, std::uint64_t used, std::uint64_t budget) -> Result<Cycle> {
    T ahead = x;
    T behind = x;
    for (std::uint64_t i = 0; i < length; ++i, ++used) {
        if (used >= budget) {
            return make_error<Cycle>(MathError::not_converged);
        }
        ahead = f(ahead);
    }
    std::uint64_t start = 0;
    for (; !(ahead == behind); ++start, used += 2) {
        if (used + 2 > budget) {
            return make_error<Cycle>(MathError::not_converged);
        }
        ahead = f(ahead);
        behind = f(behind);
    }
    return Cycle{.start = start, .length = length, .evaluations = used};
}

}  // namespace detail

template <std::equality_comparable T, class F>
auto floyd_cycle(const T& x, F f, std::uint64_t budget) -> Result<Cycle> {
    T slow = x;
    T fast = x;
    std::uint64_t used = 0;
    do {
        if (used + 3 > budget) {
            return make_error<Cycle>(MathError::not_converged);
        }
        slow = f(slow);
        fast = f(f(fast));
        used += 3;
    } while (!(slow == fast));
    // Both are on the cycle now; one round gives its length.
    std::uint64_t length = 0;
    do {
        if (used >= budget) {
            return make_error<Cycle>(MathError::not_converged);
        }
        fast = f(fast);
        ++used;
        ++length;
    } while (!(slow == fast));
    return detail::finish_cycle(x, f, length, used, budget);
}

template <std::equality_comparable T, class F>
auto brent_cycle(const T& x, F f, std::uint64_t budget) -> Result<Cycle> {
    T kept = x;
    T at = x;
    std::uint64_t used = 0;
    std::uint64_t power = 1;
    std::uint64_t length = 0;
    do {
        if (used >= budget) {
            return make_error<Cycle>(MathError::not_converged);
        }
        if (length == power) {
            kept = at;
            power *= 2;
            length = 0;
        }
        at = f(at);
        ++used;
        ++length;
    } while (!(kept == at));
    return detail::finish_cycle(x, f, length, used, budget);
}

}  // namespace nimblecas::classic
