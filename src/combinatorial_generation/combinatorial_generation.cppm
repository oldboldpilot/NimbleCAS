// NimbleCAS combinatorial generation: every object of a kind, one after the other.
// @author Olumuyiwa Oluwasanmi
//
// A generator returns a Sequence: a lazy range that holds only the object it is at. It is a value,
// it can be read any number of times with begin(), and it works with range-for and std::views. The
// reference an iterator gives is good until the iterator moves, so copy what must be kept.
//
// A kind without objects gives an empty sequence, and the empty object counts: there is one
// permutation of nothing. Elements are numbered from 0. An object of more than kMostEntries entries
// is an overflow.

export module nimblecas.combinatorial_generation;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::generation {
struct Maker;  // makes the cursors; only the functions below use it
}

export namespace nimblecas::generation {

using Tuple = std::vector<std::size_t>;
inline constexpr std::size_t kMostEntries = std::size_t{1} << 20;

// A cursor stands at an object; advance() moves to the next one, or returns false behind the last.
template <class C>
concept Cursor = std::copyable<C> && requires(C c, const C& k) {
    { k.current() } -> std::same_as<const typename C::Object&>;
    { c.advance() } -> std::same_as<bool>;
};

template <Cursor C>
class Sequence : public std::ranges::view_interface<Sequence<C>> {
public:
    class Iterator {
    public:
        using iterator_concept = std::input_iterator_tag;
        using value_type = typename C::Object;
        using difference_type = std::ptrdiff_t;
        Iterator() = default;
        explicit Iterator(std::optional<C> at) : at_(std::move(at)) {}
        // Not to be called at the end.
        [[nodiscard]] auto operator*() const -> const value_type& { return at_->current(); }
        auto operator++() -> Iterator& {
            if (at_ && !at_->advance()) {
                at_.reset();
            }
            return *this;
        }
        auto operator++(int) -> void { ++*this; }
        [[nodiscard]] auto operator==(std::default_sentinel_t) const -> bool { return !at_; }

    private:
        std::optional<C> at_;
    };

    Sequence() = default;  // empty
    explicit Sequence(C first) : first_(std::move(first)) {}
    [[nodiscard]] auto begin() const -> Iterator { return Iterator{first_}; }
    [[nodiscard]] auto end() const -> std::default_sentinel_t { return {}; }
    // The cursor at the first object, if there is one.
    [[nodiscard]] auto first() const -> const std::optional<C>& { return first_; }

private:
    std::optional<C> first_;
};

// ---- Tuples ------------------------------------------------------------------------------------

class TupleCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return digits_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit TupleCursor(Tuple radices) : radices_(std::move(radices)), digits_(radices_.size()) {}

    Tuple radices_;
    Tuple digits_;
};
class GrayTupleCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return digits_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit GrayTupleCursor(Tuple radices);

    Tuple radices_;
    Tuple digits_;
    Tuple places_;  // those with a radix above 1, the last one first
    Tuple focus_;   // where the next change is
    std::vector<bool> down_;
};
// Every tuple with 0 <= t[i] < radices[i], in lexicographic order. A radix of 0 gives none.
[[nodiscard]] auto tuples(Tuple radices) -> Sequence<TupleCursor>;
// The same tuples from 0...0 on in reflected Gray order: from one to the next a single entry
// changes, by one. Loopless: constant time for each step (7.2.1.1, Algorithm H).
[[nodiscard]] auto gray_tuples(Tuple radices) -> Sequence<GrayTupleCursor>;

// The k-th number in the binary reflected Gray order, and the inverse.
[[nodiscard]] constexpr auto gray_code(std::uint64_t k) -> std::uint64_t { return k ^ (k >> 1); }
[[nodiscard]] auto gray_rank(std::uint64_t code) -> std::uint64_t;
// The coordinates to flip, 2^n of them, for a cyclic Gray code of n bits in which the numbers of
// flips of any two coordinates differ by at most two. domain_error unless 1 <= n <= 24.
[[nodiscard]] auto balanced_gray_code(std::size_t bits) -> Result<Tuple>;

// The lexicographically first cycle of m^n digits below m that has every word of length n once.
// domain_error for m = 0 or n = 0; overflow above 2^26 digits.
[[nodiscard]] auto de_bruijn_sequence(std::size_t m, std::size_t n) -> Result<Tuple>;

// ---- Permutations ------------------------------------------------------------------------------

class ArrangementCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return items_; }
    auto advance() -> bool { return std::ranges::next_permutation(items_).found; }

private:
    friend struct Maker;
    explicit ArrangementCursor(Tuple sorted) : items_(std::move(sorted)) {}

    Tuple items_;
};
class PlainChangesCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return items_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit PlainChangesCursor(std::size_t n);

    Tuple items_;
    Tuple where_;             // the place of each item
    std::vector<bool> left_;  // the direction of each item
};
class HeapCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return items_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit HeapCursor(std::size_t n);

    Tuple items_;
    Tuple count_;
};
// The permutations of 0, ..., n-1 in lexicographic order.
[[nodiscard]] auto permutations_of(std::size_t n) -> Result<Sequence<ArrangementCursor>>;
// The different arrangements of the items, which may repeat, in lexicographic order.
[[nodiscard]] auto multiset_permutations(Tuple items) -> Sequence<ArrangementCursor>;
// By plain changes: each step exchanges two neighbours, and so does the step from the last
// permutation to the first (7.2.1.2, Algorithm P).
[[nodiscard]] auto plain_changes(std::size_t n) -> Result<Sequence<PlainChangesCursor>>;
// Heap's method: each step exchanges two items.
[[nodiscard]] auto heap_permutations(std::size_t n) -> Result<Sequence<HeapCursor>>;

// The number of arrangements before this one in lexicographic order.
[[nodiscard]] auto permutation_rank(const Tuple& arrangement) -> Result<BigInt>;
// The arrangement of the items with that rank. domain_error if there is none.
[[nodiscard]] auto permutation_unrank(Tuple items, const BigInt& rank) -> Result<Tuple>;

// ---- Combinations ------------------------------------------------------------------------------

class CombinationCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return chosen_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    CombinationCursor(std::size_t n, std::size_t k);

    std::size_t n_;
    Tuple chosen_;
};
enum class CombinationOrder : std::uint8_t { revolving_door, chase };
class GrayCombinationCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return chosen_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    GrayCombinationCursor(std::size_t n, std::size_t k, CombinationOrder order);

    // Fills the places from `at` down, each with its first choice.
    auto complete(std::size_t at, std::size_t zeros, std::size_t ones, bool flag) -> void;
    [[nodiscard]] auto next_flag(std::size_t length, bool flag, bool digit) const -> bool;
    std::size_t k_;
    CombinationOrder order_;
    std::vector<bool> bits_;  // bit i: whether i is chosen
    Tuple chosen_;
};
// The k-element subsets of 0, ..., n-1 as ascending lists, in lexicographic order of the lists.
[[nodiscard]] auto combinations_of(std::size_t n, std::size_t k) -> Result<Sequence<CombinationCursor>>;
// Each step puts one element in and takes one out; so does the step from the last to the first
// (7.2.1.3).
[[nodiscard]] auto revolving_door(std::size_t n, std::size_t k) -> Result<Sequence<GrayCombinationCursor>>;
// Homogeneous: in each step one element moves by one or two places, over no other element
// (Chase's order).
[[nodiscard]] auto homogeneous_combinations(std::size_t n, std::size_t k)
    -> Result<Sequence<GrayCombinationCursor>>;

// The rank of an ascending list among those of its size in the order of combinations_of.
// domain_error unless it ascends and is below n; overflow for n of 2^63 or more. combination_unrank
// answers domain_error if there is no such rank, and overflow for n above 2^20 or when both k and
// n - k are above 2^15.
[[nodiscard]] auto combination_rank(std::size_t n, const Tuple& chosen) -> Result<BigInt>;
[[nodiscard]] auto combination_unrank(std::size_t n, std::size_t k, const BigInt& rank)
    -> Result<Tuple>;

// ---- Compositions and partitions ---------------------------------------------------------------

class CompositionCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return parts_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit CompositionCursor(Tuple first) : parts_(std::move(first)) {}

    Tuple parts_;
};
class FixedCompositionCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return parts_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit FixedCompositionCursor(Tuple first) : parts_(std::move(first)) {}

    Tuple parts_;
};
class PartitionCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return parts_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit PartitionCursor(Tuple first) : parts_(std::move(first)) {}

    Tuple parts_;
};
class FixedPartitionCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return parts_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit FixedPartitionCursor(Tuple first) : parts_(std::move(first)) {}

    Tuple parts_;
};
// The ordered sums of positive parts, 2^(n-1) for n > 0, in lexicographic order.
[[nodiscard]] auto compositions(std::size_t n) -> Result<Sequence<CompositionCursor>>;
// Those with k parts, in lexicographic order.
[[nodiscard]] auto compositions_into(std::size_t n, std::size_t k) -> Result<Sequence<FixedCompositionCursor>>;
// The partitions of n with descending parts, from {n} down to {1, ..., 1} in lexicographic order.
[[nodiscard]] auto partitions(std::size_t n) -> Result<Sequence<PartitionCursor>>;
// Those with k parts, in colexicographic order (7.2.1.4, Algorithm H).
[[nodiscard]] auto partitions_into(std::size_t n, std::size_t k) -> Result<Sequence<FixedPartitionCursor>>;

class SetPartitionCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return blocks_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit SetPartitionCursor(std::size_t n) : blocks_(n), most_(n, 1) {}

    Tuple blocks_;
    Tuple most_;  // the number of blocks among the elements before
};
// The partitions of the set 0, ..., n-1 as restricted growth strings, in lexicographic order: entry
// i is the block of i, and the blocks are numbered by their least elements (7.2.1.5).
[[nodiscard]] auto set_partitions(std::size_t n) -> Result<Sequence<SetPartitionCursor>>;
// The blocks of such a string. domain_error if an entry is above the number of blocks before it.
[[nodiscard]] auto blocks_of(const Tuple& growth) -> Result<std::vector<Tuple>>;

// ---- Trees -------------------------------------------------------------------------------------

class ParenthesesCursor {
public:
    using Object = std::string;
    [[nodiscard]] auto current() const -> const Object& { return text_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    friend class BinaryTreeCursor;
    explicit ParenthesesCursor(std::string first) : text_(std::move(first)) {}

    std::string text_;
};
// The balanced strings of n pairs, in lexicographic order with '(' before ')' (7.2.1.6).
[[nodiscard]] auto nested_parentheses(std::size_t n) -> Result<Sequence<ParenthesesCursor>>;
// The place of a balanced string in that order, and the inverse. domain_error if not balanced, or
// if the rank is too large; overflow for a rank of more than 2^15 pairs.
[[nodiscard]] auto parentheses_rank(std::string_view text) -> Result<BigInt>;
[[nodiscard]] auto parentheses_unrank(std::size_t n, const BigInt& rank) -> Result<std::string>;

// A binary tree on the nodes 0, ..., n-1 in preorder, so that the root is 0.
struct LinkedTree {
    std::vector<std::optional<std::size_t>> left;
    std::vector<std::optional<std::size_t>> right;
    auto operator==(const LinkedTree&) const -> bool = default;
};
// "(" left ")" right for every tree. domain_error for a string that is not balanced.
[[nodiscard]] auto tree_of_parentheses(std::string_view text) -> Result<LinkedTree>;
// domain_error unless the nodes are numbered in preorder.
[[nodiscard]] auto parentheses_of_tree(const LinkedTree& tree) -> Result<std::string>;

class BinaryTreeCursor {
public:
    using Object = LinkedTree;
    [[nodiscard]] auto current() const -> const Object& { return tree_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit BinaryTreeCursor(std::size_t n);

    ParenthesesCursor text_;
    LinkedTree tree_;
};
// All binary trees with n nodes, in the order of their strings.
[[nodiscard]] auto binary_trees(std::size_t n) -> Result<Sequence<BinaryTreeCursor>>;

class RootedTreeCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return levels_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit RootedTreeCursor(std::size_t n);

    Tuple levels_;
};
class FreeTreeCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return levels_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    explicit FreeTreeCursor(std::size_t n);

    Tuple levels_;
};
// The rooted trees with n nodes up to isomorphism, for n > 0, as the levels of the nodes in
// preorder: the root has level 0. Of the orders of the subtrees the lexicographically greatest one
// is given (Beyer and Hedetniemi).
[[nodiscard]] auto rooted_trees(std::size_t n) -> Result<Sequence<RootedTreeCursor>>;
// The trees without a root up to isomorphism, each with a root at its centre (Wright, Richmond,
// Odlyzko and McKay).
[[nodiscard]] auto free_trees(std::size_t n) -> Result<Sequence<FreeTreeCursor>>;
// The parent of each node but the root. domain_error unless the first level is 0, every other is
// positive, and none exceeds the one before it by more than 1.
[[nodiscard]] auto parents_of(const Tuple& levels) -> Result<std::vector<std::optional<std::size_t>>>;

// ---- Necklaces, Lyndon words, Langford pairings --------------------------------------------------

class LyndonCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return word_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    LyndonCursor(std::size_t m, std::size_t n) : m_(m), n_(n), word_(1) {}

    std::size_t m_;
    std::size_t n_;
    Tuple word_;
};
class NecklaceCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return word_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    NecklaceCursor(std::size_t m, std::size_t n) : m_(m), word_(n) {}

    std::size_t m_;
    Tuple word_;
};
// The words of length 1 to n over 0, ..., m-1 that are less than all their proper suffixes, in
// lexicographic order (Duval).
[[nodiscard]] auto lyndon_words(std::size_t m, std::size_t n) -> Result<Sequence<LyndonCursor>>;
// The words of length n that are least among their rotations, in lexicographic order.
[[nodiscard]] auto necklaces(std::size_t m, std::size_t n) -> Result<Sequence<NecklaceCursor>>;

class LangfordCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return row_; }
    auto advance() -> bool;  // from the state before the first pairing as well

private:
    friend struct Maker;
    explicit LangfordCursor(std::size_t n);

    std::size_t n_;
    Tuple row_;                // 0 for an empty place
    std::vector<bool> used_;
    std::vector<std::pair<std::size_t, std::size_t>> moves_;  // the place, and the number set there
};
// The rows of 1, 1, ..., n, n with k numbers between the two k's, in lexicographic order; a row and
// its reversal both count. There are some for n = 0, 3 modulo 4 only; for the others the answer is
// empty at once. A step is a search that takes exponential time in n: overflow above 16.
[[nodiscard]] auto langford_pairings(std::size_t n) -> Result<Sequence<LangfordCursor>>;

// ---- Topological orders ------------------------------------------------------------------------

class TopologicalOrderCursor {
public:
    using Object = Tuple;
    [[nodiscard]] auto current() const -> const Object& { return order_; }
    auto advance() -> bool;

private:
    friend struct Maker;
    TopologicalOrderCursor(std::size_t n, std::span<const std::pair<std::size_t, std::size_t>> relations);
    auto take(std::size_t item) -> void;
    auto fill() -> void;  // on to the end with the least item that can come

    std::vector<Tuple> after_;
    Tuple waits_for_;           // for each item, how many of those before it are missing
    std::set<std::size_t> ready_;
    Tuple order_;
};
// Every order of 0, ..., n-1 in which a comes before b for each relation (a, b), lexicographically;
// none if the relations have a cycle. domain_error for an item that is not below n; overflow for
// more than kMostEntries items or relations.
[[nodiscard]] auto topological_orders(std::size_t n, std::span<const std::pair<std::size_t, std::size_t>> relations)
    -> Result<Sequence<TopologicalOrderCursor>>;

}  // namespace nimblecas::generation
