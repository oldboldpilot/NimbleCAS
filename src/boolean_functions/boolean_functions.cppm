// NimbleCAS Boolean functions: truth tables, covers, chains, decision diagrams, and bit tricks.
// @author Olumuyiwa Oluwasanmi
//
// A point is a number x whose bit i is the value of variable i. An operation of two arguments is
// the number of four bits whose bit 2a + b is its value for a and b. Diagrams are values: each one
// owns its nodes in a canonical numbering, so == compares the functions.

export module nimblecas.boolean_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::boolean {

// The 16 operations of two arguments; the named ones are the common choices.
enum class Operation : std::uint8_t {
    never = 0b0000, nor = 0b0001, less = 0b0010, greater = 0b0100, exclusive_or = 0b0110,
    nand = 0b0111, both = 0b1000, equal = 0b1001, implies = 0b1011, either = 0b1110, always = 0b1111,
};
[[nodiscard]] constexpr auto apply(Operation op, bool a, bool b) -> bool {
    return (std::to_underlying(op) >> (2 * int{a} + int{b}) & 1) != 0;
}

// ---- Truth tables ------------------------------------------------------------------------------

class TruthTable {
public:
    static constexpr std::size_t kMostVariables = 20;
    // The function that is false everywhere. overflow above 20 variables.
    [[nodiscard]] static auto make(std::size_t variables) -> Result<TruthTable>;
    // One character, '0' or '1', for each point from 0 on. domain_error for other characters or a
    // length that is no power of two.
    [[nodiscard]] static auto parse(std::string_view bits) -> Result<TruthTable>;
    // domain_error unless i < variables.
    [[nodiscard]] static auto variable(std::size_t variables, std::size_t i) -> Result<TruthTable>;
    // True where the number of true variables is one of the values (7.1.1).
    [[nodiscard]] static auto symmetric(std::size_t variables, std::span<const std::size_t> values)
        -> Result<TruthTable>;

    [[nodiscard]] auto variables() const -> std::size_t { return variables_; }
    [[nodiscard]] auto points() const -> std::size_t { return bits_.size(); }
    // False at a point that is not less than points().
    [[nodiscard]] auto at(std::size_t point) const -> bool { return point < bits_.size() && bits_[point]; }
    // Returns whether there is such a point; if not, nothing changes.
    auto set(std::size_t point, bool value) -> bool {
        if (point >= bits_.size()) {
            return false;
        }
        bits_[point] = value;
        return true;
    }
    [[nodiscard]] auto count() const -> std::size_t { return static_cast<std::size_t>(std::ranges::count(bits_, true)); }
    [[nodiscard]] auto to_string() const -> std::string;
    auto operator==(const TruthTable&) const -> bool = default;

private:
    explicit TruthTable(std::size_t variables) : variables_(variables), bits_(std::size_t{1} << variables) {}
    std::size_t variables_;
    std::vector<bool> bits_;
};

// domain_error when the numbers of variables differ.
[[nodiscard]] auto combine(Operation op, const TruthTable& f, const TruthTable& g) -> Result<TruthTable>;
[[nodiscard]] auto complement(const TruthTable& f) -> TruthTable;
// The complement of f at the complemented point.
[[nodiscard]] auto dual(const TruthTable& f) -> TruthTable;
// Entry m is the coefficient, modulo 2, of the product of the variables in m, in the only polynomial
// that has the values of f. Applied twice it gives f again.
[[nodiscard]] auto algebraic_normal_form(const TruthTable& f) -> TruthTable;
[[nodiscard]] auto depends_on(const TruthTable& f, std::size_t variable) -> bool;

[[nodiscard]] auto is_monotone(const TruthTable& f) -> bool;   // more true variables never hurt
[[nodiscard]] auto is_symmetric(const TruthTable& f) -> bool;
[[nodiscard]] auto is_affine(const TruthTable& f) -> bool;     // an exclusive or of variables and 1
[[nodiscard]] auto is_self_dual(const TruthTable& f) -> bool;
// Whether some conjunction of Horn clauses has these values: the true points are closed under &.
[[nodiscard]] auto is_horn(const TruthTable& f) -> bool;
// Whether some conjunction of clauses of two literals has: they are closed under the median.
[[nodiscard]] auto is_krom(const TruthTable& f) -> bool;

struct Threshold {
    std::vector<std::int64_t> weights;
    std::int64_t threshold{};
    auto operator==(const Threshold&) const -> bool = default;
};
// Integers such that f(x) is true exactly when the sum of the weights of the true variables is at
// least the threshold; empty if there are none. Exact, by linear programming. not_implemented above
// 8 variables; overflow if the exact fractions do not fit.
[[nodiscard]] auto threshold_form(const TruthTable& f) -> Result<std::optional<Threshold>>;

struct HornClause {
    std::vector<std::size_t> body;     // if all of these are true,
    std::optional<std::size_t> head;   // then so is this one; without it, they are not all true
};
// The model with the fewest true variables, which is contained in all others; empty if there is
// none. Linear time (7.1.1, Algorithm C). domain_error for a variable out of range, overflow above
// 2^22 variables.
[[nodiscard]] auto least_model(std::size_t variables, std::span<const HornClause> clauses)
    -> Result<std::optional<std::vector<bool>>>;

// ---- Covers ------------------------------------------------------------------------------------

// The points x with x & care = value.
struct Cube {
    std::uint32_t care = 0;
    std::uint32_t value = 0;
    auto operator<=>(const Cube&) const = default;
};
[[nodiscard]] constexpr auto covers(const Cube& cube, std::size_t point) -> bool {
    return (point & cube.care) == cube.value;
}
// The function that is true on the cubes. domain_error for a cube with other variables or a value
// outside its care set.
[[nodiscard]] auto table_of(std::size_t variables, std::span<const Cube> cubes) -> Result<TruthTable>;
// The cubes inside f that are in no greater cube inside f, sorted. Looks at all 3^n cubes; overflow
// above 12 variables.
[[nodiscard]] auto prime_implicants(const TruthTable& f) -> Result<std::vector<Cube>>;
// A cover of f by the fewest cubes, and among those with the fewest literals. The cubes may contain
// points where `free` is true. Branch and bound: not_converged after `budget` nodes.
[[nodiscard]] auto minimal_cover(const TruthTable& f, const TruthTable& free, std::size_t budget = 1000000)
    -> Result<std::vector<Cube>>;
[[nodiscard]] auto minimal_cover(const TruthTable& f, std::size_t budget = 1000000)
    -> Result<std::vector<Cube>>;

// ---- Chains ------------------------------------------------------------------------------------

// A circuit of gates with two inputs. Lines 0, ..., n-1 are the variables, line n + i is step i.
struct Chain {
    struct Step {
        Operation op{};
        std::size_t first{};
        std::size_t second{};
        auto operator==(const Step&) const -> bool = default;
    };
    std::size_t variables{};
    std::vector<Step> steps;
    std::optional<std::size_t> output;  // a line; without it, false
    bool negated = false;               // whether the output is complemented at the end
    auto operator==(const Chain&) const -> bool = default;
};
// domain_error if a step uses a line that is not ready.
[[nodiscard]] auto evaluate(const Chain& chain) -> Result<TruthTable>;
// A chain with the fewest steps (7.1.2). Exhaustive search: quick up to three variables, or five
// steps. not_converged after `budget` partial chains; not_implemented above 6 variables.
[[nodiscard]] auto optimum_chain(const TruthTable& f, std::size_t budget = 20000000) -> Result<Chain>;

// ---- Binary decision diagrams --------------------------------------------------------------------

// Reduced and ordered (7.1.4). Nodes 0 and 1 are the constants; the children of a node come before
// it, and the root is the last node of all, or a constant.
struct DiagramNode {
    std::size_t variable{};
    std::size_t low{};
    std::size_t high{};
    auto operator==(const DiagramNode&) const -> bool = default;
};
class Bdd {
public:
    static constexpr std::size_t kMostNodes = std::size_t{1} << 22;  // overflow above
    static constexpr std::size_t kMostVariables = 1000;              // overflow above
    [[nodiscard]] static auto constant(std::size_t variables, bool value) -> Result<Bdd>;
    [[nodiscard]] static auto variable(std::size_t variables, std::size_t i) -> Result<Bdd>;
    [[nodiscard]] static auto from_table(const TruthTable& f) -> Bdd;

    [[nodiscard]] auto variables() const -> std::size_t { return order_.size(); }
    [[nodiscard]] auto order() const -> std::span<const std::size_t> { return order_; }  // from the top
    [[nodiscard]] auto nodes() const -> std::span<const DiagramNode> { return nodes_; }
    [[nodiscard]] auto root() const -> std::size_t { return root_; }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.size() - 2; }  // branch nodes
    // Same function and same order. Diagrams in different orders are never equal.
    auto operator==(const Bdd&) const -> bool = default;

    // The operands must have the same variables in the same order: domain_error.
    [[nodiscard]] static auto apply(Operation op, const Bdd& f, const Bdd& g) -> Result<Bdd>;
    [[nodiscard]] static auto if_then_else(const Bdd& f, const Bdd& g, const Bdd& h) -> Result<Bdd>;
    [[nodiscard]] auto negated() const -> Bdd;
    // domain_error for a variable out of range in all of these.
    [[nodiscard]] auto restricted(std::size_t variable, bool value) const -> Result<Bdd>;
    [[nodiscard]] auto exists(std::span<const std::size_t> variables) const -> Result<Bdd>;
    [[nodiscard]] auto for_all(std::span<const std::size_t> variables) const -> Result<Bdd>;
    [[nodiscard]] auto composed(std::size_t variable, const Bdd& g) const -> Result<Bdd>;

    // domain_error unless there is a value for each variable.
    [[nodiscard]] auto evaluate(const std::vector<bool>& point) const -> Result<bool>;
    [[nodiscard]] auto count_solutions() const -> BigInt;
    // The probability of true when variable i is true with probability p[i], independently.
    [[nodiscard]] auto probability(std::span<const double> p) const -> Result<double>;
    // A solution with the greatest sum of weights of true variables; empty if there is no solution.
    // domain_error for a wrong number of weights, overflow if a sum does not fit.
    [[nodiscard]] auto best_solution(std::span<const std::int64_t> weights) const
        -> Result<std::optional<std::vector<bool>>>;
    [[nodiscard]] auto to_table() const -> Result<TruthTable>;  // overflow above 20 variables

    // The same function in another order, by exchanges of neighbours. domain_error unless the order
    // is a permutation of the variables; overflow above kMostNodes on the way.
    [[nodiscard]] auto reordered(std::span<const std::size_t> order) const -> Result<Bdd>;
    // Rudell's heuristic: each variable in turn moves to its best place. Never greater than before.
    [[nodiscard]] auto sifted() const -> Bdd;

private:
    friend class BddBuilder;
    Bdd(std::vector<std::size_t> order, std::vector<DiagramNode> nodes, std::size_t root);
    [[nodiscard]] auto quantified(std::span<const std::size_t> variables, Operation op) const -> Result<Bdd>;
    std::vector<std::size_t> order_;
    std::vector<DiagramNode> nodes_;
    std::size_t root_;
};

// ---- Families of sets --------------------------------------------------------------------------

using ElementSet = std::vector<std::size_t>;  // ascending

// A family of subsets of 0, ..., n-1 as a zero-suppressed diagram: a node whose high child is 0 is
// left out. The elements are in natural order. Every operation answers overflow when it needs more
// than kMostNodes nodes on the way.
class Family {
public:
    static constexpr std::size_t kMostNodes = Bdd::kMostNodes;
    static constexpr std::size_t kMostElements = Bdd::kMostVariables;  // overflow above
    [[nodiscard]] static auto none(std::size_t elements) -> Result<Family>;  // no set at all
    [[nodiscard]] static auto all_subsets(std::size_t elements) -> Result<Family>;
    // domain_error for an element out of range. Order and repetitions do not matter.
    [[nodiscard]] static auto from_sets(std::size_t elements, std::span<const ElementSet> sets)
        -> Result<Family>;

    [[nodiscard]] auto elements() const -> std::size_t { return elements_; }
    [[nodiscard]] auto nodes() const -> std::span<const DiagramNode> { return nodes_; }
    [[nodiscard]] auto root() const -> std::size_t { return root_; }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.size() - 2; }
    auto operator==(const Family&) const -> bool = default;
    [[nodiscard]] auto count() const -> BigInt;
    [[nodiscard]] auto contains(const ElementSet& set) const -> bool;
    // The sets in lexicographic order; overflow if there are more than `most`.
    [[nodiscard]] auto sets(std::size_t most = 1000000) const -> Result<std::vector<ElementSet>>;

    // domain_error when the numbers of elements differ.
    [[nodiscard]] auto united(const Family& other) const -> Result<Family>;
    [[nodiscard]] auto common(const Family& other) const -> Result<Family>;
    [[nodiscard]] auto without(const Family& other) const -> Result<Family>;
    [[nodiscard]] auto joined(const Family& other) const -> Result<Family>;    // all unions a | b
    [[nodiscard]] auto met(const Family& other) const -> Result<Family>;       // all intersections
    // The sets a, disjoint from every b of the other family, with a | b in this one for every b.
    // domain_error if the other family is empty.
    [[nodiscard]] auto divided(const Family& other) const -> Result<Family>;
    // The sets of this family that contain no set of the other one, or are contained in none.
    [[nodiscard]] auto not_containing(const Family& other) const -> Result<Family>;
    [[nodiscard]] auto not_within(const Family& other) const -> Result<Family>;
    [[nodiscard]] auto minimal() const -> Result<Family>;
    [[nodiscard]] auto maximal() const -> Result<Family>;
    // The minimal sets that meet every set of the family.
    [[nodiscard]] auto hitting_sets() const -> Result<Family>;

private:
    friend class FamilyBuilder;
    Family(std::size_t elements, std::vector<DiagramNode> nodes, std::size_t root)
        : elements_(elements), nodes_(std::move(nodes)), root_(root) {}
    std::size_t elements_;
    std::vector<DiagramNode> nodes_;
    std::size_t root_;
};

// ---- Words of 64 bits (7.1.3) --------------------------------------------------------------------

// Mask k has the bits whose position has a 0 in place k: all ones for k > 5.
[[nodiscard]] auto magic_mask(std::size_t k) -> std::uint64_t;
// The number of times 2 divides x, by the magic masks; 64 for 0.
[[nodiscard]] auto ruler(std::uint64_t x) -> int;
[[nodiscard]] auto sideways_sum(std::uint64_t x) -> int;  // the number of ones, by adding in parallel
[[nodiscard]] auto reversed_bits(std::uint64_t x) -> std::uint64_t;
// Exchanges the bits at i and i + shift for every i in the mask, which must not overlap its shift.
// A shift outside 0..63 has no such pair and changes nothing.
[[nodiscard]] constexpr auto delta_swap(std::uint64_t x, std::uint64_t mask, int shift) -> std::uint64_t {
    if (shift < 0 || shift > 63) {
        return x;
    }
    const std::uint64_t y = (x ^ (x >> shift)) & mask;
    return x ^ y ^ (y << shift);
}
// The bits of x at the ones of the mask, moved together at the low end, and the inverse.
[[nodiscard]] auto gathered(std::uint64_t x, std::uint64_t mask) -> std::uint64_t;
[[nodiscard]] auto scattered(std::uint64_t x, std::uint64_t mask) -> std::uint64_t;
// Bit i of the low half goes to 2i, bit i of the high half to 2i + 1; and the inverse.
[[nodiscard]] auto zipped(std::uint64_t x) -> std::uint64_t;
[[nodiscard]] auto unzipped(std::uint64_t x) -> std::uint64_t;
// Bit 8i + j moves to 8j + i.
[[nodiscard]] auto transposed_8x8(std::uint64_t x) -> std::uint64_t;
// The next greater number with as many ones; domain_error for 0 or if it does not fit (Gosper).
[[nodiscard]] auto next_same_weight(std::uint64_t x) -> Result<std::uint64_t>;
// The place of the one with r ones below it; empty if there is none.
[[nodiscard]] auto select_one(std::uint64_t x, int r) -> std::optional<int>;
// 0x80 in every byte where x is zero, or where x < y as unsigned bytes, and 0 in the others.
[[nodiscard]] auto zero_bytes(std::uint64_t x) -> std::uint64_t;
[[nodiscard]] auto less_bytes(std::uint64_t x, std::uint64_t y) -> std::uint64_t;

// Any permutation of the 64 bits by 11 delta swaps with shifts 32, 16, ..., 2, 1, 2, ..., 32.
class PermutationNetwork {
public:
    // Bit i of the result is bit source[i] of the argument. domain_error unless it is a permutation
    // of 0, ..., 63.
    [[nodiscard]] static auto make(std::span<const std::size_t> source) -> Result<PermutationNetwork>;
    [[nodiscard]] auto permuted(std::uint64_t x) const -> std::uint64_t;
    [[nodiscard]] auto inverse(std::uint64_t x) const -> std::uint64_t;

private:
    PermutationNetwork() = default;
    std::array<std::uint64_t, 11> masks_{};
};

}  // namespace nimblecas::boolean
