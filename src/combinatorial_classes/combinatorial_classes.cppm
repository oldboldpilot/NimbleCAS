// NimbleCAS combinatorial classes: how many objects of each size there are, from the way they are built.
// @author Olumuyiwa Oluwasanmi
//
// A class is built of atoms, which have the size 1, by choice, pairs, sequences, sets and cycles, and may
// contain itself: rooted trees are an atom with a multiset of rooted trees. The numbers are exact. With
// labels, the atoms of an object of the size n carry the numbers 1 to n (exponential generating functions);
// without, atoms are all alike (ordinary ones).

export module nimblecas.combinatorial_classes;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::classes {

// How the objects of a class are built.
class Construction {
public:
    // One object of the size 0.
    [[nodiscard]] static auto empty() -> Construction;
    // One object of the size 1.
    [[nodiscard]] static auto atom() -> Construction;
    // The class with this name in the equations.
    [[nodiscard]] static auto name(std::string name) -> Construction;
    // Either one of this class or one of the other; objects in both count twice.
    [[nodiscard]] auto operator+(const Construction& other) const -> Construction;
    // An object of each, in this order.
    [[nodiscard]] auto operator*(const Construction& other) const -> Construction;
    // Any number of objects, none included, in a row.
    [[nodiscard]] auto sequence() const -> Construction;
    // Any number of objects without an order; in a multiset the same one may be there many times. With
    // labels no two are the same, and both count the same.
    [[nodiscard]] auto multiset() const -> Construction;
    [[nodiscard]] auto powerset() const -> Construction;
    // One object or more in a circle, which has no first place but a direction.
    [[nodiscard]] auto cycle() const -> Construction;
    // Only the objects of these sizes, both ends included.
    [[nodiscard]] auto sizes(std::size_t least, std::size_t most = std::numeric_limits<std::size_t>::max()) const -> Construction;
    [[nodiscard]] auto operator==(const Construction&) const -> bool = default;

    enum class Kind : std::uint8_t { empty, atom, name, sum, product, sequence, multiset, powerset, cycle, sizes };
    struct Part {
        Kind kind = Kind::empty;
        std::string name;
        std::size_t least = 0;
        std::size_t most = 0;
        [[nodiscard]] auto operator==(const Part&) const -> bool = default;
    };
    // The construction in postfix order: arguments before what is built of them.
    [[nodiscard]] auto parts() const -> const std::vector<Part>& { return parts_; }

private:
    Construction() = default;
    [[nodiscard]] auto then(Part part) const -> Construction;
    std::vector<Part> parts_;
};

enum class Labels : std::uint8_t { without, with };
struct Equation {
    std::string name;
    Construction construction;
    [[nodiscard]] auto operator==(const Equation&) const -> bool = default;
};
// The numbers of objects of the sizes 0 to `largest` of the class that is named first. An object that
// contains itself without an end does not count: A = A has none. domain_error for no equation, a name with
// two or without one, or if in any equation a class has infinitely many objects of one of these sizes, or
// a sequence, set or cycle is built of a class with an object of the size 0. overflow above the size 256
// or 128 parts in all equations.
[[nodiscard]] auto count_objects(std::span<const Equation> equations, std::size_t largest, Labels labels = Labels::without) -> Result<std::vector<BigInt>>;
// The same for a construction without names.
[[nodiscard]] auto count_objects(const Construction& construction, std::size_t largest, Labels labels = Labels::without) -> Result<std::vector<BigInt>>;

// ---- For large sizes ---------------------------------------------------------------------------

// The number of objects of the size n is near constant * base^n * n^exponent: the quotient goes to 1.
struct Growth {
    double constant = 0.0;
    double base = 0.0;
    double exponent = 0.0;
    [[nodiscard]] auto operator==(const Growth&) const -> bool = default;
};
// Sequences of objects, of which there are counts[k] of the size k (or with this weight). domain_error
// for a number that is negative or not finite, for counts[0] other than 0, no object at all, or if all
// sizes have a common divisor above 1. overflow if a result is not a finite positive number.
[[nodiscard]] auto sequence_growth(std::span<const double> counts) -> Result<Growth>;
// Rooted trees in the plane with n nodes, where a node with k branches has the weight weights[k]: 1, 1,
// 1, ... for all (as many terms as wanted), 1, 2, 1 for binary trees with left and right branches.
// Leaves need a positive weight and so does some k >= 2. domain_error if not, for a number that is
// negative or not finite, or if all k with a weight have a common divisor above 1, when some sizes have
// no tree. overflow as above.
[[nodiscard]] auto tree_growth(std::span<const double> weights) -> Result<Growth>;

}  // namespace nimblecas::classes
