// NimbleCAS permutation groups: Schreier-Sims, structure, character tables and Polya counting.
// @author Olumuyiwa Oluwasanmi
//
// Points are 0 .. n-1. Products read from left to right: a.then(b) applies a first, so that
// i^(a b) = (i^a)^b. A group is given by generators; its order and membership come from a
// stabilizer chain (Knuth's form of Schreier-Sims) and are exact at any order.
//
// Functions that list elements (classes, centralizers, normalizers, Sylow subgroups, composition
// series of non-solvable groups, character tables, cycle index) need a group of order at most
// kMaxElements and answer not_implemented above it.

export module nimblecas.permutation_group;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::permgroup {

using Point = std::uint32_t;

inline constexpr std::size_t kMaxPoints = 4096;     // degree of a permutation
inline constexpr std::size_t kMaxGroupPoints = 128;  // degree of a group
inline constexpr std::size_t kMaxElements = 100000;  // order, for the enumerating functions
inline constexpr std::size_t kMaxClasses = 100;      // conjugacy classes, for character tables

namespace detail {
struct Chain;
struct Trusted;
}

class Permutation {
public:
    Permutation() = default;  // of degree 0

    // images[i] is the image of i. domain_error unless it is a bijection; overflow above
    // kMaxPoints.
    [[nodiscard]] static auto make(std::vector<Point> images) -> Result<Permutation>;
    [[nodiscard]] static auto identity(std::size_t n) -> Result<Permutation>;
    // The product of disjoint cycles on n points; (a b c) sends a to b. domain_error when a point
    // repeats or is not below n.
    [[nodiscard]] static auto from_cycles(std::size_t n,
                                          const std::vector<std::vector<Point>>& cycles)
        -> Result<Permutation>;

    [[nodiscard]] auto degree() const -> std::size_t { return images_.size(); }
    [[nodiscard]] auto images() const -> const std::vector<Point>& { return images_; }
    [[nodiscard]] auto image(Point i) const -> Result<Point>;  // domain_error unless i < degree
    [[nodiscard]] auto is_identity() const -> bool;

    // domain_error when the degrees differ.
    [[nodiscard]] auto then(const Permutation& next) const -> Result<Permutation>;
    [[nodiscard]] auto inverse() const -> Permutation;
    [[nodiscard]] auto power(std::int64_t k) const -> Permutation;
    // h^-1 g h, where g is this permutation.
    [[nodiscard]] auto conjugate_by(const Permutation& h) const -> Result<Permutation>;

    // Cycles of length at least 2, each starting at its least point, by that point.
    [[nodiscard]] auto cycles() const -> std::vector<std::vector<Point>>;
    // The number of cycles of each length, fixed points included: {length, count}, ascending.
    [[nodiscard]] auto cycle_type() const -> std::map<std::size_t, std::size_t>;
    [[nodiscard]] auto order() const -> BigInt;
    [[nodiscard]] auto sign() const -> int;
    [[nodiscard]] auto to_string() const -> std::string;  // cycle notation, "()" for the identity

    auto operator<=>(const Permutation&) const = default;

private:
    friend struct detail::Trusted;
    explicit Permutation(std::vector<Point> images) : images_(std::move(images)) {}
    std::vector<Point> images_;
};

struct ConjugacyClass {
    Permutation representative;  // the least element
    std::size_t size{};
    std::size_t element_order{};
    auto operator==(const ConjugacyClass&) const -> bool = default;
};

// An element of Z[z], z = exp(2 pi i / e): the coefficients of 1, z, ..., z^(phi(e)-1). The form
// is unique, so equal values have equal coefficients.
using Cyclotomic = std::vector<std::int64_t>;

struct CharacterTable {
    std::vector<ConjugacyClass> classes;  // by element order, size, representative
    std::size_t exponent{};               // e: the least common multiple of the element orders
    // One row for each irreducible character, one value for each class; the trivial one first,
    // the rest by degree, then by the coefficients.
    std::vector<std::vector<Cyclotomic>> characters;
};

// A cycle type {length -> count} with the number of group elements that have it.
struct CycleTerm {
    std::map<std::size_t, std::size_t> type;
    std::size_t count{};
    auto operator==(const CycleTerm&) const -> bool = default;
};

struct CompositionFactor {
    BigInt order;
    bool abelian{};  // true: the factor is cyclic of prime order
    auto operator==(const CompositionFactor&) const -> bool = default;
};

class Group {
public:
    // domain_error when a generator has another degree; overflow above kMaxGroupPoints.
    [[nodiscard]] static auto make(std::size_t degree, std::vector<Permutation> generators)
        -> Result<Group>;

    [[nodiscard]] auto degree() const -> std::size_t { return degree_; }
    [[nodiscard]] auto generators() const -> const std::vector<Permutation>& { return generators_; }
    [[nodiscard]] auto order() const -> BigInt;
    [[nodiscard]] auto contains(const Permutation& g) const -> bool;
    // The points moved by each level of the stabilizer chain, and the generators of the levels.
    [[nodiscard]] auto base() const -> std::vector<Point>;
    [[nodiscard]] auto strong_generators() const -> std::vector<Permutation>;
    // g as a shortest word in the generators: k + 1 stands for generator k, applied from left to
    // right. Only for orders at most kMaxElements. domain_error when g is not in the group.
    [[nodiscard]] auto word(const Permutation& g) const -> Result<std::vector<std::size_t>>;

    [[nodiscard]] auto orbit(Point p) const -> Result<std::vector<Point>>;  // ascending
    [[nodiscard]] auto orbits() const -> std::vector<std::vector<Point>>;   // by least point
    [[nodiscard]] auto is_transitive() const -> bool;
    // The subgroup fixing every one of the points.
    [[nodiscard]] auto stabilizer(std::span<const Point> points) const -> Result<Group>;
    // Uniformly distributed; the same element for the same seed.
    [[nodiscard]] auto random_element(std::uint64_t seed) const -> Permutation;
    [[nodiscard]] auto elements() const -> Result<std::vector<Permutation>>;  // ascending

    // Whether h lies in this group; and whether it is normal in it (domain_error if it does not).
    [[nodiscard]] auto is_subgroup(const Group& h) const -> bool;
    [[nodiscard]] auto is_normal(const Group& h) const -> Result<bool>;
    // The smallest normal subgroup of this group containing the elements (domain_error when one
    // lies outside).
    [[nodiscard]] auto normal_closure(const std::vector<Permutation>& elements) const
        -> Result<Group>;
    // The subgroup generated by the commutators of h and k, both subgroups of this group.
    [[nodiscard]] auto commutator_subgroup(const Group& h, const Group& k) const -> Result<Group>;
    [[nodiscard]] auto derived_subgroup() const -> Group;
    // G, G', G'', ... down to where it stops changing.
    [[nodiscard]] auto derived_series() const -> std::vector<Group>;
    // G, [G,G], [[G,G],G], ... down to where it stops changing.
    [[nodiscard]] auto lower_central_series() const -> std::vector<Group>;
    [[nodiscard]] auto is_abelian() const -> bool;
    [[nodiscard]] auto is_solvable() const -> bool;
    [[nodiscard]] auto is_nilpotent() const -> bool;
    [[nodiscard]] auto is_simple() const -> Result<bool>;  // the trivial group is not

    // 1 = N_0 < N_1 < ... < N_r = G, each normal in the next with a simple quotient. Solvable
    // groups of any order; others only up to kMaxElements.
    [[nodiscard]] auto composition_series() const -> Result<std::vector<Group>>;
    [[nodiscard]] auto composition_factors() const -> Result<std::vector<CompositionFactor>>;
    // A Sylow p-subgroup; domain_error when p is not a prime. The trivial group when p does not
    // divide the order.
    [[nodiscard]] auto sylow_subgroup(std::uint64_t p) const -> Result<Group>;

    [[nodiscard]] auto centralizer(const Group& h) const -> Result<Group>;
    [[nodiscard]] auto normalizer(const Group& h) const -> Result<Group>;
    [[nodiscard]] auto center() const -> Result<Group>;
    [[nodiscard]] auto conjugacy_classes() const -> Result<std::vector<ConjugacyClass>>;
    // Burnside-Dixon. Also not_implemented above kMaxClasses classes.
    [[nodiscard]] auto character_table() const -> Result<CharacterTable>;

    // The cycle index: (1/|G|) sum count * prod x_length^number.
    [[nodiscard]] auto cycle_index() const -> Result<std::vector<CycleTerm>>;
    // Orbits of the colourings of the points with k colours; k <= 1000000.
    [[nodiscard]] auto count_colourings(std::uint64_t k) const -> Result<BigInt>;
    // Orbits of the colourings that use colour i exactly content[i] times. domain_error unless the
    // counts add up to the degree; overflow above 64 colours.
    [[nodiscard]] auto count_colourings_with_content(std::span<const std::size_t> content) const
        -> Result<BigInt>;

private:
    friend struct detail::Trusted;
    Group(std::size_t degree, std::vector<Permutation> generators,
          std::shared_ptr<const detail::Chain> chain)
        : degree_(degree), generators_(std::move(generators)), chain_(std::move(chain)) {}
    std::size_t degree_;
    std::vector<Permutation> generators_;
    std::shared_ptr<const detail::Chain> chain_;
};

// The value of a Cyclotomic as a complex number; domain_error when e = 0 or the length is not
// phi(e).
[[nodiscard]] auto approximate(const Cyclotomic& value, std::size_t exponent)
    -> Result<std::complex<double>>;

// ---- Named groups ----------------------------------------------------------------------------
[[nodiscard]] auto symmetric_group(std::size_t n) -> Result<Group>;    // on n >= 1 points
[[nodiscard]] auto alternating_group(std::size_t n) -> Result<Group>;  // on n >= 1 points
[[nodiscard]] auto cyclic_group(std::size_t n) -> Result<Group>;       // on n >= 1 points
// Of order 2n, on n points for n >= 3; D_1 on 2 points and D_2 on 4.
[[nodiscard]] auto dihedral_group(std::size_t n) -> Result<Group>;
[[nodiscard]] auto quaternion_group() -> Result<Group>;  // order 8, regular on 8 points
// The Mathieu groups M_11, M_12, M_22, M_23, M_24; domain_error for another n.
[[nodiscard]] auto mathieu_group(std::size_t n) -> Result<Group>;
// g on the first points and h on the following ones.
[[nodiscard]] auto direct_product(const Group& g, const Group& h) -> Result<Group>;

}  // namespace nimblecas::permgroup
