// NimbleCAS posets: finite partially ordered sets and lattices.
// @author Olumuyiwa Oluwasanmi
//
// The elements are 0, ..., n-1. An order is made once and then never changes; it keeps its whole
// relation, so that a comparison is one look. Lists of elements ascend unless something else is said.
// An element that does not exist is a domain_error.

export module nimblecas.posets;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::posets {

using Elements = std::vector<std::size_t>;
using Pair = std::pair<std::size_t, std::size_t>;

class Poset {
public:
    // The least order in which a <= b for each pair (a, b). domain_error for an element that is not
    // below n, or when the pairs go round in a circle; overflow above 4096 elements.
    [[nodiscard]] static auto from_relations(std::size_t n, std::span<const Pair> relations) -> Result<Poset>;

    [[nodiscard]] auto size() const -> std::size_t { return above_.size(); }
    [[nodiscard]] auto at_most(std::size_t a, std::size_t b) const -> Result<bool>;    // a <= b
    [[nodiscard]] auto comparable(std::size_t a, std::size_t b) const -> Result<bool>;
    // The pairs a < b with nothing between them, in lexicographic order: the Hasse diagram.
    [[nodiscard]] auto covers() const -> std::vector<Pair>;
    // {x : x >= a} and {x : x <= a}, with a itself, and {x : a <= x <= b}, which is empty unless a <= b.
    [[nodiscard]] auto up_set(std::size_t a) const -> Result<Elements>;
    [[nodiscard]] auto down_set(std::size_t a) const -> Result<Elements>;
    [[nodiscard]] auto interval(std::size_t a, std::size_t b) const -> Result<Elements>;
    [[nodiscard]] auto minimal() const -> Elements;
    [[nodiscard]] auto maximal() const -> Elements;
    // Least first; of those that can come next always the least number.
    [[nodiscard]] auto linear_extension() const -> const Elements& { return order_; }
    [[nodiscard]] auto dual() const -> Poset;  // turned upside down
    // The order between these elements, which are renumbered 0, 1, ... as they are listed.
    // domain_error for one that comes twice.
    [[nodiscard]] auto restricted_to(std::span<const std::size_t> elements) const -> Result<Poset>;
    [[nodiscard]] auto operator==(const Poset&) const -> bool = default;

private:
    [[nodiscard]] auto less(std::size_t a, std::size_t b) const -> bool { return (above_[a].at(b / 64) >> (b % 64) & 1) != 0; }
    std::vector<std::vector<std::uint64_t>> above_;  // for each element the set of those above it
    Elements order_;
};

// ---- Constructions -----------------------------------------------------------------------------

// All are an overflow above 4096 elements.
[[nodiscard]] auto chain(std::size_t n) -> Result<Poset>;       // 0 < 1 < ... < n-1
[[nodiscard]] auto antichain(std::size_t n) -> Result<Poset>;   // nothing is comparable
[[nodiscard]] auto subset_lattice(std::size_t n) -> Result<Poset>;  // subsets of n things, as bits of the number
// The divisors of n by size; a <= b if a divides b. Element i is the divisor i in ascending order. domain_error for 0;
// not_converged when n does not factor into proved primes.
[[nodiscard]] auto divisor_lattice(std::uint64_t n) -> Result<Poset>;
// The partitions of n things in the order of combinatorial_generation::set_partitions; finer <= coarser.
[[nodiscard]] auto partition_lattice(std::size_t n) -> Result<Poset>;
// p beside q; p below q; pairs (a, b) = a |q| + b, compared in both places. The elements of q follow
// those of p.
[[nodiscard]] auto disjoint_sum(const Poset& p, const Poset& q) -> Result<Poset>;
[[nodiscard]] auto ordinal_sum(const Poset& p, const Poset& q) -> Result<Poset>;
[[nodiscard]] auto product(const Poset& p, const Poset& q) -> Result<Poset>;
// All down-sets, ordered by inclusion: a distributive lattice. They are numbered by size, then
// lexicographically. Every finite distributive lattice is one of these (Birkhoff).
struct IdealLattice {
    Poset order;
    std::vector<Elements> ideals;
};
[[nodiscard]] auto ideal_lattice(const Poset& p) -> Result<IdealLattice>;

// ---- Chains and antichains ---------------------------------------------------------------------

[[nodiscard]] auto longest_chain(const Poset& p) -> Elements;  // least first
// An antichain of the greatest size, and as few chains as possible that have every element once;
// their number is that size (Dilworth). Chains are least first.
struct ChainDecomposition {
    Elements antichain;
    std::vector<Elements> chains;
};
[[nodiscard]] auto chain_decomposition(const Poset& p) -> ChainDecomposition;
// As few antichains as possible: level k has the elements whose longest chain down has k others.
[[nodiscard]] auto levels(const Poset& p) -> std::vector<Elements>;
// The level of each element, if every pair of covers goes up by one level; otherwise nullopt.
[[nodiscard]] auto rank_function(const Poset& p) -> std::optional<std::vector<std::size_t>>;
// f_k for k = 0, 1, ...: the chains of k elements. The first is 1, for the empty chain. overflow when
// the pairs a < b times the longest chain are above 2^26.
[[nodiscard]] auto chain_counts(const Poset& p) -> Result<std::vector<BigInt>>;
// The number of linear extensions. overflow when there are more than 2^18 down-sets.
[[nodiscard]] auto count_linear_extensions(const Poset& p) -> Result<BigInt>;

// ---- Moebius functions -------------------------------------------------------------------------

// mu(a, a) = 1, and the sum of mu(a, x) over a <= x <= b is 0 for a < b; 0 unless a <= b.
[[nodiscard]] auto moebius(const Poset& p, std::size_t a, std::size_t b) -> Result<BigInt>;
// mu(a, x) for all x.
[[nodiscard]] auto moebius_from(const Poset& p, std::size_t a) -> Result<std::vector<BigInt>>;
// g(x) = sum of f(y) over y <= x, and f back from g. domain_error unless there is a value for each
// element.
[[nodiscard]] auto zeta_transform(const Poset& p, std::span<const BigInt> f) -> Result<std::vector<BigInt>>;
[[nodiscard]] auto moebius_transform(const Poset& p, std::span<const BigInt> g) -> Result<std::vector<BigInt>>;
// Z(m) = the number of chains x_1 <= ... <= x_(m-1) for m >= 2, a polynomial in m; constant term
// first.
// undefined_value for an order without elements; overflow for chains of more than 64 elements.
[[nodiscard]] auto zeta_polynomial(const Poset& p) -> Result<std::vector<BigRational>>;
// The sum of mu(0, x) t^(r - rank x) for a graded order with a least element and rank r, constant term
// first. undefined_value for another one.
[[nodiscard]] auto characteristic_polynomial(const Poset& p) -> Result<std::vector<BigInt>>;

// ---- Lattices ----------------------------------------------------------------------------------

// The least element above both and the greatest below both; nullopt if there is none.
[[nodiscard]] auto join(const Poset& p, std::size_t a, std::size_t b) -> Result<std::optional<std::size_t>>;
[[nodiscard]] auto meet(const Poset& p, std::size_t a, std::size_t b) -> Result<std::optional<std::size_t>>;
struct LatticeReport {
    bool lattice = false;       // not empty, and any two elements have a join and a meet
    bool distributive = false;  // the others are false unless it is a lattice
    bool modular = false;
    bool complemented = false;  // for each x some y with join 1 and meet 0
    auto operator==(const LatticeReport&) const -> bool = default;
};
// overflow above 512 elements.
[[nodiscard]] auto examine_lattice(const Poset& p) -> Result<LatticeReport>;
// The elements that cover exactly one other: the join-irreducible ones of a lattice.
[[nodiscard]] auto join_irreducible(const Poset& p) -> Elements;

// ---- Dimension ---------------------------------------------------------------------------------

// The least number of linear orders whose common relation this is, with such orders. 1 for a chain and
// for at most one element. overflow above 128 elements, or when `budget` steps do not decide it.
[[nodiscard]] auto realizer(const Poset& p, std::uint64_t budget = 1'000'000) -> Result<std::vector<Elements>>;

}  // namespace nimblecas::posets
