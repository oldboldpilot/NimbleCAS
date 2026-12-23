// NimbleCAS matroids: independence in vectors, graphs and elsewhere, and the greedy algorithm.
// @author Olumuyiwa Oluwasanmi
//
// The elements are 0, ..., n-1, at most 1024 of them (overflow). Sets of elements are lists
// in any order; a repetition or an element that does not exist is a domain_error. Results ascend.

export module nimblecas.matroids;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.table_field;

export namespace nimblecas::matroids {

using Elements = std::vector<std::size_t>;

class Matroid {
public:
    // The rank of a set, for a matroid of any other kind. The function gets lists that ascend, and
    // must be the rank function of a matroid: that is not tested here (see is_matroid). domain_error
    // for no function, or if the rank of all elements is above n.
    [[nodiscard]] static auto from_rank(std::size_t n, std::function<std::size_t(std::span<const std::size_t>)> rank) -> Result<Matroid>;
    [[nodiscard]] auto size() const -> std::size_t { return n_; }
    [[nodiscard]] auto rank() const -> std::size_t { return rank_; }
    [[nodiscard]] auto rank_of(std::span<const std::size_t> set) const -> Result<std::size_t>;
    [[nodiscard]] auto is_independent(std::span<const std::size_t> set) const -> Result<bool>;
    // All elements that do not raise the rank of the set.
    [[nodiscard]] auto closure(std::span<const std::size_t> set) const -> Result<Elements>;
    // An independent set of the greatest size inside the set: the first one of the lists.
    [[nodiscard]] auto basis_of(std::span<const std::size_t> set) const -> Result<Elements>;
    // The only circuit in an independent set together with one more element; empty if there is none.
    // domain_error if the set is dependent or has the element.
    [[nodiscard]] auto fundamental_circuit(std::span<const std::size_t> independent, std::size_t element) const -> Result<Elements>;

    // The bases are the complements of these ones.
    [[nodiscard]] auto dual() const -> Matroid;
    // Without some elements, and with some others contracted: the rank of a set is what it adds to
    // them. The rest is renumbered. domain_error if the lists have an element in common.
    [[nodiscard]] auto minor(std::span<const std::size_t> deleted, std::span<const std::size_t> contracted) const -> Result<Matroid>;

private:
    Matroid() = default;
    [[nodiscard]] auto fits(std::span<const std::size_t> set) const -> bool;
    [[nodiscard]] auto value(Elements set) const -> std::size_t;
    std::size_t n_ = 0;
    std::size_t rank_ = 0;
    std::shared_ptr<const std::function<std::size_t(std::span<const std::size_t>)>> function_;
};

// ---- Kinds -------------------------------------------------------------------------------------

// Independent: at most r elements. domain_error for r > n.
[[nodiscard]] auto uniform_matroid(std::size_t r, std::size_t n) -> Result<Matroid>;
// The elements are edges; independent: no circuit. Loops and parallel edges are allowed. domain_error for
// a vertex that is not below `vertices`; overflow above 2^20 vertices.
[[nodiscard]] auto graphic_matroid(std::size_t vertices, std::vector<std::pair<std::size_t, std::size_t>> edges) -> Result<Matroid>;
// The elements are the vectors, with numbers of the field; independent: linearly. domain_error for
// different lengths or a number that is not below the order of the field.
[[nodiscard]] auto linear_matroid(gf::TableField field, std::vector<std::vector<std::uint32_t>> vectors) -> Result<Matroid>;
// Independent: the elements can be given different sets among those they are in. domain_error for an
// element that is not below n; overflow above 1024 elements or above 1024 sets.
[[nodiscard]] auto transversal_matroid(std::size_t n, std::vector<Elements> sets) -> Result<Matroid>;
// At most limit[i] elements of block i. domain_error unless every element is in exactly one block, or
// for different numbers of blocks and limits.
[[nodiscard]] auto partition_matroid(std::size_t n, const std::vector<Elements>& blocks, std::vector<std::size_t> limits) -> Result<Matroid>;
// domain_error unless these are the bases of a matroid. overflow above 2000 of them.
[[nodiscard]] auto matroid_from_bases(std::size_t n, std::vector<Elements> bases) -> Result<Matroid>;
// The elements of the second follow those of the first.
[[nodiscard]] auto direct_sum(const Matroid& a, const Matroid& b) -> Result<Matroid>;

// ---- All of it: for at most 20 elements (overflow) ---------------------------------------------

// Whether the function is the rank function of a matroid: from 0 on, one more element adds 0 or 1, and
// two that add nothing add nothing together.
[[nodiscard]] auto is_matroid(const Matroid& m) -> Result<bool>;
// All in lexicographic order.
[[nodiscard]] auto bases(const Matroid& m) -> Result<std::vector<Elements>>;
[[nodiscard]] auto circuits(const Matroid& m) -> Result<std::vector<Elements>>;  // least dependent sets
[[nodiscard]] auto flats(const Matroid& m) -> Result<std::vector<Elements>>;     // closed sets
// The coefficient of x^i y^j is entry [i][j]: the sum of (x-1)^(r - r(A)) (y-1)^(|A| - r(A)) over all sets
// A. T(1, 1) is the number of bases, T(2, 1) that of independent sets.
[[nodiscard]] auto tutte_polynomial(const Matroid& m) -> Result<std::vector<std::vector<BigInt>>>;

// ---- Algorithms --------------------------------------------------------------------------------

// The parts that no circuit connects, by their least elements.
[[nodiscard]] auto connected_components(const Matroid& m) -> std::vector<Elements>;
// A basis of the greatest weight, by taking the heaviest element that still fits. domain_error unless
// there is a number for each element.
[[nodiscard]] auto heaviest_basis(const Matroid& m, std::span<const double> weights) -> Result<Elements>;
// A set of the greatest size that is independent in both (Edmonds), and a set A with
// rank_1(A) + rank_2(the others) equal to its size, which proves that there is no larger one.
// domain_error for different numbers of elements; overflow above 512.
struct CommonIndependentSet {
    Elements set;
    Elements witness;
};
[[nodiscard]] auto matroid_intersection(const Matroid& a, const Matroid& b) -> Result<CommonIndependentSet>;
// Disjoint sets, the i-th independent in the i-th matroid, with as many elements together as possible.
// domain_error for no matroids or different sizes; overflow if elements times matroids are above 512.
[[nodiscard]] auto matroid_partition(std::span<const Matroid> all) -> Result<std::vector<Elements>>;

}  // namespace nimblecas::matroids
