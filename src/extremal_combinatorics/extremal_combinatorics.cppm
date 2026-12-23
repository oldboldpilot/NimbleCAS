// NimbleCAS extremal combinatorics: how large something can be before a pattern must appear.
// @author Olumuyiwa Oluwasanmi
//
// A family is a list of sets, each a list of different numbers in any order. A number twice in a set,
// or a set twice in a family, is a domain_error; more than 20000 sets or 2^20 numbers in all are an overflow.

export module nimblecas.extremal_combinatorics;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;

export namespace nimblecas::extremal_combinatorics {

using Set = std::vector<std::size_t>;
using Family = std::vector<Set>;

// ---- Graphs ------------------------------------------------------------------------------------

// The graph with n vertices and the most edges without r + 1 vertices that are all joined (Turan):
// vertices are joined unless they are equal modulo r. domain_error for r = 0; overflow above 2^20 edges
// or vertices.
[[nodiscard]] auto turan_graph(std::size_t n, std::size_t r) -> Result<Graph>;
// The number of its edges. domain_error for r = 0.
[[nodiscard]] auto turan_number(std::uint64_t n, std::uint64_t r) -> Result<BigInt>;
// A number N such that each colouring of the edges of the complete graph with N vertices has, for some
// i, sizes[i] vertices with all edges between them in colour i: from smaller cases (Erdos and Szekeres,
// Greenwood and Gleason). For (3, 3), (3, 4), (3, 5), (4, 4) and (3, 3, 3) it is the least one: 6, 9,
// 14, 18, 17. domain_error for no sizes or a size of 0; overflow if the product of the sizes is above 2^18.
[[nodiscard]] auto ramsey_upper_bound(std::span<const std::size_t> sizes) -> Result<BigInt>;

// ---- Shadows -----------------------------------------------------------------------------------

// m = C(a_k, k) + C(a_(k-1), k-1) + ... with a_k > a_(k-1) > ..., in one way only: the numbers a, the
// first for k. Empty for m = 0. domain_error for k = 0; overflow for k above 10000.
[[nodiscard]] auto binomial_cascade(std::uint64_t m, std::uint64_t k) -> Result<std::vector<std::uint64_t>>;
// The fewest sets with k - 1 elements that are inside of m sets with k elements (Kruskal and Katona).
// The same errors.
[[nodiscard]] auto least_shadow(std::uint64_t m, std::uint64_t k) -> Result<BigInt>;
// The first m sets of k numbers, those with the smaller greatest elements first: they have the least
// shadow. domain_error for k = 0; overflow as for families.
[[nodiscard]] auto compressed_family(std::uint64_t m, std::uint64_t k) -> Result<Family>;
// All sets that come from one of the family by leaving out one number; each ascends, in lexicographic order.
[[nodiscard]] auto shadow(const Family& family) -> Result<Family>;

// ---- Families ----------------------------------------------------------------------------------

// Whether no set is inside another. overflow above 5000 sets.
[[nodiscard]] auto is_antichain(const Family& family) -> Result<bool>;
// The sum of 1 / C(n, |A|) over all sets: at most 1 for an antichain (Lubell, Yamamoto, Meshalkin).
// domain_error for a number that is not below n; overflow for n above 10000.
[[nodiscard]] auto lubell_sum(const Family& family, std::size_t n) -> Result<BigRational>;
// Whether each two sets have a common element. overflow above 5000 sets.
[[nodiscard]] auto is_intersecting(const Family& family) -> Result<bool>;
// The most sets of k numbers below n of which each two meet (Erdos, Ko and Rado). domain_error for k = 0
// or k > n; overflow for n above 10000.
[[nodiscard]] auto largest_intersecting(std::uint64_t n, std::uint64_t k) -> Result<BigInt>;

// Sets of which each two have the same numbers in common, the kernel: their places in the family.
struct Sunflower {
    std::vector<std::size_t> petals;
    Set kernel;
    [[nodiscard]] auto operator==(const Sunflower&) const -> bool = default;
};
// So many petals, by the proof of Erdos and Rado: disjoint sets if there are enough, or else the same among
// those with the most frequent number. It surely finds one among more than sunflower_bound(k, petals)
// sets of k numbers; from fewer it may return nullopt although there is one. domain_error for petals < 2.
[[nodiscard]] auto find_sunflower(const Family& family, std::size_t petals) -> Result<std::optional<Sunflower>>;
// k! (petals - 1)^k. domain_error for petals < 2; overflow for k above 1000.
[[nodiscard]] auto sunflower_bound(std::uint64_t k, std::uint64_t petals) -> Result<BigInt>;

}  // namespace nimblecas::extremal_combinatorics
