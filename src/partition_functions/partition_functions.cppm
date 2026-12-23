// Counts of combinatorial analysis, exactly (DLMF 26): partitions of an integer with restrictions, plane partitions,
// and lattice paths. The numbers that are here already in other modules: binomial, multinomial, Catalan, Bell, Euler,
// Eulerian and Stirling numbers, p(n) and derangements in nimblecas.bigcombinatorics, Gaussian polynomials in
// nimblecas.q_polynomials, and the partitions themselves in nimblecas.combinatorial_generation.
// @author Olumuyiwa Oluwasanmi
//
// Errors: domain_error for a negative argument and a PartitionRule that is none of those below; not_implemented for
// n above 10000, above 2000 for plane partitions and lattice paths, and for the side of a box above 200.

export module nimblecas.partition_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

// The conditions of 26.10(i) on the parts of a partition.
enum class PartitionRule {
    any,                // p(n)
    distinct,           // p(D, n)
    odd,                // p(O, n)
    distinct_odd,       // p(DO, n): odd and distinct
    differ_by_two,      // p(D2, n): parts differ by at least 2
    differ_by_three,    // p(D'3, n): parts differ by at least 3, and multiples of 3 by at least 6
    one_or_four_mod_5,  // the parts are 1 or 4 mod 5 (Rogers and Ramanujan)
    one_or_five_mod_6,  // the parts are 1 or 5 mod 6 (Schur)
};
[[nodiscard]] auto restricted_partitions(PartitionRule rule, std::int64_t n) -> Result<BigInt>;
// p_k(n): partitions into at most k parts, or into parts not above k (26.9(i)).
[[nodiscard]] auto partitions_at_most(std::int64_t k, std::int64_t n) -> Result<BigInt>;
// p_k(<= m, n): at most k parts, each not above m (26.9(i)).
[[nodiscard]] auto partitions_in_box(std::int64_t k, std::int64_t m, std::int64_t n) -> Result<BigInt>;
// Compositions of n into exactly k parts, c_k(n) (26.11), and all of them, c(n).
[[nodiscard]] auto composition_count(std::int64_t n) -> Result<BigInt>;
[[nodiscard]] auto composition_count(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// pp(n) (26.12(ii)).
[[nodiscard]] auto plane_partitions(std::int64_t n) -> Result<BigInt>;
// Plane partitions (26.12(i)): all inside of the box r x s x t; the symmetric ones inside of r x r x t; the cyclically
// symmetric and the totally symmetric ones inside of r x r x r; and the descending ones with no part above r.
[[nodiscard]] auto boxed_plane_partitions(std::int64_t r, std::int64_t s, std::int64_t t) -> Result<BigInt>;
[[nodiscard]] auto symmetric_plane_partitions(std::int64_t r, std::int64_t t) -> Result<BigInt>;
[[nodiscard]] auto cyclic_plane_partitions(std::int64_t r) -> Result<BigInt>;
[[nodiscard]] auto totally_symmetric_plane_partitions(std::int64_t r) -> Result<BigInt>;
[[nodiscard]] auto descending_plane_partitions(std::int64_t r) -> Result<BigInt>;

// Lattice paths (26.6(i)): D(m, n) of Delannoy, M(n) of Motzkin, N(n, k) of Narayana and r(n) of Schroeder.
[[nodiscard]] auto delannoy_number(std::int64_t m, std::int64_t n) -> Result<BigInt>;
[[nodiscard]] auto motzkin_number(std::int64_t n) -> Result<BigInt>;
[[nodiscard]] auto narayana_number(std::int64_t n, std::int64_t k) -> Result<BigInt>;
[[nodiscard]] auto schroeder_number(std::int64_t n) -> Result<BigInt>;

}  // namespace nimblecas
