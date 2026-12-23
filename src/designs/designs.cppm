// NimbleCAS designs: block designs, finite geometries, difference sets and Hadamard matrices.
// @author Olumuyiwa Oluwasanmi
//
// The points of a design are 0, ..., v-1, and a block is an ascending list of points. The same block
// can come more than once. Elements of finite fields are numbers as in gf::TableField.

export module nimblecas.designs;

import std;
import nimblecas.core;

export namespace nimblecas::designs {

using Block = std::vector<std::size_t>;

struct Design {
    std::size_t points = 0;
    std::vector<Block> blocks;
    auto operator==(const Design&) const -> bool = default;
};

// ---- Properties --------------------------------------------------------------------------------

// The number of blocks around each set of t points, if it is the same for all of them; otherwise
// nullopt. With blocks of one size k it is a t-(v, k, lambda) design. domain_error for a block that
// does not ascend or has a point that is not below v, or for t > v; overflow for more than 2^22 sets
// of t points, or as many in all blocks.
[[nodiscard]] auto balance(const Design& d, std::size_t t) -> Result<std::optional<std::uint64_t>>;
// The size of all blocks; nullopt if they differ or there are none.
[[nodiscard]] auto block_size(const Design& d) -> std::optional<std::size_t>;
// Blocks and points change places: block i of the dual has the numbers of the blocks around point i.
// domain_error for a design as above.
[[nodiscard]] auto dual(const Design& d) -> Result<Design>;
// Each block is replaced by the other points.
[[nodiscard]] auto complement(const Design& d) -> Result<Design>;
// The blocks around a point, without it; and the ones that avoid it. The points above it move down by
// one. domain_error for a point that does not exist.
[[nodiscard]] auto derived(const Design& d, std::size_t point) -> Result<Design>;
[[nodiscard]] auto residual(const Design& d, std::size_t point) -> Result<Design>;

// Whether parameters v > k > lambda > 0 of a design with as many blocks as points pass the known
// tests: lambda (v - 1) = k (k - 1), and the theorem of Bruck, Ryser and Chowla. If they do not, there
// is no such design; if they do, there may be one. domain_error unless v > k > lambda > 0; overflow for
// v above 2^31; not_converged when k - lambda or lambda does not factor.
[[nodiscard]] auto symmetric_design_possible(std::uint64_t v, std::uint64_t k, std::uint64_t lambda) -> Result<bool>;

// ---- Finite geometries -------------------------------------------------------------------------

// All need a prime power q (domain_error) and are an overflow above 2^20 incidences.

// The flats of dimension k in the projective space of dimension n over q elements, 0 <= k <= n
// (domain_error). Points are the vectors with n + 1 coordinates whose first one other than 0 is 1, in
// lexicographic order. The lines of a plane (n = 2, k = 1) are a 2-(q^2 + q + 1, q + 1, 1) design.
[[nodiscard]] auto projective_geometry(std::size_t n, std::uint64_t q, std::size_t k) -> Result<Design>;
// The flats of dimension k in the affine space: the points are all vectors with n coordinates, in
// lexicographic order. Parallel flats follow each other.
[[nodiscard]] auto affine_geometry(std::size_t n, std::uint64_t q, std::size_t k) -> Result<Design>;

// ---- Difference sets ---------------------------------------------------------------------------

// The number of ways to write each number other than 0 as a difference of two elements modulo v, if
// it is the same for all of them. domain_error for v = 0, or an element not below v or twice there.
[[nodiscard]] auto difference_count(std::uint64_t v, std::span<const std::uint64_t> set) -> Result<std::optional<std::uint64_t>>;
// The translates of the base blocks modulo v: v for each. domain_error as above; overflow above 2^20
// incidences.
[[nodiscard]] auto develop(std::uint64_t v, std::span<const std::vector<std::uint64_t>> base) -> Result<Design>;
// The exponents e in 0, ..., (q^(n+1) - 1)/(q - 1) - 1 for which the primitive element to the power e
// lies in a hyperplane (Singer). Its translates are the hyperplanes of the projective space of dimension
// n >= 1. domain_error for n = 0 or q not a prime power; overflow for fields above 65536 elements.
[[nodiscard]] auto singer_difference_set(std::size_t n, std::uint64_t q) -> Result<std::vector<std::uint64_t>>;
// The squares other than 0 modulo a prime p with p mod 4 = 3 (Paley): (p, (p-1)/2, (p-3)/4).
// domain_error for another p; overflow above 2^20.
[[nodiscard]] auto paley_difference_set(std::uint64_t p) -> Result<std::vector<std::uint64_t>>;
// The lexicographically first difference set 0 < 1 < ... modulo v with k elements and this count, or
// nullopt if there is none with a difference 1, which every set for lambda > 0 has. domain_error
// unless 0 < k <= v; overflow when `budget` steps do not decide it.
[[nodiscard]] auto find_difference_set(std::uint64_t v, std::uint64_t k, std::uint64_t lambda, std::uint64_t budget = 10'000'000)
    -> Result<std::optional<std::vector<std::uint64_t>>>;

// ---- Systems of triples ------------------------------------------------------------------------

// Triples such that each pair of points is in exactly one (Bose; Skolem). domain_error unless
// v mod 6 is 1 or 3; overflow above 1500 points.
[[nodiscard]] auto steiner_triple_system(std::size_t v) -> Result<Design>;

// ---- Hadamard matrices -------------------------------------------------------------------------

using SignMatrix = std::vector<std::vector<std::int8_t>>;  // of 1 and -1

// Square, with entries 1 and -1, and any two rows orthogonal.
[[nodiscard]] auto is_hadamard(const SignMatrix& h) -> bool;
// A matrix of order n with first row and column 1, from doubling, Paley's two constructions and
// products of these. domain_error unless n is 1, 2 or a multiple of 4; not_implemented where these do
// not give one (the least such order is 92); overflow above 2048.
[[nodiscard]] auto hadamard_matrix(std::size_t n) -> Result<SignMatrix>;
// The 2-(n-1, n/2-1, n/4-1) design in a Hadamard matrix of order n >= 8 with first row and column 1:
// the places of 1 in the other rows. domain_error for another matrix.
[[nodiscard]] auto hadamard_design(const SignMatrix& h) -> Result<Design>;

}  // namespace nimblecas::designs
