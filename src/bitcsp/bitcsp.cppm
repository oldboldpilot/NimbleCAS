// NimbleCAS bitset-domain finite CSP & branchless bitmask N-queens (branchless / bit-parallel).
// @author Olumuyiwa Oluwasanmi
//
// A finite-domain constraint problem in which each variable's live domain is a Bitset over
// its value range [0, k). Everything that matters — constraint propagation and the N-queens
// search — is done with WORD-PARALLEL BITWISE OPERATIONS and no value-by-value branching,
// so the CPU reference here has the exact control-flow shape a GPU SIMT kernel would run.
//
// SUPPORT MASKS (the branchless propagator). A binary constraint between variables x and y
// is precompiled, once, from a bool(int, int) predicate into two tables of Bitsets:
//   support_x_given_y[v] = the set of x-values compatible with y = v, and
//   support_y_given_x[u] = the set of y-values compatible with x = u.
// Revising D[x] against D[y] is then pure bitwise: OR together support_x_given_y[v] for every
// v currently in D[y] (a word-parallel union), then AND that into D[x] (a word-parallel
// intersection). No branch inspects an individual (x, y) value pair at propagation time — the
// per-pair decisions were baked into the masks up front. On a GPU each such union/intersection
// is a warp-coherent bitwise reduction; a value-branching AC-3 would instead diverge per pair.
//
// N-QUEENS (the branchless-parallel showcase). Rows are placed one at a time with three
// bitmasks — occupied columns, and the two diagonal frontiers — so the free squares of a row
// are `~(cols | d1 | d2) & board_mask`; the lowest free square is taken with `free & (-free)`
// (no conditional), and the recursion carries shifted diagonal masks. Fanning the FIRST row's
// placements across nimblecas::parallel::transform_index makes each starting column an
// independent, stateless subtree count — precisely the "one thread per subtree" launch a GPU
// performs — and the parallel total is identical to the serial one for any worker count.
//
// ERRORS (railway, Rule 32): shape faults (no variables, capacity-0 domain, out-of-range
// constraint scope, support tables whose sizes/capacities don't match the domains, an
// out-of-range N) are domain_error. INCONSISTENCY IS NOT AN ERROR: an emptied domain during
// AC-3 is a valid std::nullopt result, mirroring nimblecas.csp.

export module nimblecas.bitcsp;

import std;
import nimblecas.core;
import nimblecas.bitset;
import nimblecas.parallel;

export namespace nimblecas {

// A binary constraint between variables x and y, precompiled into support masks. For a value
// v in y's range, support_x_given_y[v] is the Bitset of x-values compatible with y = v (so its
// capacity is x's range size, and the table has y's range size entries); support_y_given_x is
// the symmetric table for revising y against x. Build with make_bit_constraint.
struct BitConstraint {
    std::size_t x;
    std::size_t y;
    std::vector<Bitset> support_x_given_y;  // indexed by a y-value; each Bitset over x's range
    std::vector<Bitset> support_y_given_x;  // indexed by an x-value; each Bitset over y's range
};

// A bitset-domain CSP: domains[i] is variable i's live Bitset over [0, capacity_i), and
// `constraints` are binary constraints referencing those variables.
struct BitCsp {
    std::vector<Bitset> domains;
    std::vector<BitConstraint> constraints;
};

// The largest range and table size make_bit_constraint builds, and the largest board
// count_nqueens counts.
inline constexpr std::size_t kMaxBitConstraintRange = std::size_t{1} << 20;
inline constexpr std::size_t kMaxBitConstraintPairs = std::size_t{1} << 24;
inline constexpr int kMaxCountedQueens = 16;

// Compiles a binary constraint on (x, y) from a predicate allowed(x_value, y_value) into the
// two support-mask tables, given x's range size kx and y's range size ky. This is the ONLY
// place the predicate is evaluated — O(kx * ky) once — after which propagation is pure bitwise.
// Past kMaxBitConstraintRange or kMaxBitConstraintPairs the tables are left empty and the
// predicate is not called; ac3_bitset refuses such a constraint with domain_error.
[[nodiscard]] auto make_bit_constraint(std::size_t x, std::size_t y, std::size_t kx,
                                       std::size_t ky,
                                       const std::function<bool(int, int)>& allowed)
    -> BitConstraint;

// AC-3 arc consistency over the support masks. Returns the pruned per-variable Bitset domains,
// or an engaged Result holding std::nullopt if some domain is emptied (arc-inconsistent — hence
// unsatisfiable, but a VALID result, not an error). Shape faults are domain_error. The worklist
// is a FIFO seeded and re-queued in a fixed arc-index order, so the fixpoint is independent of
// scheduling — deterministic. Each revise step is the branchless OR-of-supports-then-AND above.
[[nodiscard]] auto ac3_bitset(const BitCsp& csp)
    -> Result<std::optional<std::vector<Bitset>>>;

// Counts solutions to the N-queens problem with the classic BRANCHLESS bitmask search. With
// `parallel` true the first row's N placements are fanned across
// nimblecas::parallel::transform_index as independent stateless subtree counts and summed; the
// result is IDENTICAL to the serial count for any worker count. Returns domain_error unless
// 1 <= n <= 32 (the board mask must fit a 64-bit word with head-room for the diagonal shifts),
// and not_implemented above kMaxCountedQueens, where the search would run for minutes or longer.
[[nodiscard]] auto count_nqueens(int n, bool parallel) -> Result<std::uint64_t>;

}  // namespace nimblecas
