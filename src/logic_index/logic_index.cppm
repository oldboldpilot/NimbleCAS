// NimbleCAS logic clause indexing — the batched first-argument probe, CPU kernel.
// @author Olumuyiwa Oluwasanmi
//
// WHAT IS AND IS NOT PARALLELISABLE IN A PROLOG ENGINE, stated plainly because the honest
// answer is more useful than an optimistic one.
//
// SLD resolution itself is irregular: the AND-side is a data-dependent backtracking walk whose
// control flow diverges at every step, which is a poor fit for SIMT and not much better for
// SIMD. `nimblecas.logic` therefore keeps the search scalar and takes its parallelism from
// OR-parallelism over clause branches.
//
// One part of the inner loop IS regular, and it is the part that runs most often: FIRST-ARGUMENT
// INDEXING. Deciding which clauses of a predicate could possibly match a goal is a comparison of
// one integer key against a contiguous array of them, with no branching and no data dependence.
// That is exactly a SIMD/SIMT workload, and batching it across many goals at once — which is
// what a distributed or speculative engine does anyway — makes it a genuinely wide one.
//
// This module is that kernel. `index_probe_batch` takes the clause keys of a predicate and a
// batch of goal keys, and produces one candidate BITMASK per goal.
//
// THE CPU PATH IS AUTHORITATIVE. The scalar loop below defines the answer; the AVX2 and AVX-512
// paths must agree with it BIT FOR BIT, and the tests check exactly that rather than checking
// each path against its own expectations. The GPU mirror in `nimblecas.gpu` is held to the same
// standard. A faster path that computes something subtly different is not an optimisation.
//
// KEY SEMANTICS — the one thing to get right:
//   key 0 means UNKNOWN, and unknown matches everything.
// A goal whose first argument is an unbound variable has key 0 and must consider every clause;
// a clause whose first head argument is a variable has key 0 and must be considered by every
// goal. Two non-zero keys are candidates only when EQUAL. The filter may only ever rule out a
// clause it can prove cannot match: a false negative would silently lose an answer, which is
// the one outcome Rule 32 forbids. A false POSITIVE merely costs a unification attempt that
// fails, so when in doubt the answer is "candidate".

export module nimblecas.logic_index;

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.parallel;

export namespace nimblecas::logic_index {

// Which instruction set the batched probe actually used. Reported so a benchmark can say which
// path it measured instead of guessing from the host's advertised capabilities.
enum class ProbeIsa : std::uint8_t { scalar, avx2, avx512 };

[[nodiscard]] constexpr auto to_string_view(ProbeIsa isa) noexcept -> std::string_view {
    switch (isa) {
        case ProbeIsa::scalar: return "scalar";
        case ProbeIsa::avx2:   return "avx2";
        case ProbeIsa::avx512: return "avx512";
    }
    return "scalar";
}

// The widest probe path this host can actually run, decided at run time.
[[nodiscard]] auto detect_probe_isa() noexcept -> ProbeIsa;

// The index key of a term used as a first argument: its principal functor, hashed.
//
// Returns 0 for a VARIABLE, which is the "matches anything" key. Every other term kind gets a
// non-zero key, and two terms with different keys provably cannot unify.
[[nodiscard]] auto first_arg_key(const Term& t) -> std::uint64_t;

// The index keys of a program's clause heads, in clause order: the first argument's key, or 0
// for a clause whose head is an atom (no arguments at all, so nothing to discriminate on).
[[nodiscard]] auto clause_index_keys(const Program& program) -> std::vector<std::uint64_t>;

// Words per goal row in the output bitmask.
[[nodiscard]] constexpr auto probe_row_words(std::size_t clause_count) noexcept -> std::size_t {
    return (clause_count + 63U) / 64U;
}

// The batched first-argument probe.
//
// For goal `g` and clause `c`, bit `c` of row `g` is set iff clause `c` is a CANDIDATE for goal
// `g` — that is, iff `goal_keys[g] == 0 || clause_keys[c] == 0 || goal_keys[g] == clause_keys[c]`.
//
// `out_words` must be exactly `goal_keys.size() * probe_row_words(clause_keys.size())` long;
// a wrong size is a `domain_error` rather than a truncated result. Bits beyond `clause_keys
// .size()` in the final word of each row are written as 0.
//
// Rows are independent, so the batch is parallelised across goals; within a row the comparison
// is vectorised. Both are transparent: the result does not depend on either.
[[nodiscard]] auto index_probe_batch(std::span<const std::uint64_t> clause_keys,
                                     std::span<const std::uint64_t> goal_keys,
                                     std::span<std::uint64_t> out_words) -> Result<void>;

// The same probe forced onto a specific path. Exists so the tests can prove the vector paths
// agree with the scalar one bit for bit on the same input, which is the only way that claim is
// worth making. Asking for a path this host cannot run is a `domain_error`, never a silent
// downgrade to a slower one.
[[nodiscard]] auto index_probe_batch_with(ProbeIsa isa, std::span<const std::uint64_t> clause_keys,
                                          std::span<const std::uint64_t> goal_keys,
                                          std::span<std::uint64_t> out_words) -> Result<void>;

// The candidate clause indices for one goal row, decoded from the bitmask in ascending order.
[[nodiscard]] auto decode_candidates(std::span<const std::uint64_t> row, std::size_t clause_count)
    -> std::vector<std::size_t>;

}  // namespace nimblecas::logic_index
