// NimbleCAS constraint-satisfaction compiler: a finite-domain CSP emitted as parallel source.
// @author Olumuyiwa Oluwasanmi
//
// This module EMITS SOURCE. It is not a JIT: it produces C++23, CUDA or Triton text that a
// downstream toolchain compiles, and it never generates PTX, loads a module, or launches a
// kernel itself. What it returns is a string, and the honesty boundary starts there -- nothing
// here has been compiled or run, so nothing here may claim a runtime property it cannot show.
//
// It compiles the DECLARATIVE `WireCsp` of `nimblecas.csp`, not the functional `Csp`. That is
// forced rather than chosen: `Csp` carries its constraints as `std::function`, and a closure
// over this process's address space cannot be read by a code generator. The declarative form
// is less expressive -- it covers the constraint kinds `ConstraintKind` names and nothing else
// -- and that limit is inherited here in full.
//
// TWO STRATEGIES, WITH DIFFERENT GUARANTEES. The difference is the whole design, so it is
// stated before anything else:
//
//   * `exhaustive` is COMPLETE. It walks the entire assignment space as a mixed-radix index
//     range, so it settles satisfiability BOTH ways: it finds a solution if one exists, and
//     its silence is a proof that none does. It is also the product of the domain sizes, which
//     grows about as fast as anything in this repository. `max_search_space` caps it, and the
//     cap is low enough to be honest rather than aspirational.
//
//   * `min_conflicts` is INCOMPLETE, and no amount of running it changes that. It is local
//     search: from a starting assignment it repeatedly re-values a variable that is currently
//     in conflict. It has no variable-count ceiling and it is what makes this module useful at
//     a size `exhaustive` cannot reach. But it CANNOT PROVE UNSATISFIABILITY. Running out of
//     flips means UNKNOWN and is emitted as unknown -- never as "no solution".
//
// CONSTRAINT GRANULARITY MATTERS TO LOCAL SEARCH, AND THE MODEL DECIDES IT. `min_conflicts`
// steers by the NUMBER OF VIOLATED CONSTRAINTS, so how a problem is carved into constraints is
// not a presentational choice -- it is the shape of the landscape the search descends. One
// `all_different` over k variables is a single constraint: violated or not, it says nothing
// about whether two variables collide or five, so every assignment that is wrong at all looks
// equally wrong and the search has no gradient to follow. The same requirement written as the
// k(k-1)/2 pairwise `not_equal` constraints it is logically equivalent to gives a count that
// falls as the assignment improves, which is exactly what the walk needs. The two models have
// identical SOLUTION SETS and very different local-search behaviour, and `exhaustive` is
// indifferent between them. This is a property of the algorithm rather than a defect in it, so
// it is documented here rather than papered over by silently re-weighting the count -- which
// would make `conflict_count` mean something other than what it says.
//
// WHY NO BACKTRACKING SEARCH IS EMITTED. The obvious third strategy would be the backtracking
// solver `nimblecas.csp` already has, and it is deliberately absent. Backtracking's efficiency
// comes from pruning: a partial assignment is abandoned, and the shape of the remaining tree
// depends on every decision taken above it. That is a sequential dependency chain, not a
// data-parallel one, and an emitted "parallel backtracking" kernel would either serialise on
// the shared bound or duplicate the whole tree per thread. The in-process `backtracking_search`
// on one core beats anything that could honestly be emitted here, and `nimblecas.csp_dist`
// already distributes it by partitioning the space instead. Claiming otherwise would be the
// dishonest option, so the strategy is simply not offered.
//
// DETERMINISM. Every emitted program is reproducible from its inputs. `exhaustive` returns the
// SMALLEST satisfying assignment index, which is the lexicographically-first assignment and
// exactly what `backtracking_search` returns for the same problem -- independent of how the
// index range was split across threads or blocks. `min_conflicts` returns the result of the
// LOWEST-INDEXED walker that succeeded, and each walker's random choices come from a
// counter-based generator seeded by its own index, so the answer does not depend on worker
// count, scheduling, or arrival order.
//
// WHAT TRITON GETS, AND WHY IT IS NOT THE SEARCH. Triton is for dense tensor kernels; a local
// search is a data-dependent walk with a branch at every step, which is precisely what it is
// not for. So the Triton target emits a SCORER rather than a solver: given a batch of candidate
// assignments it returns the number of violated constraints for each. That is a genuine dense
// kernel, it is the expensive inner quantity of any local search, and it composes with a driver
// written in Python. Emitting a walk in Triton and calling it a solver would be a claim the
// kernel could not support.

export module nimblecas.csp_compile;

import std;
import nimblecas.core;
import nimblecas.csp;

export namespace nimblecas::csp_compile {

using nimblecas::ConstraintKind;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::WireConstraint;
using nimblecas::WireCsp;

// The language the emitted source is written in.
enum class Target : std::uint8_t {
    cpp,     // C++23, parallel over std::jthread
    cuda,    // a __global__ kernel plus a host launcher
    triton,  // a @triton.jit conflict-count scorer, not a solver -- see the header
};

// How the emitted program searches.
enum class Strategy : std::uint8_t {
    exhaustive,     // complete: settles SAT and UNSAT, but is the whole domain product
    min_conflicts,  // incomplete: scales, and can never report unsatisfiable
};

// The largest assignment space `exhaustive` may be asked to enumerate: the product of the
// domain sizes. Beyond this the emitted loop would not finish in any useful time, and emitting
// it anyway would be promising something the generated code cannot deliver.
inline constexpr std::uint64_t max_search_space = 1ULL << 32U;

// The largest shard or walker count that may be requested. Two reasons, both real. The emitted
// exhaustive scan computes a shard's range as `space * s / shards`, and with `space` bounded by
// `max_search_space` this cap keeps that product inside std::uint64_t -- an unbounded shard
// count would wrap it and hand a thread the wrong range, silently. And each shard or walker
// becomes a thread in the emitted program, so an unbounded count would emit code that tries to
// create arbitrarily many of them.
inline constexpr std::size_t max_parallelism = 1U << 16U;

// Knobs for the emitted program. The defaults are the ones the tests use.
struct EmitOptions {
    Target target{Target::cpp};
    Strategy strategy{Strategy::exhaustive};
    // exhaustive: how many index shards the work is split into. Purely a parallelism decision
    // -- it cannot change the answer, only how quickly it arrives.
    std::size_t shards{8};
    // min_conflicts: independent walkers, and each walker's step budget.
    std::size_t walkers{8};
    std::uint64_t max_steps{100000};
    // min_conflicts: the probability, in parts per 1024, of taking a random value rather than
    // the conflict-minimising one. Expressed as an integer so the emitted code needs no
    // floating point and stays bit-reproducible across toolchains.
    std::uint32_t noise_per_1024{200};
    std::uint64_t seed{0x9E3779B97F4A7C15ULL};
    // The prefix every emitted symbol carries, so two compiled problems can coexist in one
    // translation unit. It must be an identifier (a letter or _, then letters, digits or _);
    // anything else is domain_error, since it is pasted into the source.
    std::string name_prefix{"nc_csp"};
};

// Whether this problem can be compiled with this strategy at all, and if not, why.
//
// `domain_error` for a malformed problem (whatever `nimblecas::validate` rejects) and for
// options that make no sense, such as zero shards or zero walkers. `overflow` when
// `exhaustive` is asked for a space larger than `max_search_space`, or when the domain product
// does not fit in a std::uint64_t at all. `not_implemented` for a combination the target
// genuinely cannot express -- Triton with a strategy, since Triton emits only the scorer.
[[nodiscard]] auto is_compilable_for(const WireCsp& w, const EmitOptions& opts) -> Result<void>;

// The size of the assignment space: the product of the domain sizes. `overflow` if that
// product exceeds std::uint64_t.
[[nodiscard]] auto search_space(const WireCsp& w) -> Result<std::uint64_t>;

// Emits the source. The returned text is self-contained apart from the standard headers it
// includes for its target, and defines the entry points documented in `entry_point_name`.
[[nodiscard]] auto emit(const WireCsp& w, const EmitOptions& opts) -> Result<std::string>;

// The name of the primary entry point the emitted source defines, given the options. Provided
// so a caller wiring the output into a build does not have to reconstruct the mangling.
[[nodiscard]] auto entry_point_name(const EmitOptions& opts) -> std::string;

// ---------------------------------------------------------------------------
// Reference implementations.
// ---------------------------------------------------------------------------
//
// reference_exhaustive is not_implemented above kMaxReferenceSpace assignments (overflow above
// max_search_space, as for the emitter), and reference_min_conflicts above kMaxReferenceSteps
// walker steps (walkers * max_steps).
//
// These run IN THIS PROCESS the same algorithms the emitted source implements. They exist so
// the emitted program's semantics can be checked against something executable: the compiler
// cannot run its own output, so without these the only claim available would be "the text
// looks right", which is not a claim at all.

inline constexpr std::uint64_t kMaxReferenceSpace = 1ULL << 24U;
inline constexpr std::uint64_t kMaxReferenceSteps = 1ULL << 24U;

// The complete scan, returning the lexicographically-first satisfying assignment or
// std::nullopt when there is none. This is what `Strategy::exhaustive` emits.
[[nodiscard]] auto reference_exhaustive(const WireCsp& w)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// Local search, returning an assignment or std::nullopt for UNKNOWN -- never for "no solution",
// which this algorithm is not able to establish. This is what `Strategy::min_conflicts` emits.
[[nodiscard]] auto reference_min_conflicts(const WireCsp& w, std::size_t walkers,
                                           std::uint64_t max_steps, std::uint32_t noise_per_1024,
                                           std::uint64_t seed)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// The number of constraints an assignment violates: zero exactly when it is a solution. This is
// the quantity the Triton kernel computes for a whole batch.
[[nodiscard]] auto conflict_count(const WireCsp& w, std::span<const std::int64_t> assignment)
    -> Result<std::uint64_t>;

}  // namespace nimblecas::csp_compile
