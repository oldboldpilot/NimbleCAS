// NimbleCAS distributed finite-domain constraint satisfaction over task graphs.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.csp` solves a CSP in one process. This module expresses the same search as an
// explicit `nimblecas.taskdag` task graph, so it can run under any conforming `Executor`:
// `serial_executor`, `local_parallel_executor`, or `SgeeDistributedExecutor` across a cluster.
//
// THE DECOMPOSITION. Fix the first k variables to one combination of values from their
// domains. That yields one independent sub-problem, and over the ascending product of those k
// domains the sub-problems PARTITION the assignment space exactly: every complete assignment
// lies in exactly one of them. Nothing is examined twice and nothing is missed. Two
// consequences follow, and they are the whole reason this decomposition is the one used:
//
//   - a solution to any sub-problem is a solution to the original, and
//   - the original is unsatisfiable only if EVERY sub-problem is unsatisfiable.
//
// The second is what a portfolio of differently-seeded solvers can never give. A portfolio
// that finds nothing has only exhausted its own budgets and must honestly answer "unknown";
// an exhausted partition is a complete, cluster-wide proof that no solution exists. Because
// the sub-problems also partition the space, their solution COUNTS sum to the total, which is
// distributed model counting rather than merely distributed search.
//
// DETERMINISM. `nimblecas.csp` promises the lexicographically-first assignment. That promise
// survives distribution: `prefix_assignment` enumerates the prefixes in ascending
// lexicographic order, each shard returns the lexicographically-first extension of its own
// prefix, and the merge takes the lowest-indexed shard that found anything. The answer is
// therefore identical to `backtracking_search` on the same problem, for any shard count, any
// worker count, and any arrival order -- the merge is associative and index-ordered, never
// dependent on which shard happens to finish first.
//
// HONESTY. CSP is NP-complete and this module does not repeal that: partitioning divides the
// work, it does not shrink it. The task count is the PRODUCT of the fixed domains, and every
// task is materialised eagerly in the graph, so `max_prefix_tasks` caps it -- past that point
// graph construction and payload encoding cost more than the search they distribute. An
// unsatisfiable CSP is not an error; it is an honest empty result. What this module does NOT
// do is claim a verdict it has not earned: `count_distributed` takes a per-shard limit, and a
// count that hits that limit is reported as having done so rather than passed off as exact.

export module nimblecas.csp_dist;

import std;
import nimblecas.core;
import nimblecas.csp;
import nimblecas.taskdag;

export namespace nimblecas::csp_dist {

using nimblecas::Csp;
using nimblecas::Executor;
using nimblecas::MathError;
using nimblecas::OpId;
using nimblecas::Payload;
using nimblecas::Result;
using nimblecas::TaskGraph;
using nimblecas::TaskRegistry;
using nimblecas::WireCsp;

// Operation names registered in the task registry. The executor ships an op id and arguments,
// never code, so a worker that has not registered these cannot run what it is handed.
inline constexpr std::string_view solve_op_id = "nimblecas.csp.prefix_solve/v1";
inline constexpr std::string_view count_op_id = "nimblecas.csp.prefix_count/v1";

// The largest number of prefix sub-problems a split may produce. The tasks are materialised
// eagerly, each carrying its own encoded sub-problem, so beyond this the graph itself is the
// bottleneck rather than the search.
inline constexpr std::uint64_t max_prefix_tasks = 1U << 16U;

// The outcome of a distributed count. `exact` is false exactly when some shard stopped at its
// limit, in which case `count` is a LOWER BOUND on the true number of solutions and is
// reported as such rather than as a total.
struct CountResult {
    std::uint64_t count{0};
    bool exact{true};

    [[nodiscard]] auto operator==(const CountResult&) const noexcept -> bool = default;
};

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------
//
// Little-endian fixed-width integers, matching the convention `nimblecas.taskdag_sgee` uses
// for envelope framing. Signed values travel as their two's-complement bit pattern, which
// C++20 onward defines exactly, so INT64_MIN survives a round trip unchanged.

[[nodiscard]] auto encode_csp(const WireCsp& w) -> Result<Payload>;
[[nodiscard]] auto decode_csp(std::span<const std::byte> bytes) -> Result<WireCsp>;
[[nodiscard]] auto encode_solution(const std::optional<std::vector<std::int64_t>>& s)
    -> Result<Payload>;
[[nodiscard]] auto decode_solution(std::span<const std::byte> bytes)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// Registers both operations. BOTH the coordinator and every worker must call this on their
// own registry at startup.
[[nodiscard]] auto register_ops(TaskRegistry& reg) -> Result<void>;

// ---------------------------------------------------------------------------
// Graph construction.
// ---------------------------------------------------------------------------

// One task per prefix sub-problem, with no dependencies between them. Exposed because a graph
// is the unit a scheduler or a profiler wants to see.
//
// `domain_error` if `fixed_vars` is zero or exceeds the variable count, or if the problem is
// malformed; `overflow` if the prefix product exceeds `max_prefix_tasks`.
[[nodiscard]] auto build_prefix_graph(const TaskRegistry& reg, const WireCsp& w,
                                      std::size_t fixed_vars) -> Result<TaskGraph>;

[[nodiscard]] auto build_count_graph(const TaskRegistry& reg, const WireCsp& w,
                                     std::size_t fixed_vars, std::uint64_t per_shard_limit)
    -> Result<TaskGraph>;

// ---------------------------------------------------------------------------
// Distributed entry points.
// ---------------------------------------------------------------------------

// The lexicographically-first solution, or std::nullopt when the CSP is unsatisfiable --
// which, because the prefixes partition the space, is a COMPLETE answer and not a budget
// having run out. Identical to `backtracking_search(as_csp(w))` for any executor.
[[nodiscard]] auto solve_distributed(const WireCsp& w, std::size_t fixed_vars, Executor& exec)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// The total number of solutions, summed over the partition. `per_shard_limit` of 0 means no
// cap, and the result is then exact; a non-zero limit caps each shard's enumeration and the
// result says whether any shard reached it.
[[nodiscard]] auto count_distributed(const WireCsp& w, std::size_t fixed_vars,
                                     std::uint64_t per_shard_limit, Executor& exec)
    -> Result<CountResult>;

}  // namespace nimblecas::csp_dist
