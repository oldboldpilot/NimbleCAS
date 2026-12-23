// NimbleCAS distributed classical planning over task graphs.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.planning` searches in one process. This module expresses the same searches as
// explicit `nimblecas.taskdag` task graphs, so they run under any conforming `Executor`:
// `serial_executor`, `local_parallel_executor`, or `SgeeDistributedExecutor` across a cluster.
//
// WHAT IS ACTUALLY PARALLEL HERE, AND WHAT IS NOT.
//
// Heuristic search is not embarrassingly parallel and this module does not pretend otherwise.
// The open list is a sequential dependency: which state is expanded next depends on every
// expansion before it. What IS data-parallel is the expensive part -- EVALUATING the successors.
// A delete-relaxation heuristic solves a relaxed planning task per state, and on any task worth
// distributing that dominates everything else the search does. So the decomposition is:
//
//   the coordinator owns the open and closed lists and decides WHAT to expand;
//   the workers expand and evaluate, and own nothing.
//
// A worker is handed the task and a batch of states, and returns each state's successors with
// their heuristic values. It holds no search state between rounds, which is what lets a round be
// an ordinary task graph with no messages between workers.
//
// PARALLEL EXPANSION OF AN f-LAYER, AND WHY IT KEEPS OPTIMALITY.
//
// `distributed_astar_plan` expands, in each round, EVERY open state sharing the minimum f. A*
// requires only that states be expanded in non-decreasing order of f; it does not care in which
// order the states of one f-layer are taken. Expanding a whole layer at once is therefore a legal
// A* expansion order, and the plan that comes out is optimal for the same reason the serial one
// is. What parallelism buys is that the layer's evaluations happen at once; what it costs is that
// a layer may contain one state or ten thousand, so the speedup is a property of the task and is
// not claimed here in advance.
//
// THE EQUIVALENCE CONTRACT, STATED EXACTLY.
//
// `distributed_astar_plan` returns a plan of the SAME COST as `astar_plan`, always. It does NOT
// promise the same plan. `astar_plan` breaks ties toward the state discovered earlier, and
// "earlier" is a property of the serial expansion order that expanding a layer at once does not
// have. Where a task has several optimal plans the two may pick different ones -- both optimal,
// both valid. Within this module the choice is deterministic: successors merge in shard-index
// then batch order, and ties break toward the lower operator index, so the SAME executor and the
// same task give the same plan on every run, at any shard or worker count. Claiming the stronger
// property would mean serialising the layer, which is the entire thing being avoided.
//
// `distributed_gbfs_plan` makes no claim about plan length, exactly as `gbfs_plan` does not.
//
// HONESTY. Planning is PSPACE-complete and distributing it does not repeal that. Every plan is
// replayed from the initial state by `nimblecas::planning::validate_plan` before it is returned,
// so an invalid plan is an error and never a result. `undefined_value` means the reachable state
// space was exhausted -- a proof that no plan exists -- and `not_converged` means the expansion
// budget ran out, which is not a proof of anything. The two are different answers and the error
// codes keep them apart.
//
// `max_expansions` is enforced at LAYER granularity, not exactly, and that is a real limitation
// rather than an oversight. An f-layer is atomic to the optimality argument -- stopping part-way
// through one and returning what had been found would forfeit precisely the guarantee this entry
// point exists to make -- so a run may overshoot the budget by up to the size of the layer it is
// in. It bounds when the search gives up; it is not a promise about the exact count.

export module nimblecas.planning_dist;

import std;
import nimblecas.core;
import nimblecas.planning;
import nimblecas.taskdag;

export namespace nimblecas::planning_dist {

using nimblecas::Executor;
using nimblecas::MathError;
using nimblecas::OpId;
using nimblecas::Payload;
using nimblecas::Result;
using nimblecas::TaskGraph;
using nimblecas::TaskRegistry;
using nimblecas::planning::Plan;
using nimblecas::planning::PlanResult;
using nimblecas::planning::SearchStats;
using nimblecas::planning::State;
using nimblecas::planning::Task;

// Which heuristic the workers evaluate with. The admissibility of the choice is what decides
// whether the search above it may claim optimality, so it is named rather than implied.
enum class Heuristic : std::uint8_t {
    h_max,  // ADMISSIBLE -- the only one `distributed_astar_plan` accepts
    h_add,  // inadmissible
    h_ff,   // inadmissible, and carries preferred operators
};

// Operation names registered in the task registry. The executor ships an op id and arguments,
// never code, so a worker that has not registered these cannot run what it is handed.
inline constexpr std::string_view expand_op_id = "nimblecas.planning.expand_shard/v1";
inline constexpr std::string_view evaluate_op_id = "nimblecas.planning.evaluate_shard/v1";

// The largest number of states one round may carry. A round materialises every state of the
// layer into task payloads, so an unbounded layer would make the payloads, rather than the
// search, the thing that fails.
inline constexpr std::size_t max_layer_states = 1U << 20U;

// One generated successor, as it comes back from a worker.
struct Successor {
    State state;
    std::size_t parent{0};       // index into the batch the worker was handed
    std::size_t op_index{0};     // the operator applied
    std::int64_t step_cost{0};   // that operator's cost
    std::int64_t heuristic{-1};  // the successor's h, or -1 for "unreachable under the relaxation"
    bool preferred{false};       // reached by a preferred operator (h_ff only)

    [[nodiscard]] auto operator==(const Successor&) const -> bool = default;
};

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------
//
// Little-endian fixed-width integers, matching the convention `nimblecas.taskdag_sgee` uses for
// envelope framing. Signed values travel as their two's-complement bit pattern, which C++20
// onward defines exactly, so INT64_MIN survives a round trip unchanged.

[[nodiscard]] auto encode_task(const Task& task) -> Result<Payload>;
[[nodiscard]] auto decode_task(std::span<const std::byte> bytes) -> Result<Task>;
[[nodiscard]] auto encode_states(std::span<const State> states, Heuristic h) -> Result<Payload>;
[[nodiscard]] auto decode_successors(std::span<const std::byte> bytes)
    -> Result<std::vector<Successor>>;

// Registers both operations. BOTH the coordinator and every worker must call this on their own
// registry at startup.
[[nodiscard]] auto register_ops(TaskRegistry& reg) -> Result<void>;

// ---------------------------------------------------------------------------
// Graph construction.
// ---------------------------------------------------------------------------

// One round: the states split across `shards` tasks, with no dependencies between them.
// Exposed because a round is the unit a scheduler or a profiler wants to see.
//
// `domain_error` for a malformed task, a zero shard count, or an empty batch; `overflow` if the
// batch exceeds `max_layer_states`.
[[nodiscard]] auto build_round_graph(const TaskRegistry& reg, const Task& task,
                                     std::span<const State> states, Heuristic h,
                                     std::size_t shards) -> Result<TaskGraph>;

// ---------------------------------------------------------------------------
// Distributed entry points.
// ---------------------------------------------------------------------------

// The heuristic value of each state, evaluated across `exec`. Exposed because it is the actual
// parallel primitive the searches are built on, and because batch evaluation is useful on its
// own -- for a portfolio, or for measuring a heuristic over a sample of states.
//
// A `std::nullopt` entry means the goal is unreachable from that state even under the delete
// relaxation, which for `h_max` is a proof that it is unreachable in the real task.
[[nodiscard]] auto distributed_evaluate(const Task& task, std::span<const State> states,
                                        Heuristic h, std::size_t shards, Executor& exec)
    -> Result<std::vector<std::optional<std::int64_t>>>;

// OPTIMAL distributed planning: A* with h_max, expanding a whole f-layer per round.
//
// Returns a plan of the same COST as `astar_plan` -- see the equivalence contract in the header
// for why the plan itself may differ when several optimal plans exist. `undefined_value` when
// the task is provably unsolvable, `not_converged` when `max_expansions` ran out.
[[nodiscard]] auto distributed_astar_plan(const Task& task, std::uint64_t max_expansions,
                                          std::size_t shards, Executor& exec)
    -> Result<PlanResult>;

// SATISFICING distributed planning: greedy best-first search, expanding a batch of the best
// states per round. NO CLAIM OF OPTIMALITY, exactly as `gbfs_plan` makes none.
//
// `beam` is how many of the best-h states are expanded per round; 1 reproduces a strictly serial
// greedy search, and larger values trade more work per round for fewer rounds.
[[nodiscard]] auto distributed_gbfs_plan(const Task& task, std::uint64_t max_expansions,
                                         std::size_t beam, std::size_t shards, Executor& exec)
    -> Result<PlanResult>;

}  // namespace nimblecas::planning_dist
