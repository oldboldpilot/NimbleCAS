// NimbleCAS task-DAG scheduler: deterministic, single-node wavefront execution of a
// dependency graph of pure computation steps, with a pluggable Executor seam.
// @author Olumuyiwa Oluwasanmi
//
// WHAT THIS IS. A TaskGraph is built incrementally: add_task(fn, deps, hint) appends one
// task whose dependencies must already have been issued TaskIds, so the graph is ACYCLIC
// BY CONSTRUCTION — no cycle check is ever needed or possible to fail. Each task's
// depth = 1 + max(parent depth) (0 for a task with no deps) places it in a wavefront
// LEVEL; an Executor runs level 0, then level 1, and so on, and within a level every task
// is independent of every other task in that level (their dependencies all sit at
// strictly smaller depth), so an executor is free to run a level's tasks concurrently.
//
// DETERMINISM CONTRACT. serial_executor() and local_parallel_executor() produce
// BIT-IDENTICAL TaskRunResult::outputs for the same TaskGraph, for any thread count. Each
// TaskFn is a pure function of its parents' payloads (never of scheduling), and every
// level's parallel evaluation goes through nimblecas.parallel::transform_index, which is
// order-preserving, so the accumulation back into `outputs` always happens in a single
// fixed index order — never in thread-completion order. No atomics-driven nondeterminism.
//
// ERROR POISONING. If task T's own TaskFn returns an error, T IS executed (that is how the
// error was discovered) and the error becomes T's output; T counts toward `executed`. Any
// task that depends, directly or transitively, on T is POISONED: it is NOT executed (its
// TaskFn is never called), its output slot carries the error of its lowest-topological-
// index failing ancestor (TaskId order == issuance order == a topological order here, so
// "lowest index" is well-defined and independent of scheduling), and this propagates
// deterministically to further descendants. An independent subgraph with no failing
// ancestor still runs to completion.
//
// ── HONESTY BOUNDARY (Rule 32) ───────────────────────────────────────────────────────────
// This is a SINGLE-NODE, LOCAL fork-join scheduler, now with an additive TaskRegistry
// and add_named_task path for named operations. Payload (std::vector<std::byte>) is
// serializable by construction. Unnamed TaskFn closures cannot be serialized to remote
// processes; named tasks identified by a registered OpId ("<domain>.<op>/v<N>") allow a
// remote/distributed backend (such as nimblecas.taskdag_sgee) to ship op identifiers and
// arguments while executing identical code across nodes. Named tasks run on local
// executors bit-identically to plain closure tasks.

module;
#include <cassert>  // assert is a macro, which import std does not have

export module nimblecas.taskdag;

import std;
import nimblecas.core;

export namespace nimblecas {

// A task's output (or another task's input): an opaque byte blob. Serializable by
// construction (it already IS bytes); how a caller encodes/decodes domain values into it
// is outside this module's concern.
using Payload = std::vector<std::byte>;

// A task's compute step: given its arguments (bound literals first, then parents'
// outputs in the exact order dependencies were declared to add_task / add_named_task),
// produces this task's own output or fails. MUST be a PURE function of `args` — no
// shared mutable state, no visible side effects — because local_parallel_executor
// invokes every task in a wavefront level concurrently; levels are independent by
// construction (a task's depth is strictly greater than every one of its dependencies'
// depths), so this is the only requirement placed on TaskFn.
using TaskFn = std::function<Result<Payload>(std::span<const Payload>)>;

// Canonical identifier for a registered task operation string (e.g. "nimblecas.poly.eval_batch/v1").
using OpId = std::string;

// Registry mapping versioned OpId strings to executable TaskFn bodies.
// The coordinator and worker processes populate an identical registry at startup.
class TaskRegistry {
public:
    TaskRegistry() = default;

    // Registers `fn` under `id`. Fails with domain_error if `id` violates the OpId grammar
    // (<domain>.<op>/v<N>, ASCII, <= 256 bytes) or is already registered.
    [[nodiscard]] auto register_op(OpId id, TaskFn fn) -> Result<void>;

    // Lookup. nullopt if absent; the reference stays valid as long as the registry does.
    [[nodiscard]] auto find(std::string_view id) const noexcept
        -> std::optional<std::reference_wrapper<const TaskFn>>;

    // Number of registered operations.
    [[nodiscard]] constexpr auto size() const noexcept -> std::size_t { return ops_.size(); }

    // FNV-1a fingerprint over sorted OpIds, each followed by '\0'.
    [[nodiscard]] auto fingerprint() const noexcept -> std::uint64_t;

private:
    [[nodiscard]] static auto validate_op_id(std::string_view id) noexcept -> bool;

    std::map<OpId, TaskFn, std::less<>> ops_;
};

// Opaque handle to a task within the TaskGraph that issued it. TaskId order == issuance
// order == a valid topological order (a task can only depend on already-issued ids).
struct TaskId {
    std::size_t value{0};

    [[nodiscard]] auto operator==(const TaskId&) const noexcept -> bool = default;
};

// Recorded cost estimate for a task, in seconds, e.g. from a prior profiling run.
//
// Neither executor SCHEDULES with it — both are plain level-synchronous wavefront schedulers, and
// a future cost-aware scheduler (critical-path ordering, load balancing across a distributed
// backend) would read it via TaskGraph::hint(id). It is not unused, though: the SGEE coordinator
// sums mean_seconds to derive a default run deadline when none is configured. A hint is therefore
// advisory about TIME, never about RESULTS — a wrong or absent estimate can only affect how long
// the run is willing to wait, never what it computes.
struct CostHint {
    double mean_seconds{0.0};
    double variance{0.0};
};

// Builds a dependency graph of pure computation tasks. Immutable-by-append: add_task only
// ever appends (existing tasks are never removed or mutated), and every dependency must
// already have a TaskId issued by THIS graph — which makes the graph acyclic by
// construction, with no separate cycle check needed or possible to fail.
class TaskGraph {
public:
    // Appends a new task depending on `deps` (parents' outputs are passed to `fn` in this
    // exact order) with an optional cost hint, returning the new task's TaskId. Fails with
    // domain_error, WITHOUT adding the task, if any entry of `deps` references a TaskId
    // unknown to this graph — i.e. dep.value >= size() at the time of this call (it names
    // a task not yet issued, or one from a different graph).
    [[nodiscard]] auto add_task(TaskFn fn, std::span<const TaskId> deps = {}, CostHint hint = {})
        -> Result<TaskId>;

    // Appends a new task whose TaskFn body is copied from `reg` for `op`. Fails with
    // domain_error (adding nothing) if `op` is not in `reg` or any entry of `deps` is unknown.
    [[nodiscard]] auto add_named_task(const TaskRegistry& reg, OpId op,
                                      std::span<const TaskId> deps = {},
                                      CostHint hint = {}) -> Result<TaskId>;

    // Appends a new named task with bound literal arguments. Fails with domain_error
    // (adding nothing) if `op` is not in `reg` or any entry of `deps` is unknown.
    [[nodiscard]] auto add_named_task(const TaskRegistry& reg, OpId op,
                                      std::vector<Payload> literals,
                                      std::span<const TaskId> deps = {},
                                      CostHint hint = {}) -> Result<TaskId>;

    // Number of tasks issued so far.
    [[nodiscard]] constexpr auto size() const noexcept -> std::size_t { return tasks_.size(); }

    // ── Accessors below are for Executor implementations (this module's two shipped
    // executors, and any future one built against this same interface) ─────────────────
    // The curated, stable surface for callers assembling a graph is add_task/size plus
    // TaskRunResult; these exist so an Executor never needs a friend declaration or a
    // second, parallel representation of the graph.

    // This task's dependencies, in the exact order given to add_task.
    [[nodiscard]] constexpr auto deps(TaskId id) const noexcept -> std::span<const TaskId> {
        assert(id.value < tasks_.size() && "TaskGraph::deps: id not issued by this graph");
        return tasks_[id.value].deps;
    }

    // Bound literal arguments for this task (empty for tasks added without literals).
    [[nodiscard]] constexpr auto literals(TaskId id) const noexcept -> std::span<const Payload> {
        assert(id.value < tasks_.size() && "TaskGraph::literals: id not issued by this graph");
        return tasks_[id.value].literals;
    }

    // This task's wavefront level: 0 for a task with no dependencies, else
    // 1 + max(parent depth).
    [[nodiscard]] constexpr auto depth(TaskId id) const noexcept -> std::size_t {
        assert(id.value < tasks_.size() && "TaskGraph::depth: id not issued by this graph");
        return tasks_[id.value].depth;
    }

    // The cost hint recorded at add_task.
    [[nodiscard]] constexpr auto hint(TaskId id) const noexcept -> const CostHint& {
        assert(id.value < tasks_.size() && "TaskGraph::hint: id not issued by this graph");
        return tasks_[id.value].hint;
    }

    // The op_id recorded at add_named_task, or empty for a plain add_task closure.
    [[nodiscard]] constexpr auto op_id(TaskId id) const noexcept -> std::string_view {
        assert(id.value < tasks_.size() && "TaskGraph::op_id: id not issued by this graph");
        return tasks_[id.value].op_id;
    }

    // Number of distinct depths present (0 for an empty graph).
    [[nodiscard]] constexpr auto num_levels() const noexcept -> std::size_t { return levels_.size(); }

    // Every TaskId at the given depth, in ascending TaskId (== issuance) order.
    [[nodiscard]] constexpr auto level(std::size_t d) const noexcept -> std::span<const TaskId> {
        assert(d < levels_.size() && "TaskGraph::level: depth out of range");
        return levels_[d];
    }

    // Invokes this task's TaskFn with the given parent outputs. Safe to call concurrently
    // for distinct `id`s, since TaskFn is required to be pure (see TaskFn's doc comment).
    [[nodiscard]] auto invoke(TaskId id, std::span<const Payload> args) const -> Result<Payload>;

private:
    struct Task {
        TaskFn fn;
        std::vector<TaskId> deps;
        CostHint hint;
        std::size_t depth{0};
        std::string op_id;
        std::vector<Payload> literals;
    };

    std::vector<Task> tasks_;
    std::vector<std::vector<TaskId>> levels_;  // levels_[d] = tasks at depth d, issuance order
};

// Result of running a TaskGraph to completion.
struct TaskRunResult {
    // outputs[id.value] is task id's result: its own value/error, or (if poisoned) the
    // error of its lowest-topological-index failing ancestor.
    std::vector<Result<Payload>> outputs;
    // measured_seconds[id.value] is the wall-clock time TaskFn took to run, or 0.0 for a
    // task that was poisoned (never invoked).
    std::vector<double> measured_seconds;
    // Number of tasks actually invoked (poisoned tasks are not counted; a task whose own
    // TaskFn returned an error IS counted — it had to run to discover that).
    std::size_t executed{0};
};

// Pluggable execution backend for a TaskGraph. Every Executor must honour the determinism
// contract documented at the top of this module: for a given TaskGraph, `run` must return
// outputs bit-identical to every other Executor's, because a TaskFn's result depends only
// on its own parents' payloads.
class Executor {
public:
    virtual ~Executor() = default;

    [[nodiscard]] virtual auto name() const noexcept -> std::string_view = 0;

    [[nodiscard]] virtual auto run(const TaskGraph& g) -> Result<TaskRunResult> = 0;
};

// The deterministic reference implementation: runs every task strictly one at a time, in
// wavefront (level-by-level, ascending TaskId within a level) order. Always available; use
// this to validate a faster executor's output.
[[nodiscard]] auto serial_executor() -> std::unique_ptr<Executor>;

// Wavefront execution with each level's independent tasks fanned out across
// nimblecas.parallel::transform_index. Bit-identical to serial_executor() for the same
// graph (see the determinism contract above) — this is purely a wall-clock optimization.
[[nodiscard]] auto local_parallel_executor() -> std::unique_ptr<Executor>;

}  // namespace nimblecas
