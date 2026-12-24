// NimbleCAS cost-aware task scheduling module: deterministic wavefront ordering
// and cost resolution for TaskGraph execution.
// @author Olumuyiwa Oluwasanmi
//
// WHAT THIS IS. A deterministic cost-resolution and task-ordering layer built on top of
// nimblecas.taskdag. Within each wavefront level of a TaskGraph, tasks are independent by
// construction and may be scheduled in an order determined by execution-time estimates.
//
// THREE-TIER COST RESOLUTION:
// 1. Caller-supplied per-task CostHint (if known: finite, mean > 0.0).
// 2. Frozen CostTable per-OpId entry (for named tasks when per-task hint is unknown).
// 3. Unknown (effective cost = 0.0, sorting last in ascending TaskId issuance order).
// Closure tasks (empty OpId) never match the CostTable.
//
// ORDERING POLICY:
// Longest-expected-processing-time-first (LPT) with an optional variance risk margin:
//   effective_cost = mean + lambda * sqrt(variance)  (lambda >= 0, default 0.0)
// Tasks are sorted by (effective_cost descending, TaskId ascending).
//
// ── HONESTY BOUNDARY (Rule 32) ───────────────────────────────────────────────────────────
// A cost model is a HINT about TIME (wall-clock scheduling order), never about RESULTS.
// A wrong, negative, NaN, infinite, or absent estimate changes only the order in which
// independent tasks within a wavefront level are executed, never what is computed.
// TaskRunResult::outputs is guaranteed bit-identical to serial_executor() under every
// policy and every cost input.
//
// DETERMINISM:
// Given the same TaskGraph, CostTable, and ScheduleParams, level_order() produces the
// exact same order across runs and platforms. Ties are broken strictly by ascending TaskId
// (issuance order). Costs are frozen inputs (from offline calibration), never dynamic
// feedback from live clocks inside executors.
//
// UNMEASURED PERFORMANCE:
// Whether cost-aware ordering yields any wall-clock reduction on a given hardware/workload
// configuration is unmeasured pending execution of the pre-registered benchmark harness
// (ROADMAP §6.1 / M6_SPEC §2.5). On uniform-cost levels or hint-free graphs, ordering is a
// strict no-op.

export module nimblecas.taskdag_sched;

import std;
import nimblecas.core;
import nimblecas.parallel;
import nimblecas.taskdag;

export namespace nimblecas {

// Frozen table mapping registered OpId strings to offline-calibrated CostHints.
// Deterministic ordered map (std::less<>) matching TaskRegistry.
using CostTable = std::map<OpId, CostHint, std::less<>>;

// Scheduling configuration parameters.
struct ScheduleParams {
    // Risk hedge parameter for variance: effective_cost = mean + risk_lambda * sqrt(var).
    // Defaults to 0.0 (pure LPT). Negative/non-finite values are sanitized to 0.0.
    double risk_lambda{0.0};
};

// Target device affinity category for a registered operation.
enum class Affinity : std::uint8_t {
    cpu_only = 0,
    gpu_only = 1,
    hybrid = 2
};

// Frozen table mapping OpId strings to target device affinity.
using AffinityTable = std::map<OpId, Affinity, std::less<>>;

// An optional cost table, borrowed: the table must outlive whatever holds this.
using CostTableRef = std::optional<std::reference_wrapper<const CostTable>>;

// Sanitizes a CostHint to prevent non-finite/hostile values from violating strict weak ordering.
// - Non-finite or non-positive mean_seconds (<= 0.0) -> unknown ({0.0, 0.0}).
// - Finite positive mean clamped to [1e-9, 1e9] seconds.
// - Non-finite or negative variance (< 0.0) -> 0.0.
// - Finite non-negative variance clamped to [0.0, 1e18] seconds^2.
[[nodiscard]] auto sanitize(const CostHint& hint) noexcept -> CostHint;

// Resolves the effective scheduling cost for a task according to the three-tier precedence:
// 1. Caller per-task hint (if known after sanitization).
// 2. Frozen CostTable lookup by `op` (if task hint is unknown and `op` is non-empty).
// 3. Unknown (0.0).
// Returns a finite non-negative cost: 0.0 if unknown, else mean + lambda * sqrt(variance).
[[nodiscard]] auto effective_cost(const CostHint& task_hint, std::string_view op,
                                  CostTableRef table, const ScheduleParams& params) noexcept
    -> double;

// Computes the deterministic execution order for a wavefront level of tasks.
// Sorts by (effective_cost descending, TaskId ascending).
// Strict no-op (preserves original level order) if all tasks are hint-free / unknown.
[[nodiscard]] auto level_order(const TaskGraph& g, std::span<const TaskId> level,
                               CostTableRef table, const ScheduleParams& params)
    -> std::vector<TaskId>;

// Deterministic mapping from Affinity enum to SGEE wire placement tag:
// - cpu_only -> 1 (SgeePlacement::cpu)
// - gpu_only -> 2 (SgeePlacement::gpu)
// - hybrid   -> 1 (SgeePlacement::cpu; hybrid resolves to cpu until a GPU task worker exists)
// Note: returns std::uint8_t to keep module imports acyclic (nimblecas.taskdag_sgee imports
// nimblecas.taskdag_sched).
[[nodiscard]] auto to_placement(Affinity a) noexcept -> std::uint8_t;

// Wavefront local executor that orders independent tasks within each level by effective cost
// before fanning out across nimblecas.parallel::transform_index.
// Produces outputs bit-identical to serial_executor().
[[nodiscard]] auto cost_ordered_local_executor(CostTableRef table = std::nullopt,
                                               ScheduleParams params = {},
                                               std::size_t grain = 1) -> std::unique_ptr<Executor>;

// Dynamic heterogeneous CPU/GPU/Remote scheduling (ROADMAP §6.1).
// Device selection kernel `select_hetero_device` synthesized and proved via
// sensen's SMT kernel (`sen reason synthesise`).
enum class HeteroDevice : std::uint8_t {
    cpu = 0,
    gpu = 1,
    remote = 2,
};

struct HeteroDeviceCost {
    std::int64_t cpu_us{10};
    std::int64_t gpu_us{10};
    std::int64_t remote_us{10};
};

using HeteroCostTable = std::map<OpId, HeteroDeviceCost, std::less<>>;

struct HeteroScheduleEntry {
    TaskId id;
    HeteroDevice device{HeteroDevice::cpu};
    std::int64_t start_us{0};
    std::int64_t finish_us{0};
};

struct HeteroSchedulePlan {
    std::vector<HeteroScheduleEntry> entries;
    std::int64_t makespan_us{0};
};

[[nodiscard]] auto select_hetero_device(std::int64_t cpu_finish,
                                        std::int64_t gpu_finish,
                                        std::int64_t remote_finish) noexcept -> HeteroDevice;

// domain_error for a negative round trip; overflow when a time of the plan has more than 64 bits.
[[nodiscard]] auto schedule_heterogeneous(
    const TaskGraph& g,
    std::optional<std::reference_wrapper<const AffinityTable>> affinity_table = std::nullopt,
    std::optional<std::reference_wrapper<const HeteroCostTable>> cost_table = std::nullopt,
    std::int64_t remote_rtt_us = 500) -> Result<HeteroSchedulePlan>;

}  // namespace nimblecas
