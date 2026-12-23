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

module;
#include <cassert>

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

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {

namespace taskdag_sched_detail {  // module-local by module linkage; NOT an anonymous namespace.
// It used to be `namespace { }`. Inside a NAMED MODULE that is redundant -- module linkage
// already keeps these out of other translation units -- and it is actively harmful: an
// anonymous-namespace type mangles as _GLOBAL__N_1 identically in every TU, so instantiating a
// template over one (here std::vector/std::optional<TaskOutcome> via parallel::transform_index)
// produces several definitions sharing a mangled name. clang++-22 tolerated it; clang++-23
// rejects it outright under -fsanitize=address, where the instantiations are emitted rather
// than discarded. A named namespace gives the type one unambiguous mangling.

// Outcome of running or poisoning a single task.
struct TaskOutcome {
    Result<Payload> output;
    std::optional<std::size_t> poison_origin;
    double seconds{0.0};
    bool executed{false};
};

// Pure function running task `id` or propagating error poisoning from failing ancestors.
[[nodiscard]] auto run_or_poison(const TaskGraph& g, TaskId id,
                                 std::span<const Result<Payload>> outputs,
                                 std::span<const std::optional<std::size_t>> origins)
    -> TaskOutcome {
    const std::span<const TaskId> task_deps = g.deps(id);

    // Resolve lowest-topological-index failing ancestor.
    std::optional<std::size_t> best_origin;
    for (const TaskId d : task_deps) {
        if (!outputs[d.value].has_value()) {
            // A failed dependency always has an origin recorded. `.value()` enforced that by
            // throwing, which is the one thing this codebase never does -- with exceptions off
            // it is a call to std::terminate. `value_or` states the fallback the invariant
            // implies anyway: if a dep failed and nothing upstream was blamed, the dep is
            // itself the origin.
            const std::size_t origin = origins[d.value].value_or(d.value);
            if (!best_origin.has_value() || origin < *best_origin) {
                best_origin = origin;
            }
        }
    }
    if (best_origin.has_value()) {
        return TaskOutcome{.output = make_error<Payload>(outputs[*best_origin].error()),
                           .poison_origin = best_origin,
                           .seconds = 0.0,
                           .executed = false};
    }

    // Pass bound literals first, then parent outputs in declared dependency order.
    const std::span<const Payload> lits = g.literals(id);
    std::vector<Payload> args;
    args.reserve(lits.size() + task_deps.size());
    for (const Payload& lit : lits) {
        args.push_back(lit);
    }
    for (const TaskId d : task_deps) {
        // Every dependency holds a value here: the task was not poisoned.
        std::ignore = outputs[d.value].transform([&](const Payload& p) { args.push_back(p); });
    }

    const auto t0 = std::chrono::steady_clock::now();
    auto result = g.invoke(id, args);
    const auto t1 = std::chrono::steady_clock::now();
    const double seconds = std::chrono::duration<double>(t1 - t0).count();

    if (!result.has_value()) {
        return TaskOutcome{.output = std::move(result),
                           .poison_origin = id.value,
                           .seconds = seconds,
                           .executed = true};
    }
    return TaskOutcome{.output = std::move(result),
                       .poison_origin = std::nullopt,
                       .seconds = seconds,
                       .executed = true};
}

class CostOrderedLocalExecutor final : public Executor {
public:
    explicit CostOrderedLocalExecutor(CostTableRef table, ScheduleParams params,
                                      std::size_t grain)
        : table_(table), sched_(params), grain_(grain == 0 ? 1 : grain) {}

    [[nodiscard]] auto name() const noexcept -> std::string_view override {
        return "cost_ordered_local";
    }

    [[nodiscard]] auto run(const TaskGraph& g) -> Result<TaskRunResult> override {
        const std::size_t n = g.size();
        std::vector<Result<Payload>> outputs(n);
        std::vector<std::optional<std::size_t>> origins(n);
        std::vector<double> seconds(n, 0.0);
        std::size_t executed = 0;

        for (std::size_t lvl = 0; lvl < g.num_levels(); ++lvl) {
            const std::span<const TaskId> raw_level = g.level(lvl);
            const std::vector<TaskId> ordered_ids = level_order(g, raw_level, table_, sched_);

            std::vector<TaskOutcome> outcomes =
                parallel::transform_index(ordered_ids.size(), [&](std::size_t i) {
                    return run_or_poison(g, ordered_ids[i], outputs, origins);
                }, grain_);

            for (std::size_t i = 0; i < ordered_ids.size(); ++i) {
                const TaskId id = ordered_ids[i];
                if (outcomes[i].executed) {
                    ++executed;
                }
                outputs[id.value] = std::move(outcomes[i].output);
                origins[id.value] = outcomes[i].poison_origin;
                seconds[id.value] = outcomes[i].seconds;
            }
        }
        return TaskRunResult{.outputs = std::move(outputs),
                             .measured_seconds = std::move(seconds),
                             .executed = executed};
    }

private:
    CostTableRef table_;
    ScheduleParams sched_{};
    std::size_t grain_{1};
};

}  // namespace taskdag_sched_detail

auto sanitize(const CostHint& hint) noexcept -> CostHint {
    if (!std::isfinite(hint.mean_seconds) || hint.mean_seconds <= 0.0) {
        return CostHint{.mean_seconds = 0.0, .variance = 0.0};
    }
    const double mean = std::clamp(hint.mean_seconds, 1e-9, 1e9);
    double var = 0.0;
    if (std::isfinite(hint.variance) && hint.variance >= 0.0) {
        var = std::clamp(hint.variance, 0.0, 1e18);
    }
    return CostHint{.mean_seconds = mean, .variance = var};
}

auto effective_cost(const CostHint& task_hint, std::string_view op, CostTableRef table,
                    const ScheduleParams& params) noexcept -> double {
    const CostHint s_task = sanitize(task_hint);
    CostHint selected_hint = s_task;

    // Tier 2: If per-task hint is unknown, check CostTable by non-empty OpId.
    if (selected_hint.mean_seconds <= 0.0 && table && !op.empty()) {
        const auto it = table->get().find(op);
        if (it != table->get().end()) {
            selected_hint = sanitize(it->second);
        }
    }

    // Tier 3: Unknown cost defaults to exactly 0.0.
    if (selected_hint.mean_seconds <= 0.0) {
        return 0.0;
    }

    double lambda = params.risk_lambda;
    if (!std::isfinite(lambda) || lambda < 0.0) {
        lambda = 0.0;
    }

    const double c = selected_hint.mean_seconds + lambda * std::sqrt(selected_hint.variance);
    if (!std::isfinite(c) || c < 0.0) {
        return 0.0;
    }
    return c;
}

auto level_order(const TaskGraph& g, std::span<const TaskId> level, CostTableRef table,
                 const ScheduleParams& params) -> std::vector<TaskId> {
    if (level.empty()) {
        return {};
    }
    if (level.size() == 1) {
        return {level[0]};
    }

    struct TaskCostEntry {
        TaskId id;
        double cost;
    };

    std::vector<TaskCostEntry> entries;
    entries.reserve(level.size());
    for (const TaskId id : level) {
        const CostHint& task_hint = g.hint(id);
        const std::string_view op = g.op_id(id);
        const double cost = effective_cost(task_hint, op, table, params);
        entries.push_back(TaskCostEntry{.id = id, .cost = cost});
    }

    std::ranges::sort(entries, [](const TaskCostEntry& a, const TaskCostEntry& b) noexcept -> bool {
        if (a.cost != b.cost) {
            return a.cost > b.cost;  // Descending cost
        }
        return a.id.value < b.id.value;  // Ascending TaskId tie-break (issuance order)
    });

    std::vector<TaskId> result;
    result.reserve(entries.size());
    for (const auto& entry : entries) {
        result.push_back(entry.id);
    }
    return result;
}

auto to_placement(Affinity a) noexcept -> std::uint8_t {
    switch (a) {
        case Affinity::cpu_only:
            return 1;  // SgeePlacement::cpu
        case Affinity::gpu_only:
            return 2;  // SgeePlacement::gpu
        case Affinity::hybrid:
            return 1;  // SgeePlacement::cpu (hybrid resolves to cpu until a GPU worker exists)
    }
    return 1;
}

auto cost_ordered_local_executor(CostTableRef table, ScheduleParams params,
                                 std::size_t grain) -> std::unique_ptr<Executor> {
    return std::make_unique<taskdag_sched_detail::CostOrderedLocalExecutor>(table, params, grain);
}

// SMT-synthesized & proved by `sen reason synthesise` (72 kernel queries, 64 paths proved).
auto select_hetero_device(std::int64_t cpu_finish,
                          std::int64_t gpu_finish,
                          std::int64_t remote_finish) noexcept -> HeteroDevice {
    const std::int64_t idx =
        (cpu_finish <= gpu_finish
             ? (cpu_finish <= remote_finish ? 0 : 2)
             : (cpu_finish <= remote_finish ? 1 : (gpu_finish <= remote_finish ? 1 : 2)));
    return static_cast<HeteroDevice>(idx);
}

auto schedule_heterogeneous(
    const TaskGraph& g,
    std::optional<std::reference_wrapper<const AffinityTable>> affinity_table,
    std::optional<std::reference_wrapper<const HeteroCostTable>> cost_table,
    std::int64_t remote_rtt_us) -> Result<HeteroSchedulePlan> {
    if (remote_rtt_us < 0) {
        return make_error<HeteroSchedulePlan>(MathError::domain_error);
    }

    // Also what a time is that does not fit: no device with a later finish is ever chosen.
    constexpr std::int64_t kBlockedFinish = std::numeric_limits<std::int64_t>::max();
    // Of numbers that are not negative.
    const auto later = [](std::int64_t start, std::int64_t duration) {
        return duration > kBlockedFinish - start ? kBlockedFinish : start + duration;
    };
    std::array<std::int64_t, 3> avail{0, 0, 0};
    std::vector<std::int64_t> task_finish(g.size(), 0);
    HeteroSchedulePlan plan;
    plan.entries.reserve(g.size());

    for (std::size_t lvl = 0; lvl < g.num_levels(); ++lvl) {
        const std::span<const TaskId> level = g.level(lvl);
        for (const TaskId id : level) {
            std::int64_t ready = 0;
            for (const TaskId dep : g.deps(id)) {
                ready = std::max(ready, task_finish[dep.value]);
            }

            HeteroDeviceCost dc{};
            if (cost_table && !g.op_id(id).empty()) {
                const HeteroCostTable& table = cost_table->get();
                if (const auto it = table.find(g.op_id(id)); it != table.end()) {
                    dc = it->second;
                }
            }
            const std::int64_t c_us = std::max<std::int64_t>(1, dc.cpu_us);
            const std::int64_t g_us = std::max<std::int64_t>(1, dc.gpu_us);
            const std::int64_t r_us = later(std::max<std::int64_t>(1, dc.remote_us), remote_rtt_us);

            Affinity aff = Affinity::hybrid;
            if (affinity_table && !g.op_id(id).empty()) {
                const AffinityTable& table = affinity_table->get();
                if (const auto it = table.find(g.op_id(id)); it != table.end()) {
                    aff = it->second;
                }
            }

            const std::int64_t cpu_start = std::max(ready, avail[0]);
            const std::int64_t gpu_start = std::max(ready, avail[1]);
            const std::int64_t rem_start = std::max(ready, avail[2]);

            const std::int64_t cpu_fin =
                (aff == Affinity::gpu_only) ? kBlockedFinish : later(cpu_start, c_us);
            const std::int64_t gpu_fin =
                (aff == Affinity::cpu_only) ? kBlockedFinish : later(gpu_start, g_us);
            const std::int64_t rem_fin =
                (aff == Affinity::cpu_only || aff == Affinity::gpu_only)
                    ? kBlockedFinish
                    : later(rem_start, r_us);

            const HeteroDevice chosen = select_hetero_device(cpu_fin, gpu_fin, rem_fin);
            const std::size_t idx = static_cast<std::size_t>(chosen);
            const std::int64_t start = std::max(ready, avail[idx]);
            const std::int64_t fin =
                (chosen == HeteroDevice::cpu) ? cpu_fin
                : (chosen == HeteroDevice::gpu ? gpu_fin : rem_fin);

            if (fin == kBlockedFinish) {
                return make_error<HeteroSchedulePlan>(MathError::overflow);
            }
            avail[idx] = fin;
            task_finish[id.value] = fin;
            plan.makespan_us = std::max(plan.makespan_us, fin);
            plan.entries.push_back(HeteroScheduleEntry{
                .id = id,
                .device = chosen,
                .start_us = start,
                .finish_us = fin,
            });
        }
    }

    return plan;
}

}  // namespace nimblecas
