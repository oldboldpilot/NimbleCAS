// Implementation of nimblecas.taskdag.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.taskdag;

import std;
import nimblecas.core;
import nimblecas.parallel;

namespace nimblecas {

auto TaskRegistry::register_op(OpId id, TaskFn fn) -> Result<void> {
    if (!validate_op_id(id)) {
        return make_error<void>(MathError::domain_error);
    }
    auto [it, inserted] = ops_.emplace(std::move(id), std::move(fn));
    if (!inserted) {
        return make_error<void>(MathError::domain_error);
    }
    return {};
}

auto TaskRegistry::find(std::string_view id) const noexcept -> std::optional<std::reference_wrapper<const TaskFn>> {
    const auto it = ops_.find(id);
    if (it == ops_.end()) {
        return std::nullopt;
    }
    return it->second;
}

auto TaskRegistry::fingerprint() const noexcept -> std::uint64_t {
    std::uint64_t hash = 0xcbf29ce484222325ULL;
    constexpr std::uint64_t prime = 0x00000100000001b3ULL;
    for (const auto& [id, fn] : ops_) {
        for (const char c : id) {
            hash ^= static_cast<std::uint64_t>(static_cast<unsigned char>(c));
            hash *= prime;
        }
        hash ^= 0ULL;
        hash *= prime;
    }
    return hash;
}

auto TaskRegistry::validate_op_id(std::string_view id) noexcept -> bool {
    if (id.empty() || id.size() > 256) {
        return false;
    }
    for (const char c : id) {
        const auto uc = static_cast<unsigned char>(c);
        if (uc >= 128 || c == '\0') {
            return false;
        }
    }
    const auto v_pos = id.rfind("/v");
    if (v_pos == std::string_view::npos || v_pos == 0) {
        return false;
    }
    // The prefix must be <domain>.<operation> — require the '.' separator so the grammar the
    // docs advertise is actually enforced (e.g. "poly_eval/v1" without a domain is rejected).
    if (!id.substr(0, v_pos).contains('.')) {
        return false;
    }
    const std::string_view ver = id.substr(v_pos + 2);
    if (ver.empty()) {
        return false;
    }
    for (const char c : ver) {
        if (c < '0' || c > '9') {
            return false;
        }
    }
    return true;
}

auto TaskGraph::add_task(TaskFn fn, std::span<const TaskId> deps, CostHint hint) -> Result<TaskId> {
    for (const TaskId d : deps) {
        if (d.value >= tasks_.size()) {
            return make_error<TaskId>(MathError::domain_error);
        }
    }
    std::size_t new_depth = 0;
    for (const TaskId d : deps) {
        new_depth = std::max(new_depth, tasks_[d.value].depth + 1);
    }
    const TaskId id{tasks_.size()};
    tasks_.push_back(Task{.fn = std::move(fn),
                           .deps = std::vector<TaskId>(deps.begin(), deps.end()),
                           .hint = hint,
                           .depth = new_depth,
                           .op_id = {}});
    if (new_depth >= levels_.size()) {
        levels_.resize(new_depth + 1);
    }
    levels_[new_depth].push_back(id);
    return id;
}

auto TaskGraph::add_named_task(const TaskRegistry& reg, OpId op, std::span<const TaskId> deps, CostHint hint) -> Result<TaskId> {
    return add_named_task(reg, std::move(op), std::vector<Payload>{}, deps, hint);
}

auto TaskGraph::add_named_task(const TaskRegistry& reg, OpId op, std::vector<Payload> literals, std::span<const TaskId> deps, CostHint hint) -> Result<TaskId> {
    const auto fn = reg.find(op);
    if (!fn) {
        return make_error<TaskId>(MathError::domain_error);
    }
    for (const TaskId d : deps) {
        if (d.value >= tasks_.size()) {
            return make_error<TaskId>(MathError::domain_error);
        }
    }
    std::size_t new_depth = 0;
    for (const TaskId d : deps) {
        new_depth = std::max(new_depth, tasks_[d.value].depth + 1);
    }
    const TaskId id{tasks_.size()};
    tasks_.push_back(Task{.fn = fn->get(),
                           .deps = std::vector<TaskId>(deps.begin(), deps.end()),
                           .hint = hint,
                           .depth = new_depth,
                           .op_id = std::move(op),
                           .literals = std::move(literals)});
    if (new_depth >= levels_.size()) {
        levels_.resize(new_depth + 1);
    }
    levels_[new_depth].push_back(id);
    return id;
}

auto TaskGraph::invoke(TaskId id, std::span<const Payload> args) const -> Result<Payload> {
    assert(id.value < tasks_.size() && "TaskGraph::invoke: id not issued by this graph");
    return tasks_[id.value].fn(args);
}

namespace taskdag_detail {  // module-local by module linkage; NOT an anonymous namespace.
// It used to be `namespace { }`. Inside a NAMED MODULE that is redundant -- module linkage
// already keeps these out of other translation units -- and it is actively harmful: an
// anonymous-namespace type mangles as _GLOBAL__N_1 identically in every TU, so instantiating a
// template over one (here std::vector/std::optional<TaskOutcome> via parallel::transform_index)
// produces several definitions sharing a mangled name. clang++-22 tolerated it; clang++-23
// rejects it outright under -fsanitize=address, where the instantiations are emitted rather
// than discarded. A named namespace gives the type one unambiguous mangling.

// Outcome of attempting to run (or poison) a single task within a wavefront level.
struct TaskOutcome {
    Result<Payload> output;
    // Set iff `output` is an INHERITED error (this task was poisoned): the id of the
    // ancestor whose own TaskFn actually returned that error. Unset when this task
    // succeeded, and — deliberately — also SET (to this task's own id) when this task's
    // own TaskFn returned the error, so a descendant reading this via TaskGraph::deps can
    // always find the true origin in one hop without re-walking history.
    std::optional<std::size_t> poison_origin;
    double seconds{0.0};
    bool executed{false};
};

// Runs task `id`, or poisons it, given the ALREADY-COMPLETED results of every task at a
// strictly smaller depth (that suffices: `outputs`/`origins` need only be valid at the
// indices `id`'s dependencies occupy, which — by the depth invariant — were all finished
// in an earlier wavefront level). A pure function of its arguments: no shared mutable
// state, so distinct `id`s in the same level may call this concurrently.
[[nodiscard]] auto run_or_poison(const TaskGraph& g, TaskId id,
                                 std::span<const Result<Payload>> outputs,
                                 std::span<const std::optional<std::size_t>> origins)
    -> TaskOutcome {
    const std::span<const TaskId> task_deps = g.deps(id);

    // Find the lowest-topological-index ancestor (among direct deps, but each dep's own
    // `origins` entry already resolves to the TRUE originating failure, so this one hop
    // is enough) whose error should poison this task, if any.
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

    // Every dependency succeeded (or there are none): actually run this task.
    // Args contract: literals first, then parent outputs in declared dependency order.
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
        // This task ran and failed: it is its own poison origin for any descendant.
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

class SerialExecutor final : public Executor {
public:
    [[nodiscard]] auto name() const noexcept -> std::string_view override { return "serial"; }

    [[nodiscard]] auto run(const TaskGraph& g) -> Result<TaskRunResult> override {
        const std::size_t n = g.size();
        std::vector<Result<Payload>> outputs(n);
        std::vector<std::optional<std::size_t>> origins(n);
        std::vector<double> seconds(n, 0.0);
        std::size_t executed = 0;

        for (std::size_t lvl = 0; lvl < g.num_levels(); ++lvl) {
            for (const TaskId id : g.level(lvl)) {
                TaskOutcome outcome = run_or_poison(g, id, outputs, origins);
                if (outcome.executed) {
                    ++executed;
                }
                outputs[id.value] = std::move(outcome.output);
                origins[id.value] = outcome.poison_origin;
                seconds[id.value] = outcome.seconds;
            }
        }
        return TaskRunResult{
            .outputs = std::move(outputs), .measured_seconds = std::move(seconds), .executed = executed};
    }
};

class LocalParallelExecutor final : public Executor {
public:
    [[nodiscard]] auto name() const noexcept -> std::string_view override {
        return "local_parallel";
    }

    [[nodiscard]] auto run(const TaskGraph& g) -> Result<TaskRunResult> override {
        const std::size_t n = g.size();
        std::vector<Result<Payload>> outputs(n);
        std::vector<std::optional<std::size_t>> origins(n);
        std::vector<double> seconds(n, 0.0);
        std::size_t executed = 0;

        for (std::size_t lvl = 0; lvl < g.num_levels(); ++lvl) {
            const std::span<const TaskId> ids = g.level(lvl);
            // Tasks within a level are independent by construction (their dependencies
            // all sit at a strictly smaller depth, i.e. an earlier, already-completed
            // level), so they may be evaluated concurrently. transform_index is
            // order-preserving: outcomes[i] always corresponds to ids[i] regardless of
            // scheduling, so the write-back loop below is a fixed, deterministic index
            // order — bit-identical to SerialExecutor's sequential one.
            // Grain 1, NOT parallel::default_grain (256). That default exists for elementwise
            // work — expression nodes, coefficients — where a single item costs nanoseconds and
            // forking genuinely costs more than it saves. A task-DAG task is the opposite kind of
            // thing: it is an arbitrary user computation, potentially milliseconds or seconds of
            // work, so the fork is negligible against it and one task per range is right.
            // With the default, every level under 256 tasks ran SERIALLY on this "parallel"
            // executor — which is most real levels, including every modgcd round. The existing
            // parity test happens to use 500 leaves, comfortably over the threshold, which is why
            // that went unnoticed.
            // Determinism is unaffected: transform_index is order-preserving at any grain, and the
            // write-back below indexes by position regardless.
            std::vector<TaskOutcome> outcomes =
                parallel::transform_index(ids.size(), [&](std::size_t i) {
                    return run_or_poison(g, ids[i], outputs, origins);
                }, /*grain=*/1);
            for (std::size_t i = 0; i < ids.size(); ++i) {
                const TaskId id = ids[i];
                if (outcomes[i].executed) {
                    ++executed;
                }
                outputs[id.value] = std::move(outcomes[i].output);
                origins[id.value] = outcomes[i].poison_origin;
                seconds[id.value] = outcomes[i].seconds;
            }
        }
        return TaskRunResult{
            .outputs = std::move(outputs), .measured_seconds = std::move(seconds), .executed = executed};
    }
};

}  // namespace taskdag_detail

auto serial_executor() -> std::unique_ptr<Executor> {
    return std::make_unique<taskdag_detail::SerialExecutor>();
}

auto local_parallel_executor() -> std::unique_ptr<Executor> {
    return std::make_unique<taskdag_detail::LocalParallelExecutor>();
}

}  // namespace nimblecas
