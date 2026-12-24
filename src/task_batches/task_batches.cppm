// Batches of independent named tasks: building the graph, running it and reading the results in the order
// of the tasks. What the distributed searches have in common.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.task_batches;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.taskdag;

export namespace nimblecas {

// Adds a task without dependencies that runs the operation with these arguments.
[[nodiscard]] auto add_task(TaskGraph& graph, const TaskRegistry& registry, std::string_view operation, std::vector<Payload> arguments) -> Result<void>;

// The arguments of an operation that takes n of them; domain_error when there are more or fewer.
[[nodiscard]] auto expect_arguments(std::span<const Payload> arguments, std::size_t n) -> Result<std::span<const Payload>>;

// Runs the graph and gives the payload of each task, in the order of the tasks, to consume, which returns a
// Result<void>. The first error in this order ends it, whatever the order was in which the tasks ended.
template <typename Consume>
[[nodiscard]] auto run_tasks(const TaskGraph& graph, Executor& executor, Consume consume) -> Result<void> {
    return executor.run(graph).and_then([&](const TaskRunResult& run) {
        return try_for_each(run.outputs, [&](const Result<Payload>& outcome) { return outcome.and_then(consume); });
    });
}

// Runs the graph and gives the first value that find, which returns a Result<std::optional<T>>, finds in the
// payloads in the order of the tasks. Errors of later tasks do not count.
template <typename Find>
[[nodiscard]] auto find_in_tasks(const TaskGraph& graph, Executor& executor, Find find) -> std::invoke_result_t<Find&, const Payload&> {
    return executor.run(graph).and_then([&](const TaskRunResult& run) {
        return try_find_first(run.outputs, [&](const Result<Payload>& outcome) { return outcome.and_then(find); });
    });
}

// What f, which returns a result, gives for a registry that register_operations has filled.
template <typename Register, typename F>
[[nodiscard]] auto with_operations(const Register& register_operations, const F& f) -> std::invoke_result_t<const F&, const TaskRegistry&> {
    TaskRegistry registry;
    return register_operations(registry).and_then([&] { return f(std::as_const(registry)); });
}

}  // namespace nimblecas
