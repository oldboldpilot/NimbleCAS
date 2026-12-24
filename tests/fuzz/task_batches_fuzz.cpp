// Fuzz tests for nimblecas.task_batches (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Tasks that return their argument, or an error for an empty one: the results are read in the order of the tasks.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.taskdag;
import nimblecas.task_batches;

using namespace nimblecas;

namespace {

constexpr std::string_view kEcho = "nimblecas.fuzz.echo/v1";

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto register_echo(TaskRegistry& registry) -> Result<void> {
    return registry.register_op(OpId{kEcho}, [](std::span<const Payload> arguments) -> Result<Payload> {
        return expect_arguments(arguments, 1).and_then([](std::span<const Payload> a) {
            return a.front().empty() ? make_error<Payload>(MathError::undefined_value) : Result<Payload>{a.front()};
        });
    });
}
auto graph_of(const std::vector<std::int64_t>& sizes) -> Result<TaskGraph> {
    return with_operations(register_echo, [&](const TaskRegistry& registry) {
        TaskGraph graph;
        return try_for_each(sizes, [&](std::int64_t size) { return add_task(graph, registry, kEcho, {Payload(static_cast<std::size_t>(size))}); }).transform([&] { return std::move(graph); });
    });
}

// The sizes up to the first 0, whose task fails; then the error.
auto run_tasks_in_order(const std::vector<std::int64_t>& sizes) -> fuzz::Verdict {
    const auto exec = local_parallel_executor();
    std::vector<std::int64_t> seen;
    const auto done = graph_of(sizes).and_then([&](const TaskGraph& graph) {
        return run_tasks(graph, *exec, [&](const Payload& p) -> Result<void> {
            seen.push_back(std::ssize(p));
            return {};
        });
    });
    const auto zero = std::ranges::find(sizes, 0);
    return holds(std::ranges::equal(seen, std::ranges::subrange(sizes.begin(), zero)) && (zero == sizes.end() ? done.has_value() : done == std::unexpected(MathError::undefined_value)),
                 "not the results before the first error");
}
// The first size above 5. An error before it counts, one after it does not.
auto find_in_tasks_first(const std::vector<std::int64_t>& sizes) -> fuzz::Verdict {
    const auto exec = serial_executor();
    const auto found = graph_of(sizes).and_then([&](const TaskGraph& graph) {
        return find_in_tasks(graph, *exec, [](const Payload& p) { return Result<std::optional<std::size_t>>{p.size() > 5 ? std::optional{p.size()} : std::nullopt}; });
    });
    const auto first = std::ranges::find_if(sizes, [](std::int64_t s) { return s > 5 || s == 0; });
    if (first == sizes.end()) {
        return holds(found && !*found, "found something");
    }
    return holds(*first == 0 ? found == std::unexpected(MathError::undefined_value) : found && *found == static_cast<std::size_t>(*first), "not the first one");
}
auto expect_arguments_exactly(std::int64_t given, std::int64_t wanted) -> fuzz::Verdict {
    const std::vector<Payload> arguments(static_cast<std::size_t>(given));
    const auto got = expect_arguments(arguments, static_cast<std::size_t>(wanted));
    return holds(given == wanted ? got && got->size() == arguments.size() : got == std::unexpected(MathError::domain_error), "a wrong number of arguments");
}

}  // namespace

auto main() -> int {
    const auto sizes = fuzz::vectors_of(fuzz::mixed(fuzz::integers(1, 9), fuzz::integers(0, 0), 0.1), 0, 9);
    return fuzz::Suite("fuzz: nimblecas.task_batches")
        .law("run_tasks_in_order", run_tasks_in_order, sizes)
        .law("find_in_tasks_first", find_in_tasks_first, sizes)
        .law("expect_arguments_exactly", expect_arguments_exactly, fuzz::integers(0, 3), fuzz::integers(0, 3))
        .excluded("add_task", "both laws about sizes")
        .excluded("with_operations", "both laws about sizes")
        .run();
}
