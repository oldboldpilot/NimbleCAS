// The implementation of nimblecas.task_batches.
// @author Olumuyiwa Oluwasanmi

module nimblecas.task_batches;

import std;
import nimblecas.core;
import nimblecas.taskdag;

namespace nimblecas {

auto add_task(TaskGraph& graph, const TaskRegistry& registry, std::string_view operation, std::vector<Payload> arguments) -> Result<void> {
    return graph.add_named_task(registry, OpId{operation}, std::move(arguments)).transform([](const auto&) {});
}

auto expect_arguments(std::span<const Payload> arguments, std::size_t n) -> Result<std::span<const Payload>> {
    return arguments.size() == n ? Result<std::span<const Payload>>{arguments} : make_error<std::span<const Payload>>(MathError::domain_error);
}

}  // namespace nimblecas
