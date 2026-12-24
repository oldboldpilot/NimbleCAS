// Tests for nimblecas.task_batches.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.taskdag;
import nimblecas.task_batches;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr std::string_view kEcho = "nimblecas.tests.echo/v1";

// Gives back its argument; undefined_value for an empty one.
auto register_echo(TaskRegistry& registry) -> Result<void> {
    return registry.register_op(OpId{kEcho}, [](std::span<const Payload> arguments) -> Result<Payload> {
        return expect_arguments(arguments, 1).and_then([](std::span<const Payload> a) {
            return a.front().empty() ? make_error<Payload>(MathError::undefined_value) : Result<Payload>{a.front()};
        });
    });
}
// One task for each size.
auto echo_graph(std::initializer_list<std::size_t> sizes) -> Result<TaskGraph> {
    return with_operations(register_echo, [&](const TaskRegistry& registry) {
        TaskGraph graph;
        return try_for_each(sizes, [&](std::size_t n) { return add_task(graph, registry, kEcho, {Payload(n)}); }).transform([&] { return std::move(graph); });
    });
}

auto in_order(TestContext& t) -> void {
    const auto exec = serial_executor();
    std::vector<std::size_t> seen;
    const auto consume = [&](const Payload& p) -> Result<void> {
        seen.push_back(p.size());
        return {};
    };
    const auto run = [&](std::initializer_list<std::size_t> sizes) { return echo_graph(sizes).and_then([&](const TaskGraph& graph) { return run_tasks(graph, *exec, consume); }); };
    t.expect(run({3, 1, 2}).has_value() && seen == std::vector<std::size_t>{3, 1, 2}, "the results in the order of the tasks");
    seen.clear();
    t.expect_error(run({4, 0, 5}), MathError::undefined_value, "the error of the second task");
    t.expect(seen == std::vector<std::size_t>{4}, "nothing is read after it");
}
auto first_found(TestContext& t) -> void {
    const auto exec = serial_executor();
    const auto large = [](const Payload& p) { return Result<std::optional<std::size_t>>{p.size() > 2 ? std::optional{p.size()} : std::nullopt}; };
    const auto find = [&](std::initializer_list<std::size_t> sizes) { return echo_graph(sizes).and_then([&](const TaskGraph& graph) { return find_in_tasks(graph, *exec, large); }); };
    using Found = Result<std::optional<std::size_t>>;
    t.expect(find({1, 3, 4}) == Found{3}, "the first that is large");
    t.expect(find({1, 3, 0}) == Found{3}, "an error after it does not count");
    t.expect_error(find({1, 0, 3}), MathError::undefined_value, "an error before it does");
    t.expect(find({1, 2}) == Found{std::nullopt}, "none is large");
}
auto wrong_use(TestContext& t) -> void {
    const std::vector<Payload> two(2);
    t.expect(expect_arguments(two, 2).has_value(), "two arguments");
    t.expect_error(expect_arguments(two, 1), MathError::domain_error, "one too many");
    t.expect_error(expect_arguments(two, 3), MathError::domain_error, "one missing");
    TaskGraph graph;
    t.expect(!add_task(graph, TaskRegistry{}, kEcho, {}).has_value(), "an operation that is not registered");
    const auto twice = [](TaskRegistry& registry) { return register_echo(registry).and_then([&] { return register_echo(registry); }); };
    t.expect_error(with_operations(twice, [](const TaskRegistry&) { return Result<int>{1}; }), MathError::domain_error, "the error of the registration");
}

}  // namespace

auto main() -> int { return TestSuite{"nimblecas.task_batches"}.test("in_order", in_order).test("first_found", first_found).test("wrong_use", wrong_use).run(); }
