# `nimblecas.task_batches` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/task_batches/task_batches.cppm`, `src/task_batches/task_batches.cpp`

Batches of independent named tasks: building the graph, running it and reading the results in the order of the tasks. What the distributed searches have in common. Depends on [`core`](core.md) (`Result`, `MathError`, `Payload`) and [`taskdag`](taskdag.md) (`TaskGraph`, `TaskRegistry`, `Executor`).

```cpp
import nimblecas.task_batches;
```

## API

| Name | Meaning |
| :--- | :--- |
| `add_task` | Adds a task without dependencies that runs the operation with the given arguments. Returns `Result<void>` |
| `expect_arguments` | Validates that a span of arguments has exactly the requested count. Returns `Result<std::span<const Payload>>`, yielding `domain_error` if the count does not match |
| `run_tasks` | Runs the graph and gives the payload of each task, in the order of the tasks, to consume, which returns a `Result<void>`. The first error in task order ends it. Template function parameterized by `Consume` |
| `find_in_tasks` | Runs the graph and gives the first value that find, which returns a `Result<std::optional<T>>`, finds in the payloads in the order of the tasks. Errors of later tasks do not count. Template function parameterized by `Find` |
| `with_operations` | Runs f with a registry that register_operations has filled. Template function parameterized by `Register` and `F` |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The number of arguments does not match the expected count in `expect_arguments` |
| any | The error of a task, of `consume`, `find`, `f` or the registration, handed on as it is. An operation that is not registered is an error of `add_task` |

## Example

```cpp
import nimblecas.taskdag;
import nimblecas.railway;

constexpr std::string_view kEcho = "nimblecas.tests.echo/v1";

// Gives back its argument.
auto register_echo(TaskRegistry& registry) -> Result<void> {
    return registry.register_op(OpId{kEcho}, [](std::span<const Payload> arguments) -> Result<Payload> {
        return expect_arguments(arguments, 1).transform([](std::span<const Payload> a) { return a.front(); });
    });
}

const auto graph = with_operations(register_echo, [](const TaskRegistry& registry) {
    TaskGraph g;
    return try_for_each(std::array{5UZ, 10UZ, 3UZ}, [&](std::size_t n) { return add_task(g, registry, kEcho, {Payload(n)}); }).transform([&] { return std::move(g); });
});
std::vector<std::size_t> sizes;
const auto exec = serial_executor();
const auto done = graph.and_then([&](const TaskGraph& g) {
    return run_tasks(g, *exec, [&](const Payload& p) -> Result<void> {
        sizes.push_back(p.size());
        return {};
    });
});
// sizes is {5, 10, 3}: the order of the tasks.
```

## See also

- [`nimblecas.sat_dist`](sat_dist.md) — distributed Boolean satisfiability.
- [`nimblecas.csp_dist`](csp_dist.md) — distributed constraint satisfaction.
- [`nimblecas.planning_dist`](planning_dist.md) — distributed automated planning.
- [`nimblecas.logic_dist`](logic_dist.md) — distributed logic programming.
- [`nimblecas.search_dist`](search_dist.md) — distributed graph algorithms.
- [`nimblecas.taskdag`](taskdag.md) — task DAGs, registries, and executors.
- [`nimblecas.core`](core.md) — `Result<T>`, `MathError`, and binary `Payload` serialization.
- [Documentation hub](../Index.md)
