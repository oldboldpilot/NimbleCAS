// Fuzz tests for nimblecas.planning_dist (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// On tasks with a few states the plans are compared with the shortest paths in the graph of all states. Damaged
// payloads give an error or a plan that is valid.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_damage;
import nimblecas.planning;
import nimblecas.planning_dist;
import nimblecas.taskdag;

using namespace nimblecas;
using namespace nimblecas::planning_dist;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto shards_of(i64 n) -> std::size_t { return static_cast<std::size_t>(n); }

// Two variables with three values each. Each number is an operator: which variable it needs at which value, which it sets, and
// its cost.
auto task_of(const std::vector<i64>& codes, i64 goal) -> Task {
    Task task{.domain_size = {3, 3}, .operators = {}, .initial = {0, 0}, .goal = {{.var = static_cast<std::size_t>(goal % 2), .value = static_cast<std::int32_t>(goal / 2 % 3)}}};
    for (const i64 code : codes) {
        planning::Operator op;
        op.name = std::format("op{}", code);
        op.preconditions = {{.var = static_cast<std::size_t>(code % 2), .value = static_cast<std::int32_t>(code / 2 % 3)}};
        op.effects = {{.var = static_cast<std::size_t>(code / 6 % 2), .value = static_cast<std::int32_t>(code / 12 % 3)}};
        op.cost = code / 36 % 5;
        task.operators.push_back(std::move(op));
    }
    return task;
}
// The least cost of a plan, by relaxing all operators in all states as often as there are states.
auto least_cost(const Task& task) -> std::optional<i64> {
    std::map<State, i64> cost{{task.initial, 0}};
    for (int round = 0; round < 9; ++round) {
        const auto before = cost;
        for (const auto& [state, c] : before) {
            for (std::size_t i = 0; i < task.operators.size(); ++i) {
                if (planning::applicable(task, state, i)) {
                    const auto next = planning::apply(task, state, i);
                    const i64 sum = c + task.operators.at(i).cost;
                    const auto [at, added] = cost.try_emplace(next.value_or(state), sum);
                    at->second = std::min(at->second, sum);
                }
            }
        }
    }
    std::optional<i64> best;
    for (const auto& [state, c] : cost) {
        if (planning::holds(state, task.goal)) {
            best = std::min(best.value_or(c), c);
        }
    }
    return best;
}

auto plans(const std::vector<i64>& codes, i64 goal, i64 shards, i64 beam) -> fuzz::Verdict {
    const Task task = task_of(codes, goal);
    const auto want = least_cost(task);
    const auto exec = serial_executor();
    const auto best = distributed_astar_plan(task, 1000, shards_of(shards), *exec);
    const auto quick = distributed_gbfs_plan(task, 1000, shards_of(beam), shards_of(shards), *exec);
    if (!want) {
        return holds(best == std::unexpected(MathError::undefined_value) && quick == std::unexpected(MathError::undefined_value), "a plan where none exists");
    }
    return holds(best && best->plan.cost == *want && planning::validate_plan(task, best->plan) && quick && quick->plan.cost >= *want && planning::validate_plan(task, quick->plan),
                 "not the best plan, or none");
}
auto heuristics(const std::vector<i64>& codes, i64 goal, i64 shards, i64 which) -> fuzz::Verdict {
    const Task task = task_of(codes, goal);
    std::vector<State> states;
    for (std::int32_t a = 0; a < 3; ++a) {
        for (std::int32_t b = 0; b < 3; ++b) {
            states.push_back({a, b});
        }
    }
    const auto h = static_cast<Heuristic>(which);
    const auto exec = serial_executor();
    const auto got = distributed_evaluate(task, states, h, shards_of(shards), *exec);
    return holds(got && std::ranges::equal(*got, states, [&](const auto& value, const State& s) {
        return value == (h == Heuristic::h_max ? planning::h_max(task, s) : h == Heuristic::h_add ? planning::h_add(task, s) : planning::h_ff(task, s).value);
    }), "another value than the serial one");
}
auto round_trip(const std::vector<i64>& codes, i64 goal, i64 place, i64 bits) -> fuzz::Verdict {
    const Task task = task_of(codes, goal);
    return encode_task(task).and_then([&](const Payload& bytes) {
        const auto changed = decode_task(fuzz::damaged(bytes, place, bits));
        const bool sound = !changed || planning::validate(*changed);
        return decode_task(bytes).and_then([](const Task& again) { return encode_task(again); }).transform([&](const Payload& again) { return holds(sound && again == bytes, "something else came back"); });
    }).value_or(fuzz::Verdict{"what was written cannot be read"});
}
auto lying_workers(const std::vector<i64>& codes, i64 goal, i64 place, i64 bits) -> fuzz::Verdict {
    const Task task = task_of(codes, goal);
    fuzz::DamagingExecutor exec{place, bits};
    const auto valid = [&](const auto& r) { return !r || planning::validate_plan(task, r->plan); };
    const std::vector<State> states{{0, 0}, {1, 2}};
    const auto values = distributed_evaluate(task, states, Heuristic::h_add, 2, exec);
    return holds(valid(distributed_astar_plan(task, 50, 2, exec)) && valid(distributed_gbfs_plan(task, 50, 2, 2, exec)) && (!values || values->size() == 2), "a plan that is none");
}
auto damaged_arguments(const std::vector<i64>& codes, i64 goal, i64 place, i64 bits) -> fuzz::Verdict {
    TaskRegistry reg;
    const std::vector<State> states{{0, 0}, {2, 1}};
    return register_ops(reg).and_then([&] { return zip_results(encode_task(task_of(codes, goal)), encode_states(states, Heuristic::h_ff)); }).transform(unpacked([&](const Payload& task, const Payload& batch) {
        for (const std::string_view op : {expand_op_id, evaluate_op_id}) {
            for (const auto& [first, second] : {std::pair{fuzz::damaged(task, place, bits), batch}, std::pair{task, fuzz::damaged(batch, place, bits)}}) {
                TaskGraph graph;
                const auto run = graph.add_named_task(reg, OpId{op}, {first, second}).and_then([&](const auto&) { return serial_executor()->run(graph); });
                if (!run || (run->outputs.front() && !decode_successors(*run->outputs.front()))) {
                    return fuzz::Verdict{"the worker wrote what cannot be read"};
                }
            }
        }
        return fuzz::pass();
    })).value_or(fuzz::Verdict{"a good task was refused"});
}
auto rounds(const std::vector<i64>& codes, i64 states, i64 shards) -> fuzz::Verdict {
    TaskRegistry reg;
    const std::vector<State> batch(static_cast<std::size_t>(states), State{0, 0});
    const auto graph = register_ops(reg).and_then([&] { return build_round_graph(reg, task_of(codes, 0), batch, Heuristic::h_max, shards_of(shards)); });
    return holds(graph && std::cmp_equal(graph->size(), std::min(states, shards)), "not one task for each shard with states");
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 179), 0, 8);
    const auto goals = fuzz::integers(0, 5);
    const auto shards = fuzz::mixed(fuzz::integers(1, 5), fuzz::integers(std::numeric_limits<i64>::max() - 1, std::numeric_limits<i64>::max()), 0.1);
    const auto places = fuzz::integers(0, 9'999);
    const auto bits = fuzz::mixed(fuzz::integers(0, 15), fuzz::Arbitrary<i64>::make(), 0.4);
    return fuzz::Suite("fuzz: nimblecas.planning_dist")
        .law("plans", plans, codes, goals, shards, fuzz::integers(1, 3))
        .law("heuristics", heuristics, codes, goals, shards, fuzz::integers(0, 2))
        .law("round_trip", round_trip, codes, goals, places, bits)
        .law("lying_workers", lying_workers, codes, goals, places, bits)
        .law("damaged_arguments", damaged_arguments, codes, goals, places, bits)
        .law("rounds", rounds, codes, fuzz::integers(1, 9), shards)
        .excluded("encode_task", "law round_trip")
        .excluded("decode_task", "law round_trip")
        .excluded("encode_states", "law damaged_arguments")
        .excluded("decode_successors", "law damaged_arguments")
        .excluded("register_ops", "law damaged_arguments")
        .excluded("build_round_graph", "law rounds")
        .excluded("distributed_evaluate", "law heuristics")
        .excluded("distributed_astar_plan", "law plans")
        .excluded("distributed_gbfs_plan", "law plans")
        .run();
}
