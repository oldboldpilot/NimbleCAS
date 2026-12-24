// The implementation of nimblecas.planning_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.planning_dist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.planning;
import nimblecas.taskdag;
import nimblecas.byte_stream;
import nimblecas.task_batches;

namespace nimblecas::planning_dist {

namespace {

constexpr std::uint64_t task_magic = 0x4e43535f5054534bULL;  // "NCS_PTSK"
constexpr std::uint64_t batch_magic = 0x4e43535f50424348ULL;  // "NCS_PBCH"
constexpr std::uint64_t succ_magic = 0x4e43535f50535543ULL;   // "NCS_PSUC"

// The sum of two costs, where the largest number stands for unreachable, as it does for a sum that does not fit.
// nimblecas.planning adds the same way; anything else would be another answer than the one promised.
[[nodiscard]] auto add_capped(std::int64_t a, std::int64_t b) noexcept -> std::int64_t {
    constexpr std::int64_t unreachable = std::numeric_limits<std::int64_t>::max();
    std::int64_t out = 0;
    return a == unreachable || b == unreachable || __builtin_add_overflow(a, b, &out) ? unreachable : out;
}

// --- Values of 32 bits, as they stand in states and conditions; a larger one is refused ---

auto append_values(Payload& out, std::span<const std::int32_t> values) -> void {
    append_u64(out, values.size());
    std::ranges::for_each(values, [&](std::int32_t v) { append_i64(out, v); });
}
[[nodiscard]] auto take_value(ByteReader& in) -> std::int32_t {
    const std::int64_t v = in.i64();
    in.require(std::in_range<std::int32_t>(v));
    return in.good() ? static_cast<std::int32_t>(v) : 0;
}
[[nodiscard]] auto take_values(ByteReader& in) -> std::vector<std::int32_t> {
    std::vector<std::int32_t> out(in.count(8));
    std::ranges::generate(out, [&] { return take_value(in); });
    return out;
}

auto append_condition(Payload& out, const nimblecas::planning::Condition& c) -> void {
    append_u64(out, c.size());
    for (const auto& fact : c) {
        append_u64(out, fact.var);
        append_i64(out, fact.value);
    }
}
[[nodiscard]] auto take_condition(ByteReader& in) -> nimblecas::planning::Condition {
    nimblecas::planning::Condition c(in.count(16));
    for (auto& fact : c) {
        fact.var = static_cast<std::size_t>(in.u64());
        fact.value = take_value(in);
    }
    return c;
}

// The value of the heuristic for a state, and the operators that h_ff prefers there.
struct Evaluated {
    std::optional<std::int64_t> value;
    std::vector<std::size_t> preferred;
};
[[nodiscard]] auto evaluate_one(const Task& task, const State& s, Heuristic h) -> Evaluated {
    switch (h) {
        case Heuristic::h_max:
            return Evaluated{.value = nimblecas::planning::h_max(task, s), .preferred = {}};
        case Heuristic::h_add:
            return Evaluated{.value = nimblecas::planning::h_add(task, s), .preferred = {}};
        case Heuristic::h_ff: {
            auto ff = nimblecas::planning::h_ff(task, s);
            return Evaluated{.value = ff.value, .preferred = std::move(ff.preferred)};
        }
    }
    return Evaluated{};
}

}  // namespace

auto encode_task(const Task& task) -> Result<Payload> {
    return nimblecas::planning::validate(task).transform([&] {
        Payload out;
        append_u64(out, task_magic);
        append_values(out, task.domain_size);
        append_values(out, task.initial);
        append_condition(out, task.goal);
        append_u64(out, task.operators.size());
        for (const auto& op : task.operators) {
            append_u64(out, op.name.size());
            append_text(out, op.name);
            append_condition(out, op.preconditions);
            append_condition(out, op.effects);
            append_i64(out, op.cost);
        }
        return out;
    });
}

auto decode_task(std::span<const std::byte> bytes) -> Result<Task> {
    ByteReader in{bytes, task_magic};
    Task task;
    task.domain_size = take_values(in);
    task.initial = take_values(in);
    task.goal = take_condition(in);
    task.operators.resize(in.count(32));
    for (auto& op : task.operators) {
        op.name = in.text();
        op.preconditions = take_condition(in);
        op.effects = take_condition(in);
        op.cost = in.i64();
    }
    // A task that is not valid is an error of the bytes: every worker would find the same fault again.
    return in.finish(std::move(task)).and_then([](Task decoded) {
        return nimblecas::planning::validate(decoded).transform([&] { return std::move(decoded); }).transform_error([](MathError) { return MathError::syntax_error; });
    });
}

auto encode_states(std::span<const State> states, Heuristic h) -> Result<Payload> {
    if (states.empty()) {
        return make_error<Payload>(MathError::domain_error);
    }
    Payload out;
    append_u64(out, batch_magic);
    append_u64(out, static_cast<std::uint64_t>(h));
    append_u64(out, states.size());
    std::ranges::for_each(states, [&](const State& s) { append_values(out, s); });
    return out;
}

namespace {

struct Batch {
    Heuristic heuristic = Heuristic::h_max;
    std::vector<State> states;
};
[[nodiscard]] auto decode_batch(std::span<const std::byte> bytes) -> Result<Batch> {
    ByteReader in{bytes, batch_magic};
    const std::uint64_t h = in.u64();
    in.require(h <= static_cast<std::uint64_t>(Heuristic::h_ff));
    Batch batch{.heuristic = in.good() ? static_cast<Heuristic>(h) : Heuristic::h_max, .states = std::vector<State>(in.count(8))};
    std::ranges::generate(batch.states, [&] { return take_values(in); });
    return in.finish(std::move(batch));
}

// Whether each variable has a value of its domain.
[[nodiscard]] auto is_state_of(const Task& task, const State& s) -> bool {
    return s.size() == task.num_vars() && std::ranges::all_of(std::views::zip(s, task.domain_size), [](const auto& pair) {
        const auto& [value, size] = pair;
        return value >= 0 && value < size;
    });
}

[[nodiscard]] auto encode_successors(const std::vector<Successor>& all) -> Payload {
    Payload out;
    append_u64(out, succ_magic);
    append_u64(out, all.size());
    for (const Successor& s : all) {
        append_values(out, s.state);
        append_u64(out, s.parent);
        append_u64(out, s.op_index);
        append_i64(out, s.step_cost);
        append_i64(out, s.heuristic);
        append_u64(out, s.preferred ? 1ULL : 0ULL);
    }
    return out;
}

}  // namespace

auto decode_successors(std::span<const std::byte> bytes) -> Result<std::vector<Successor>> {
    ByteReader in{bytes, succ_magic};
    std::vector<Successor> out(in.count(48));
    for (Successor& s : out) {
        s.state = take_values(in);
        s.parent = static_cast<std::size_t>(in.u64());
        s.op_index = static_cast<std::size_t>(in.u64());
        s.step_cost = in.i64();
        s.heuristic = in.i64();
        const std::uint64_t preferred = in.u64();
        in.require(preferred <= 1);
        s.preferred = preferred == 1;
    }
    return in.finish(std::move(out));
}

namespace {

// All states that one operator leads to from state number `place` of the batch, each with its heuristic.
[[nodiscard]] auto successors_of(const Task& task, const State& s, std::size_t place, Heuristic h) -> Result<std::vector<Successor>> {
    // The preferred operators come from the relaxed plan of the state itself.
    const Evaluated here = evaluate_one(task, s, h);
    std::vector<Successor> out;
    return try_for_each(std::views::iota(std::size_t{0}, task.operators.size()), [&](std::size_t i) -> Result<void> {
        if (!nimblecas::planning::applicable(task, s, i)) {
            return {};
        }
        return nimblecas::planning::apply(task, s, i).transform([&](State next) {
            const Evaluated there = evaluate_one(task, next, h);
            out.push_back(Successor{.state = std::move(next),
                                    .parent = place,
                                    .op_index = i,
                                    .step_cost = task.operators[i].cost,
                                    .heuristic = there.value.value_or(-1),
                                    .preferred = std::ranges::contains(here.preferred, i)});
        });
    }).transform([&] { return std::move(out); });
}

// Runs f(task, state, place, heuristic), which returns a Result<std::vector<Successor>>, for each state of a batch. The
// arguments are the task and the batch.
template <typename F>
[[nodiscard]] auto for_batch(std::span<const Payload> args, const F& f) -> Result<Payload> {
    return expect_arguments(args, 2).and_then([&](std::span<const Payload> a) {
        return decode_task(a.front()).and_then([&](const Task& task) {
            return decode_batch(a.back()).and_then([&](const Batch& batch) {
                std::vector<Successor> all;
                return try_for_each(std::views::iota(std::size_t{0}, batch.states.size()), [&](std::size_t i) {
                    const State& s = batch.states[i];
                    return (is_state_of(task, s) ? f(task, s, i, batch.heuristic) : make_error<std::vector<Successor>>(MathError::syntax_error)).transform([&](std::vector<Successor> some) {
                        std::ranges::move(some, std::back_inserter(all));
                    });
                }).transform([&] { return encode_successors(all); });
            });
        });
    });
}

[[nodiscard]] auto expand_shard(std::span<const Payload> args) -> Result<Payload> { return for_batch(args, successors_of); }

// Only the heuristic of each state, in the form of a successor by no operator, so that one decoder serves both.
[[nodiscard]] auto evaluate_shard(std::span<const Payload> args) -> Result<Payload> {
    return for_batch(args, [](const Task& task, const State& s, std::size_t place, Heuristic h) -> Result<std::vector<Successor>> {
        return std::vector{Successor{.state = s, .parent = place, .op_index = 0, .step_cost = 0, .heuristic = evaluate_one(task, s, h).value.value_or(-1), .preferred = false}};
    });
}

// The first state of each shard, and the number of states at the end. The shards differ in size by one at most, and
// none is empty.
[[nodiscard]] auto shard_starts(std::size_t states, std::size_t shards) -> std::vector<std::size_t> {
    const std::size_t used = std::min(shards, states);
    const std::size_t base = states / used;
    const std::size_t rest = states % used;
    return std::views::iota(std::size_t{0}, used + 1) | std::views::transform([=](std::size_t s) { return s * base + std::min(s, rest); }) | std::ranges::to<std::vector>();
}

[[nodiscard]] auto round_graph(const TaskRegistry& reg, const Task& task, std::span<const State> states, Heuristic h, std::size_t shards, std::string_view operation) -> Result<TaskGraph> {
    if (states.empty() || shards == 0) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    if (states.size() > max_layer_states) {
        return make_error<TaskGraph>(MathError::overflow);
    }
    return encode_task(task).and_then([&](const Payload& encoded) {
        TaskGraph graph;
        return try_for_each(shard_starts(states.size(), shards) | std::views::adjacent<2>, [&](const auto& range) {
            const auto& [first, last] = range;
            return encode_states(states.subspan(first, last - first), h).and_then([&](Payload batch) { return add_task(graph, reg, operation, {encoded, std::move(batch)}); });
        }).transform([&] { return std::move(graph); });
    });
}

// The results of a round in the order of the shards and their batches, whatever the order was in which the shards ended.
// The parents are numbered within the round. What a worker says has to fit the task and its batch.
[[nodiscard]] auto run_round(const Task& task, std::span<const State> states, Heuristic h,
                             std::size_t shards, Executor& exec, std::string_view operation)
    -> Result<std::vector<Successor>> {
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return round_graph(reg, task, states, h, shards, operation); }).and_then([&](const TaskGraph& graph) {
        std::vector<Successor> all;
        const auto starts = shard_starts(states.size(), shards);
        auto shard = starts.begin();
        const auto collect = [&](const Payload& payload) {
            const std::size_t first = *shard++;
            const std::size_t count = *shard - first;
            const auto fits = [&](const Successor& s) { return s.parent < count && s.op_index < std::max(task.operators.size(), std::size_t{1}) && is_state_of(task, s.state); };
            return decode_successors(payload).and_then([&](std::vector<Successor> some) {
                if (!std::ranges::all_of(some, fits)) {
                    return make_error<void>(MathError::syntax_error);
                }
                for (Successor& s : some) {
                    s.parent += first;
                    all.push_back(std::move(s));
                }
                return Result<void>{};
            });
        };
        return run_tasks(graph, exec, collect).transform([&] { return std::move(all); });
    });
}

// The search tree of the coordinator, from which a plan is read back.
struct Node {
    State state;
    std::int64_t g{0};
    std::size_t parent{0};      // the root is its own parent
    std::size_t op_index{0};    // the operator that led here
};

[[nodiscard]] auto plan_to(const std::vector<Node>& nodes, std::size_t goal) -> Plan {
    Plan plan{.steps = {}, .cost = nodes[goal].g};
    for (std::size_t at = goal; at != 0; at = nodes[at].parent) {
        plan.steps.push_back(nodes[at].op_index);
    }
    std::ranges::reverse(plan.steps);
    return plan;
}

// What both searches do with a layer of nodes. A goal among them is the result. Otherwise the layer is expanded and visit
// gets each successor, with its parent, which is one of the layer. The budget is looked at in between, as the serial search
// does: a goal in hand is a result even with a budget of 0. It counts whole layers, so that a run may exceed it by one.
template <typename Visit>
[[nodiscard]] auto advance(const Task& task, std::vector<Node>& nodes, const std::vector<std::size_t>& layer, Heuristic h, std::uint64_t max_expansions, std::size_t shards,
                           Executor& exec, SearchStats& stats, const Visit& visit) -> Result<std::optional<PlanResult>> {
    using Found = std::optional<PlanResult>;
    const auto goal = std::ranges::find_if(layer, [&](std::size_t i) { return nimblecas::planning::holds(nodes[i].state, task.goal); });
    if (goal != layer.end()) {
        Plan plan = plan_to(nodes, *goal);
        return nimblecas::planning::validate_plan(task, plan).transform([&](const State&) { return Found{PlanResult{.plan = std::move(plan), .stats = stats}}; });
    }
    if (stats.expanded >= max_expansions) {
        return make_error<Found>(MathError::not_converged);
    }
    stats.expanded += layer.size();
    const auto states = layer | std::views::transform([&](std::size_t i) { return nodes[i].state; }) | std::ranges::to<std::vector>();
    return run_round(task, states, h, shards, exec, expand_op_id).transform([&](const std::vector<Successor>& successors) {
        for (const Successor& s : successors) {
            ++stats.generated;
            ++stats.evaluated;
            // Without a heuristic there is no plan through this state, even when nothing is ever deleted.
            if (s.heuristic >= 0) {
                const std::size_t parent = layer[s.parent];
                visit(s, Node{.state = s.state, .g = add_capped(nodes[parent].g, s.step_cost), .parent = parent, .op_index = s.op_index});
            }
        }
        return Found{};
    });
}

// Runs step, which returns a Result<std::optional<PlanResult>>, while open has entries. No plan exists when it runs empty.
template <typename Open, typename Step>
[[nodiscard]] auto search(const Open& open, const Step& step) -> Result<PlanResult> {
    using Found = std::optional<PlanResult>;
    return try_while(Found{}, [&](const Found& f) { return !f && !open.empty(); }, [&](const Found&) { return step(); }).and_then([](Found f) {
        return f ? Result<PlanResult>{*std::move(f)} : make_error<PlanResult>(MathError::undefined_value);
    });
}

}  // namespace

auto register_ops(TaskRegistry& reg) -> Result<void> {
    return reg.register_op(OpId{expand_op_id}, expand_shard).and_then([&] { return reg.register_op(OpId{evaluate_op_id}, evaluate_shard); });
}

auto build_round_graph(const TaskRegistry& reg, const Task& task, std::span<const State> states,
                       Heuristic h, std::size_t shards) -> Result<TaskGraph> {
    return round_graph(reg, task, states, h, shards, expand_op_id);
}

auto distributed_evaluate(const Task& task, std::span<const State> states, Heuristic h,
                          std::size_t shards, Executor& exec)
    -> Result<std::vector<std::optional<std::int64_t>>> {
    return run_round(task, states, h, shards, exec, evaluate_op_id).transform([&](const std::vector<Successor>& all) {
        std::vector<std::optional<std::int64_t>> out(states.size());
        for (const Successor& s : all) {
            out[s.parent] = s.heuristic < 0 ? std::nullopt : std::optional{s.heuristic};
        }
        return out;
    });
}

auto distributed_astar_plan(const Task& task, std::uint64_t max_expansions, std::size_t shards,
                            Executor& exec) -> Result<PlanResult> {
    return nimblecas::planning::validate(task).and_then([&]() -> Result<PlanResult> {
        if (shards == 0) {
            return make_error<PlanResult>(MathError::domain_error);
        }
        // h_max is the admissible one, and the least cost is the point of this search: it is no parameter.
        const auto root = nimblecas::planning::h_max(task, task.initial);
        if (!root) {
            return make_error<PlanResult>(MathError::undefined_value);
        }
        SearchStats stats;
        ++stats.evaluated;
        std::vector<Node> nodes{Node{.state = task.initial}};
        std::map<State, std::size_t> best{{task.initial, 0}};  // the node with the least known cost for each state
        std::map<std::int64_t, std::vector<std::size_t>> open{{*root, {0}}};  // the nodes for each f = g + h, in the order they came
        const auto visit = [&](const Successor& s, Node node) {
            const auto [at, added] = best.try_emplace(s.state, nodes.size());
            if (!added && nodes[at->second].g <= node.g) {
                return;  // reached before at no higher cost
            }
            at->second = nodes.size();
            open[add_capped(node.g, s.heuristic)].push_back(nodes.size());
            nodes.push_back(std::move(node));
        };
        // All nodes of the least f, which A* may expand in any order. A goal among them is the best plan: f is a lower bound
        // of the cost. A node whose state was reached at a lower cost later is stale, and expanding it would be wasted.
        return search(open, [&]() -> Result<std::optional<PlanResult>> {
            std::vector<std::size_t> layer = std::move(open.extract(open.begin()).mapped());
            std::erase_if(layer, [&](std::size_t i) { return best.at(nodes[i].state) != i; });
            return layer.empty() ? Result<std::optional<PlanResult>>{} : advance(task, nodes, layer, Heuristic::h_max, max_expansions, shards, exec, stats, visit);
        });
    });
}

auto distributed_gbfs_plan(const Task& task, std::uint64_t max_expansions, std::size_t beam,
                           std::size_t shards, Executor& exec) -> Result<PlanResult> {
    return nimblecas::planning::validate(task).and_then([&]() -> Result<PlanResult> {
        if (shards == 0 || beam == 0) {
            return make_error<PlanResult>(MathError::domain_error);
        }
        const auto root = nimblecas::planning::h_ff(task, task.initial);
        if (!root.value) {
            return make_error<PlanResult>(MathError::undefined_value);
        }
        SearchStats stats;
        ++stats.evaluated;
        std::vector<Node> nodes{Node{.state = task.initial}};
        std::set<State> seen{task.initial};
        // The least h comes first, then a preferred successor, then the earlier node.
        struct Entry {
            std::int64_t h{0};
            int not_preferred{0};
            std::size_t node{0};

            [[nodiscard]] auto operator<=>(const Entry&) const noexcept = default;
        };
        std::set<Entry> open{Entry{.h = *root.value}};
        const auto visit = [&](const Successor& s, Node node) {
            if (seen.insert(s.state).second) {
                open.insert(Entry{.h = s.heuristic, .not_preferred = s.preferred ? 0 : 1, .node = nodes.size()});
                nodes.push_back(std::move(node));
            }
        };
        return search(open, [&] {
            std::vector<std::size_t> layer;
            while (layer.size() < beam && !open.empty()) {
                layer.push_back(open.begin()->node);
                open.erase(open.begin());
            }
            return advance(task, nodes, layer, Heuristic::h_ff, max_expansions, shards, exec, stats, visit);
        });
    });
}

}  // namespace nimblecas::planning_dist
