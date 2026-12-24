// The implementation of nimblecas.sat_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sat_dist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sat;
import nimblecas.taskdag;
import nimblecas.byte_stream;
import nimblecas.task_batches;

namespace nimblecas::sat_dist {

namespace {

constexpr std::uint64_t cnf_magic = 0x4e43535f434e4631ULL;  // "NCS_CNF1"
constexpr std::uint64_t res_magic = 0x4e43535f52455331ULL;  // "NCS_RES1"

}  // namespace

auto encode_cnf(const Cnf& cnf) -> Result<Payload> {
    if (cnf.num_vars == 0 || cnf.num_vars > max_wire_vars) {
        return make_error<Payload>(MathError::domain_error);
    }
    Payload out;
    append_u64(out, cnf_magic);
    append_u64(out, cnf.num_vars);
    append_u64(out, cnf.clauses.size());
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        append_u64(out, clause.size());
        append_i64s(out, clause);
    }
    return out;
}

auto decode_cnf(std::span<const std::byte> bytes) -> Result<Cnf> {
    ByteReader in{bytes, cnf_magic};
    const std::uint64_t variables = in.u64();
    // A solver takes memory for each variable, so the bytes alone may not decide on their number.
    in.require(variables > 0 && variables <= max_wire_vars);
    Cnf cnf{.num_vars = static_cast<std::size_t>(variables), .clauses = std::vector<std::vector<std::int64_t>>(in.count(8))};
    std::ranges::generate(cnf.clauses, [&] { return in.i64s(); });
    return in.finish(std::move(cnf));
}

auto encode_result(const SatResult& r) -> Result<Payload> {
    Payload out;
    append_u64(out, res_magic);
    append_u64(out, static_cast<std::uint64_t>(r.verdict));
    append_u64(out, r.model.size());
    out.append_range(r.model | std::views::transform([](bool b) { return static_cast<std::byte>(b ? 1 : 0); }));
    return out;
}

auto decode_result(std::span<const std::byte> bytes) -> Result<SatResult> {
    ByteReader in{bytes, res_magic};
    const std::uint64_t verdict = in.u64();
    in.require(verdict <= 2);
    const std::string model = in.text();
    return in.finish(verdict).transform([&](std::uint64_t v) {
        return SatResult{.verdict = static_cast<SatVerdict>(v), .model = model | std::views::transform([](char c) { return c != 0; }) | std::ranges::to<std::vector<bool>>()};
    });
}

namespace {

[[nodiscard]] auto good_cube(const Cnf& cnf, std::size_t cube_vars) -> bool { return cube_vars > 0 && cube_vars <= cnf.num_vars && cube_vars <= max_cube_vars; }

}  // namespace

auto cube_of(const Cnf& cnf, std::size_t cube_vars, std::uint64_t cube_index) -> Result<Cnf> {
    if (!good_cube(cnf, cube_vars) || cube_index >= (1ULL << cube_vars)) {
        return make_error<Cnf>(MathError::domain_error);
    }
    Cnf out = cnf;
    out.clauses.reserve(cnf.clauses.size() + cube_vars);
    for (const std::size_t i : std::views::iota(std::size_t{0}, cube_vars)) {
        // Variable i + 1 fixed to bit i of the index, as a clause of its own: the restriction is part of the formula, and
        // the solver needs to know nothing about cubes.
        const std::int64_t v = static_cast<std::int64_t>(i) + 1;
        const bool positive = ((cube_index >> i) & 1ULL) != 0ULL;
        out.clauses.push_back(std::vector<std::int64_t>{positive ? v : -v});
    }
    return out;
}

namespace {

struct Portfolio {
    std::size_t index = 0;
    std::size_t shards = 0;
    std::uint64_t seed = 0;
};
[[nodiscard]] auto decode_portfolio(std::span<const std::byte> bytes) -> Result<Portfolio> {
    ByteReader in{bytes};
    Portfolio p;
    p.index = static_cast<std::size_t>(in.u64());
    p.shards = static_cast<std::size_t>(in.u64());
    p.seed = in.u64();
    return in.finish(p);
}
[[nodiscard]] auto decode_budget(std::span<const std::byte> bytes) -> Result<std::uint64_t> {
    ByteReader in{bytes};
    const std::uint64_t budget = in.u64();
    return in.finish(budget);
}

// One solver of the portfolio. The arguments are the formula and the place in the portfolio.
[[nodiscard]] auto portfolio_shard(std::span<const Payload> args) -> Result<Payload> {
    return expect_arguments(args, 2)
        .and_then([](std::span<const Payload> a) {
            return decode_cnf(a.front()).and_then([&](const Cnf& cnf) {
                return decode_portfolio(a.back()).and_then([&](const Portfolio& p) { return solve_shard(cnf, p.index, p.shards, p.seed); });
            });
        })
        .and_then(encode_result);
}

// One cube. The arguments are the restricted formula, so that a worker knows nothing about the decomposition, and the
// largest number of conflicts. 0 is no limit: that makes the answer complete.
[[nodiscard]] auto cube_shard(std::span<const Payload> args) -> Result<Payload> {
    return expect_arguments(args, 2)
        .and_then([](std::span<const Payload> a) {
            return decode_cnf(a.front()).and_then([&](const Cnf& cnf) {
                return decode_budget(a.back()).and_then([&](std::uint64_t budget) { return cdcl(cnf, budget == 0 ? std::numeric_limits<std::uint64_t>::max() : budget); });
            });
        })
        .and_then(encode_result);
}

}  // namespace

auto register_ops(TaskRegistry& reg) -> Result<void> {
    return reg.register_op(OpId{portfolio_op_id}, portfolio_shard).and_then([&] { return reg.register_op(OpId{cube_op_id}, cube_shard); });
}

auto build_portfolio_graph(const TaskRegistry& reg, const Cnf& cnf, std::uint64_t base_seed,
                           std::size_t shards) -> Result<TaskGraph> {
    if (shards == 0 || shards > max_portfolio_shards) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    return encode_cnf(cnf).and_then([&](const Payload& formula) {
        TaskGraph graph;
        return try_for_each(std::views::iota(std::size_t{0}, shards), [&](std::size_t s) {
            Payload place;
            append_u64(place, s);
            append_u64(place, shards);
            append_u64(place, base_seed);
            return add_task(graph, reg, portfolio_op_id, {formula, std::move(place)});
        }).transform([&] { return std::move(graph); });
    });
}

auto build_cube_graph(const TaskRegistry& reg, const Cnf& cnf, std::size_t cube_vars,
                      std::uint64_t max_conflicts) -> Result<TaskGraph> {
    if (!good_cube(cnf, cube_vars)) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    TaskGraph graph;
    return try_for_each(std::views::iota(std::uint64_t{0}, std::uint64_t{1} << cube_vars), [&](std::uint64_t i) {
        return cube_of(cnf, cube_vars, i).and_then(encode_cnf).and_then([&](Payload restricted) {
            Payload budget;
            append_u64(budget, max_conflicts);
            return add_task(graph, reg, cube_op_id, {std::move(restricted), std::move(budget)});
        });
    }).transform([&] { return std::move(graph); });
}

namespace {

// What the tasks found. The model is that of the first task with one: the tasks are read in their order.
struct Verdicts {
    bool unsatisfiable = false;
    bool unknown = false;
    std::optional<SatResult> model;
};
[[nodiscard]] auto verdicts(const TaskGraph& graph, Executor& exec) -> Result<Verdicts> {
    Verdicts all;
    const auto add = [&](SatResult r) {
        all.unsatisfiable = all.unsatisfiable || r.verdict == SatVerdict::unsatisfiable;
        all.unknown = all.unknown || r.verdict == SatVerdict::unknown;
        if (r.verdict == SatVerdict::satisfiable && !all.model) {
            all.model = std::move(r);
        }
    };
    return run_tasks(graph, exec, [&](const Payload& payload) { return decode_result(payload).transform(add); }).transform([&] { return std::move(all); });
}

// The model, if it satisfies the whole formula and not only what its task saw.
[[nodiscard]] auto verified(const Cnf& cnf, const SatResult& model) -> Result<SatResult> {
    return verify_assignment(cnf, model.model) ? Result<SatResult>{model} : make_error<SatResult>(MathError::undefined_value);
}

}  // namespace

auto solve_portfolio_distributed(const Cnf& cnf, std::uint64_t base_seed, std::size_t shards,
                                 Executor& exec) -> Result<SatResult> {
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return build_portfolio_graph(reg, cnf, base_seed, shards); })
        .and_then([&](const TaskGraph& graph) { return verdicts(graph, exec); })
        .and_then([&](const Verdicts& found) -> Result<SatResult> {
            if (found.unsatisfiable && found.model) {
                return make_error<SatResult>(MathError::undefined_value);  // both cannot be true
            }
            if (found.model) {
                return verified(cnf, *found.model);
            }
            // One complete solver is enough for this.
            return SatResult{.verdict = found.unsatisfiable ? SatVerdict::unsatisfiable : SatVerdict::unknown, .model = {}};
        });
}

auto solve_cubes_distributed(const Cnf& cnf, std::size_t cube_vars, std::uint64_t max_conflicts,
                             Executor& exec) -> Result<SatResult> {
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return build_cube_graph(reg, cnf, cube_vars, max_conflicts); })
        .and_then([&](const TaskGraph& graph) { return verdicts(graph, exec); })
        .and_then([&](const Verdicts& found) -> Result<SatResult> {
            if (found.model) {
                return verified(cnf, *found.model);
            }
            // The cubes cover all assignments: without a model in any of them there is none, unless one ran out of budget.
            return SatResult{.verdict = found.unknown ? SatVerdict::unknown : SatVerdict::unsatisfiable, .model = {}};
        });
}

}  // namespace nimblecas::sat_dist
