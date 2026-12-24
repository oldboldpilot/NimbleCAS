// The implementation of nimblecas.csp_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.csp_dist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.csp;
import nimblecas.taskdag;
import nimblecas.byte_stream;
import nimblecas.task_batches;

namespace nimblecas::csp_dist {

namespace {

constexpr std::uint64_t csp_magic = 0x4e43535f43535031ULL;  // "NCS_CSP1"
constexpr std::uint64_t sol_magic = 0x4e43535f434f4c31ULL;  // "NCS_COL1"
constexpr std::uint64_t cnt_magic = 0x4e43535f43434e31ULL;  // "NCS_CCN1"

using Assignment = std::vector<std::int64_t>;

}  // namespace

auto encode_csp(const WireCsp& w) -> Result<Payload> {
    return nimblecas::validate(w).transform([&] {
        Payload out;
        const auto append_list = [&](std::span<const std::int64_t> values) {
            append_u64(out, values.size());
            append_i64s(out, values);
        };
        append_u64(out, csp_magic);
        append_u64(out, w.domains.size());
        std::ranges::for_each(w.domains, append_list);
        append_u64(out, w.constraints.size());
        for (const auto& c : w.constraints) {
            append_u64(out, static_cast<std::uint64_t>(c.kind));
            append_u64(out, c.scope.size());
            std::ranges::for_each(c.scope, [&](std::size_t index) { append_u64(out, index); });
            append_list(c.params);
        }
        return out;
    });
}

auto decode_csp(std::span<const std::byte> bytes) -> Result<WireCsp> {
    ByteReader in{bytes, csp_magic};
    WireCsp w;
    w.domains.resize(in.count(8));
    std::ranges::generate(w.domains, [&] { return in.i64s(); });
    w.constraints.resize(in.count(24));
    for (nimblecas::WireConstraint& c : w.constraints) {
        const std::uint64_t kind = in.u64();
        in.require(kind <= static_cast<std::uint64_t>(nimblecas::ConstraintKind::table_allowed));
        c.kind = in.good() ? static_cast<nimblecas::ConstraintKind>(kind) : nimblecas::ConstraintKind{};
        c.scope.resize(in.count(8));
        std::ranges::generate(c.scope, [&] { return static_cast<std::size_t>(in.u64()); });
        c.params = in.i64s();
    }
    // A problem that is not valid is an error of the bytes: every shard would find the same fault again.
    return in.finish(std::move(w)).and_then([](WireCsp decoded) {
        return nimblecas::validate(decoded).transform([&] { return std::move(decoded); }).transform_error([](MathError) { return MathError::syntax_error; });
    });
}

auto encode_solution(const std::optional<std::vector<std::int64_t>>& s) -> Result<Payload> {
    Payload out;
    append_u64(out, sol_magic);
    append_u64(out, s ? 1ULL : 0ULL);
    if (s) {
        append_u64(out, s->size());
        append_i64s(out, *s);
    }
    return out;
}

auto decode_solution(std::span<const std::byte> bytes)
    -> Result<std::optional<std::vector<std::int64_t>>> {
    ByteReader in{bytes, sol_magic};
    const std::uint64_t engaged = in.u64();
    in.require(engaged <= 1);
    std::optional<Assignment> s;
    if (engaged == 1) {
        s = in.i64s();
    }
    return in.finish(std::move(s));
}

namespace {

// The operation `solve_op_id`: the first solution of a restricted problem in lexicographic order, or none.
[[nodiscard]] auto prefix_solve(std::span<const Payload> args) -> Result<Payload> {
    return expect_arguments(args, 1)
        .and_then([](std::span<const Payload> a) { return decode_csp(a.front()); })
        .and_then([](const WireCsp& w) { return nimblecas::as_csp(w); })
        .and_then([](const auto& c) { return nimblecas::backtracking_search_fc(c); })
        .and_then([](const auto& found) { return encode_solution(found); });
}

[[nodiscard]] auto decode_limit(std::span<const std::byte> bytes) -> Result<std::uint64_t> {
    ByteReader in{bytes};
    const std::uint64_t limit = in.u64();
    return in.finish(limit);
}

// The operation `count_op_id`: the number of solutions up to a limit, where 0 is none, and whether it was reached. A
// shard that stopped at its limit may have had more to find: that is the difference between a total and a lower bound.
[[nodiscard]] auto prefix_count_shard(std::span<const Payload> args) -> Result<Payload> {
    const auto encoded = [](std::uint64_t n, std::uint64_t limit) {
        Payload out;
        append_u64(out, cnt_magic);
        append_u64(out, n);
        append_u64(out, limit != 0 && n == limit ? 1ULL : 0ULL);
        return out;
    };
    return expect_arguments(args, 2).and_then([&](std::span<const Payload> a) {
        return decode_csp(a.front()).and_then([&](const WireCsp& w) {
            return decode_limit(a.back()).and_then([&](std::uint64_t limit) {
                return nimblecas::as_csp(w).and_then([&](const auto& c) { return nimblecas::solution_count(c, limit); }).transform([&](std::uint64_t n) { return encoded(n, limit); });
            });
        });
    });
}

[[nodiscard]] auto decode_count(std::span<const std::byte> bytes) -> Result<CountResult> {
    ByteReader in{bytes, cnt_magic};
    const std::uint64_t n = in.u64();
    const std::uint64_t capped = in.u64();
    in.require(capped <= 1);
    return in.finish(CountResult{.count = n, .exact = capped == 0});
}

// One task of the operation for each assignment of the first variables: the restricted problem, then `more`.
[[nodiscard]] auto prefix_graph(const TaskRegistry& reg, const WireCsp& w, std::size_t fixed_vars, std::string_view operation, const std::vector<Payload>& more)
    -> Result<TaskGraph> {
    if (fixed_vars == 0 || fixed_vars > w.domains.size()) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    TaskGraph graph;
    const auto add = [&](std::uint64_t i) {
        return nimblecas::prefix_assignment(w, fixed_vars, i)
            .and_then([&](const Assignment& prefix) { return nimblecas::restrict_prefix(w, std::span<const std::int64_t>(prefix)); })
            .and_then([](const WireCsp& restricted) { return encode_csp(restricted); })
            .and_then([&](Payload problem) {
                std::vector<Payload> args{std::move(problem)};
                args.append_range(more);
                return add_task(graph, reg, operation, std::move(args));
            });
    };
    return nimblecas::prefix_count(w, fixed_vars)
        .and_then([&](std::uint64_t total) {
            return total > max_prefix_tasks ? make_error<void>(MathError::overflow) : try_for_each(std::views::iota(std::uint64_t{0}, total), add);
        })
        .transform([&] { return std::move(graph); });
}

// Whether the values solve the problem.
[[nodiscard]] auto solves(const WireCsp& w, const Assignment& values) -> bool {
    const auto in_domain = [](const auto& pair) { return std::ranges::contains(std::get<0>(pair), std::get<1>(pair)); };
    const auto satisfied = [&](const nimblecas::WireConstraint& c) {
        const auto scope = c.scope | std::views::transform([&](std::size_t i) { return values[i]; }) | std::ranges::to<std::vector>();
        return nimblecas::holds(c, std::span<const std::int64_t>(scope));
    };
    return values.size() == w.domains.size() && std::ranges::all_of(std::views::zip(w.domains, values), in_domain) && std::ranges::all_of(w.constraints, satisfied);
}

}  // namespace

auto register_ops(TaskRegistry& reg) -> Result<void> {
    return reg.register_op(OpId{solve_op_id}, prefix_solve).and_then([&] { return reg.register_op(OpId{count_op_id}, prefix_count_shard); });
}

auto build_prefix_graph(const TaskRegistry& reg, const WireCsp& w, std::size_t fixed_vars)
    -> Result<TaskGraph> {
    return prefix_graph(reg, w, fixed_vars, solve_op_id, {});
}

auto build_count_graph(const TaskRegistry& reg, const WireCsp& w, std::size_t fixed_vars,
                       std::uint64_t per_shard_limit) -> Result<TaskGraph> {
    Payload limit;
    append_u64(limit, per_shard_limit);
    return prefix_graph(reg, w, fixed_vars, count_op_id, {limit});
}

auto solve_distributed(const WireCsp& w, std::size_t fixed_vars, Executor& exec)
    -> Result<std::optional<std::vector<std::int64_t>>> {
    using Solution = std::optional<Assignment>;
    // The results come in the order of the tasks, which is the lexicographic order of the prefixes: the first solution is
    // the first of all. It is checked against the whole problem, not the restricted one that a shard saw, so that a faulty
    // shard is an error and not a wrong answer. None at all is a complete answer: the prefixes cover everything.
    const auto checked = [&](const Payload& payload) {
        return decode_solution(payload).and_then([&](Solution s) { return !s || solves(w, *s) ? Result<Solution>{std::move(s)} : make_error<Solution>(MathError::undefined_value); });
    };
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return build_prefix_graph(reg, w, fixed_vars); }).and_then([&](const TaskGraph& graph) {
        return find_in_tasks(graph, exec, checked);
    });
}

auto count_distributed(const WireCsp& w, std::size_t fixed_vars, std::uint64_t per_shard_limit,
                       Executor& exec) -> Result<CountResult> {
    CountResult sum;
    const auto add = [&](const CountResult& part) {
        sum.exact = sum.exact && part.exact;
        return __builtin_add_overflow(sum.count, part.count, &sum.count) ? make_error<void>(MathError::overflow) : Result<void>{};
    };
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return build_count_graph(reg, w, fixed_vars, per_shard_limit); })
        .and_then([&](const TaskGraph& graph) { return run_tasks(graph, exec, [&](const Payload& payload) { return decode_count(payload).and_then(add); }); })
        .transform([&] { return sum; });
}

}  // namespace nimblecas::csp_dist
