// The implementation of nimblecas.logic_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.logic_dist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.logic;
import nimblecas.logic_parser;
import nimblecas.taskdag;
import nimblecas.byte_stream;
import nimblecas.task_batches;

namespace nimblecas::logic_dist {

namespace {

using nimblecas::atom_of;
using nimblecas::compound_of;
using nimblecas::int_of;
using nimblecas::is_atom;
using nimblecas::is_compound;
using nimblecas::is_int;
using nimblecas::is_var;
using nimblecas::var_of;

// --- Writing ---

// A number as a Prolog integer. In practice the budget of steps keeps the generations far below the limit.
[[nodiscard]] auto encode_number(std::uint64_t n) -> Result<Term> {
    return std::in_range<std::int64_t>(n) ? Result<Term>{make_int(static_cast<std::int64_t>(n))} : make_error<Term>(MathError::overflow);
}

// v(Name, Generation), a(Name), i(Value) or c(Functor, [Arguments]).
[[nodiscard]] auto encode_term(const Term& t) -> Result<Term> {
    if (is_var(t)) {
        const VarNode& v = var_of(t);
        return encode_number(v.generation).transform([&](const Term& generation) { return make_compound("v", {make_atom(v.name), generation}); });
    }
    if (is_atom(t)) {
        return make_compound("a", {make_atom(atom_of(t).name)});
    }
    if (is_int(t)) {
        return make_compound("i", {make_int(int_of(t).value)});
    }
    const CompoundNode& c = compound_of(t);
    return try_transform(c.args, encode_term).transform([&](std::vector<Term> args) { return make_compound("c", {make_atom(c.functor), make_list(std::move(args))}); });
}

[[nodiscard]] auto encode_terms(const std::vector<Term>& terms) -> Result<Term> {
    return try_transform(terms, encode_term).transform([](std::vector<Term> encoded) { return make_list(std::move(encoded)); });
}

[[nodiscard]] auto encode_clause(const Clause& clause) -> Result<Term> {
    return zip_results(encode_term(clause.head), encode_terms(clause.body)).transform(unpacked([](const Term& head, const Term& body) { return make_compound("cl", {head, body}); }));
}

[[nodiscard]] auto to_payload(const Term& document) -> Payload {
    Payload out;
    append_text(out, logic_parser::to_source(document));
    return out;
}

// --- Reading. What this module did not write is a syntax_error: there is no lenient reading of it ---

using Arguments = std::reference_wrapper<const std::vector<Term>>;

// The arguments of t, if it is a compound term with this functor and so many arguments. They live as long as t.
[[nodiscard]] auto arguments_of(const Term& t, std::string_view functor, std::size_t arity) -> Result<Arguments> {
    const bool fits = is_compound(t) && compound_of(t).functor == functor && compound_of(t).args.size() == arity;
    return fits ? Result<Arguments>{std::cref(compound_of(t).args)} : make_error<Arguments>(MathError::syntax_error);
}

[[nodiscard]] auto decode_name(const Term& t) -> Result<std::string> { return is_atom(t) ? Result<std::string>{atom_of(t).name} : make_error<std::string>(MathError::syntax_error); }
[[nodiscard]] auto decode_number(const Term& t) -> Result<std::uint64_t> {
    return is_int(t) && int_of(t).value >= 0 ? Result<std::uint64_t>{static_cast<std::uint64_t>(int_of(t).value)} : make_error<std::uint64_t>(MathError::syntax_error);
}

// The items of a list, which has to end with [].
[[nodiscard]] auto items_of(const Term& t) -> Result<std::vector<Term>> {
    std::vector<Term> out;
    Term rest = t;
    while (is_compound(rest) && compound_of(rest).functor == "." && compound_of(rest).args.size() == 2) {
        out.push_back(compound_of(rest).args.front());
        rest = Term{compound_of(rest).args.back()};
    }
    return is_atom(rest) && atom_of(rest).name == "[]" ? Result<std::vector<Term>>{std::move(out)} : make_error<std::vector<Term>>(MathError::syntax_error);
}

// The items of a list, each through f, which returns a result.
template <typename F>
[[nodiscard]] auto decode_items(const Term& list, const F& f) -> Result<std::vector<typename std::invoke_result_t<const F&, const Term&>::value_type>> {
    return items_of(list).and_then([&](const std::vector<Term>& items) { return try_transform(items, f); });
}

[[nodiscard]] auto decode_term(const Term& t) -> Result<Term> {
    if (!is_compound(t)) {
        return make_error<Term>(MathError::syntax_error);
    }
    const CompoundNode& c = compound_of(t);
    if (c.functor == "v" && c.args.size() == 2) {
        return zip_results(decode_name(c.args.front()), decode_number(c.args.back())).transform(unpacked([](const std::string& name, std::uint64_t generation) { return make_var(name, generation); }));
    }
    if (c.functor == "a" && c.args.size() == 1) {
        return decode_name(c.args.front()).transform([](const std::string& name) { return make_atom(name); });
    }
    if (c.functor == "i" && c.args.size() == 1 && is_int(c.args.front())) {
        return make_int(int_of(c.args.front()).value);
    }
    if (c.functor != "c" || c.args.size() != 2) {
        return make_error<Term>(MathError::syntax_error);
    }
    return zip_results(decode_name(c.args.front()), decode_items(c.args.back(), decode_term)).and_then(unpacked([](const std::string& functor, std::vector<Term> args) {
        // make_compound makes an atom of a compound term without arguments, so none was written.
        return args.empty() ? make_error<Term>(MathError::syntax_error) : Result<Term>{make_compound(functor, std::move(args))};
    }));
}

[[nodiscard]] auto decode_clause(const Term& t) -> Result<Clause> {
    return arguments_of(t, "cl", 2).and_then([](const std::vector<Term>& parts) {
        return zip_results(decode_term(parts.front()), decode_items(parts.back(), decode_term)).transform(unpacked([](const Term& head, std::vector<Term> body) {
            return Clause{.head = head, .body = std::move(body)};
        }));
    });
}

[[nodiscard]] auto parse_payload(std::span<const std::byte> bytes) -> Result<Term> {
    const auto text = bytes | std::views::transform([](std::byte b) { return static_cast<char>(b); }) | std::ranges::to<std::string>();
    return logic_parser::parse_term(text);
}

}  // namespace

auto encode_shard(const Shard& shard) -> Result<Payload> {
    // Checked here: a shard that can only fail at the worker would report it from the wrong place.
    if (shard.goals.empty()) {
        return make_error<Payload>(MathError::domain_error);
    }
    return zip_results(encode_number(shard.clause_index), encode_number(shard.max_solutions), encode_terms(shard.goals), try_transform(shard.program, encode_clause))
        .transform(unpacked([](const Term& index, const Term& most, const Term& goals, std::vector<Term> clauses) {
            return to_payload(make_compound("shard", {index, most, goals, make_list(std::move(clauses))}));
        }));
}

auto decode_shard(std::span<const std::byte> bytes) -> Result<Shard> {
    return parse_payload(bytes).and_then([](const Term& document) {
        return arguments_of(document, "shard", 4).and_then([](const std::vector<Term>& parts) {
            Shard out;
            return decode_number(parts[0])
                .transform([&](std::uint64_t index) { out.clause_index = static_cast<std::size_t>(index); })
                .and_then([&] { return decode_number(parts[1]).transform(assign_to(out.max_solutions)); })
                .and_then([&] { return decode_items(parts[2], decode_term).transform(assign_to(out.goals)); })
                .and_then([&] { return decode_items(parts[3], decode_clause).transform(assign_to(out.program)); })
                .transform([&] { return std::move(out); });
        });
    });
}

auto encode_answers(const std::vector<Substitution>& answers) -> Result<Payload> {
    const auto encode_binding = [](const auto& binding) {
        const auto& [key, value] = binding;
        return zip_results(encode_number(key.generation), encode_term(value)).transform(unpacked([&](const Term& generation, const Term& term) {
            return make_compound("bnd", {make_atom(key.name), generation, term});
        }));
    };
    return try_transform(answers, [&](const Substitution& s) {
        return try_transform(s, encode_binding).transform([](std::vector<Term> bindings) { return make_compound("sub", {make_list(std::move(bindings))}); });
    }).transform([](std::vector<Term> all) { return to_payload(make_compound("answers", {make_list(std::move(all))})); });
}

auto decode_answers(std::span<const std::byte> bytes) -> Result<std::vector<Substitution>> {
    using Binding = Substitution::value_type;
    const auto decode_binding = [](const Term& t) {
        return arguments_of(t, "bnd", 3).and_then([](const std::vector<Term>& parts) {
            return zip_results(decode_name(parts[0]), decode_number(parts[1]), decode_term(parts[2])).transform(unpacked([](const std::string& name, std::uint64_t generation, const Term& value) {
                return Binding{VarKey{.name = name, .generation = generation}, value};
            }));
        });
    };
    const auto decode_answer = [&](const Term& t) {
        return arguments_of(t, "sub", 1).and_then([&](const std::vector<Term>& parts) { return decode_items(parts.front(), decode_binding); }).transform([](std::vector<Binding> bindings) {
            return Substitution{std::move(bindings)};
        });
    };
    return parse_payload(bytes).and_then([&](const Term& document) {
        return arguments_of(document, "answers", 1).and_then([&](const std::vector<Term>& parts) { return decode_items(parts.front(), decode_answer); });
    });
}

auto register_ops(TaskRegistry& reg) -> Result<void> {
    // Decodes, solves the one branch and encodes the answers. An error of the branch itself, such as a floundering negation or an
    // exhausted budget, travels back as it is: the coordinator can tell it from a shard that never arrived.
    return reg.register_op(OpId(shard_op_id), [](std::span<const Payload> args) -> Result<Payload> {
        return expect_arguments(args, 1)
            .and_then([](std::span<const Payload> a) { return decode_shard(a.front()); })
            .and_then([](const Shard& s) { return solve_clause_branch(s.program, s.goals, s.clause_index, s.max_solutions); })
            .and_then(encode_answers);
    });
}

auto is_distributable(const Program& program, const std::vector<Term>& goals) -> bool {
    // solve_or_parallel decides this for the case with shared memory. Asking it keeps one answer rather than two that can
    // differ. An error is a query that is malformed or unsound, which is none to distribute.
    return !goals.empty() && solve_or_parallel(program, goals, 1).has_value();
}

auto build_shard_graph(const TaskRegistry& reg, const Program& program,
                       const std::vector<Term>& goals, std::uint64_t max_solutions)
    -> Result<TaskGraph> {
    if (goals.empty()) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    // The branches of the clauses do not depend on each other, so the graph has one level.
    TaskGraph graph;
    return try_for_each(std::views::iota(std::size_t{0}, program.size()), [&](std::size_t i) {
        return encode_shard(Shard{.program = program, .goals = goals, .clause_index = i, .max_solutions = max_solutions}).and_then([&](Payload shard) {
            return add_task(graph, reg, shard_op_id, {std::move(shard)});
        });
    }).transform([&] { return std::move(graph); });
}

auto solve_distributed(const Program& program, const std::vector<Term>& goals,
                       std::uint64_t max_solutions, Executor& exec)
    -> Result<std::vector<Substitution>> {
    if (!is_distributable(program, goals)) {
        // A query with a cut, a change of the database or a leading builtin has answers, only not by this way.
        return solve(program, goals, max_solutions);
    }
    // The answers in the order of the clauses. Once there are enough, later shards do not count, not even with an error: the serial
    // resolution would never have come to their clauses. `true` ends the reading.
    std::vector<Substitution> out;
    const auto is_enough = [&] { return max_solutions != 0 && out.size() >= max_solutions; };
    const auto collect = [&](const Payload& payload) {
        return decode_answers(payload).transform([&](std::vector<Substitution> answers) {
            for (Substitution& s : answers) {
                if (!is_enough()) {
                    out.push_back(std::move(s));
                }
            }
            return is_enough() ? std::optional{true} : std::nullopt;
        });
    };
    return with_operations(register_ops, [&](const TaskRegistry& reg) { return build_shard_graph(reg, program, goals, max_solutions); })
        .and_then([&](const TaskGraph& graph) { return find_in_tasks(graph, exec, collect); })
        .transform([&](const auto&) { return std::move(out); });
}

}  // namespace nimblecas::logic_dist
