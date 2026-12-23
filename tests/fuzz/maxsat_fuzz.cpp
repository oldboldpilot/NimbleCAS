// Fuzz tests for nimblecas.maxsat (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the definition: the cost of every one of the 2^n assignments.

import std;
import nimblecas.core;
import nimblecas.maxsat;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Literals = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

constexpr std::size_t kMaxVars = 9;

auto literal(fuzz::Source& source, std::size_t vars) -> std::int64_t {
    const auto v = static_cast<std::int64_t>(source.below(vars)) + 1;
    return source.chance(0.5) ? v : -v;
}
auto clause(fuzz::Source& source, std::size_t vars) -> Literals {
    Literals out;
    const auto size = source.chance(0.02) ? 0 : 1 + source.below(4);
    for (std::uint64_t k = 0; k < size; ++k) {
        out.push_back(literal(source, vars));
    }
    return out;
}
auto draw_instance(fuzz::Source& source) -> MaxSatInstance {
    const auto vars = static_cast<std::size_t>(1 + source.below(kMaxVars));
    MaxSatInstance out{vars, {}, {}};
    for (auto k = source.below(3 * vars); k > 0; --k) {
        out.hard.push_back(clause(source, vars));
    }
    // Equal weights, small ones, or powers of two up to the largest that cannot overflow.
    const auto kind = source.below(3);
    for (auto k = source.below(4 * vars); k > 0; --k) {
        const auto weight = kind == 0   ? 1
                            : kind == 1 ? 1 + static_cast<std::int64_t>(source.below(20))
                                        : std::int64_t{1} << source.below(57);
        out.soft.push_back({clause(source, vars), weight});
    }
    return out;
}
auto smaller(const MaxSatInstance& instance) -> std::vector<MaxSatInstance> {
    std::vector<MaxSatInstance> out;
    for (std::size_t k = 0; k < instance.hard.size(); ++k) {
        out.push_back(instance);
        out.back().hard.erase(out.back().hard.begin() + static_cast<std::ptrdiff_t>(k));
    }
    for (std::size_t k = 0; k < instance.soft.size(); ++k) {
        out.push_back(instance);
        out.back().soft.erase(out.back().soft.begin() + static_cast<std::ptrdiff_t>(k));
    }
    return out;
}
auto instances() -> fuzz::Domain<MaxSatInstance> { return {draw_instance, smaller}; }

auto satisfied(const Literals& literals, std::uint64_t assignment) -> bool {
    return std::ranges::any_of(literals, [assignment](std::int64_t lit) {
        const bool value = ((assignment >> (std::abs(lit) - 1)) & 1U) == 1;
        return value == (lit > 0);
    });
}
auto cost(const MaxSatInstance& instance, std::uint64_t assignment) -> std::optional<std::int64_t> {
    if (!std::ranges::all_of(instance.hard, [&](const auto& c) { return satisfied(c, assignment); })) {
        return std::nullopt;
    }
    std::int64_t sum = 0;
    for (const auto& soft : instance.soft) {
        sum += satisfied(soft.literals, assignment) ? 0 : soft.weight;
    }
    return sum;
}
auto least_cost(const MaxSatInstance& instance) -> std::optional<std::int64_t> {
    std::optional<std::int64_t> best;
    for (std::uint64_t a = 0; a < std::uint64_t{1} << instance.num_vars; ++a) {
        if (const auto c = cost(instance, a); c && (!best || *c < *best)) {
            best = c;
        }
    }
    return best;
}
auto as_bits(const std::vector<bool>& model) -> std::uint64_t {
    std::uint64_t bits = 0;
    for (const bool value : model | std::views::reverse) {
        bits = 2 * bits + (value ? 1 : 0);
    }
    return bits;
}

// What every result must satisfy, whatever its verdict.
auto honest(const MaxSatInstance& instance, const Result<MaxSatResult>& result) -> fuzz::Verdict {
    if (!result) {
        return "refused a valid instance";
    }
    const auto best = least_cost(instance);
    switch (result->verdict) {
        case MaxSatVerdict::infeasible:
            return holds(!best && result->model.empty(), "claims infeasible, but there is a model");
        case MaxSatVerdict::unknown:
            return holds(result->model.empty() && (!best || result->lower_bound <= *best),
                         "the lower bound is above the optimum");
        default: break;
    }
    if (result->model.size() != instance.num_vars ||
        cost(instance, as_bits(result->model)) != result->cost) {
        return "the model does not have the cost reported";
    }
    if (result->verdict == MaxSatVerdict::optimal) {
        return holds(best == result->cost && result->lower_bound == result->cost, "not the optimum");
    }
    return holds(result->lower_bound <= *best && result->lower_bound < result->cost,
                 "the bounds do not enclose the optimum");
}
auto decided(const Result<MaxSatResult>& result) -> bool {
    return result && (result->verdict == MaxSatVerdict::optimal ||
                      result->verdict == MaxSatVerdict::infeasible);
}

template <class Solve>
auto exact(Solve solve) {
    return [solve](const MaxSatInstance& instance) -> fuzz::Verdict {
        const auto result = solve(instance, 10'000'000);
        return decided(result) ? honest(instance, result) : "no verdict within a large budget";
    };
}
template <class Solve>
auto bounded(Solve solve) {
    return [solve](const MaxSatInstance& instance, std::int64_t budget) {
        return honest(instance, solve(instance, static_cast<std::uint64_t>(budget)));
    };
}
constexpr auto core_guided = [](const auto& i, std::uint64_t b) { return maxsat_core_guided(i, b); };
constexpr auto linear = [](const auto& i, std::uint64_t b) { return maxsat_linear_search(i, b); };
constexpr auto branching = [](const auto& i, std::uint64_t b) { return maxsat_branch_and_bound(i, b); };
constexpr auto local = [](const auto& i, std::uint64_t b) { return maxsat_local_search(i, b, 42 + b); };

auto cost_is_the_definition(const MaxSatInstance& instance, std::int64_t bits) -> fuzz::Verdict {
    std::vector<bool> model;
    for (std::size_t v = 0; v < instance.num_vars; ++v) {
        model.push_back((bits & 1) == 1);
        bits >>= 1;
    }
    const auto expected = cost(instance, as_bits(model));
    const auto actual = maxsat_cost(instance, model);
    return holds(expected ? actual == *expected : !actual && actual == std::unexpected(MathError::domain_error),
                 "differs from the definition");
}
auto wcnf_round_trip(const MaxSatInstance& instance) -> fuzz::Verdict {
    const auto text = to_wcnf(instance);
    const auto back = text ? parse_wcnf(*text) : make_error<MaxSatInstance>(text.error());
    return holds(back && back->num_vars == instance.num_vars && back->hard == instance.hard &&
                     std::ranges::equal(back->soft, instance.soft,
                                        [](const SoftClause& a, const SoftClause& b) {
                                            return a.literals == b.literals && a.weight == b.weight;
                                        }),
                 "parse_wcnf(to_wcnf(x)) != x");
}
auto any_text(const std::string& text) -> fuzz::Verdict {
    const auto parsed = parse_wcnf(text);
    return holds(parsed || parsed == std::unexpected(MathError::syntax_error), "an unexpected error");
}

}  // namespace

template <>
struct std::formatter<MaxSatInstance> : std::formatter<std::string> {
    template <class Context>
    auto format(const MaxSatInstance& instance, Context& context) const {
        auto text = to_wcnf(instance).value_or("(invalid)");
        std::ranges::replace(text, '\n', ';');
        return std::formatter<std::string>::format(text, context);
    }
};

auto main() -> int {
    using fuzz::integers;
    return fuzz::Suite("fuzz: nimblecas.maxsat", 1500)
        .function("maxsat_core_guided", exact(core_guided), instances())
        .function("maxsat_linear_search", exact(linear), instances())
        .function("maxsat_branch_and_bound", exact(branching), instances())
        .law("maxsat_core_guided within a budget", bounded(core_guided), instances(), integers(0, 12))
        .law("maxsat_linear_search within a budget", bounded(linear), instances(), integers(0, 12))
        .law("maxsat_branch_and_bound within a budget", bounded(branching), instances(), integers(0, 60))
        .function("maxsat_local_search", bounded(local), instances(), integers(0, 300))
        .function("maxsat_cost", cost_is_the_definition, instances(), integers(0, 511))
        .function("to_wcnf", wcnf_round_trip, instances())
        .function("parse_wcnf", any_text, fuzz::any_string(40))
        .run();
}
