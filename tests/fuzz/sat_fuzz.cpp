// Fuzz tests for nimblecas.sat (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the definition: all 2^n assignments are tried.

import std;
import nimblecas.core;
import nimblecas.sat;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Clause = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto literal(fuzz::Source& source, std::size_t vars) -> std::int64_t {
    const auto v = static_cast<std::int64_t>(source.below(vars)) + 1;
    return source.chance(0.5) ? v : -v;
}
// About 4.3 clauses of three literals for each variable is where both verdicts are common.
auto draw_formula(fuzz::Source& source) -> Cnf {
    const auto vars = static_cast<std::size_t>(1 + source.below(9));
    Cnf out{vars, {}};
    for (auto k = source.below(6 * vars + 2); k > 0; --k) {
        Clause clause;
        for (auto size = source.chance(0.01) ? 0 : 1 + source.below(4) % 3 + source.below(2); size > 0; --size) {
            clause.push_back(literal(source, vars));
        }
        out.clauses.push_back(clause);
    }
    return out;
}
auto smaller(const Cnf& cnf) -> std::vector<Cnf> {
    std::vector<Cnf> out;
    for (std::size_t k = 0; k < cnf.clauses.size(); ++k) {
        out.push_back(cnf);
        out.back().clauses.erase(out.back().clauses.begin() + static_cast<std::ptrdiff_t>(k));
    }
    return out;
}
auto formulas() -> fuzz::Domain<Cnf> { return {draw_formula, smaller}; }

auto satisfies(const Clause& clause, std::uint64_t assignment) -> bool {
    return std::ranges::any_of(clause, [assignment](std::int64_t lit) {
        const bool value = ((assignment >> (std::abs(lit) - 1)) & 1U) == 1;
        return value == (lit > 0);
    });
}
auto satisfies(const Cnf& cnf, std::uint64_t assignment) -> bool {
    return std::ranges::all_of(cnf.clauses, [&](const Clause& c) { return satisfies(c, assignment); });
}
auto satisfiable(const Cnf& cnf) -> bool {
    return std::ranges::any_of(std::views::iota(std::uint64_t{0}, std::uint64_t{1} << cnf.num_vars),
                               [&](std::uint64_t a) { return satisfies(cnf, a); });
}
auto model_of(std::uint64_t bits, std::size_t n) -> std::vector<bool> {
    std::vector<bool> out;
    for (; out.size() < n; bits >>= 1) {
        out.push_back((bits & 1) == 1);
    }
    return out;
}
auto bits_of(const std::vector<bool>& model) -> std::uint64_t {
    std::uint64_t bits = 0;
    for (const bool value : model | std::views::reverse) {
        bits = 2 * bits + (value ? 1 : 0);
    }
    return bits;
}

// A verdict that is given is right. `unknown` is allowed when `may_give_up`.
template <class Answer>
auto honest(const Cnf& cnf, const Result<Answer>& r, bool may_give_up) -> fuzz::Verdict {
    if (!r) {
        return "refused a valid formula";
    }
    switch (r->verdict) {
        case SatVerdict::satisfiable:
            return holds(r->model.size() == cnf.num_vars && satisfies(cnf, bits_of(r->model)),
                         "the model does not satisfy the formula");
        case SatVerdict::unsatisfiable:
            return holds(r->model.empty() && !satisfiable(cnf), "claims unsatisfiable");
        default: return holds(may_give_up && r->model.empty(), "gave up");
    }
}

auto dpll_decides(const Cnf& cnf) -> fuzz::Verdict { return honest(cnf, dpll(cnf), false); }
auto cdcl_decides(const Cnf& cnf) -> fuzz::Verdict { return honest(cnf, cdcl(cnf, 1'000'000), false); }
auto cdcl_with_budget(const Cnf& cnf, std::int64_t budget) -> fuzz::Verdict {
    return honest(cnf, cdcl(cnf, static_cast<std::uint64_t>(budget)), true);
}
auto searched(const Cnf& cnf, const Result<SatResult>& r) -> fuzz::Verdict {
    return r && r->verdict == SatVerdict::unsatisfiable ? "a local search cannot prove this"
                                                        : honest(cnf, r, true);
}
auto walks(const Cnf& cnf, std::int64_t flips, double noise, std::uint64_t seed) -> fuzz::Verdict {
    const auto r = walksat(cnf, static_cast<std::uint64_t>(flips), noise, seed);
    return noise >= 0.0 && noise <= 1.0 ? searched(cnf, r)
                                        : holds(!r && r == std::unexpected(MathError::domain_error), "noise");
}
auto climbs(const Cnf& cnf, std::int64_t flips, std::uint64_t seed) -> fuzz::Verdict {
    return searched(cnf, gsat(cnf, static_cast<std::uint64_t>(flips), 3, seed));
}
// Workers 2 and 3 are local searches with a large fixed budget, which they spend in full when
// there is no model. The checks of walksat and gsat cover that case with small budgets.
auto useful_workers(const Cnf& cnf, std::int64_t workers) -> std::size_t {
    const auto n = static_cast<std::size_t>(workers);
    return satisfiable(cnf) ? n : std::min<std::size_t>(n, 2);
}
auto portfolio(const Cnf& cnf, std::int64_t workers, std::uint64_t seed) -> fuzz::Verdict {
    return honest(cnf, solve_portfolio(cnf, seed, useful_workers(cnf, workers)), false);
}
auto shards(const Cnf& cnf, std::int64_t workers, std::uint64_t seed) -> fuzz::Verdict {
    const std::size_t n = useful_workers(cnf, workers);
    for (std::size_t k = 0; k < n; ++k) {
        if (auto verdict = honest(cnf, solve_shard(cnf, k, n, seed), true)) {
            return verdict;
        }
    }
    return holds(!solve_shard(cnf, n, n, seed), "accepted a shard out of range");
}
auto verification(const Cnf& cnf, std::int64_t bits) -> fuzz::Verdict {
    const auto model = model_of(static_cast<std::uint64_t>(bits), cnf.num_vars);
    return holds(verify_assignment(cnf, model) == satisfies(cnf, bits_of(model)),
                 "differs from the definition");
}

// `cnf` with one unit clause for each assumption.
auto with(Cnf cnf, const Clause& assumptions) -> Cnf {
    for (const std::int64_t lit : assumptions) {
        cnf.clauses.push_back({lit});
    }
    return cnf;
}
// Adds the clauses one part at a time and solves in between, each time under other assumptions.
// Whatever the solver keeps from earlier calls must not change an answer.
auto incremental(const Cnf& cnf, std::uint64_t seed, std::int64_t budget) -> fuzz::Verdict {
    fuzz::Source source(seed);
    IncrementalSat solver;
    while (solver.num_vars() < cnf.num_vars) {
        solver.new_variable();
    }
    Cnf so_far{cnf.num_vars, {}};
    for (std::size_t round = 0; round < 6; ++round) {
        for (const auto& clause : cnf.clauses | std::views::drop(so_far.clauses.size()) |
                                      std::views::take(1 + cnf.clauses.size() / 5)) {
            if (!solver.add_clause(clause)) {
                return "refused a valid clause";
            }
            so_far.clauses.push_back(clause);
        }
        Clause assumptions;
        for (auto k = source.below(5); k > 0; --k) {
            assumptions.push_back(literal(source, cnf.num_vars));
        }
        const bool limited = source.chance(0.3);
        const auto limit = limited ? static_cast<std::uint64_t>(budget) : 1'000'000;
        const auto r = solver.solve(assumptions, limit);
        if (auto verdict = honest(with(so_far, assumptions), r, limited)) {
            return verdict;
        }
        if (r->conflicts > limit) {
            return "exceeded the budget";
        }
        if (r->verdict == SatVerdict::unsatisfiable) {
            const bool taken_from_assumptions = std::ranges::all_of(
                r->core, [&](std::int64_t l) { return std::ranges::contains(assumptions, l); });
            if (!taken_from_assumptions || satisfiable(with(so_far, r->core))) {
                return "not a core";
            }
        }
    }
    return fuzz::pass();
}
auto malformed(const Cnf& cnf, std::int64_t beyond) -> fuzz::Verdict {
    const std::int64_t n = static_cast<std::int64_t>(cnf.num_vars);
    for (const std::int64_t bad : {std::int64_t{0}, n + beyond, -n - beyond,
                                   std::numeric_limits<std::int64_t>::min()}) {
        const Cnf broken = with(cnf, {bad});
        for (const auto& r : {dpll(broken), cdcl(broken, 10), walksat(broken, 10, 0.5, 1),
                              gsat(broken, 10, 1, 1), solve_portfolio(broken, 1, 2)}) {
            if (r || r.error() != MathError::domain_error) {
                return "accepted a bad literal";
            }
        }
        IncrementalSat solver(cnf.num_vars);
        const Clause clause{bad};
        if (solver.add_clause(clause) || solver.solve(clause, 10) || !solver.solve({}, 10)) {
            return "IncrementalSat: a bad literal is accepted or does damage";
        }
    }
    return fuzz::pass();
}

}  // namespace

template <>
struct std::formatter<Cnf> : std::formatter<std::string> {
    template <class Context>
    auto format(const Cnf& cnf, Context& context) const {
        return std::formatter<std::string>::format(
            std::format("Cnf{{{}, {}}}", cnf.num_vars, fuzz::show(cnf.clauses)), context);
    }
};

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.sat", 1500)
        .function("dpll", dpll_decides, formulas())
        .function("cdcl", cdcl_decides, formulas())
        .law("cdcl within a budget", cdcl_with_budget, formulas(), integers(0, 12))
        .function("walksat", walks, formulas(), integers(0, 100),
                  fuzz::mixed(fuzz::reals(0.0, 1.0), fuzz::any_real(), 0.2), seeds)
        .function("gsat", climbs, formulas(), integers(0, 100), seeds)
        .function("solve_portfolio", portfolio, formulas(), integers(1, 5), seeds)
        .function("solve_shard", shards, formulas(), integers(1, 5), seeds)
        .function("verify_assignment", verification, formulas(), integers(0, 511))
        .law("IncrementalSat: add_clause, new_variable, num_vars, solve", incremental, formulas(),
             seeds, integers(0, 8))
        .law("malformed formulas", malformed, formulas(), integers(1, 1000))
        .run();
}
