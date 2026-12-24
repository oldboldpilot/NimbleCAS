// The incremental CDCL solver of nimblecas.sat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sat;

import std;
import nimblecas.core;
import nimblecas.parallel;

namespace nimblecas {

namespace {

constexpr auto negated(std::size_t lit) -> std::size_t { return lit ^ 1U; }
constexpr auto variable(std::size_t lit) -> std::size_t { return lit / 2; }

// The caller has checked that the literal names an existing variable.
constexpr auto encoded(std::int64_t lit) -> std::size_t {
    return lit > 0 ? 2 * static_cast<std::size_t>(lit - 1) : 2 * static_cast<std::size_t>(-lit - 1) + 1;
}
constexpr auto decoded(std::size_t lit) -> std::int64_t {
    const auto name = static_cast<std::int64_t>(variable(lit)) + 1;
    return lit % 2 == 0 ? name : -name;
}

constexpr double kActivityLimit = 1e100;
constexpr double kActivityDecay = 0.95;
constexpr std::uint64_t kFirstRestart = 100;

}  // namespace

IncrementalSat::IncrementalSat(std::size_t num_vars) {
    for (std::size_t v = 0; v < num_vars; ++v) {
        new_variable();
    }
}

auto IncrementalSat::new_variable() -> std::int64_t {
    order_.emplace(0.0, value_.size());
    value_.push_back(0);
    phase_.push_back(false);
    assigned_at_.push_back(0);
    reasons_.emplace_back();
    activity_.push_back(0.0);
    watches_.resize(2 * value_.size());
    return static_cast<std::int64_t>(value_.size());
}

auto IncrementalSat::valid(std::span<const std::int64_t> literals) const -> bool {
    const auto n = static_cast<std::int64_t>(value_.size());
    return std::ranges::all_of(literals, [n](std::int64_t l) { return l != 0 && l >= -n && l <= n; });
}

auto IncrementalSat::truth(Lit lit) const -> int {
    const int v = value_[variable(lit)];
    return lit % 2 == 0 ? v : -v;
}

auto IncrementalSat::assign(Lit lit, std::optional<ClauseId> reason) -> void {
    const std::size_t v = variable(lit);
    value_[v] = lit % 2 == 0 ? 1 : -1;
    assigned_at_[v] = level();
    reasons_[v] = reason;
    trail_.push_back(lit);
}

auto IncrementalSat::attach(std::vector<Lit> clause) -> ClauseId {
    const ClauseId id = clauses_.size();
    watches_[clause.front()].push_back(id);
    watches_[clause[1]].push_back(id);
    clauses_.push_back(std::move(clause));
    return id;
}

auto IncrementalSat::add_clause(std::span<const std::int64_t> clause) -> Result<void> {
    if (!valid(clause)) {
        return make_error<void>(MathError::domain_error);
    }
    auto lits = clause | std::views::transform(encoded) | std::ranges::to<std::vector>();
    std::ranges::sort(lits);
    lits.erase(std::ranges::unique(lits).begin(), lits.end());
    // Between calls only facts are assigned, so a true literal settles the clause for good. The
    // two literals of a variable are neighbours in the encoding.
    const bool tautology =
        std::ranges::adjacent_find(lits, [](Lit a, Lit b) { return b == negated(a); }) != lits.end();
    if (tautology || std::ranges::any_of(lits, [this](Lit l) { return truth(l) > 0; })) {
        return {};
    }
    std::erase_if(lits, [this](Lit l) { return truth(l) < 0; });
    if (lits.empty()) {
        consistent_ = false;
    } else if (lits.size() == 1) {
        assign(lits.front(), std::nullopt);
    } else {
        attach(std::move(lits));
    }
    return {};
}

auto IncrementalSat::propagate() -> std::optional<ClauseId> {
    std::optional<ClauseId> conflict;
    while (propagated_ < trail_.size() && !conflict) {
        const Lit falsified = negated(trail_[propagated_]);
        ++propagated_;
        std::vector<ClauseId> kept;
        for (const ClauseId id : std::exchange(watches_[falsified], {})) {
            auto& clause = clauses_[id];
            if (clause.front() == falsified) {
                std::swap(clause.front(), clause[1]);
            }
            if (conflict || truth(clause.front()) > 0) {
                kept.push_back(id);
                continue;
            }
            auto rest = clause | std::views::drop(2);
            const auto other = std::ranges::find_if(rest, [this](Lit l) { return truth(l) >= 0; });
            if (other != rest.end()) {
                std::swap(clause[1], *other);
                watches_[clause[1]].push_back(id);
                continue;
            }
            kept.push_back(id);
            if (truth(clause.front()) < 0) {
                conflict = id;
            } else {
                assign(clause.front(), id);
            }
        }
        watches_[falsified] = std::move(kept);
    }
    return conflict;
}

auto IncrementalSat::bump(std::size_t v) -> void {
    activity_[v] += increment_;
    if (activity_[v] > kActivityLimit) {
        increment_ /= kActivityLimit;
        order_ = {};
        for (auto&& [index, activity] : std::views::enumerate(activity_)) {
            activity /= kActivityLimit;
            order_.emplace(activity, static_cast<std::size_t>(index));
        }
    } else {
        order_.emplace(activity_[v], v);
    }
}

// The first unique implication point: resolves the conflict with the reasons of the literals of
// this level, latest first, until one of them is left. That one comes first in the result, and
// a literal of the highest other level second.
auto IncrementalSat::analyze(ClauseId conflict) -> std::vector<Lit> {
    std::vector<bool> seen(value_.size(), false);
    std::vector<Lit> learnt{0};
    std::size_t open = 0;
    const auto take = [&](ClauseId id) {
        for (const Lit lit : clauses_[id]) {
            const std::size_t v = variable(lit);
            if (seen[v] || assigned_at_[v] == 0 || truth(lit) > 0) {
                continue;
            }
            seen[v] = true;
            bump(v);
            if (assigned_at_[v] == level()) {
                ++open;
            } else {
                learnt.push_back(lit);
            }
        }
    };
    take(conflict);
    for (const Lit lit : trail_ | std::views::reverse) {
        const std::size_t v = variable(lit);
        if (!seen[v] || assigned_at_[v] != level()) {
            continue;
        }
        if (--open == 0) {
            learnt.front() = negated(lit);
            break;
        }
        // Only a decision has no reason, and it is the last open literal of its level.
        if (reasons_[v]) {
            take(*reasons_[v]);
        }
    }
    if (learnt.size() > 2) {
        const auto deepest = std::ranges::max_element(
            learnt | std::views::drop(1), {}, [this](Lit l) { return assigned_at_[variable(l)]; });
        std::swap(learnt[1], *deepest);
    }
    increment_ /= kActivityDecay;
    return learnt;
}

auto IncrementalSat::learn(std::vector<Lit> clause) -> void {
    const Lit asserted = clause.front();
    if (clause.size() == 1) {
        backtrack(0);
        assign(asserted, std::nullopt);
        return;
    }
    backtrack(assigned_at_[variable(clause[1])]);
    assign(asserted, attach(std::move(clause)));
}

auto IncrementalSat::backtrack(std::size_t to_level) -> void {
    if (level() <= to_level) {
        return;
    }
    const std::size_t kept = level_starts_[to_level];
    for (const Lit lit : trail_ | std::views::drop(kept)) {
        const std::size_t v = variable(lit);
        phase_[v] = value_[v] > 0;
        value_[v] = 0;
        order_.emplace(activity_[v], v);
    }
    trail_.resize(kept);
    level_starts_.resize(to_level);
    propagated_ = kept;
}

auto IncrementalSat::next_variable() -> std::optional<std::size_t> {
    while (!order_.empty()) {
        const auto [activity, v] = order_.top();
        order_.pop();
        // An entry with an old activity has a newer one in the queue.
        if (value_[v] == 0 && activity == activity_[v]) {
            return v;
        }
    }
    return std::nullopt;
}

// The assumptions that made `failed`, itself an assumption, false.
auto IncrementalSat::final_core(Lit failed) const -> std::vector<std::int64_t> {
    std::vector<std::int64_t> core{decoded(failed)};
    std::vector<bool> seen(value_.size(), false);
    seen[variable(failed)] = true;
    for (const Lit lit : trail_ | std::views::reverse) {
        const std::size_t v = variable(lit);
        if (!seen[v] || assigned_at_[v] == 0) {
            continue;
        }
        if (!reasons_[v]) {
            core.push_back(decoded(lit));
            continue;
        }
        for (const Lit cause : clauses_[*reasons_[v]]) {
            seen[variable(cause)] = true;
        }
    }
    return core;
}

auto IncrementalSat::solve(std::span<const std::int64_t> assumptions, std::uint64_t max_conflicts)
    -> Result<AssumptionResult> {
    if (!valid(assumptions)) {
        return make_error<AssumptionResult>(MathError::domain_error);
    }
    const auto assumed = assumptions | std::views::transform(encoded) | std::ranges::to<std::vector>();
    std::uint64_t conflicts = 0;
    const auto finish = [&](SatVerdict verdict, std::vector<bool> model,
                            std::vector<std::int64_t> core) {
        backtrack(0);
        return AssumptionResult{verdict, std::move(model), std::move(core), conflicts};
    };
    std::uint64_t restart_length = kFirstRestart;
    std::uint64_t restart_at = kFirstRestart;
    while (consistent_) {
        if (const auto conflict = propagate()) {
            if (level() == 0) {
                consistent_ = false;
                break;
            }
            if (conflicts == max_conflicts) {
                return finish(SatVerdict::unknown, {}, {});
            }
            ++conflicts;
            learn(analyze(*conflict));
            if (conflicts >= restart_at) {
                backtrack(0);
                restart_length += restart_length / 2;
                restart_at = conflicts + restart_length;
            }
            continue;
        }
        // Each assumption has its own level, empty when the assumption already holds.
        if (level() < assumed.size()) {
            const Lit next = assumed[level()];
            if (truth(next) < 0) {
                return finish(SatVerdict::unsatisfiable, {}, final_core(next));
            }
            level_starts_.push_back(trail_.size());
            if (truth(next) == 0) {
                assign(next, std::nullopt);
            }
            continue;
        }
        const auto v = next_variable();
        if (!v) {
            auto model = value_ | std::views::transform([](int x) { return x > 0; }) |
                         std::ranges::to<std::vector<bool>>();
            return finish(SatVerdict::satisfiable, std::move(model), {});
        }
        level_starts_.push_back(trail_.size());
        assign(2 * *v + (phase_[*v] ? 0U : 1U), std::nullopt);
    }
    return finish(SatVerdict::unsatisfiable, {}, {});
}

}  // namespace nimblecas
