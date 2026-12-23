// NimbleCAS internal parallel SAT solver — DPLL, CDCL, WalkSAT/GSAT (distributed-ready).
// @author Olumuyiwa Oluwasanmi
//
// A deterministic Boolean-satisfiability substrate for NimbleCAS. Conjunctive normal form
// (CNF) is the shared representation: a literal is a signed 64-bit integer (variable v in
// 1..num_vars, negative meaning ¬v, 0 illegal), a clause is a disjunction of literals, and a
// formula is their conjunction. Four engines are provided — two COMPLETE (DPLL, CDCL) that
// can prove both satisfiability and unsatisfiability, and two STOCHASTIC LOCAL SEARCH engines
// (WalkSAT, GSAT) that can only ever exhibit a model or give up. Above them sits a CPU
// portfolio and a stateless-shard entry point that make the module distributed-ready.
//
// DETERMINISM. The complete solvers are pure functions of the formula (fixed tie-breaks, no
// RNG). The local-search solvers are pure functions of (formula, seed): they draw from the
// counter-based nimblecas.rng substrate, so equal seeds reproduce equal runs bit-for-bit.
// There is no time or entropy seeding anywhere. Every solver is hard-capped (recursion is
// bounded by the variable count; the iterative engines by max_conflicts / max_flips /
// max_restarts), so each call always terminates.
//
// HONESTY — COST AND COMPLETENESS. SAT is NP-complete: the complete solvers can take time
// exponential in the number of variables (DPLL is bounded only by the search tree; CDCL is
// bounded additionally by its max_conflicts budget and returns `unknown` when that budget is
// spent before a verdict). The local-search solvers are INCOMPLETE: they can find a model but
// can NEVER prove unsatisfiability, so they return only `satisfiable` or `unknown` and MUST
// NEVER return `unsatisfiable`. The caps guarantee termination, not a verdict.
//
// HONESTY — PARALLELISM AND GPUs. SAT search is deeply irregular (data-dependent branching,
// pointer chasing, dynamic clause learning) and is a POOR fit for GPUs; there is deliberately
// no CUDA here. The realistic parallelism is a CPU PORTFOLIO: launch several INDEPENDENT
// solver configurations on the same formula and race them. Because each configuration is a
// pure function of (formula, worker_index, base_seed) with no shared mutable state, a worker
// is also the natural unit of DISTRIBUTED execution — `solve_shard` exposes exactly one such
// worker so an external orchestrator can place one shard per process/machine and merge the
// per-shard verdicts with a trivial associative all-reduce (any UNSAT from a complete worker
// wins; else the model from the lowest worker index; else unknown).
//
// All failure travels the railway (Result<T> / MathError), never an exception. A malformed
// CNF — a literal equal to 0, a variable index exceeding num_vars, or num_vars == 0 — is a
// domain_error.

export module nimblecas.sat;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.parallel;

export namespace nimblecas {

// A CNF formula over variables 1..num_vars. Each inner vector is a clause (a disjunction of
// literals); the formula is the conjunction of its clauses. A literal is a signed variable
// index: +v asserts variable v, −v asserts ¬v, and 0 is never a legal literal. An empty
// clause is permitted and denotes falsity (an unsatisfiable formula); an empty clause list
// denotes truth. num_vars == 0 is malformed.
struct Cnf {
    std::size_t num_vars;
    std::vector<std::vector<std::int64_t>> clauses;
};

// The three possible outcomes of a solve. `unknown` is only ever produced by a resource cap
// (CDCL's conflict budget, or a local-search flip/restart budget), never as a substitute for
// a verdict a complete solver could have reached given time.
enum class SatVerdict : std::uint8_t { satisfiable, unsatisfiable, unknown };

// The result of a solve. `model` is 0-indexed and, when present, has size num_vars with
// model[v-1] giving the Boolean value assigned to variable v. It is non-empty only when
// verdict == satisfiable (and is then guaranteed to satisfy every clause — see
// verify_assignment); it is empty for unsatisfiable and unknown.
struct SatResult {
    SatVerdict verdict;
    std::vector<bool> model;
};

// True iff `model` satisfies EVERY clause of `cnf` — i.e. each clause contains at least one
// literal made true by the assignment (model[v-1] is variable v; +v is satisfied when the
// variable is true, −v when it is false). Returns false for a model whose size differs from
// num_vars, for a malformed CNF (literal 0 or an out-of-range variable), and for any clause
// (including the empty clause) with no satisfied literal. Every solver in this module calls
// this on its own candidate before returning `satisfiable`; a failed self-check is treated as
// an internal bug and reported as undefined_value rather than a false positive.
[[nodiscard]] auto verify_assignment(const Cnf& cnf, const std::vector<bool>& model) -> bool;

// COMPLETE solver: classic DPLL — unit propagation + pure-literal elimination + chronological
// backtracking over the lowest-index unassigned variable (true before false). Always reaches
// a definitive verdict (never `unknown`): `satisfiable` with a verified model, or
// `unsatisfiable`. WORST CASE is exponential in num_vars. Returns domain_error for a malformed
// CNF; undefined_value only if its own model fails the internal self-check (a bug).
[[nodiscard]] auto dpll(const Cnf& cnf) -> Result<SatResult>;

// COMPLETE solver: CDCL (conflict-driven clause learning) with 1-UIP learned clauses,
// non-chronological backjumping, and Luby restarts. Deterministic — no RNG, fixed decision
// order (lowest-index variable, false first) and tie-breaks. It performs at most
// `max_conflicts` conflict analyses: if it reaches a verdict within that budget it returns
// `satisfiable` (verified model) or `unsatisfiable`; if the budget is spent first it returns
// `unknown`. A conflict at decision level 0 is always UNSAT regardless of budget. Returns
// domain_error for a malformed CNF; undefined_value only on a failed self-check.
[[nodiscard]] auto cdcl(const Cnf& cnf, std::uint64_t max_conflicts) -> Result<SatResult>;

// STOCHASTIC LOCAL SEARCH: WalkSAT. From a random full assignment, repeatedly pick a random
// currently-unsatisfied clause; with probability `noise` flip a uniformly random variable in
// it, otherwise flip the variable in it whose flip breaks the fewest currently-satisfied
// clauses (ties broken by clause order). Runs at most `max_flips` flips.
//
// INCOMPLETE — CANNOT PROVE UNSAT: returns `satisfiable` with a verified model if one is found
// within the flip budget, else `unknown`. It MUST NEVER return `unsatisfiable`. Deterministic
// given `seed`. Returns domain_error for a malformed CNF or for noise outside [0, 1].
[[nodiscard]] auto walksat(const Cnf& cnf, std::uint64_t max_flips, double noise,
                           std::uint64_t seed) -> Result<SatResult>;

// STOCHASTIC LOCAL SEARCH: GSAT. Runs 1 + max_restarts independent tries (an initial random
// assignment plus max_restarts restarts). Within each try it performs up to `max_flips`
// greedy flips: at each step it flips the variable whose flip most reduces the number of
// unsatisfied clauses (net gain = clauses made satisfied − clauses broken; ties broken by the
// lowest variable index), accepting sideways and uphill moves as classic GSAT does.
//
// INCOMPLETE — CANNOT PROVE UNSAT: returns `satisfiable` with a verified model if any try
// reaches one, else `unknown`. It MUST NEVER return `unsatisfiable`. Deterministic given
// `seed`. Returns domain_error for a malformed CNF.
[[nodiscard]] auto gsat(const Cnf& cnf, std::uint64_t max_flips, std::uint64_t max_restarts,
                        std::uint64_t seed) -> Result<SatResult>;

// PARALLEL CPU PORTFOLIO. Runs `workers` INDEPENDENT solver configurations concurrently over
// the same formula via nimblecas::parallel::transform_index and merges their verdicts. Each
// worker is a pure function of (cnf, worker_index, base_seed) with NO shared mutable state:
// the configuration is chosen by worker_index (worker 0 is always complete DPLL, guaranteeing
// the portfolio itself always reaches a definitive verdict; other indices cycle through CDCL
// with index-varied conflict budgets, WalkSAT, and GSAT), and each stochastic worker is
// seeded with splitmix64(base_seed ^ worker_index).
//
// DETERMINISTIC MERGE (an associative all-reduce): any `unsatisfiable` from a complete worker
// is definitive and wins; otherwise the `satisfiable` model from the LOWEST worker index is
// returned; otherwise `unknown`. Because each worker is stateless and keyed only by
// (index, seed), the merge does not depend on scheduling or worker count. Returns domain_error
// for a malformed CNF or workers == 0.
[[nodiscard]] auto solve_portfolio(const Cnf& cnf, std::uint64_t base_seed, std::size_t workers)
    -> Result<SatResult>;

// DISTRIBUTED SHARD. Returns the verdict of exactly ONE portfolio worker — the configuration
// keyed by (shard_index, base_seed) — computed with no shared state. This is the unit of
// distributed execution: an external orchestrator runs one process/task per shard, possibly on
// separate machines, over shards 0..num_shards-1, then merges the per-shard SatResults with
// the SAME associative reduction solve_portfolio uses (UNSAT from a complete shard wins; else
// the model from the lowest shard index; else unknown). The reduction is a trivial commutative
// combine, so shards can be collected in any order. `num_shards` bounds the shard space only
// (a shard's computation depends solely on its own index and base_seed, never on num_shards —
// that independence is exactly what makes the design distributable). Returns domain_error for a
// malformed CNF, num_shards == 0, or shard_index >= num_shards.
[[nodiscard]] auto solve_shard(const Cnf& cnf, std::size_t shard_index, std::size_t num_shards,
                               std::uint64_t base_seed) -> Result<SatResult>;

// The answer of IncrementalSat::solve. `model` is filled only for satisfiable. `core` is filled
// only for unsatisfiable: assumptions that cannot all hold together with the clauses. An empty
// core means that the clauses alone are unsatisfiable. A core need not be minimal.
struct AssumptionResult {
    SatVerdict verdict;
    std::vector<bool> model;
    std::vector<std::int64_t> core;
    std::uint64_t conflicts;  // spent on this call
};

// COMPLETE solver for a formula that grows between calls: CDCL with watched literals, activity
// order, saved phases and restarts. What it learns in one call is kept for the next. Not
// thread-safe: use one object per thread.
class IncrementalSat {
public:
    explicit IncrementalSat(std::size_t num_vars = 0);

    [[nodiscard]] auto num_vars() const noexcept -> std::size_t { return value_.size(); }

    // Adds a variable and returns its positive literal.
    auto new_variable() -> std::int64_t;

    // Adds a clause for all later calls. domain_error for a literal that is 0 or names a variable
    // that does not exist; the formula is then unchanged.
    [[nodiscard]] auto add_clause(std::span<const std::int64_t> clause) -> Result<void>;

    // Decides the clauses together with `assumptions`, which hold for this call only. `unknown`
    // after `max_conflicts` conflicts. domain_error for an invalid literal.
    [[nodiscard]] auto solve(std::span<const std::int64_t> assumptions, std::uint64_t max_conflicts)
        -> Result<AssumptionResult>;

private:
    // Inside, literal 2 v is variable v (from 0) and 2 v + 1 is its negation.
    using Lit = std::size_t;
    using ClauseId = std::size_t;

    [[nodiscard]] auto valid(std::span<const std::int64_t> literals) const -> bool;
    [[nodiscard]] auto truth(Lit lit) const -> int;  // 1 true, -1 false, 0 open
    [[nodiscard]] auto level() const -> std::size_t { return level_starts_.size(); }
    [[nodiscard]] auto propagate() -> std::optional<ClauseId>;
    [[nodiscard]] auto analyze(ClauseId conflict) -> std::vector<Lit>;
    [[nodiscard]] auto final_core(Lit failed) const -> std::vector<std::int64_t>;
    [[nodiscard]] auto next_variable() -> std::optional<std::size_t>;
    auto assign(Lit lit, std::optional<ClauseId> reason) -> void;
    auto attach(std::vector<Lit> clause) -> ClauseId;
    auto learn(std::vector<Lit> clause) -> void;
    auto backtrack(std::size_t to_level) -> void;
    auto bump(std::size_t variable) -> void;

    bool consistent_ = true;
    std::vector<std::vector<Lit>> clauses_;          // the first two literals are watched
    std::vector<std::vector<ClauseId>> watches_;     // by literal
    std::vector<int> value_;                         // by variable: 1, -1, or 0 for open
    std::vector<bool> phase_;                        // the last value, tried first
    std::vector<std::size_t> assigned_at_;           // decision level
    std::vector<std::optional<ClauseId>> reasons_;   // nothing for a decision
    std::vector<double> activity_;
    double increment_ = 1.0;
    std::priority_queue<std::pair<double, std::size_t>> order_;  // may hold stale entries
    std::vector<Lit> trail_;
    std::vector<std::size_t> level_starts_;
    std::size_t propagated_ = 0;
};

}  // namespace nimblecas
