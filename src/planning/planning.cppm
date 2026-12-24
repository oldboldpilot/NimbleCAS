// NimbleCAS classical planning — SAS+ tasks, delete-relaxation heuristics, and heuristic search.
// @author Olumuyiwa Oluwasanmi
//
// The planning layer above `nimblecas.search`: a task is a set of finite-domain variables, a set
// of operators with preconditions and effects, an initial state and a partial goal, and a PLAN is
// a sequence of operators that carries the initial state into one satisfying the goal.
//
// WHY THIS SHAPE, AND NOT STRIPS PROPOSITIONS.
//
// SAS+ gives each variable a finite domain and lets a state be one value per variable, where
// STRIPS would use a set of independent propositions. The difference is not cosmetic: SAS+ makes
// mutual exclusion STRUCTURAL -- a package cannot be in two places because its variable holds one
// value -- where STRIPS has to encode that in axioms and every heuristic has to rediscover it.
// This is the representation Fast Downward and the planners built on it use, for that reason.
//
// THE HEURISTICS, AND WHAT EACH IS ACTUALLY WORTH.
//
// All three come from the DELETE RELAXATION: pretend a variable, once it has taken a value, keeps
// that value forever alongside its new one. The relaxed task is solvable in polynomial time, and
// the cost of relaxing is that the estimate ignores every way an action can undo progress.
//
//   h_max      ADMISSIBLE. The cost of a set of facts is the cost of its DEAREST member. Never
//              overestimates, so A* with it returns an OPTIMAL plan -- and it is weak, because
//              taking a maximum throws away everything the other facts cost.
//   h_add      INADMISSIBLE. The cost of a set is the SUM over its members. Far more informative
//              than h_max and systematically too large, because it counts shared subplans once
//              per fact that needs them. Use it to search fast, never to claim optimality.
//   h_ff       INADMISSIBLE, and the workhorse. It extracts an actual RELAXED PLAN and counts
//              it, so it never double-counts a shared action the way h_add does, and it yields
//              PREFERRED OPERATORS as a by-product -- the first actions of that relaxed plan,
//              which are the ones worth trying first. Greedy best-first search with h_ff and
//              preferred operators is the configuration that made satisficing planning practical,
//              and it is what `gbfs_plan` runs.
//
// WHAT IS GUARANTEED.
//
//   * `astar_plan` with h_max returns an OPTIMAL plan, or reports honestly that it could not.
//   * `gbfs_plan` returns a VALID plan and makes NO claim about its length. Every plan either
//     entry point returns is validated by replaying it from the initial state before it is
//     handed back -- a plan that does not reach the goal is reported as an error, never returned.
//   * Both are deterministic: ties break by the lowest operator index and then by the state's
//     canonical order, so the same task gives the same plan on every run and every machine.
//
// The distributed entry point is in `nimblecas.planning_dist`; this module is the task, the
// heuristics and the in-process searches.

export module nimblecas.planning;

import std;
import nimblecas.core;

export namespace nimblecas::planning {

// One variable's assignment: variable index and the value it takes.
struct FactPair {
    std::size_t var{0};
    std::int32_t value{0};

    [[nodiscard]] auto operator==(const FactPair&) const noexcept -> bool = default;
    [[nodiscard]] auto operator<=>(const FactPair&) const noexcept = default;
};

// A complete state: one value per variable.
using State = std::vector<std::int32_t>;

// A partial assignment: the conditions an operator needs, or the goal. Kept SORTED by variable, so
// two conditions over the same variables compare and hash identically however they were built.
using Condition = std::vector<FactPair>;

// One operator (an "action"). `cost` must be non-negative; unit costs are the common case and give
// plan length as the plan cost.
struct Operator {
    std::string name;
    Condition preconditions;
    Condition effects;
    std::int64_t cost{1};
};

// A SAS+ planning task.
//
// `domain_size[v]` is the number of values variable v may take, so its legal values are
// 0 .. domain_size[v] - 1.
struct Task {
    std::vector<std::int32_t> domain_size;
    std::vector<Operator> operators;
    State initial;
    Condition goal;

    [[nodiscard]] constexpr auto num_vars() const noexcept -> std::size_t { return domain_size.size(); }
};

// A plan: the operator indices to apply, in order, and the total cost.
struct Plan {
    std::vector<std::size_t> steps;
    std::int64_t cost{0};

    [[nodiscard]] constexpr auto length() const noexcept -> std::size_t { return steps.size(); }
};

// ---------------------------------------------------------------------------
// Validation and semantics.
// ---------------------------------------------------------------------------

// Checks everything the searches below rely on: domains positive, the initial state complete and
// in range, every precondition and effect naming a real variable and a legal value, conditions
// sorted and free of a variable mentioned twice, and no negative operator cost.
//
// `domain_error` names the first violation. Checking here means a malformed task is refused before
// a search spends time on it and before a heuristic reads past an array.
[[nodiscard]] auto validate(const Task& task) -> Result<void>;

// Whether `state` satisfies every pair in `condition`.
[[nodiscard]] auto holds(const State& state, const Condition& condition) -> bool;

// Whether the operator's preconditions hold in `state`.
[[nodiscard]] auto applicable(const Task& task, const State& state, std::size_t op_index) -> bool;

// `state` with the operator's effects applied. The operator must be applicable; `domain_error`
// otherwise, rather than a state that quietly ignored a precondition.
[[nodiscard]] auto apply(const Task& task, const State& state, std::size_t op_index)
    -> Result<State>;

// Replays `plan` from the initial state and returns the state it reaches, checking applicability
// at every step.
//
// `domain_error` if any step is inapplicable; `undefined_value` if the plan runs to the end without
// reaching the goal. Every plan this module returns has been through here first -- a search that
// produced an invalid plan is a bug, and this is what turns that bug into an error rather than a
// confidently wrong answer.
[[nodiscard]] auto validate_plan(const Task& task, const Plan& plan) -> Result<State>;

// ---------------------------------------------------------------------------
// Delete-relaxation heuristics.
// ---------------------------------------------------------------------------

// Estimated cost to the goal from `state`, taking the DEAREST fact of a set.
//
// ADMISSIBLE: never overestimates, so A* with it returns an optimal plan. Returns
// `std::nullopt` when the goal is unreachable even under the relaxation, which is a proof that it
// is unreachable in the real task -- the one thing a relaxation can prove outright.
[[nodiscard]] auto h_max(const Task& task, const State& state) -> std::optional<std::int64_t>;

// Estimated cost taking the SUM over a set's facts.
//
// INADMISSIBLE: systematically too large, because a subplan shared by several facts is counted
// once for each of them. More informative than h_max in practice, and unusable for optimality.
[[nodiscard]] auto h_add(const Task& task, const State& state) -> std::optional<std::int64_t>;

// The FF heuristic, and the preferred operators that come with it.
struct FfResult {
    // The cost of an extracted relaxed plan. `std::nullopt` when the goal is unreachable even
    // under the relaxation.
    std::optional<std::int64_t> value;
    // The operators of the relaxed plan applicable in `state` RIGHT NOW -- Hoffmann's helpful
    // actions. Ascending by operator index, so the ordering is the task's rather than the
    // extraction's. Empty when the goal is unreachable, and possibly empty when it is not.
    std::vector<std::size_t> preferred;
};

// Extracts a relaxed plan and counts it.
//
// INADMISSIBLE, but far better behaved than h_add: because it counts an actual plan, an action
// serving several goals is counted once. The preferred operators are the reason to call this
// rather than h_add -- they cut the branching factor sharply, and `gbfs_plan` uses them.
[[nodiscard]] auto h_ff(const Task& task, const State& state) -> FfResult;

// ---------------------------------------------------------------------------
// Search.
// ---------------------------------------------------------------------------

// What a search did, beyond the plan itself. Reported because "no plan" and "gave up" are
// different answers and a caller sizing a run needs to tell them apart.
struct SearchStats {
    std::uint64_t expanded{0};
    std::uint64_t generated{0};
    std::uint64_t evaluated{0};
};

struct PlanResult {
    Plan plan;
    SearchStats stats;
};

// OPTIMAL planning: A* with h_max.
//
// Returns a plan of minimum cost, validated before it is returned. `undefined_value` when the task
// is provably unsolvable -- the search exhausted every reachable state -- and `not_converged` when
// `max_expansions` ran out first, which means the answer is unknown rather than that none exists.
// Those two must not be confused, and the error codes keep them apart.
//
// Ties in f break toward the lower h, then toward the state discovered earlier, so the plan is
// reproducible.
[[nodiscard]] auto astar_plan(const Task& task, std::uint64_t max_expansions)
    -> Result<PlanResult>;

// SATISFICING planning: greedy best-first search on h_ff with PREFERRED OPERATORS.
//
// This is the configuration that made satisficing planning practical, and the preferred-operator
// part is most of why. Two open lists are kept -- one holding every successor, one holding only
// the successors reached by a preferred operator -- and expansion alternates between them. The
// preferred list finds plans quickly when the heuristic is pointing the right way; the ordinary
// list is what stops the search being trapped when it is not. Neither alone behaves as well.
//
// NO CLAIM OF OPTIMALITY. The plan is valid and usually far from shortest, and asking this
// function for an optimal plan is a category error -- use `astar_plan`.
//
// `undefined_value` when the reachable state space is exhausted without reaching the goal;
// `not_converged` when `max_expansions` ran out.
[[nodiscard]] auto gbfs_plan(const Task& task, std::uint64_t max_expansions)
    -> Result<PlanResult>;

// GBFS on h_add instead of h_ff, and with no preferred operators.
//
// Kept because it is the honest control for the pair above: h_ff's advantage is a claim, and a
// claim needs something to be measured against. The tests compare expansions between them.
[[nodiscard]] auto gbfs_plan_hadd(const Task& task, std::uint64_t max_expansions)
    -> Result<PlanResult>;

// ---------------------------------------------------------------------------
// Wire representation, for the distributed planner.
// ---------------------------------------------------------------------------

// A state's canonical bytes. Used to hash a state to a shard and to key a closed list, so two
// equal states always agree on both.
[[nodiscard]] auto encode_state(const State& state) -> std::vector<std::byte>;
[[nodiscard]] auto decode_state(std::span<const std::byte> bytes, std::size_t num_vars)
    -> Result<State>;

// A stable 64-bit hash of a state.
//
// Stable in the strong sense: it depends only on the state's values, not on the platform, the
// build or the run. A distributed search that partitioned states by an unstable hash would send
// the same state to different workers on different runs, and its results would stop being
// reproducible -- so this is part of the contract rather than an implementation detail.
[[nodiscard]] auto hash_state(const State& state) noexcept -> std::uint64_t;

}  // namespace nimblecas::planning
