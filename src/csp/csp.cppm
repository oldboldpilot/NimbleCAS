// NimbleCAS finite-domain constraint satisfaction — AC-3, backtracking, forward checking (parallel).
// @author Olumuyiwa Oluwasanmi
//
// A deterministic finite-domain CSP toolkit. Variables are indices 0..n-1, each with a
// finite integer domain (values ascending, deduplicated by the caller). Constraints come
// in two flavours: binary relations R(x, y) and general n-ary relations over a variable
// scope. AC-3 enforces arc consistency over the BINARY constraints only; backtracking (with
// an optional forward-checking variant) and a solution counter honour BOTH binary and
// general constraints; and a parallel entry point fans the first variable's domain across
// workers.
//
// DETERMINISM: every solver returns the SAME answer regardless of thread count. Search uses
// a STATIC variable order (index 0, 1, ..., n-1) and tries each variable's values in the
// caller-supplied ascending order, so "the solution" is always the lexicographically-first
// complete assignment (compare by variable index, ties broken by ascending domain value).
// AC-3's worklist is a FIFO of arcs seeded and re-queued in arc-index order, so its pruned
// domains do not depend on scheduling either.
//
// HONESTY: backtracking is worst-case exponential (CSP is NP-complete); `solution_count`
// therefore takes a hard `limit` so enumeration can never run away. AC-3 only establishes
// arc consistency over binary constraints — it is a preprocessing/propagation step, NOT a
// complete solver: an arc-consistent CSP can still be unsatisfiable (e.g. three mutually
// distinct variables over a two-value domain stay arc consistent yet have no solution).
// An UNSATISFIABLE problem is not an error; it is a valid empty result (std::nullopt for the
// searches, 0 for the count, a disengaged optional for an emptied AC-3 domain). CSP search
// is irregular and branchy, so the realistic parallel win is CPU branch-parallelism /
// distribution across independent subtrees — NOT the GPU; there is deliberately no CUDA here.

export module nimblecas.csp;

import std;
import nimblecas.core;
import nimblecas.parallel;

export namespace nimblecas {

// Every entry point wants each domain strictly increasing, so that it is a set and "first" means
// lexicographically first; anything else is domain_error.
//
// The searches try at most `node_budget` values. A search that spends it before it has its
// answer is not_converged, which is never "no solution" and never a partial count. Problems of
// more than kMaxCspVariables variables are not_implemented by the searches.
inline constexpr std::uint64_t kDefaultCspNodes = 10'000'000;
inline constexpr std::size_t kMaxCspVariables = 2000;

// A binary constraint on variables x and y: allowed(a, b) is true iff assigning x = a and
// y = b is permitted. The relation need not be symmetric; the value order matches (x, y).
struct BinaryConstraint {
    std::size_t x;
    std::size_t y;
    std::function<bool(std::int64_t, std::int64_t)> allowed;
};

// A general n-ary constraint over `scope`: allowed(values) is true iff the assignment that
// binds scope[k] = values[k] (values passed in scope order) is permitted.
struct Constraint {
    std::vector<std::size_t> scope;
    std::function<bool(std::span<const std::int64_t>)> allowed;
};

// A finite-domain CSP: per-variable domains (index i owns domains[i]) plus binary and
// general constraints. Variables are the indices 0..domains.size()-1.
struct Csp {
    std::vector<std::vector<std::int64_t>> domains;
    std::vector<BinaryConstraint> binary;
    std::vector<Constraint> general;
};

// AC-3 arc consistency over the BINARY constraints only. Returns the pruned per-variable
// domains, or an engaged Result holding std::nullopt if any domain is emptied (the CSP is
// arc-inconsistent — hence certainly unsatisfiable). General constraints are ignored here.
// Shape faults (empty variable set, out-of-range constraint scope, empty initial domain)
// are domain_error. The worklist is processed in a fixed arc-index order, so the pruned
// domains are independent of any scheduling.
[[nodiscard]] auto ac3(const Csp& csp)
    -> Result<std::optional<std::vector<std::vector<std::int64_t>>>>;

// Plain backtracking honouring both binary and general constraints. Returns the
// lexicographically-first complete assignment (static variable order, ascending values), or
// std::nullopt if the CSP is unsatisfiable. A returned assignment is verified to satisfy
// every constraint before it is handed back; a violation would be an internal bug and is
// reported as undefined_value.
[[nodiscard]] auto backtracking_search(const Csp& csp,
                                       std::uint64_t node_budget = kDefaultCspNodes)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// Backtracking augmented with FORWARD CHECKING: after each assignment the domains of the
// as-yet-unassigned variables are pruned of values that can no longer be consistent, and a
// branch is abandoned the instant a future domain empties.
//
// VARIABLE ORDER — a deliberate choice: the classic companion to forward checking is MRV
// (minimum-remaining-values) dynamic ordering. MRV, however, changes WHICH variable is
// branched on first, and therefore which complete assignment is discovered "first" — it
// would no longer be the lexicographically-first one that `backtracking_search` returns.
// Because the contract here is to return the SAME lexicographically-first solution, this
// routine KEEPS THE STATIC variable order and uses forward checking purely for pruning.
// Forward checking only removes values that no solution could use, so the first complete
// assignment found is bit-for-bit identical to `backtracking_search`'s — just reached with
// less thrashing.
[[nodiscard]] auto backtracking_search_fc(const Csp& csp,
                                          std::uint64_t node_budget = kDefaultCspNodes)
    -> Result<std::optional<std::vector<std::int64_t>>>;

// Counts complete, constraint-satisfying assignments up to `limit` (limit == 0 means no cap;
// enumeration then explores the whole tree). The cap is a runaway guard: once `limit`
// solutions have been seen the search stops and returns `limit`. Returns 0 for an
// unsatisfiable CSP. Shape faults are domain_error.
[[nodiscard]] auto solution_count(const Csp& csp, std::uint64_t limit,
                                  std::uint64_t node_budget = kDefaultCspNodes)
    -> Result<std::uint64_t>;

// Parallel search: the FIRST variable's domain is split across workers via
// nimblecas::parallel::transform_index — worker j fixes variable 0 to the j-th domain value
// and solves that subtree INDEPENDENTLY, as a pure function of the value it was handed (it
// copies the CSP and shares nothing mutable). The lexicographically-first solution overall
// is the one from the smallest j that yields any solution, since variable 0 is the primary
// lexicographic key and its domain is ascending; results are therefore combined in index
// order. The answer is identical to `backtracking_search` for any worker count.
//
// This stateless per-branch decomposition is exactly what makes the problem distributable:
// each first-variable value is one self-contained task, so the same split maps onto an
// external orchestrator (one shard per value) with no shared state to reconcile.
// The node budget is for each first value separately. A value whose search spends it, before any
// lower value has a solution, makes the whole call not_converged.
[[nodiscard]] auto parallel_search(const Csp& csp, std::uint64_t node_budget = kDefaultCspNodes)
    -> Result<std::optional<std::vector<std::int64_t>>>;


// ---------------------------------------------------------------------------
// The declarative layer: a CSP that can be SERIALISED and EMITTED.
// ---------------------------------------------------------------------------
//
// `Csp` above carries its constraints as `std::function`. That is the right representation
// for an in-process solver -- any predicate the caller can write is expressible -- but a
// `std::function` is a closure over this process's address space: it cannot be sent to a
// worker, and it cannot be read by a code generator. Distribution and ahead-of-time emission
// therefore need constraints as DATA, and that is what `WireCsp` is.
//
// The trade is deliberate and worth stating plainly: the declarative form is strictly LESS
// EXPRESSIVE than the functional one. It covers the constraint families below and nothing
// else. A problem outside that set is still solvable in-process through `Csp`; it simply
// cannot be shipped or compiled, and `WireCsp` will not pretend otherwise.
//
// `as_csp` converts back, so the SAME problem can be run through the existing solvers. That
// is what makes the distributed and emitted answers checkable against a known-good one
// rather than merely self-consistent.
enum class ConstraintKind : std::uint8_t {
    // Binary, no parameters.
    not_equal,      // x != y
    equal,          // x == y
    // Binary, one parameter k.
    less_equal,     // x + k <= y
    abs_diff_ne,    // |x - y| != k  -- the diagonal constraint of the n-queens family
    // Variadic over the whole scope, no parameters.
    all_different,  // pairwise distinct
    // Variadic: params are the |scope| coefficients followed by the right-hand side.
    linear_eq,      // sum(coef[i] * x[scope[i]]) == rhs
    linear_le,      // sum(coef[i] * x[scope[i]]) <= rhs
    // Variadic extensional relation: params is a flat row-major array of allowed tuples,
    // each |scope| values wide. An assignment is permitted iff it equals some row.
    table_allowed,
};

// One declarative constraint. `scope` names the variables it constrains, in the order its
// parameters expect; `params` carries the kind's numeric arguments, empty where it takes none.
struct WireConstraint {
    ConstraintKind kind{ConstraintKind::not_equal};
    std::vector<std::size_t> scope;
    std::vector<std::int64_t> params;

    [[nodiscard]] auto operator==(const WireConstraint&) const -> bool = default;
};

// A finite-domain CSP in fully declarative form: per-variable domains plus data-only
// constraints. Variables are the indices 0..domains.size()-1, exactly as in `Csp`.
struct WireCsp {
    std::vector<std::vector<std::int64_t>> domains;
    std::vector<WireConstraint> constraints;

    [[nodiscard]] constexpr auto num_vars() const noexcept -> std::size_t { return domains.size(); }
};

// The arity a kind requires, or std::nullopt when it accepts any scope of two or more.
[[nodiscard]] auto fixed_arity(ConstraintKind kind) noexcept -> std::optional<std::size_t>;

// Checks every invariant the other entry points rely on: a non-empty variable set, no empty
// domain, every scope index in range and free of duplicates, the arity each kind demands, and
// the parameter count each kind demands.
//
// It ALSO bounds the linear kinds. `linear_eq`/`linear_le` accumulate a weighted sum, and a
// sum that overflows std::int64_t would be undefined behaviour in the evaluator and a wrong
// answer in the emitted code. Rather than check on every evaluation -- in the inner loop of a
// search, and in generated CUDA where there is nowhere to report it -- the worst-case
// magnitude is computed ONCE here from the coefficients and the domain extremes, and a
// constraint that could overflow is refused with `MathError::overflow`. Every constraint that
// passes validation can then be evaluated with plain int64 arithmetic that cannot overflow.
[[nodiscard]] auto validate(const WireCsp& w) -> Result<void>;

// Evaluates one declarative constraint against the values of its scope, passed in scope order.
// Requires `values.size() == c.scope.size()` and a constraint that has passed `validate`;
// under those conditions it cannot overflow and has no failure mode of its own.
[[nodiscard]] auto holds(const WireConstraint& c, std::span<const std::int64_t> values) -> bool;

// Builds the functional `Csp` this declarative problem denotes, so every solver above runs on
// it unchanged.
//
// Arity-2 constraints become BINARY constraints, and `all_different` is expanded into its
// pairwise not-equals -- which is exactly what it means -- so that AC-3, which propagates over
// binary constraints only, can prune them. Putting them in `general` would be semantically
// identical and strictly weaker in propagation.
[[nodiscard]] auto as_csp(const WireCsp& w) -> Result<Csp>;

// A `WireCsp` restricted by fixing the first `fixed_vars` variables to the values `assignment`
// names, by shrinking each of those domains to the single value. The result is an independent
// sub-problem over the same variables.
//
// This is the decomposition distribution rests on: over the ascending domain product of the
// first k variables, the sub-problems PARTITION the assignment space exactly -- no assignment
// is examined twice and none is missed -- so a solution to any of them is a solution to the
// original, and only if every one is unsatisfiable is the original unsatisfiable.
[[nodiscard]] auto restrict_prefix(const WireCsp& w, std::span<const std::int64_t> assignment)
    -> Result<WireCsp>;

// The number of prefix sub-problems `restrict_prefix` yields over the first `fixed_vars`
// variables: the product of those domain sizes. `overflow` if that product exceeds
// std::uint64_t; `domain_error` if `fixed_vars` exceeds the variable count.
[[nodiscard]] auto prefix_count(const WireCsp& w, std::size_t fixed_vars) -> Result<std::uint64_t>;

// The `index`-th prefix assignment in ascending lexicographic order over the first
// `fixed_vars` domains, so that index 0..prefix_count-1 enumerates the partition exactly once.
[[nodiscard]] auto prefix_assignment(const WireCsp& w, std::size_t fixed_vars,
                                     std::uint64_t index) -> Result<std::vector<std::int64_t>>;

}  // namespace nimblecas
