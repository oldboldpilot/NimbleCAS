// NimbleCAS logic programming — unification and SLD resolution over Horn clauses (OR-parallel).
// @author Olumuyiwa Oluwasanmi
//
// A small Prolog core: first-order terms, Robinson unification WITH occurs-check, and SLD
// resolution (depth-first, backtracking) over definite Horn clauses, plus an OR-parallel
// solver. Everything is deterministic: clauses are tried in program order, subgoals
// left-to-right, and variables are standardised-apart by a rename counter threaded
// explicitly through the search (never a global or random source), so a given
// program+query always enumerates the same answers in the same order.
//
// Terms are immutable values shared via CowPtr (nimblecas.core, Rule 22): copying a Term is
// an O(1) refcount bump and read-only sharing across threads is safe — which is exactly
// what makes the OR-parallel decomposition below sound (branches only READ shared terms and
// produce new ones; no handle is ever mutated via write()).
//
// HONESTY / SCOPE (deliberate limitations, documented rather than hidden):
//  * SLD resolution is only semi-decidable: a left-recursive rule or an infinite derivation
//    can diverge. Two budgets bound the search so it ALWAYS terminates and returns the
//    solutions found within budget — this is NOT a completeness claim. `default_step_budget`
//    caps the total number of resolution attempts, and `max_derivation_depth` caps the
//    length of any single derivation (which also keeps the native recursion bounded, so a
//    runaway program can never overflow the C++ stack). A query with NO solutions is an
//    EMPTY answer list, never an error; only a malformed program/query (a non-callable head
//    or goal — a bare variable or integer where a predicate is required) is a domain_error.
//  * Clause bodies are definite Horn goals plus NEGATION AS FAILURE (`\+ G`, below). Cut,
//    arithmetic evaluation, and the other impure Prolog features are intentionally NOT
//    implemented.
//
// NEGATION AS FAILURE (`\+ G`) — AND THE TWO PLACES REAL PROLOG LIES
//
// `\+ G` succeeds iff G is NOT PROVABLE from the program. That is emphatically not "G is
// false": under the closed-world assumption the two coincide, and outside it they do not.
// The name is the honest one, and the two ways the rule breaks are handled rather than
// papered over — each is a textbook instance of Rule 32 (never return a plausible-looking
// wrong value).
//
//  1. FLOUNDERING (a non-ground negated goal). `\+ G` is only sound when G is GROUND at the
//     moment it is called. With the single fact `p(1)`, standard Prolog answers the query
//     `\+ p(X)` with FAILURE — yet `∃X ¬p(X)` is plainly TRUE (X = 2 witnesses it). Worse,
//     the answer depends on goal order: `\+ p(X), X = 2` fails while `X = 2, \+ p(X)`
//     succeeds, so conjunction stops being commutative. Prolog returns that answer with no
//     indication anything went wrong. This solver instead REFUSES: a negated goal that is
//     still non-ground after the current substitution is applied returns domain_error. A
//     wrong answer that looks right is the one outcome worth failing loudly to avoid.
//
//  2. NEGATION AS *BUDGET EXHAUSTION*. The budgets above make the search always terminate,
//     which means "found no solution" has two very different causes: the space was searched
//     out, or the search was cut off. Only the first licenses concluding "not provable". If
//     the sub-search for G is truncated by the step or depth budget without finding a
//     solution, concluding `\+ G` would silently upgrade "I ran out of time" into "it is not
//     provable" — and, because the budgets are a resource limit rather than a property of the
//     program, the same query could then answer differently on a different day. That case
//     returns not_converged instead. This is the negation-specific counterpart of the
//     semi-decidability caveat above: a truncated POSITIVE search honestly under-reports
//     answers, but a truncated NEGATIVE one would INVENT them.
//
// Both conditions are errors rather than silent failures, so `\+` never contributes an answer
// the solver cannot stand behind. Negation binds nothing: on success the substitution is
// unchanged (there is no witness to bind), which is why `\+` is a test, not a generator.
//
// OR-PARALLELISM: the natural parallel/distributed decomposition of SLD resolution is
// OR-parallelism — the independent clause branches for a goal. `solve_or_parallel` maps the
// first goal's candidate clauses across workers with `parallel::transform_index`; each
// branch is a stateless continuation carrying its OWN copy of the substitution and rename
// counter (no shared mutable state), and the branch results are concatenated in clause order.
// The output is identical to the serial `solve` WHENEVER the enumeration completes within the
// budgets — the normal terminating case. Note the honest caveat: the step/depth budgets are a
// PER-BRANCH safety cap here, not a single shared quota, so a query that actually EXHAUSTS its
// step budget mid-search may return additional solutions in parallel that serial `solve`'s one
// global budget would have cut off. "One branch per clause" is exactly the "one shard per
// clause" shape a distributed engine would use.
// SLD's AND-side backtracking, by contrast, is irregular and data-dependent — a poor fit for
// SIMT/GPU execution — so this solver targets CPU/distributed parallelism only and
// deliberately ships no CUDA path.

export module nimblecas.logic;

import std;
import nimblecas.core;
import nimblecas.parallel;

export namespace nimblecas {

// A Term is one of: a logic Variable, an Atom (symbolic constant), an Integer constant, or a
// Compound (functor + argument terms). The variant is wrapped in a struct so Term can hold a
// CowPtr<TermNode> while TermNode is still incomplete (a variant alias cannot be
// forward-declared).
struct TermNode;

// ---------------------------------------------------------------------------
// Term — a copy-on-write handle to an immutable first-order term node.
// ---------------------------------------------------------------------------
class Term {
public:
    // Wraps a fully-formed node; prefer the make_* free factories below.
    explicit Term(TermNode value);

    [[nodiscard]] constexpr auto node() const -> const TermNode& { return node_.read(); }

private:
    CowPtr<TermNode> node_;
};

// ---------------------------------------------------------------------------
// Node kinds.
// ---------------------------------------------------------------------------

// A logic variable is identified by NAME plus a rename GENERATION. Standardising a clause
// apart stamps a fresh generation on every variable, so the same source name reused across
// clause activations yields distinct variables while staying consistent within one clause.
struct VarNode {
    std::string name;
    std::uint64_t generation;
};

// A symbolic constant, e.g. `tom` or the list terminator `[]`.
struct AtomNode {
    std::string name;
};

// An integer constant.
struct IntNode {
    std::int64_t value;
};

// A functor applied to one or more argument terms, e.g. parent(tom, bob). A zero-argument
// compound is normalised to an Atom (see make_compound).
struct CompoundNode {
    std::string functor;
    std::vector<Term> args;
};

struct TermNode {
    std::variant<VarNode, AtomNode, IntNode, CompoundNode> value;
};

// ---------------------------------------------------------------------------
// Kind predicates and typed accessors.
// ---------------------------------------------------------------------------
//
// Exported because every consumer that builds or walks terms needs them — the parser
// module, and any caller inspecting an answer. The accessors have a PRECONDITION: call
// `atom_of(t)` only after `is_atom(t)` returned true.

// Kind predicates and typed accessors over a Term's node variant.
[[nodiscard]] auto is_var(const Term& t) -> bool {
    return std::holds_alternative<VarNode>(t.node().value);
}
[[nodiscard]] auto is_atom(const Term& t) -> bool {
    return std::holds_alternative<AtomNode>(t.node().value);
}
[[nodiscard]] auto is_int(const Term& t) -> bool {
    return std::holds_alternative<IntNode>(t.node().value);
}
[[nodiscard]] auto is_compound(const Term& t) -> bool {
    return std::holds_alternative<CompoundNode>(t.node().value);
}
[[nodiscard]] auto var_of(const Term& t) -> const VarNode& {
    return std::get<VarNode>(t.node().value);
}
[[nodiscard]] auto atom_of(const Term& t) -> const AtomNode& {
    return std::get<AtomNode>(t.node().value);
}
[[nodiscard]] auto int_of(const Term& t) -> const IntNode& {
    return std::get<IntNode>(t.node().value);
}
[[nodiscard]] auto compound_of(const Term& t) -> const CompoundNode& {
    return std::get<CompoundNode>(t.node().value);
}

// A goal or clause head must denote a predicate: an atom (0-arity) or a compound. A bare
// variable or integer is not callable and marks the program/query as malformed.
[[nodiscard]] auto is_callable(const Term& t) -> bool { return is_atom(t) || is_compound(t); }

// A '.'/2 cons cell used to encode lists.
[[nodiscard]] auto is_cons(const Term& t) -> bool {
    if (!is_compound(t)) {
        return false;
    }
    const CompoundNode& c = compound_of(t);
    return c.functor == "." && c.args.size() == 2;
}
[[nodiscard]] auto is_nil(const Term& t) -> bool {
    return is_atom(t) && atom_of(t).name == "[]";
}

// ---------------------------------------------------------------------------
// Term factories (Prolog-style constructors).
// ---------------------------------------------------------------------------

// A logic variable. `generation` defaults to 0 (the "source" generation); standardise-apart
// overwrites it with the solver's rename counter.
[[nodiscard]] auto make_var(std::string name, std::uint64_t generation = 0) -> Term;
// A symbolic constant.
[[nodiscard]] auto make_atom(std::string name) -> Term;
// An integer constant.
[[nodiscard]] auto make_int(std::int64_t value) -> Term;
// A compound term; with empty args it collapses to make_atom(functor) since a 0-arg compound
// is just an atom.
[[nodiscard]] auto make_compound(std::string functor, std::vector<Term> args) -> Term;

// The empty list, i.e. the atom `[]`.
[[nodiscard]] auto make_nil() -> Term;
// A proper list `[e0, e1, ...]` encoded as nested '.'/2 cons cells terminated by make_nil().
[[nodiscard]] auto make_list(std::vector<Term> elements) -> Term;

// The reserved functor of negation as failure. Deliberately `\+` — the ISO operator — because
// it is not a name a user could define a predicate with by accident. `not` is NOT treated as a
// synonym: silently reinterpreting a user's own `not/1` predicate as negation is exactly the
// kind of quiet meaning change Rule 32 forbids.
inline constexpr std::string_view naf_functor = "\\+";

// The negated goal `\+ G`: succeeds iff G is not provable. See the header for the two
// conditions (floundering, budget exhaustion) that make this an ERROR rather than a failure.
[[nodiscard]] auto make_not(Term goal) -> Term;

// Whether `t` is a well-formed negated goal `\+`/1.
[[nodiscard]] auto is_negation(const Term& t) -> bool;

// Whether `t` contains no variables. A negated goal must be ground when called for its answer
// to be sound, so this is the predicate the solver gates `\+` on.
[[nodiscard]] auto is_ground(const Term& t) -> bool;

// Structural (syntactic) equality of terms: identical trees, with variables equal iff both
// name and generation match.
[[nodiscard]] auto operator==(const Term& a, const Term& b) -> bool;
[[nodiscard]] auto operator!=(const Term& a, const Term& b) -> bool;

// Prolog-style rendering: atoms/integers verbatim, compounds as f(a, b), and '.'/2 spines as
// list syntax [a, b] (or [a | Tail] when improper). A variable prints as its name, suffixed
// with _<generation> once standardised apart.
[[nodiscard]] auto to_string(const Term& t) -> std::string;

// ---------------------------------------------------------------------------
// Substitutions, clauses, and programs.
// ---------------------------------------------------------------------------

// The identity of a logic variable: name plus rename generation.
struct VarKey {
    std::string name;
    std::uint64_t generation;
};

[[nodiscard]] auto operator==(const VarKey& a, const VarKey& b) -> bool {
    return a.generation == b.generation && a.name == b.name;
}

// An ordered variable -> term binding set. A std::vector of pairs (not a hash map) keeps
// iteration order deterministic, which the solver relies on for reproducible answers.
// The identity of the variable `t`. Precondition: `is_var(t)`.
[[nodiscard]] auto key_of(const Term& t) -> VarKey {
    const VarNode& v = var_of(t);
    return VarKey{.name = v.name, .generation = v.generation};
}

using Substitution = std::vector<std::pair<VarKey, Term>>;

// A definite Horn clause `head :- body[0], body[1], ...`. A fact has an empty body.
struct Clause {
    Term head;
    std::vector<Term> body;
};

using Program = std::vector<Clause>;

// ---------------------------------------------------------------------------
// Budgets that guarantee termination (see the semi-decidability note in the header).
// ---------------------------------------------------------------------------

// Maximum number of clause-resolution attempts across an entire search. Exhausting it stops
// the search and returns whatever was found so far (not a completeness guarantee).
inline constexpr std::uint64_t default_step_budget = 1'000'000;

// Maximum length of any single SLD derivation. Also bounds the native recursion depth so a
// non-terminating program cannot overflow the C++ stack.
inline constexpr std::uint64_t max_derivation_depth = 1'000;

// ---------------------------------------------------------------------------
// Predicate indicators and the builtin table.
// ---------------------------------------------------------------------------

// A predicate is named by functor and arity: `parent/2`. Rendered as "name/arity", which is
// also the key the clause index is bucketed by.
[[nodiscard]] auto indicator(std::string_view name, std::size_t arity) -> std::string;

// The predicate indicator of a callable term, or nullopt when `t` is not callable.
[[nodiscard]] auto indicator_of(const Term& t) -> std::optional<std::string>;

// Whether `name`/`arity` is a builtin this engine defines itself. A program may not supply
// clauses for one: two meanings for the same goal, chosen by whichever was tried first, is
// exactly the silent ambiguity Rule 32 exists to prevent. `validate_program` rejects such a
// clause, and `assert/1` refuses it at runtime with the same error.
[[nodiscard]] auto is_builtin(std::string_view name, std::size_t arity) -> bool;

// Every builtin indicator this engine implements, sorted, for documentation and for a caller
// that wants to check a program against the reserved set before running it.
[[nodiscard]] auto builtin_indicators() -> std::vector<std::string>;

// ---------------------------------------------------------------------------
// Standard order of terms.
// ---------------------------------------------------------------------------

// Three-way comparison in the ISO standard order: Var < Integer < Atom < Compound, integers
// by value, atoms by name, compounds by ARITY then functor then arguments left to right.
// Variables are ordered by (generation, name), which is total and deterministic — that is what
// lets `sort/2` remove duplicates reproducibly. Returns a negative value, zero, or a positive
// value in the manner of strcmp.
[[nodiscard]] auto compare_terms(const Term& a, const Term& b) -> int;

// ---------------------------------------------------------------------------
// The clause database.
// ---------------------------------------------------------------------------

// An indexed, mutable clause store.
//
// Two things distinguish it from the plain `Program` vector it is built from:
//
//  * FIRST-ARGUMENT INDEXING. Clauses are bucketed by predicate indicator and, within a
//    predicate, by the principal functor of the first head argument. A call with a bound first
//    argument only ever considers clauses whose first argument could unify with it, plus those
//    whose first argument is a variable. This is a pure performance property: candidates are
//    always returned in clause order, so the answers and their order are exactly what an
//    unindexed linear scan produces.
//
//  * STABLE CLAUSE IDENTITY. `retract` marks a clause dead rather than erasing it, and
//    `asserta` orders a clause ahead of the others rather than shifting them. A clause's
//    internal index therefore never moves, which is what makes it safe to mutate the database
//    from inside a running search — an active clause loop is holding indices.
//
// Copying a Database copies its clauses; the type is a value, and two copies are independent.
class Database {
public:
    Database() = default;

    // A database over `p`, keeping program order.
    [[nodiscard]] static auto from(Program p) -> Database;

    // A copy with `c` appended (fluent; the receiver is unchanged).
    [[nodiscard]] auto with_clause(Clause c) const -> Database;

    // Adds `c` as the LAST clause of its predicate. Rejects a clause for a builtin.
    auto assertz(Clause c) -> Result<void>;
    // Adds `c` as the FIRST clause of its predicate. Rejects a clause for a builtin.
    auto asserta(Clause c) -> Result<void>;

    // The live clauses, in clause order.
    [[nodiscard]] auto clauses() const -> Program;
    // How many clauses are live.
    [[nodiscard]] auto size() const -> std::size_t;
    // Whether any clause is defined for this indicator (used to tell an UNDEFINED predicate
    // apart from one that is defined and simply has no matching clause).
    [[nodiscard]] auto is_defined(std::string_view ind) const -> bool;

private:
    friend struct DatabaseAccess;
    struct Entry {
        Clause clause;
        std::int64_t order{};
        bool live{true};
    };
    std::vector<Entry> entries_;
    std::int64_t next_high_{0};
    std::int64_t next_low_{0};
};

// ---------------------------------------------------------------------------
// Solvers.
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Core operations.
// ---------------------------------------------------------------------------

// Robinson unification WITH occurs-check, applying the incoming substitution `in` as it goes.
// Returns the extended most-general-unifier substitution, or std::nullopt when the terms do
// not unify. The occurs-check failure (e.g. unifying X with f(X)) is a normal non-unification
// — it yields nullopt, NOT a MathError. The Result wrapper is reserved for genuine errors and
// is presently always the value branch.
[[nodiscard]] auto unify(const Term& a, const Term& b, const Substitution& in)
    -> Result<std::optional<Substitution>>;

// Resolves every variable in `t` against `s` to a fixed point, rebuilding compounds with
// their arguments resolved. unify never makes a cyclic substitution; in one built by hand, a
// variable met again inside its own binding is left as it is.
[[nodiscard]] auto apply_substitution(const Substitution& s, const Term& t) -> Term;

// SLD resolution over `program` for the conjunction `goals`, depth-first with backtracking,
// standardising each clause apart per activation via a deterministic rename counter. Answers
// are enumerated in a fixed order (clauses in program order, subgoals left-to-right) up to
// `max_solutions` (0 = all reachable within the budgets). Each returned substitution binds the
// query's variables (restricted to them; any residual internal variables are canonicalised so
// the output does not depend on the internal rename counter). A query with no solutions
// returns an empty vector. A malformed program/query returns domain_error.
//
// The query runs against its OWN copy of the program, so `assert/1` and `retract/1` are visible
// for the remainder of the query and then discarded. Hold a `Machine` for updates that persist
// across queries — a solver handed a `const Program&` cannot honestly claim to have changed it.
[[nodiscard]] auto solve(const Program& program, const std::vector<Term>& goals,
                         std::uint64_t max_solutions) -> Result<std::vector<Substitution>>;

// The first solution to `goals`, or std::nullopt if there is none within budget.
[[nodiscard]] auto solve_first(const Program& program, const std::vector<Term>& goals)
    -> Result<std::optional<Substitution>>;

// As `solve`, but against a database the caller owns, so database updates PERSIST in `db`.
[[nodiscard]] auto solve_in(Database& db, const std::vector<Term>& goals,
                            std::uint64_t max_solutions) -> Result<std::vector<Substitution>>;

// OR-parallel SLD resolution: the first goal's candidate clauses are explored as independent
// branches via parallel::transform_index (one branch per clause, each a stateless continuation
// with its own substitution, rename counter and database copy), and the branch results are
// concatenated in clause order. Byte-for-byte identical to solve() whenever the search completes
// within budget; because each branch carries its own (not a shared) step/depth budget, a query
// that exhausts the step budget mid-search may enumerate further here than serial solve() would.
//
// A query whose program contains a CUT or a DATABASE UPDATE is run serially instead. Both break
// the decomposition: a cut commits to one clause after the others have already been evaluated,
// and a side effect performed by a branch serial resolution would never have reached cannot be
// un-performed by the merge. Delegating keeps the contract callers rely on — the same answers
// as `solve` — rather than trading it for parallelism.
// Solves `goals` committed to ONE clause of the first goal's predicate.
//
// This is the unit of work OR-parallelism fans out over, and — because it is a pure function of
// its arguments with no shared state — it is also the unit a DISTRIBUTED shard can carry to
// another process. `solve_or_parallel` and `nimblecas.logic_dist` both call it, so the local and
// distributed decompositions cannot drift apart.
//
// Answers are restricted to the query's variables exactly as `solve` does, so concatenating
// every clause's answers IN CLAUSE ORDER yields precisely what `solve` returns. A `clause_index`
// out of range, or naming a clause for a different predicate, gives an EMPTY answer list rather
// than an error: not being an alternative is not a failure.
//
// The budget is PER BRANCH here, not a share of one global quota — the same honest caveat
// `solve_or_parallel` documents, and for the same reason: a branch cannot know what the others
// have spent without talking to them, and talking to them is what the decomposition avoids.
[[nodiscard]] auto solve_clause_branch(const Program& program, const std::vector<Term>& goals,
                                       std::size_t clause_index, std::uint64_t max_solutions)
    -> Result<std::vector<Substitution>>;

[[nodiscard]] auto solve_or_parallel(const Program& program, const std::vector<Term>& goals,
                                     std::uint64_t max_solutions)
    -> Result<std::vector<Substitution>>;

// ---------------------------------------------------------------------------
// Machine — a database that persists across queries.
// ---------------------------------------------------------------------------

// Owns a clause database, so `assert/1` and `retract/1` performed by one query are visible to
// the next. This is the only place in the module where a query's effects outlive it, and it is
// a separate type precisely so that the free `solve` functions can keep their pure reading.
class Machine {
public:
    [[nodiscard]] static auto create() -> Machine;
    [[nodiscard]] static auto from(Program p) -> Machine;

    // A copy with `c` appended (fluent; the receiver is unchanged).
    [[nodiscard]] auto with_clause(Clause c) const -> Machine;

    // Adds every clause of `p`, rejecting one that redefines a builtin.
    auto consult(Program p) -> Result<void>;

    // Runs a query against this machine's database, which the query may update.
    [[nodiscard]] auto solve(const std::vector<Term>& goals, std::uint64_t max_solutions)
        -> Result<std::vector<Substitution>>;
    [[nodiscard]] auto solve_first(const std::vector<Term>& goals)
        -> Result<std::optional<Substitution>>;

    [[nodiscard]] auto database() const -> const Database&;

private:
    Database db_;
};

}  // namespace nimblecas
