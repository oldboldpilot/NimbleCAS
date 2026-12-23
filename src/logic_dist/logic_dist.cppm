// NimbleCAS distributed logic — SLD resolution as a task graph over SGEE.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.logic` already decomposes a query into independent OR-branches: one per candidate
// clause of the first goal, each a pure function of its arguments with its own substitution,
// rename counter, step budget and database copy. `solve_or_parallel` fans those across threads.
// This module fans the SAME branches across PROCESSES, by expressing them as a `TaskGraph` of
// `nimblecas.taskdag` tasks — which any `Executor` can run: the serial reference, the local
// parallel one, or `nimblecas.taskdag_sgee`'s distributed executor over a broker.
//
// The decomposition is not re-derived here. `solve_clause_branch` is the unit of work in both
// cases, so the local and distributed paths cannot drift apart — a bug fixed in one is fixed in
// both, and a test that pins one pins the other.
//
// WHAT CROSSES THE WIRE, and why it is Prolog text.
//
// A `TaskFn` is `Result<Payload>(span<const Payload>)` — opaque bytes in, opaque bytes out. A
// shard therefore has to be serialised, and this module writes it as PROLOG TEXT, read back by
// `nimblecas.logic_parser`. That is a deliberate choice over inventing a binary format:
//
//   * the reader and writer are already implemented, already tested, and already hold a
//     round-trip guarantee — what the writer emits, the reader reads back as the same term;
//   * a shard on the wire is READABLE, so a stuck worker's payload can be inspected by a person
//     rather than hex-dumped;
//   * there is one term representation in the system rather than two that can disagree.
//
// The cost is size, and it is the right trade for a payload whose cost is dominated by the
// search it triggers rather than by its own bytes.
//
// Variables are encoded EXPLICITLY as `v(Name, Generation)` rather than written as source
// variables. Source syntax cannot express a variable's rename generation — `to_source` renders a
// standardised-apart variable as a NAME, which reads back as a different variable with
// generation 0. For ordinary program text that is harmless; for a shard it would silently merge
// variables that the solver had carefully kept apart. Being explicit costs a few bytes and
// removes the whole class of failure.
//
// THE FAN-OUT IS ONE LEVEL DEEP. This is the honest limit of the design and worth stating
// before anyone measures it and is surprised.
//
// A shard runs a COMPLETE sub-derivation in its own process — depth-first, with backtracking,
// to exhaustion or to its budget — and returns every answer it found. The graph is therefore
// STATIC: one task per top-level clause, no dependencies, known before the run starts. That is
// what lets an ordinary `TaskGraph` express it at all, because a `TaskFn` receives only its
// argument bytes and has no handle on the broker: a worker CANNOT enqueue new work, so a
// decomposition that discovered tasks as it went could not be expressed this way.
//
// The consequence is that parallelism is bounded by the number of candidate clauses at the top
// goal. A query whose first goal has two clauses uses two workers however deep the search below
// them runs, and a deeply recursive query over a single clause distributes to exactly one.
//
// Lifting it does NOT need new SGEE plumbing, which is the useful part: a shard that hits its
// budget could return a CONTINUATION — the goal list and substitution it stopped at — and a
// coordinator loop could build a fresh graph from those continuations and run another wave.
// `TaskGraph` is immutable-by-append and a per-wave graph is cheap, so adaptive splitting is a
// coordinator-side loop over successive static graphs rather than a change to the substrate.
// That is future work, and it is deliberately not pretended to here.
//
// WHAT IS REFUSED, and why refusing is right.
//
// A program containing a CUT or a DATABASE UPDATE is not distributable, exactly as it is not
// OR-parallelisable: a cut commits to one clause after the others have already been evaluated,
// and a side effect performed by a shard that serial resolution would never have reached cannot
// be un-performed by the merge. `solve_distributed` runs such a program SERIALLY rather than
// refusing outright, because the contract callers rely on is the ANSWERS — the same ones
// `solve` gives — and delegating keeps that contract while a refusal would break it.

export module nimblecas.logic_dist;

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.logic_parser;
import nimblecas.taskdag;

export namespace nimblecas::logic_dist {

// The registered operation a shard runs under. Versioned, because the wire format is part of the
// contract between a coordinator and a worker that may be running a different build: bumping the
// version is how an incompatible change announces itself instead of being discovered as a
// mis-parsed payload.
inline constexpr std::string_view shard_op_id = "nimblecas.logic.sld_shard/v1";

// One unit of distributed work: prove `goals` against `program`, committed to the clause at
// `clause_index`, for at most `max_solutions` answers (0 = all within budget).
struct Shard {
    Program program;
    std::vector<Term> goals;
    std::size_t clause_index{0};
    std::uint64_t max_solutions{0};
};

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------

// Encodes a shard as Prolog text. Fails with `domain_error` on a malformed program or query —
// the same conditions `solve` refuses, checked HERE so a shard is never sent to a worker that
// can only fail on arrival.
[[nodiscard]] auto encode_shard(const Shard& shard) -> Result<Payload>;

// Reads a shard back. `syntax_error` when the bytes are not the text this module writes.
[[nodiscard]] auto decode_shard(std::span<const std::byte> bytes) -> Result<Shard>;

// Encodes answers — a list of substitutions, each a list of variable bindings.
[[nodiscard]] auto encode_answers(const std::vector<Substitution>& answers) -> Result<Payload>;

[[nodiscard]] auto decode_answers(std::span<const std::byte> bytes)
    -> Result<std::vector<Substitution>>;

// ---------------------------------------------------------------------------
// Running.
// ---------------------------------------------------------------------------

// Registers the shard operation. BOTH the coordinator and every worker must call this on their
// own registry at startup: the distributed executor ships an op id and arguments, never code, so
// a worker that has not registered the op cannot run the shard it is handed.
[[nodiscard]] auto register_ops(TaskRegistry& reg) -> Result<void>;

// Whether `goals` against `program` can be fanned out at all. False for a leading builtin or
// control construct (which resolves against no clause), and for a program containing a cut or a
// database update (whose effects a speculative shard cannot take back).
[[nodiscard]] auto is_distributable(const Program& program, const std::vector<Term>& goals)
    -> bool;

// Builds the task graph: one named task per clause of the first goal's predicate, each carrying
// its shard as a bound literal, with no dependencies between them — OR-branches are independent
// by construction, which is exactly why this decomposition is the one worth distributing.
//
// `domain_error` when the query is not distributable; check with `is_distributable` first if you
// want to choose a different strategy rather than be refused.
[[nodiscard]] auto build_shard_graph(const TaskRegistry& reg, const Program& program,
                                     const std::vector<Term>& goals,
                                     std::uint64_t max_solutions) -> Result<TaskGraph>;

// Solves `goals` by running the shard graph on `exec`, then merging the per-clause answers in
// CLAUSE ORDER.
//
// The result is what `solve` returns, and that is the whole point: `exec` may be the serial
// executor, the local parallel one, or a distributed one over a broker, and the answers must not
// be able to tell which. A query that cannot be distributed is run serially rather than refused.
[[nodiscard]] auto solve_distributed(const Program& program, const std::vector<Term>& goals,
                                     std::uint64_t max_solutions, Executor& exec)
    -> Result<std::vector<Substitution>>;

}  // namespace nimblecas::logic_dist
