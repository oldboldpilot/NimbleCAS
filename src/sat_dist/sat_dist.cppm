// NimbleCAS distributed SAT — portfolio and cube-and-conquer as task graphs over SGEE.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.sat` already has the unit of distributed work and says so: `solve_shard` is one
// portfolio worker, keyed only by (shard index, base seed), with no shared state. This module
// takes that unit and the cube decomposition below and expresses both as `nimblecas.taskdag`
// graphs, which any `Executor` runs -- the serial reference, the local parallel one, or the SGEE
// distributed executor over a broker.
//
// TWO DECOMPOSITIONS, AND THEY ANSWER DIFFERENT QUESTIONS.
//
// PORTFOLIO runs differently-configured solvers on the WHOLE formula and takes the first useful
// answer. It is the right shape when a formula is probably satisfiable, since one lucky
// configuration finishes the job and the rest are wasted work that cost nothing. Its weakness is
// that it inherits every worker's budget: if no worker is complete, the merged verdict is
// `unknown`, and `unknown` is all it can honestly say.
//
// CUBE-AND-CONQUER splits the search SPACE instead. Fixing k variables to every one of their 2^k
// combinations partitions the assignments exactly, so each cube is a smaller independent formula
// and the verdicts compose: SATISFIABLE if any cube is, UNSATISFIABLE only if EVERY cube is. That
// second half is what portfolio cannot give -- a complete UNSAT proof across a cluster -- and it
// is the reason both are here rather than just the simpler one.
//
// The partition is exact, which matters more than it might look. Because the cubes are disjoint
// and cover everything, no assignment is tested twice and none is missed, so the merged verdict
// is the verdict of the original formula rather than an approximation of it.
//
// WHAT THE MERGE GUARANTEES. Both reductions are associative and order-independent, so the answer
// does not depend on which worker finished first or how many there were. Where several cubes are
// satisfiable, the model from the LOWEST cube index wins -- a rule, not a race. A caller can run
// the same formula on one thread or a hundred machines and compare the results directly, and the
// tests do exactly that.
//
// EVERY MODEL IS VERIFIED BEFORE IT IS RETURNED, by `verify_assignment` against the ORIGINAL
// formula rather than the restricted cube. A cube's solver only ever saw a formula with extra unit
// clauses; checking its model against the real thing is what makes a returned `satisfiable`
// trustworthy, and a model that fails that check is reported as `undefined_value` rather than
// passed on.

export module nimblecas.sat_dist;

import std;
import nimblecas.core;
import nimblecas.sat;
import nimblecas.taskdag;

export namespace nimblecas::sat_dist {

// The registered operations, versioned because a wire format is part of the contract between a
// coordinator and a worker that may be running a different build.
inline constexpr std::string_view portfolio_op_id = "nimblecas.sat.portfolio_shard/v1";
inline constexpr std::string_view cube_op_id = "nimblecas.sat.cube_shard/v1";

// The most variables a cube split may fix. 2^k cubes are built eagerly, so this is the point at
// which the GRAPH itself becomes the problem rather than the search.
inline constexpr std::size_t max_cube_vars = 20;

// A formula with more variables is not sent, and not accepted: a solver takes memory for each of them, whether a clause
// has it or not.
inline constexpr std::size_t max_wire_vars = std::size_t{1} << 26U;

// A larger portfolio is a domain_error: each shard is a task with a copy of the formula.
inline constexpr std::size_t max_portfolio_shards = std::size_t{1} << 16U;

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------
//
// Little-endian fixed-width integers, the same convention `nimblecas.taskdag_sgee` uses for
// envelope framing. A CNF travels as its literals; a verdict travels as a byte plus the model.

[[nodiscard]] auto encode_cnf(const Cnf& cnf) -> Result<Payload>;
[[nodiscard]] auto decode_cnf(std::span<const std::byte> bytes) -> Result<Cnf>;
[[nodiscard]] auto encode_result(const SatResult& r) -> Result<Payload>;
[[nodiscard]] auto decode_result(std::span<const std::byte> bytes) -> Result<SatResult>;

// ---------------------------------------------------------------------------
// Running.
// ---------------------------------------------------------------------------

// Registers both operations. BOTH the coordinator and every worker must call this on their own
// registry at startup: the distributed executor ships an op id and arguments, never code.
[[nodiscard]] auto register_ops(TaskRegistry& reg) -> Result<void>;

// The cubes of a k-variable split: `cube_index` fixes variable v (1-based, v <= cube_vars) to bit
// (v-1) of the index. Returns the formula restricted to that cube, which is the original clauses
// with one unit clause appended per fixed variable.
//
// Exposed because it is the whole content of the decomposition, and a caller checking that the
// cubes really do partition the space should be able to look at them.
//
// `domain_error` if `cube_vars` exceeds the variable count or `max_cube_vars`, or if `cube_index`
// is out of range for that many variables.
[[nodiscard]] auto cube_of(const Cnf& cnf, std::size_t cube_vars, std::uint64_t cube_index)
    -> Result<Cnf>;

// Builds the portfolio graph: one task per shard, each carrying the whole formula and its own
// (index, seed), with no dependencies between them.
[[nodiscard]] auto build_portfolio_graph(const TaskRegistry& reg, const Cnf& cnf,
                                         std::uint64_t base_seed, std::size_t shards)
    -> Result<TaskGraph>;

// Builds the cube graph: one task per cube, 2^cube_vars of them.
[[nodiscard]] auto build_cube_graph(const TaskRegistry& reg, const Cnf& cnf, std::size_t cube_vars,
                                    std::uint64_t max_conflicts) -> Result<TaskGraph>;

// Runs the portfolio across `exec` and merges with the reduction `solve_portfolio` uses: a
// definitive UNSAT wins; otherwise the model from the lowest shard index; otherwise `unknown`.
//
// Equal to `nimblecas.sat`'s in-process `solve_portfolio` for the same formula, seed and worker
// count -- which is the contract, and what the tests assert on both executors.
//
// `domain_error` for a malformed formula or `shards == 0`.
[[nodiscard]] auto solve_portfolio_distributed(const Cnf& cnf, std::uint64_t base_seed,
                                               std::size_t shards, Executor& exec)
    -> Result<SatResult>;

// Runs the cube decomposition across `exec` and merges.
//
// The verdict is COMPLETE when every cube's own solver was complete: `satisfiable` as soon as one
// cube is, `unsatisfiable` only when all of them are, and `unknown` when no cube found a model and
// at least one hit its conflict budget -- because then the formula's status genuinely is not
// known, and saying `unsatisfiable` there would be a wrong answer rather than a cautious one.
//
// `max_conflicts` of 0 means no budget: each cube runs its CDCL to a definitive verdict, so the
// result is always complete. That is the right setting when completeness is the point and the
// wrong one when a stuck cube would hold up the run.
//
// `domain_error` for a malformed formula, or a `cube_vars` outside 1..min(num_vars, max_cube_vars).
[[nodiscard]] auto solve_cubes_distributed(const Cnf& cnf, std::size_t cube_vars,
                                           std::uint64_t max_conflicts, Executor& exec)
    -> Result<SatResult>;

}  // namespace nimblecas::sat_dist
