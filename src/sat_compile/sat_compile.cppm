// NimbleCAS SAT compiler — a CNF formula emitted as parallel C++, CUDA and Triton source.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.logic_compile` turns a Prolog program into source; this turns a CNF FORMULA into
// source, in the same three targets and with the same discipline: what comes out is code a
// compiler reads, never PTX and never a JIT.
//
// WHAT IS DATA-PARALLEL ABOUT SAT, AND WHAT IS NOT.
//
// This is the honest part, and it should be read before the API.
//
// CDCL — the algorithm every serious solver uses, and the one `nimblecas.sat` implements — CANNOT
// be emitted as a data-parallel kernel. Its power comes from clause learning, and each learned
// clause is derived by analysing the conflict that the PREVIOUS learned clauses led to. That is a
// sequential dependency chain by construction: there is no wavefront in it, no independent pieces
// to hand to lanes, and a "GPU CDCL solver" that claimed otherwise would be claiming something
// false. For a hard formula, `nimblecas.sat`'s `cdcl` on one core beats anything emitted here.
//
// What IS data-parallel is EVALUATING MANY ASSIGNMENTS AT ONCE. A clause under a fixed assignment
// is an OR of literals; a formula is an AND of clauses; and both are bitwise operations that do
// not care how many assignments are packed into a word. Pack 64 assignments into a `uint64_t` and
// one AND evaluates all 64. Pack eight of those into a vector register and one instruction
// evaluates 512. Give a GPU a million such blocks and it evaluates 64 million assignments per
// launch. That is a real algorithm with a real speedup, and it is what this module emits.
//
// The cost of that honesty is stated just as plainly: the emitted solver is COMPLETE BUT
// EXPONENTIAL. It enumerates every one of the 2^n assignments. There is no learning, no
// propagation and no backtracking to prune with -- the whole point is that there are no branches
// to diverge on. That makes it excellent up to roughly 30 variables on a GPU and roughly 26 on a
// CPU, and useless well before 60. Above that range, use `nimblecas.sat`. This module refuses
// nothing in that range because the emitted code stays CORRECT however long it would run; what it
// will not do is pretend the run is short.
//
// HOW A VARIABLE BECOMES A BIT PATTERN.
//
// Number the assignments 0, 1, 2, ... and let block b cover assignments [64b, 64b + 64). Variable
// v (1-based, so index i = v - 1) takes the value of bit i of the assignment number. Within a
// block the low six bits vary and the rest do not, so:
//
//   * i < 6: the variable's 64 values form a FIXED pattern, the same in every block. Index 0 is
//     0xAAAA...A (alternating), index 1 is 0xCCCC...C, and so on up to index 5, which is
//     0xFFFFFFFF00000000. These are compile-time constants in the emitted code.
//   * i >= 6: the variable is CONSTANT across the whole block, equal to bit (i - 6) of b. It
//     emits as `0 - ((b >> (i - 6)) & 1)`, which is all-ones or all-zeros with no branch.
//
// So every literal is a word, every clause an OR of words, and the formula an AND of clauses --
// straight-line code with no data-dependent control flow anywhere, which is exactly why it
// vectorises and exactly why it suits a GPU. The formula is BAKED IN as constants: that is the
// compilation, and it is what lets the compiler fold, reassociate and schedule the whole thing.
//
// THE ANSWER IS THE SMALLEST SATISFYING ASSIGNMENT, on every target. Not "a" satisfying
// assignment: the smallest. Lanes are searched by lowest set bit and blocks are reduced by
// minimum, so a CPU run, a SIMD run, a CUDA run and a Triton run over the same formula return the
// same number. That is a testable claim rather than a hope, and the tests check it -- a solver
// whose answer depended on the thread count would be far harder to trust.

export module nimblecas.sat_compile;

import std;
import nimblecas.core;
import nimblecas.sat;

export namespace nimblecas::sat_compile {

// The three source languages, matching `nimblecas.logic_compile`'s vocabulary so a caller that
// knows one compiler knows the other.
enum class Target : std::uint8_t { cpp, cuda, triton };

// WHICH ALGORITHM IS EMITTED, and the choice is not a tuning knob -- the two answer different
// questions and fail in different ways.
//
//   exhaustive: COMPLETE. Enumerates every assignment, so it settles satisfiable AND
//     unsatisfiable. Bit-parallel, branch-free, and capped by 2^n: excellent to about thirty
//     variables and useless well before sixty. It is the right choice only when the formula is
//     small enough that a definite UNSAT is worth having.
//
//   walksat: INCOMPLETE, and that is the whole trade. Stochastic local search cannot prove
//     unsatisfiability -- it can only ever exhibit a model or run out of flips -- so a formula it
//     does not solve is `unknown` and never `unsatisfiable`. In exchange it does not care about
//     2^n at all: it scales to thousands of variables and hundreds of thousands of clauses, which
//     is the range real formulas live in. The parallelism is ACROSS WALKERS, each an independent
//     random walk, which is as close to embarrassing as parallelism gets.
enum class Strategy : std::uint8_t { exhaustive, walksat };

// WHICH LOCAL-SEARCH RULE, when the strategy is `walksat`. All four share the outer walk -- pick
// an unsatisfied clause, flip one of its variables -- and differ ONLY in which variable they pick.
// That is the whole design space of stochastic local search for SAT, and these are the rules that
// have actually won competitions.
//
//   skc         WalkSAT/SKC (Selman, Kautz, Cohen 1994). If some variable breaks nothing, take it;
//               otherwise flip a coin between a random variable of the clause and the one that
//               breaks fewest. The baseline every later rule is measured against, and still
//               respectable.
//
//   probsat     probSAT (Balint & Schoning 2012), which won the random track of the SAT
//               Competition. It abandons the greedy/random dichotomy entirely: every variable in
//               the clause gets a probability that DECAYS WITH ITS BREAK COUNT, and one draw
//               picks among them. There is no noise parameter to tune and no special case for a
//               free move -- a break of zero simply gets the largest weight. Simpler than what it
//               beat, which is the interesting part.
//
//   novelty_plus       Novelty+ (McAllester, Selman & Kautz 1997; Hoos 1999). Ranks the clause's
//               variables by score and consults AGE: if the best variable is the one flipped most
//               recently, it is probably being undone, so the second best is taken with some
//               probability instead. The `+` is Hoos's fix for the stagnation the original
//               suffered -- a small chance of a uniformly random walk step, which is what makes
//               it probabilistically approximately complete rather than able to loop forever.
//
//   adaptive_novelty_plus  AdaptNovelty+ (Hoos 2002). Novelty+ with the noise TUNED BY THE SEARCH
//               ITSELF: when the best unsatisfied-clause count stops improving the noise rises,
//               and when it improves again the noise falls back. It removes the parameter that
//               mattered most and was hardest to set, which is why it stayed competitive for a
//               decade.
enum class SlsVariant : std::uint8_t { skc, probsat, novelty_plus, adaptive_novelty_plus };

// How much a variable count costs. `max_variables` is the representability limit, not a taste
// judgement: assignment numbers are unsigned 64-bit and `~0` is reserved as the "no solution"
// sentinel, so 63 variables is where the numbering itself runs out.
inline constexpr std::size_t max_variables = 63;

// Assignments evaluated by one word, and by one emitted SIMD group. The group is eight words
// wide, which is one AVX-512 register; on a narrower machine the compiler splits it, and the
// emitted code is identical either way.
inline constexpr std::uint64_t assignments_per_block = 64;
inline constexpr std::uint64_t blocks_per_group = 8;

struct CompileOptions {
    Target target{Target::cpp};
    Strategy strategy{Strategy::exhaustive};
    // Base name for the emitted entry points, e.g. "puzzle" yields `puzzle_solve`.
    std::string entry{"formula"};
    // C++ only. The vector-extension path, eight blocks at a time.
    bool emit_simd{true};
    // C++ only. A std::jthread fan-out over disjoint block ranges, reduced by minimum so the
    // answer does not depend on the thread count.
    bool emit_parallel{true};

    // ---- walksat only ----
    // Independent random walks. Each has its own seed and its own state, so they never
    // communicate; this is the axis the emitted code parallelises over.
    std::uint32_t walkers{64};
    // Flips per walker before it gives up. The single knob that trades time for solve rate.
    std::uint64_t max_flips{100000};
    // The random-walk probability, as an integer PERCENT rather than a double: the decision is
    // then exact and identical on every machine, where a float comparison could differ. 50 is a
    // reasonable default for 3-SAT; the literature's 0.5 to 0.57 band lives here.
    std::uint32_t noise_percent{50};
    // Walkers are seeded from this, deterministically, so the same base seed gives the same
    // answer whatever order they finish in.
    std::uint64_t base_seed{0x9E3779B97F4A7C15ULL};
    // Which variable-choice rule the walk uses.
    SlsVariant variant{SlsVariant::skc};
};

// Whether this formula can be compiled at all, and why not when it cannot.
//
// `domain_error` for a malformed CNF -- zero variables, a literal of 0, or a literal naming a
// variable outside 1..num_vars. An EMPTY clause is accepted and compiles to a formula no
// assignment satisfies, because that is what an empty clause means; an empty clause LIST is
// accepted and every assignment satisfies it.
//
// The `max_variables` cap applies to `exhaustive` ALONE. It is the enumerator's limit, not SAT's:
// exhaustive search numbers every assignment in a 64-bit word and so runs out at 63 variables,
// while a random walk never numbers an assignment and has no such ceiling. Applying one cap to
// both would have made the walker refuse exactly the formulas it exists for.
[[nodiscard]] auto is_compilable_for(const Cnf& cnf, Strategy strategy) -> Result<void>;

// Shorthand for the exhaustive strategy, which is what this asked before there was a choice.
[[nodiscard]] auto is_compilable(const Cnf& cnf) -> Result<void>;

// Emits the solver source for `cnf`.
//
// The returned text is complete and standalone: it includes what it needs, defines what it uses,
// and depends on no NimbleCAS header. That is deliberate -- emitted code is meant to be dropped
// into another build, and a hidden dependency discovered at link time is the worst place to find
// one.
//
// `domain_error` when `is_compilable` refuses, or when `entry` is not a valid identifier.
[[nodiscard]] auto compile(const Cnf& cnf, const CompileOptions& opts) -> Result<std::string>;

// The smallest satisfying assignment of `cnf`, or nullopt when there is none, computed by exactly
// the algorithm the emitted code implements.
//
// This exists to be the ORACLE: emitted C++, emitted CUDA and emitted Triton must all agree with
// it, and a test can check that without a GPU or a compiler in the loop. It is not the fast path
// and is not meant to be -- for a real solve, use `nimblecas.sat`.
//
// `not_converged` if the enumeration would exceed `max_blocks` blocks, so a caller can bound the
// work rather than discover its size by waiting.
[[nodiscard]] auto reference_solve(const Cnf& cnf, std::uint64_t max_blocks)
    -> Result<std::optional<std::uint64_t>>;

// The model as `nimblecas.sat` represents it -- one bool per variable, `model[v - 1]` for
// variable v -- given an assignment number from any of the solvers above.
[[nodiscard]] auto model_of(std::uint64_t assignment, std::size_t num_vars) -> std::vector<bool>;

// What a WalkSAT run found.
struct WalkResult {
    bool found{false};
    // The lowest-indexed walker that succeeded; meaningless when `found` is false.
    std::uint32_t walker{0};
    std::vector<bool> model;
    // Walkers actually run. Fewer than requested when one succeeded early, which is the honest
    // way to report that the rest were never needed.
    std::uint32_t walkers_run{0};
};

// Runs the emitted WalkSAT algorithm in process, EXACTLY as the generated code runs it: the same
// seeding, the same move rule, the same tie-breaks, the same walker ordering.
//
// This is the ORACLE. Emitted C++ and emitted CUDA are checked against it, and because the walk
// is a pure function of (base_seed, walker index) the check is for an identical model rather than
// merely a satisfying one. It is not the fast path; for a real solve, run the emitted code.
//
// INCOMPLETE, and the return type says so: `found` false means no walk succeeded within its
// budget, which is UNKNOWN and never a proof of unsatisfiability.
//
// `domain_error` for a malformed formula, zero walkers, or a noise percentage above 100.
[[nodiscard]] auto reference_walksat(const Cnf& cnf, std::uint32_t walkers,
                                     std::uint64_t max_flips, std::uint32_t noise_percent,
                                     std::uint64_t base_seed) -> Result<WalkResult>;

}  // namespace nimblecas::sat_compile
