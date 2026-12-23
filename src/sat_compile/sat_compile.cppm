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

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas::sat_compile {

namespace {

// The six fixed patterns. Pattern[i] has bit L set exactly when bit i of L is set, which is the
// value of variable index i for the assignment in lane L.
constexpr std::array<std::uint64_t, 6> lane_patterns{
    0xAAAAAAAAAAAAAAAAULL,  // i = 0: every other lane
    0xCCCCCCCCCCCCCCCCULL,  // i = 1
    0xF0F0F0F0F0F0F0F0ULL,  // i = 2
    0xFF00FF00FF00FF00ULL,  // i = 3
    0xFFFF0000FFFF0000ULL,  // i = 4
    0xFFFFFFFF00000000ULL,  // i = 5: the top half of the block
};

[[nodiscard]] auto is_identifier(std::string_view s) -> bool {
    if (s.empty() || s.size() > 128) {
        return false;
    }
    if ((std::isalpha(static_cast<unsigned char>(s.front())) == 0) && s.front() != '_') {
        return false;
    }
    return std::ranges::all_of(s, [](char c) {
        return (std::isalnum(static_cast<unsigned char>(c)) != 0) || c == '_';
    });
}

[[nodiscard]] auto var_of(std::int64_t lit) -> std::size_t {
    const std::uint64_t mag = lit < 0 ? (0ULL - static_cast<std::uint64_t>(lit))
                                      : static_cast<std::uint64_t>(lit);
    return static_cast<std::size_t>(mag);
}

[[nodiscard]] auto hex64(std::uint64_t v) -> std::string {
    return std::format("0x{:016X}ULL", v);
}

// The word holding variable index `i`'s value across one 64-assignment block.
[[nodiscard]] auto block_word_cpp(std::size_t i, std::string_view block) -> std::string {
    if (i < lane_patterns.size()) {
        return hex64(lane_patterns[i]);
    }
    return std::format("(0ULL - (({} >> {}) & 1ULL))", block, i - lane_patterns.size());
}

// The same for a SIMD group of eight consecutive blocks, covering 512 assignments.
//
// Three regimes rather than two, because the eight LANES of the group are eight consecutive block
// numbers: indices 6, 7 and 8 vary between lanes and are therefore lane-constant vectors, and only
// index 9 upward is constant across the whole group.
[[nodiscard]] auto group_word_cpp(std::size_t i, std::string_view group, std::string_view entry)
    -> std::string {
    if (i < lane_patterns.size()) {
        return std::format("nc_{}_splat({})", entry, hex64(lane_patterns[i]));
    }
    const std::size_t b = i - lane_patterns.size();
    if (b < 3) {
        std::string lanes;
        for (const std::uint64_t lane : std::views::iota(std::uint64_t{0}, blocks_per_group)) {
            if (!lanes.empty()) {
                lanes += ", ";
            }
            lanes += ((lane >> b) & 1ULL) != 0 ? "~0ULL" : "0ULL";
        }
        return std::format("nc_{}_u64x8{{{}}}", entry, lanes);
    }
    return std::format("nc_{}_splat(0ULL - (({} >> {}) & 1ULL))", entry, group, b - 3);
}

// One clause as an OR of literal words. An EMPTY clause is falsity, and emits as the zero word --
// which is exactly right, since ANDing it leaves nothing satisfied.
[[nodiscard]] auto clause_expr(const std::vector<std::int64_t>& clause,
                               const std::function<std::string(std::size_t)>& word,
                               std::string_view zero) -> std::string {
    if (clause.empty()) {
        return std::string(zero);
    }
    std::string out;
    for (const std::int64_t lit : clause) {
        if (!out.empty()) {
            out += " | ";
        }
        const std::string w = word(var_of(lit) - 1);
        out += lit < 0 ? std::format("~({})", w) : w;
    }
    return std::format("({})", out);
}

// ---------------------------------------------------------------------------
// C++ emission.
// ---------------------------------------------------------------------------

[[nodiscard]] auto emit_cpp(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    std::string out;

    out += std::format(
        "// Generated by nimblecas.sat_compile. Do not edit.\n"
        "//\n"
        "// A complete SAT solver for one fixed formula: {} variables, {} clauses, baked in as\n"
        "// straight-line bitwise code with no data-dependent branching. Each 64-bit word carries\n"
        "// 64 candidate assignments at once, so one AND evaluates 64 of them.\n"
        "//\n"
        "// COMPLETE BUT EXPONENTIAL: this enumerates all 2^{} assignments. It has no propagation\n"
        "// and no learning to prune with -- that absence is what makes it branch-free and fast\n"
        "// per assignment, and it is also why a CDCL solver wins on any formula large enough to\n"
        "// need one.\n"
        "//\n"
        "// Every entry point returns the SMALLEST satisfying assignment, or nc_{}_none. The answer\n"
        "// does not depend on the thread count.\n\n",
        cnf.num_vars, cnf.clauses.size(), cnf.num_vars, e);

    // `import std;` rather than headers. Rules 11/12/41 govern the code this emitter WRITES
    // as much as the emitter itself -- a generated file is still project source, and the widths
    // below are the fixed-width names for the same reason.
    //
    // Two emitted solvers are meant to be includable in ONE translation unit, so this import has
    // to survive appearing after declarations another include already made. In a non-module
    // translation unit it does, and importing the same module twice is fine.
    out += "import std;\n\n";

    out += std::format("inline constexpr std::uint32_t nc_{}_vars = {};\n", e, cnf.num_vars);
    out += std::format("inline constexpr std::uint64_t nc_{}_none = ~0ULL;\n", e);
    out += std::format("inline constexpr std::uint64_t nc_{}_blocks = {}ULL;\n\n", e,
                       cnf.num_vars <= 6 ? 1ULL : (1ULL << (cnf.num_vars - 6)));

    // ---- scalar block kernel ----
    out += std::format(
        "// The satisfying lanes of block `b`, one bit per assignment in [64b, 64b + 64).\n"
        "//\n"
        "// `b` is [[maybe_unused]] because whether it is read depends on the FORMULA: the first\n"
        "// six variables are constant lane patterns, so a formula of six variables or fewer\n"
        "// names the block index nowhere.\n"
        "[[nodiscard]] constexpr auto nc_{}_block([[maybe_unused]] std::uint64_t b) noexcept\n"
        "    -> std::uint64_t {{\n"
        "    std::uint64_t sat = ~0ULL;\n",
        e);
    const auto scalar_word = [](std::size_t i) { return block_word_cpp(i, "b"); };
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        out += std::format("    sat &= {};\n", clause_expr(clause, scalar_word, "0ULL"));
    }
    if (cnf.num_vars < 6) {
        // Fewer than six variables do not fill a block, so the lanes above 2^n repeat assignments
        // that do not exist. Masking them off is what keeps "smallest satisfying assignment"
        // meaningful for a tiny formula.
        out += std::format("    sat &= {};  // only 2^{} lanes are real assignments\n",
                           hex64((1ULL << (1ULL << cnf.num_vars)) - 1ULL), cnf.num_vars);
    }
    out += "    return sat;\n}\n\n";

    out += std::format(
        "// The smallest satisfying assignment in blocks [first, first + count), or nc_{0}_none.\n"
        "[[nodiscard]] constexpr auto {0}_solve_range(std::uint64_t first,\n"
        "                                            std::uint64_t count) noexcept\n"
        "    -> std::uint64_t {{\n"
        "    for (std::uint64_t b = first; b < first + count; ++b) {{\n"
        "        const std::uint64_t sat = nc_{0}_block(b);\n"
        "        if (sat != 0ULL) {{\n"
        "            // std::countr_zero rather than the GNU count-trailing-zeros builtin:\n"
        "            // the same instruction here, and defined by the standard rather than by\n"
        "            // whichever compiler happens to be reading this.\n"
        "            return (b << 6) | static_cast<std::uint64_t>(std::countr_zero(sat));\n"
        "        }}\n"
        "    }}\n"
        "    return nc_{0}_none;\n"
        "}}\n\n",
        e);

    // ---- SIMD ----
    if (opts.emit_simd) {
        out += std::format(
            "// Eight blocks -- 512 assignments -- per iteration, through a compiler vector type.\n"
            "//\n"
            "// A vector extension rather than intrinsics, deliberately: the same source compiles\n"
            "// to one AVX-512 instruction, to a pair of AVX2 instructions, or to scalar code,\n"
            "// according to the -march the caller builds with, and the RESULT is identical in\n"
            "// every case. There is no ISA dispatch here to get wrong.\n"
            "//\n"
            "// The vector type and its splat carry the entry name, like everything else here.\n"
            "// Two emitted solvers must be includable in ONE translation unit, and a shared\n"
            "// unprefixed helper collides the moment anyone tries.\n"
            "using nc_{0}_u64x8 [[gnu::vector_size(64)]] = std::uint64_t;\n\n"
            "[[nodiscard]] constexpr auto nc_{0}_splat(std::uint64_t v) noexcept\n"
            "    -> nc_{0}_u64x8 {{\n"
            "    return nc_{0}_u64x8{{v, v, v, v, v, v, v, v}};\n"
            "}}\n\n"
            "// The satisfying lanes of the eight blocks 8g .. 8g+7, one word per block.\n"
            "// `g` is [[maybe_unused]] for the same reason as `b` above, one regime later:\n"
            "// three more indices vary between the lanes of a group, so the group number is\n"
            "// first read at the tenth variable.\n"
            "[[nodiscard]] constexpr auto nc_{0}_group([[maybe_unused]] std::uint64_t g) noexcept\n"
            "    -> nc_{0}_u64x8 {{\n"
            "    nc_{0}_u64x8 sat = nc_{0}_splat(~0ULL);\n",
            e);
        const auto simd_word = [&e](std::size_t i) { return group_word_cpp(i, "g", e); };
        for (const std::vector<std::int64_t>& clause : cnf.clauses) {
            out += std::format(
                "    sat &= {};\n",
                clause_expr(clause, simd_word, std::format("nc_{}_splat(0ULL)", e)));
        }
        if (cnf.num_vars < 6) {
            out += std::format("    sat &= nc_{}_splat({});\n", e,
                               hex64((1ULL << (1ULL << cnf.num_vars)) - 1ULL));
        }
        out += "    return sat;\n}\n\n";

        out += std::format(
            "// As {0}_solve_range, eight blocks at a time. Same answer, by construction: the\n"
            "// lanes are scanned in block order and the lowest set bit wins.\n"
            "[[nodiscard]] constexpr auto {0}_solve_range_simd(std::uint64_t first,\n"
            "                                                 std::uint64_t count) noexcept\n"
            "    -> std::uint64_t {{\n"
            "    std::uint64_t b = first;\n"
            "    const std::uint64_t last = first + count;\n"
            "    // Lead-in until the group boundary, so groups stay aligned to multiples of 8.\n"
            "    for (; b < last && (b % 8ULL) != 0ULL; ++b) {{\n"
            "        const std::uint64_t sat = nc_{0}_block(b);\n"
            "        if (sat != 0ULL) {{\n"
            "            return (b << 6) | static_cast<std::uint64_t>(std::countr_zero(sat));\n"
            "        }}\n"
            "    }}\n"
            "    for (; b + 8ULL <= last; b += 8ULL) {{\n"
            "        const nc_{0}_u64x8 sat = nc_{0}_group(b / 8ULL);\n"
            "        for (std::uint32_t lane = 0; lane < 8U; ++lane) {{\n"
            "            if (sat[lane] != 0ULL) {{\n"
            "                return ((b + lane) << 6) |\n"
            "                       static_cast<std::uint64_t>(std::countr_zero(sat[lane]));\n"
            "            }}\n"
            "        }}\n"
            "    }}\n"
            "    for (; b < last; ++b) {{\n"
            "        const std::uint64_t sat = nc_{0}_block(b);\n"
            "        if (sat != 0ULL) {{\n"
            "            return (b << 6) | static_cast<std::uint64_t>(std::countr_zero(sat));\n"
            "        }}\n"
            "    }}\n"
            "    return nc_{0}_none;\n"
            "}}\n\n",
            e);
    }

    // ---- whole-space entry points ----
    const std::string range_fn =
        opts.emit_simd ? std::format("{}_solve_range_simd", e) : std::format("{}_solve_range", e);

    out += std::format(
        "// The smallest satisfying assignment of the whole formula, or nc_{}_none.\n"
        "[[nodiscard]] constexpr auto {}_solve() noexcept -> std::uint64_t {{\n"
        "    return {}(0ULL, nc_{}_blocks);\n"
        "}}\n\n",
        e, e, range_fn, e);

    if (opts.emit_parallel) {
        out += std::format(
            "// The same answer, across `threads` workers.\n"
            "//\n"
            "// Each worker owns a disjoint block range and reports its own smallest hit; the\n"
            "// reduction is a MINIMUM, so the result is the smallest satisfying assignment\n"
            "// whatever order the workers finish in and however many there are. A worker that\n"
            "// finds nothing reports the sentinel, which is the largest value and so loses the\n"
            "// minimum without needing a special case.\n"
            "[[nodiscard]] inline auto {}_solve_parallel(std::uint32_t threads) noexcept\n"
            "    -> std::uint64_t {{\n"
            "    const std::uint32_t workers_wanted = threads == 0U ? 1U : threads;\n"
            "    const std::uint64_t total = nc_{}_blocks;\n"
            "    const std::uint64_t per = (total + workers_wanted - 1U) / workers_wanted;\n"
            "    std::vector<std::uint64_t> found(workers_wanted, nc_{}_none);\n"
            "    {{\n"
            "        std::vector<std::jthread> workers;\n"
            "        workers.reserve(workers_wanted);\n"
            "        for (std::uint32_t t = 0; t < workers_wanted; ++t) {{\n"
            "            const std::uint64_t first = static_cast<std::uint64_t>(t) * per;\n"
            "            if (first >= total) {{\n"
            "                break;\n"
            "            }}\n"
            "            const std::uint64_t count =\n"
            "                (first + per > total) ? (total - first) : per;\n"
            "            workers.emplace_back([&found, t, first, count]() {{\n"
            "                found[t] = {}(first, count);\n"
            "            }});\n"
            "        }}\n"
            "    }}\n"
            "    // A minimum reduction, so the answer does not depend on the thread count.\n"
            "    return std::ranges::min(found);\n"
            "}}\n",
            e, e, e, range_fn);
    }
    return out;
}

// ---------------------------------------------------------------------------
// CUDA emission.
// ---------------------------------------------------------------------------

// The device memory of every emitted CUDA file.
constexpr std::string_view device_buffer_text =
#include "../gpu/emitted_device_buffer.inc"
    ;

[[nodiscard]] auto emit_cuda(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    std::string out;

    out += std::format(
        "// Generated by nimblecas.sat_compile. Do not edit.\n"
        "//\n"
        "// One fixed formula -- {} variables, {} clauses -- as a CUDA kernel. Each thread owns\n"
        "// one block of 64 candidate assignments and evaluates all 64 with straight-line bitwise\n"
        "// code. There is no data-dependent branching in the evaluation, so no warp divergence.\n"
        "//\n"
        "// The result is reduced with atomicMin, which makes it the SMALLEST satisfying\n"
        "// assignment and therefore independent of launch geometry and scheduling -- the same\n"
        "// number the emitted C++ returns.\n\n"
        "#include <cstdint>\n\n"
        "{}"
        "__device__ __constant__ unsigned long long nc_{}_none_d = ~0ULL;\n"
        "static const unsigned long long nc_{}_none = ~0ULL;\n"
        "static const unsigned long long nc_{}_blocks = {}ULL;\n\n",
        cnf.num_vars, cnf.clauses.size(), device_buffer_text, e, e, e,
        cnf.num_vars <= 6 ? 1ULL : (1ULL << (cnf.num_vars - 6)));

    out += std::format(
        "__device__ __forceinline__ unsigned long long nc_{}_block(unsigned long long b) {{\n"
        "    unsigned long long sat = ~0ULL;\n",
        e);
    const auto word = [](std::size_t i) { return block_word_cpp(i, "b"); };
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        out += std::format("    sat &= {};\n", clause_expr(clause, word, "0ULL"));
    }
    if (cnf.num_vars < 6) {
        out += std::format("    sat &= {};\n", hex64((1ULL << (1ULL << cnf.num_vars)) - 1ULL));
    }
    out += "    return sat;\n}\n\n";

    out += std::format(
        "// `out` is one element, which the host sets to ~0ULL before the launch.\n"
        "__global__ void {0}_kernel(unsigned long long first, unsigned long long count,\n"
        "                          nc_span<unsigned long long> out) {{\n"
        "    const unsigned long long stride =\n"
        "        static_cast<unsigned long long>(blockDim.x) * gridDim.x;\n"
        "    unsigned long long best = ~0ULL;\n"
        "    for (unsigned long long i = blockIdx.x * blockDim.x + threadIdx.x; i < count;\n"
        "         i += stride) {{\n"
        "        const unsigned long long b = first + i;\n"
        "        const unsigned long long sat = nc_{0}_block(b);\n"
        "        if (sat != 0ULL) {{\n"
        "            const unsigned long long cand =\n"
        "                (b << 6) | static_cast<unsigned long long>(__ffsll(\n"
        "                    static_cast<long long>(sat)) - 1);\n"
        "            if (cand < best) {{\n"
        "                best = cand;\n"
        "            }}\n"
        "        }}\n"
        "    }}\n"
        "    // One atomic per thread rather than per hit: the per-thread minimum is computed in\n"
        "    // a register first, so a formula with many solutions does not serialise on the\n"
        "    // atomic.\n"
        "    if (best != ~0ULL) {{\n"
        "        atomicMin(&out.front(), best);\n"
        "    }}\n"
        "}}\n\n",
        e);

    out += std::format(
        "// Host wrapper: launches over the whole assignment space. `found` stores the smallest\n"
        "// satisfying assignment in `answer`. `exhausted` is a PROOF of unsatisfiability: every\n"
        "// assignment was tried. `failed` is a CUDA error and says nothing about the formula.\n"
        "[[nodiscard]] inline auto {0}_solve_cuda(unsigned long long& answer, int grid = 1024,\n"
        "                                         int block = 256) -> nc_outcome {{\n"
        "    unsigned long long best[1] = {{nc_{0}_none}};\n"
        "    const nc_device_buffer<unsigned long long> out(1);\n"
        "    if (!out || !out.upload(best)) {{\n"
        "        return nc_outcome::failed;\n"
        "    }}\n"
        "    {0}_kernel<<<grid, block>>>(0ULL, nc_{0}_blocks, out.view());\n"
        "    if (!nc_kernels_ran() || !out.download(best)) {{\n"
        "        return nc_outcome::failed;\n"
        "    }}\n"
        "    if (best[0] == nc_{0}_none) {{\n"
        "        return nc_outcome::exhausted;\n"
        "    }}\n"
        "    answer = best[0];\n"
        "    return nc_outcome::found;\n"
        "}}\n",
        e);
    return out;
}

// ---------------------------------------------------------------------------
// Triton emission.
// ---------------------------------------------------------------------------

// Triton has no count-trailing-zeros, so the kernel reduces to the smallest satisfying BLOCK and
// the host resolves the lane within it. That costs one scalar step on a single block and keeps the
// kernel to operations Triton actually has -- which is better than emitting a clever bit trick
// that a future Triton release might evaluate differently.
[[nodiscard]] auto emit_triton(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    const std::uint64_t blocks = cnf.num_vars <= 6 ? 1ULL : (1ULL << (cnf.num_vars - 6));

    // Triton integers are signed, so the masks are emitted as their signed two's-complement value.
    const auto signed_of = [](std::uint64_t v) {
        return std::format("{}", static_cast<std::int64_t>(v));
    };
    const auto tri_word = [&signed_of](std::size_t i) -> std::string {
        if (i < lane_patterns.size()) {
            return std::format("tl.full(b.shape, {}, tl.int64)", signed_of(lane_patterns[i]));
        }
        return std::format("(-((b >> {}) & 1))", i - lane_patterns.size());
    };

    std::string out;
    out += std::format(
        "# Generated by nimblecas.sat_compile. Do not edit.\n"
        "#\n"
        "# One fixed formula -- {} variables, {} clauses -- as a Triton kernel. Each lane owns one\n"
        "# block of 64 candidate assignments and evaluates all 64 with bitwise operations, so a\n"
        "# tile of BLOCK lanes tests BLOCK * 64 assignments with no branching.\n"
        "#\n"
        "# The kernel reduces to the smallest satisfying BLOCK via tl.atomic_min; the host resolves\n"
        "# which lane inside that block, because Triton has no count-trailing-zeros. The answer is\n"
        "# therefore the smallest satisfying assignment, the same number the C++ and CUDA emissions\n"
        "# return.\n"
        "#\n"
        "# COMPLETE BUT EXPONENTIAL: {} blocks of 64 assignments each.\n\n"
        "import triton\n"
        "import triton.language as tl\n\n"
        "NC_VARS = {}\n"
        "NC_BLOCKS = {}\n"
        "NC_NONE = -1\n\n\n"
        "@triton.jit\n"
        "def {}_kernel(out_ptr, n_blocks, BLOCK: tl.constexpr):\n"
        "    pid = tl.program_id(0)\n"
        "    offs = pid * BLOCK + tl.arange(0, BLOCK)\n"
        "    in_range = offs < n_blocks\n"
        "    b = offs.to(tl.int64)\n"
        "    sat = tl.full(b.shape, -1, tl.int64)\n",
        cnf.num_vars, cnf.clauses.size(), blocks, cnf.num_vars, blocks, e);

    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        out += std::format("    sat = sat & {}\n",
                           clause_expr(clause, tri_word, "tl.full(b.shape, 0, tl.int64)"));
    }
    if (cnf.num_vars < 6) {
        out += std::format("    sat = sat & tl.full(b.shape, {}, tl.int64)\n",
                           signed_of((1ULL << (1ULL << cnf.num_vars)) - 1ULL));
    }

    out += std::format(
        "    hit = in_range & (sat != 0)\n"
        "    # Lanes that missed are pushed to the maximum so they lose the minimum.\n"
        "    cand = tl.where(hit, b, tl.full(b.shape, 0x7FFFFFFFFFFFFFFF, tl.int64))\n"
        "    best = tl.min(cand, axis=0)\n"
        "    if best != 0x7FFFFFFFFFFFFFFF:\n"
        "        tl.atomic_min(out_ptr, best)\n\n\n"
        "def {}_block_mask(b):\n"
        "    \"\"\"The satisfying lanes of one block, on the host -- the same formula in Python.\n\n"
        "    Used to resolve which assignment inside the winning block satisfies the formula.\n"
        "    \"\"\"\n"
        "    mask = (1 << 64) - 1\n"
        "    sat = mask\n",
        e, e);

    const auto py_word = [](std::size_t i) -> std::string {
        if (i < lane_patterns.size()) {
            return std::format("0x{:016X}", lane_patterns[i]);
        }
        return std::format("(0 - ((b >> {}) & 1))", i - lane_patterns.size());
    };
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        out += std::format("    sat &= {} & mask\n", clause_expr(clause, py_word, "0"));
    }
    if (cnf.num_vars < 6) {
        out += std::format("    sat &= 0x{:016X}\n", (1ULL << (1ULL << cnf.num_vars)) - 1ULL);
    }

    out += std::format(
        "    return sat & mask\n\n\n"
        "def {}_solve(device='cuda', BLOCK=1024):\n"
        "    \"\"\"The smallest satisfying assignment, or None.\"\"\"\n"
        "    import torch\n"
        "    out = torch.full((1,), 0x7FFFFFFFFFFFFFFF, dtype=torch.int64, device=device)\n"
        "    grid = (triton.cdiv(NC_BLOCKS, BLOCK),)\n"
        "    {}_kernel[grid](out, NC_BLOCKS, BLOCK=BLOCK)\n"
        "    best_block = int(out[0].item())\n"
        "    if best_block == 0x7FFFFFFFFFFFFFFF:\n"
        "        return None\n"
        "    sat = {}_block_mask(best_block)\n"
        "    if sat == 0:\n"
        "        return None\n"
        "    lane = (sat & -sat).bit_length() - 1\n"
        "    return (best_block << 6) | lane\n",
        e, e, e);
    return out;
}

// ---------------------------------------------------------------------------
// WalkSAT — the tables, the walk, and the three targets.
// ---------------------------------------------------------------------------

// The flattened formula every WalkSAT emission needs.
//
// Occurrences are split BY SIGN, which is the one representation choice that matters here.
// Flipping variable v breaks exactly those clauses in which v's literal is currently the only
// true one -- and if v is currently true, those are among its POSITIVE occurrences and nowhere
// else. Splitting by sign turns the break count into a scan of one contiguous list with no sign
// test per element, which is both faster and vectorisable.
struct FlatFormula {
    std::vector<std::int32_t> lits;      // clause literals, flattened
    std::vector<std::uint32_t> cstart;   // clause c spans lits[cstart[c] .. cstart[c+1])
    std::vector<std::uint32_t> occ_pos;  // clauses in which +v appears
    std::vector<std::uint32_t> op_start; // variable v (0-based) spans occ_pos[op_start[v] ..]
    std::vector<std::uint32_t> occ_neg;
    std::vector<std::uint32_t> on_start;
};

[[nodiscard]] auto flatten(const Cnf& cnf) -> FlatFormula {
    FlatFormula f;
    f.cstart.reserve(cnf.clauses.size() + 1);
    f.cstart.push_back(0);
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        for (const std::int64_t lit : clause) {
            f.lits.push_back(static_cast<std::int32_t>(lit));
        }
        f.cstart.push_back(static_cast<std::uint32_t>(f.lits.size()));
    }

    std::vector<std::vector<std::uint32_t>> pos(cnf.num_vars);
    std::vector<std::vector<std::uint32_t>> neg(cnf.num_vars);
    for (const std::size_t c : std::views::iota(std::size_t{0}, cnf.clauses.size())) {
        for (const std::int64_t lit : cnf.clauses[c]) {
            const std::size_t v = var_of(lit) - 1;
            (lit > 0 ? pos : neg)[v].push_back(static_cast<std::uint32_t>(c));
        }
    }
    f.op_start.reserve(cnf.num_vars + 1);
    f.on_start.reserve(cnf.num_vars + 1);
    f.op_start.push_back(0);
    f.on_start.push_back(0);
    for (const std::size_t v : std::views::iota(std::size_t{0}, cnf.num_vars)) {
        f.occ_pos.insert(f.occ_pos.end(), pos[v].begin(), pos[v].end());
        f.occ_neg.insert(f.occ_neg.end(), neg[v].begin(), neg[v].end());
        f.op_start.push_back(static_cast<std::uint32_t>(f.occ_pos.size()));
        f.on_start.push_back(static_cast<std::uint32_t>(f.occ_neg.size()));
    }
    return f;
}

// A table, wrapped so a large formula does not become one enormous line, in the form its target
// actually wants: a `std::array` for C++, which the walk takes spans over (Rule 24), and a plain
// `__managed__` array for CUDA, where device code cannot use one.
template <typename T>
[[nodiscard]] auto table_of(bool device, std::string_view cpp_type, std::string_view cuda_type,
                            std::string_view name, const std::vector<T>& values) -> std::string {
    std::string out =
        device ? std::format("__managed__ {} {}[] = {{", cuda_type, name)
               : std::format("inline constexpr std::array<{}, {}> {}{{", cpp_type,
                             std::max<std::size_t>(values.size(), 1), name);
    if (values.empty()) {
        // A zero-length array is not valid C++, and an empty occurrence list is entirely normal
        // for a variable that appears with only one sign. One unused element costs nothing and
        // keeps every index expression uniform.
        return out + "0};\n";
    }
    for (const std::size_t i : std::views::iota(std::size_t{0}, values.size())) {
        if (i % 16 == 0) {
            out += "\n    ";
        }
        out += std::format("{},", values[i]);
    }
    out += "\n};\n";
    return out;
}

// The formula tables, shared by every WalkSAT target.
[[nodiscard]] auto emit_tables(const Cnf& cnf, const FlatFormula& f, std::string_view e,
                               bool device) -> std::string {
    std::string out;
    const std::string_view scalar = device ? "__managed__ unsigned" : "inline constexpr std::uint32_t";
    out += std::format("{} nc_{}_nvars = {}u;\n", scalar, e, cnf.num_vars);
    out += std::format("{} nc_{}_nclauses = {}u;\n\n", scalar, e, cnf.clauses.size());
    out += table_of(device, "std::int32_t", "int", std::format("nc_{}_lits", e), f.lits);
    out += table_of(device, "std::uint32_t", "unsigned", std::format("nc_{}_cstart", e), f.cstart);
    out += table_of(device, "std::uint32_t", "unsigned", std::format("nc_{}_occp", e), f.occ_pos);
    out += table_of(device, "std::uint32_t", "unsigned", std::format("nc_{}_opstart", e), f.op_start);
    out += table_of(device, "std::uint32_t", "unsigned", std::format("nc_{}_occn", e), f.occ_neg);
    out += table_of(device, "std::uint32_t", "unsigned", std::format("nc_{}_onstart", e), f.on_start);
    out += '\n';
    return out;
}

// ---------------------------------------------------------------------------
// WalkSAT — C++.
// ---------------------------------------------------------------------------

// The variable-choice rule, which is the ONLY thing the four variants disagree about.
//
// Everything around it -- the random unsatisfied clause, the incremental counts, the flip -- is
// shared, so emitting the rule as one function keeps the variants honest: a bug in the walk is a
// bug in all four, and a difference between them is a difference in the rule and nothing else.
[[nodiscard]] auto emit_choose_cpp(SlsVariant variant, std::string_view e, std::size_t max_clause)
    -> std::string {
    std::string out;

    out += std::format(
        "// The largest clause in this formula, so the per-clause scratch is a fixed array rather\n"
        "// than an allocation inside the hot loop. It is the REAL maximum: sizing the scratch by\n"
        "// a fixed 64 and stopping the gather there would silently drop the remaining literals of\n"
        "// a wider clause, and the rule would then choose from a clause it could not see all of.\n"
        "inline constexpr std::uint32_t nc_{0}_maxclause = {1}U;\n\n",
        e, std::max<std::size_t>(max_clause, 1));

    // Common prologue: gather the clause's variables and their break counts.
    out += std::format(
        "// Picks the variable to flip from clause [from, to).\n"
        "//\n"
        "// `noise` is a percentage; `step` is the flip counter, which the age-based rules need.\n"
        "[[nodiscard]] inline auto nc_{0}_choose(const nc_{0}_scratch& s, std::uint32_t from,\n"
        "                                        std::uint32_t to, std::uint64_t step,\n"
        "                                        std::uint32_t noise, std::uint64_t& rng)\n"
        "    -> std::uint32_t {{\n"
        "    std::array<std::uint32_t, nc_{0}_maxclause> vars{{}};\n"
        "    std::array<std::uint32_t, nc_{0}_maxclause> brk{{}};\n"
        "    std::uint32_t n = 0;\n"
        "    for (std::uint32_t i = from; i < to; ++i) {{\n"
        "        const std::int32_t lit = nc_{0}_lits[i];\n"
        "        vars[n] = static_cast<std::uint32_t>(lit < 0 ? -lit : lit) - 1U;\n"
        "        brk[n] = nc_{0}_break_count(s, vars[n]);\n"
        "        ++n;\n"
        "    }}\n"
        "    if (n == 0U) {{\n"
        "        return 0U;\n"
        "    }}\n",
        e);

    switch (variant) {
        case SlsVariant::skc:
            out += std::format(
                "    // WalkSAT/SKC. A free move is never worth gambling against, so a zero break\n"
                "    // is taken outright; otherwise flip a coin between random and greedy.\n"
                "    std::uint32_t best = 0U;\n"
                "    bool freebie = false;\n"
                "    for (std::uint32_t i = 1U; i < n; ++i) {{\n"
                "        if (brk[i] < brk[best] || (brk[i] == brk[best] && vars[i] < vars[best])) {{\n"
                "            best = i;\n"
                "        }}\n"
                "    }}\n"
                "    for (std::uint32_t i = 0; i < n; ++i) {{\n"
                "        if (brk[i] == 0U) {{\n"
                "            freebie = true;\n"
                "        }}\n"
                "    }}\n"
                "    // SKC has no age rule, so the flip counter is genuinely unused here. Naming\n"
                "    // it in a discard keeps the four rules on one signature.\n"
                "    static_cast<void>(step);\n"
                "    if (!freebie && (nc_{0}_next(rng) % 100ULL) < noise) {{\n"
                "        return vars[nc_{0}_next(rng) % n];\n"
                "    }}\n"
                "    return vars[best];\n"
                "}}\n\n",
                e);
            break;

        case SlsVariant::probsat:
            out += std::format(
                "    // probSAT. Every variable gets a weight that HALVES with each unit of break,\n"
                "    // and one draw picks among them -- no noise parameter, and no special case\n"
                "    // for a free move, because a break of zero simply carries the largest weight.\n"
                "    //\n"
                "    // Halving is cb = 2 in the exponential family. The literature's best 3-SAT\n"
                "    // setting is nearer 2.3 to 2.5, which cannot be represented exactly in\n"
                "    // integers -- and a floating-point weight would make the same seed give\n"
                "    // different answers on different machines. Exact reproducibility is worth\n"
                "    // more here than the last few percent of solve rate, and this comment is the\n"
                "    // honest record of that trade.\n"
                "    // probSAT takes neither the noise setting nor the flip counter.\n"
                "    static_cast<void>(noise);\n"
                "    static_cast<void>(step);\n"
                "    std::array<std::uint64_t, nc_{0}_maxclause> weight{{}};\n"
                "    std::uint64_t total = 0ULL;\n"
                "    for (std::uint32_t i = 0; i < n; ++i) {{\n"
                "        const std::uint32_t capped = brk[i] > 40U ? 40U : brk[i];\n"
                "        weight[i] = 1ULL << (40U - capped);\n"
                "        total += weight[i];\n"
                "    }}\n"
                "    std::uint64_t r = nc_{0}_next(rng) % total;\n"
                "    for (std::uint32_t i = 0; i < n; ++i) {{\n"
                "        if (r < weight[i]) {{\n"
                "            return vars[i];\n"
                "        }}\n"
                "        r -= weight[i];\n"
                "    }}\n"
                "    return vars[n - 1U];\n"
                "}}\n\n",
                e);
            break;

        case SlsVariant::novelty_plus:
        case SlsVariant::adaptive_novelty_plus:
            out += std::format(
                "    // Novelty scores by MAKE MINUS BREAK, not by break alone. A variable that\n"
                "    // breaks two clauses but repairs five is a good move, and a rule that cannot\n"
                "    // see the five will refuse it -- scoring on break alone measurably wrecks\n"
                "    // this variant, which is why the make count is computed here and not\n"
                "    // borrowed from the SKC path.\n"
                "    std::array<std::int32_t, nc_{0}_maxclause> score{{}};\n"
                "    for (std::uint32_t i = 0; i < n; ++i) {{\n"
                "        score[i] = static_cast<std::int32_t>(nc_{0}_make_count(s, vars[i])) -\n"
                "                   static_cast<std::int32_t>(brk[i]);\n"
                "    }}\n"
                "    // The `+` is this branch: a small chance of a uniformly random step, which\n"
                "    // stops the rule looping forever on a region it keeps re-entering. Without\n"
                "    // it the original Novelty can stagnate outright.\n"
                "    if ((nc_{0}_next(rng) % 100ULL) < 2ULL) {{\n"
                "        return vars[nc_{0}_next(rng) % n];\n"
                "    }}\n"
                "    std::uint32_t best = 0U;\n"
                "    std::uint32_t second = 0U;\n"
                "    bool have_second = false;\n"
                "    for (std::uint32_t i = 1U; i < n; ++i) {{\n"
                "        if (score[i] > score[best] ||\n"
                "            (score[i] == score[best] && vars[i] < vars[best])) {{\n"
                "            second = best;\n"
                "            have_second = true;\n"
                "            best = i;\n"
                "        }} else if (!have_second ||\n"
                "                   score[i] > score[second] ||\n"
                "                   (score[i] == score[second] && vars[i] < vars[second])) {{\n"
                "            second = i;\n"
                "            have_second = true;\n"
                "        }}\n"
                "    }}\n"
                "    if (!have_second) {{\n"
                "        return vars[best];\n"
                "    }}\n"
                "    // The AGE test, and the whole idea of Novelty: if the best variable is the\n"
                "    // one flipped most recently in this clause, taking it again probably just\n"
                "    // undoes the last move, so the second best is considered instead.\n"
                "    std::uint32_t youngest = 0U;\n"
                "    for (std::uint32_t i = 1U; i < n; ++i) {{\n"
                "        if (s.age[vars[i]] > s.age[vars[youngest]]) {{\n"
                "            youngest = i;\n"
                "        }}\n"
                "    }}\n"
                "    // The age comparison is relative, so the absolute flip counter is not read.\n"
                "    static_cast<void>(step);\n"
                "    if (best != youngest) {{\n"
                "        return vars[best];\n"
                "    }}\n"
                "    if ((nc_{0}_next(rng) % 100ULL) < noise) {{\n"
                "        return vars[second];\n"
                "    }}\n"
                "    return vars[best];\n"
                "}}\n\n",
                e);
            break;
    }
    return out;
}
[[nodiscard]] auto emit_cpp_walksat(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    const FlatFormula f = flatten(cnf);
    std::string out;

    std::size_t max_clause = 1;
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        max_clause = std::max(max_clause, clause.size());
    }

    // AdaptNovelty+ starts from PURE GREED and lets stagnation raise the noise; every other
    // variant takes the caller's setting. Starting the adaptive rule at the caller's noise would
    // be a different algorithm wearing its name.
    const std::string initial_noise =
        opts.variant == SlsVariant::adaptive_novelty_plus ? "0U" : "noise_percent";

    // AdaptNovelty+'s noise control, emitted into the walk loop only for that variant. Hoos's
    // constants: the noise rises when the best unsatisfied count has not improved for a sixth of
    // the clause count, and falls by half that step when it does improve. Everything is integer
    // percent, so the schedule is exact and reproducible.
    // The adaptive schedule's state. Declared for every variant, these were two unused
    // variables in three of the four emitted files -- and `noise_percent` is genuinely unread by
    // the adaptive rule, which starts from zero and tunes itself.
    const std::string adapt_state =
        opts.variant == SlsVariant::adaptive_novelty_plus
            ? std::string(
                  "    // AdaptNovelty+ sets its own noise, so the caller's setting is not read.\n"
                  "    static_cast<void>(noise_percent);\n"
                  "    std::uint64_t best_unsat = 0xFFFFFFFFFFFFFFFFULL;\n"
                  "    std::uint64_t last_improve = 0ULL;\n")
            : std::string("");

    const std::string adapt =
        opts.variant == SlsVariant::adaptive_novelty_plus
            ? std::string(
                  "        // AdaptNovelty+ (Hoos 2002): the noise is tuned by the search rather\n"
                  "        // than by the caller, which removes the parameter that mattered most\n"
                  "        // and was hardest to set.\n"
                  "        //\n"
                  "        // Hoos's constants, and they are the algorithm rather than taste. The\n"
                  "        // noise starts at ZERO -- pure greedy -- and only stagnation raises it:\n"
                  "        // if the best unsatisfied count has not improved for a sixth of the\n"
                  "        // clause count, p rises by a fifth of its headroom. Progress lowers it\n"
                  "        // again, by HALF that step, so the noise falls back more slowly than it\n"
                  "        // climbed and the search is not thrown straight back into greed.\n"
                  "        const std::uint64_t now_unsat = s.unsat.size();\n"
                  "        if (now_unsat < best_unsat) {\n"
                  "            best_unsat = now_unsat;\n"
                  "            last_improve = flip;\n"
                  "            noise = noise - noise / 10U;\n"
                  "        } else if (flip - last_improve > (nc_" + e +
                  "_nclauses / 6U) + 1U) {\n"
                  "            noise = noise + ((100U - noise) / 5U);\n"
                  "            if (noise > 99U) {\n"
                  "                noise = 99U;\n"
                  "            }\n"
                  "            last_improve = flip;\n"
                  "            // The reference count RESETS here, and this line is the whole\n"
                  "            // difference between a working adaptive schedule and a ratchet.\n"
                  "            // Measured against an all-time minimum, the decay becomes\n"
                  "            // unreachable the moment the search plateaus: the noise then only\n"
                  "            // ever climbs, reaching 99 and staying there, and the search is\n"
                  "            // left flipping almost at random. Comparing against the count at\n"
                  "            // the last adaptation instead lets progress pull the noise back\n"
                  "            // down, which is what makes the schedule two-directional.\n"
                  "            best_unsat = now_unsat;\n"
                  "        }\n")
            : std::string("");

    out += std::format(
        "// Generated by nimblecas.sat_compile. Do not edit.\n"
        "//\n"
        "// WalkSAT/SKC for one fixed formula: {} variables, {} clauses, flattened into static\n"
        "// tables so the whole search is index arithmetic over constant arrays.\n"
        "//\n"
        "// INCOMPLETE. This cannot prove unsatisfiability -- it exhibits a model or it runs out\n"
        "// of flips, and running out means UNKNOWN, never `no solution`. In exchange it does not\n"
        "// care about 2^n and scales to formulas an enumerator could not begin.\n"
        "//\n"
        "// The parallelism is ACROSS WALKERS. Each walk is an independent Markov chain with its\n"
        "// own seed and its own state; they never communicate, so W walkers are W times the\n"
        "// search with no synchronisation at all. The reduction takes the LOWEST-INDEXED walker\n"
        "// that succeeded rather than the first to finish, so the answer is reproducible however\n"
        "// many threads run it.\n\n"
        "import std;\n\n",
        cnf.num_vars, cnf.clauses.size());
    out += emit_tables(cnf, f, e, /*device=*/false);

    out += std::format(
        "// xorshift64*, seeded through splitmix64. Self-contained on purpose: emitted code must\n"
        "// not depend on the host's <random>, whose engines differ between standard libraries\n"
        "// and would make the same seed give different answers on different machines.\n"
        "[[nodiscard]] constexpr auto nc_{0}_mix(std::uint64_t z) noexcept -> std::uint64_t {{\n"
        "    z += 0x9E3779B97F4A7C15ULL;\n"
        "    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;\n"
        "    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;\n"
        "    return z ^ (z >> 31);\n"
        "}}\n\n"
        "// Advances the state and returns the draw, so the result is never incidental.\n"
        "[[nodiscard]] constexpr auto nc_{0}_next(std::uint64_t& state) noexcept -> std::uint64_t {{\n"
        "    std::uint64_t x = state;\n"
        "    x ^= x >> 12;\n"
        "    x ^= x << 25;\n"
        "    x ^= x >> 27;\n"
        "    state = x;\n"
        "    return x * 0x2545F4914F6CDD1DULL;\n"
        "}}\n\n"
        "// Scratch for one walker. Allocated once per walker rather than per restart: the walk is\n"
        "// long and the allocation is not part of what is being measured.\n"
        "struct nc_{0}_scratch {{\n"
        "    std::vector<std::uint8_t> assign;      // one byte per variable\n"
        "    std::vector<std::uint32_t> true_count; // true literals in each clause\n"
        "    std::vector<std::uint32_t> unsat;      // the currently unsatisfied clauses\n"
        "    std::vector<std::uint32_t> unsat_at;   // where clause c sits in `unsat`\n"
        "    std::vector<std::uint64_t> age;        // step each variable was last flipped at\n"
        "\n"
        "    // The scratch sizes itself (Rule 6). A separate allocate step is a step a caller can\n"
        "    // omit, and an unsized scratch indexes out of bounds on the first flip.\n"
        "    nc_{0}_scratch()\n"
        "        : assign(nc_{0}_nvars, 0), true_count(nc_{0}_nclauses, 0),\n"
        "          unsat_at(nc_{0}_nclauses, 0), age(nc_{0}_nvars, 0ULL) {{\n"
        "        unsat.reserve(nc_{0}_nclauses);\n"
        "    }}\n"
        "}};\n\n",
        e);

    out += std::format(
        "// The number of clauses that flipping variable v would BREAK: those where v's literal is\n"
        "// currently the only true one. Because occurrences are split by sign, the clauses at risk\n"
        "// are exactly one contiguous list and no sign test is needed inside the loop.\n"
        "[[nodiscard]] inline auto nc_{0}_break_count(const nc_{0}_scratch& s, std::uint32_t v)\n"
        "    -> std::uint32_t {{\n"
        "    using nc_{0}_list = std::span<const std::uint32_t>;\n"
        "    const bool val = s.assign[v] != 0U;\n"
        "    const nc_{0}_list list = val ? nc_{0}_list{{nc_{0}_occp}} : nc_{0}_list{{nc_{0}_occn}};\n"
        "    const nc_{0}_list start =\n"
        "        val ? nc_{0}_list{{nc_{0}_opstart}} : nc_{0}_list{{nc_{0}_onstart}};\n"
        "    const std::uint32_t from = start[v];\n"
        "    const std::uint32_t to = start[v + 1U];\n"
        "    const nc_{0}_list counts{{s.true_count}};\n"
        "    std::uint32_t broken = 0;\n",
        e);
    if (opts.emit_simd) {
        out += std::format(
            "    // Eight clause counts per iteration through a compiler vector type. This is the\n"
            "    // hot loop of WalkSAT -- a scan of a contiguous index list, gathering counts and\n"
            "    // testing each against one -- and it is the one part of the walk that is genuinely\n"
            "    // data-parallel. Everything else in the flip is a dependent gather.\n"
            "    using nc_{0}_u32x8 [[gnu::vector_size(32)]] = std::uint32_t;\n"
            "    std::uint32_t i = from;\n"
            "    for (; i + 8U <= to; i += 8U) {{\n"
            "        nc_{0}_u32x8 g{{}};\n"
            "        for (std::uint32_t k = 0; k < 8U; ++k) {{\n"
            "            g[k] = counts[list[i + k]];\n"
            "        }}\n"
            "        const nc_{0}_u32x8 hit = (g == 1U);\n"
            "        for (std::uint32_t k = 0; k < 8U; ++k) {{\n"
            "            broken += (hit[k] != 0U) ? 1U : 0U;\n"
            "        }}\n"
            "    }}\n"
            "    for (; i < to; ++i) {{\n"
            "        broken += (counts[list[i]] == 1U) ? 1U : 0U;\n"
            "    }}\n",
            e);
    } else {
        out += std::format(
            "    for (std::uint32_t i = from; i < to; ++i) {{\n"
            "        broken += (counts[list[i]] == 1U) ? 1U : 0U;\n"
            "    }}\n");
    }
    out += "    return broken;\n}\n\n";

    out += std::format(
        "// The number of clauses that flipping v would MAKE: those currently unsatisfied in\n"
        "// which v's literal would become true.\n"
        "//\n"
        "// Novelty scores by make MINUS break, not by break alone. A variable that breaks two\n"
        "// clauses but repairs five is a good move, and a rule that cannot see the five will\n"
        "// refuse it -- which is measurably worse, not merely different.\n"
        "[[nodiscard]] inline auto nc_{0}_make_count(const nc_{0}_scratch& s, std::uint32_t v)\n"
        "    -> std::uint32_t {{\n"
        "    using nc_{0}_list = std::span<const std::uint32_t>;\n"
        "    const bool val = s.assign[v] != 0U;\n"
        "    // Flipping v makes its OPPOSITE-sign occurrences true.\n"
        "    const nc_{0}_list list = val ? nc_{0}_list{{nc_{0}_occn}} : nc_{0}_list{{nc_{0}_occp}};\n"
        "    const nc_{0}_list start =\n"
        "        val ? nc_{0}_list{{nc_{0}_onstart}} : nc_{0}_list{{nc_{0}_opstart}};\n"
        "    std::uint32_t made = 0;\n"
        "    for (std::uint32_t i = start[v]; i < start[v + 1U]; ++i) {{\n"
        "        made += (s.true_count[list[i]] == 0U) ? 1U : 0U;\n"
        "    }}\n"
        "    return made;\n"
        "}}\n\n",
        e);

    out += std::format(
        "inline auto nc_{0}_set_unsat(nc_{0}_scratch& s, std::uint32_t c) -> void {{\n"
        "    s.unsat_at[c] = static_cast<std::uint32_t>(s.unsat.size());\n"
        "    s.unsat.push_back(c);\n"
        "}}\n\n"
        "inline auto nc_{0}_clear_unsat(nc_{0}_scratch& s, std::uint32_t c) -> void {{\n"
        "    // Swap-with-last removal, so dropping a clause from the unsatisfied set is O(1) and\n"
        "    // the set stays a dense array a random index can address directly.\n"
        "    const std::uint32_t at = s.unsat_at[c];\n"
        "    const std::uint32_t last = s.unsat.back();\n"
        "    s.unsat[at] = last;\n"
        "    s.unsat_at[last] = at;\n"
        "    s.unsat.pop_back();\n"
        "}}\n\n"
        "// Flips v and repairs the incremental state. The counts and the unsatisfied set are\n"
        "// maintained rather than recomputed -- that is what makes a flip cost the size of one\n"
        "// variable's occurrence list instead of the whole formula.\n"
        "inline auto nc_{0}_flip(nc_{0}_scratch& s, std::uint32_t v) -> void {{\n"
        "    using nc_{0}_list = std::span<const std::uint32_t>;\n"
        "    const bool was = s.assign[v] != 0U;\n"
        "    s.assign[v] = static_cast<std::uint8_t>(was ? 0U : 1U);\n"
        "    const nc_{0}_list losing = was ? nc_{0}_list{{nc_{0}_occp}} : nc_{0}_list{{nc_{0}_occn}};\n"
        "    const nc_{0}_list lstart =\n"
        "        was ? nc_{0}_list{{nc_{0}_opstart}} : nc_{0}_list{{nc_{0}_onstart}};\n"
        "    const nc_{0}_list gaining =\n"
        "        was ? nc_{0}_list{{nc_{0}_occn}} : nc_{0}_list{{nc_{0}_occp}};\n"
        "    const nc_{0}_list gstart =\n"
        "        was ? nc_{0}_list{{nc_{0}_onstart}} : nc_{0}_list{{nc_{0}_opstart}};\n"
        "    for (std::uint32_t i = gstart[v]; i < gstart[v + 1U]; ++i) {{\n"
        "        const std::uint32_t c = gaining[i];\n"
        "        if (s.true_count[c]++ == 0U) {{\n"
        "            nc_{0}_clear_unsat(s, c);\n"
        "        }}\n"
        "    }}\n"
        "    for (std::uint32_t i = lstart[v]; i < lstart[v + 1U]; ++i) {{\n"
        "        const std::uint32_t c = losing[i];\n"
        "        if (--s.true_count[c] == 0U) {{\n"
        "            nc_{0}_set_unsat(s, c);\n"
        "        }}\n"
        "    }}\n"
        "}}\n\n",
        e);

    out += emit_choose_cpp(opts.variant, e, max_clause);

    out += std::format(
        "// One independent walk. Returns 1 and leaves the model in `s->assign` on success.\n"
        "//\n"
        "// The move rule is WalkSAT/SKC: pick a random unsatisfied clause; if some variable in it\n"
        "// breaks nothing, take that one (a free move is never worth gambling against); otherwise\n"
        "// with probability `noise` take a random variable from the clause and with the remaining\n"
        "// probability the one that breaks fewest. The random move is what escapes local minima,\n"
        "// and without it this degenerates into greedy descent that sticks.\n"
        "[[nodiscard]] inline auto nc_{0}_walk(nc_{0}_scratch& s, std::uint64_t seed,\n"
        "                                      std::uint64_t max_flips,\n"
        "                                      std::uint32_t noise_percent) -> bool {{\n"
        "    std::uint32_t noise = {2};\n"
        "{3}"
        "    std::uint64_t rng = nc_{0}_mix(seed) | 1ULL;\n"
        "    for (std::uint32_t v = 0; v < nc_{0}_nvars; ++v) {{\n"
        "        s.assign[v] = static_cast<std::uint8_t>(nc_{0}_next(rng) & 1ULL);\n"
        "        // Ages MUST be cleared per walk, not per walker range. The flip counter restarts\n"
        "        // at zero here, so an age left from the previous walk would read as being in the\n"
        "        // future, and the age-based rules would consult nonsense.\n"
        "        s.age[v] = 0ULL;\n"
        "    }}\n"
        "    s.unsat.clear();\n"
        "    for (std::uint32_t c = 0; c < nc_{0}_nclauses; ++c) {{\n"
        "        std::uint32_t t = 0;\n"
        "        for (std::uint32_t i = nc_{0}_cstart[c]; i < nc_{0}_cstart[c + 1U]; ++i) {{\n"
        "            const std::int32_t lit = nc_{0}_lits[i];\n"
        "            const std::uint32_t v = static_cast<std::uint32_t>(lit < 0 ? -lit : lit) - 1U;\n"
        "            t += ((lit > 0) == (s.assign[v] != 0U)) ? 1U : 0U;\n"
        "        }}\n"
        "        s.true_count[c] = t;\n"
        "        if (t == 0U) {{\n"
        "            nc_{0}_set_unsat(s, c);\n"
        "        }}\n"
        "    }}\n\n"
        "    for (std::uint64_t flip = 0; flip < max_flips; ++flip) {{\n"
        "        if (s.unsat.empty()) {{\n"
        "            return true;\n"
        "        }}\n"
        "        const std::uint32_t pick =\n"
        "            static_cast<std::uint32_t>(nc_{0}_next(rng) % s.unsat.size());\n"
        "        const std::uint32_t c = s.unsat[pick];\n"
        "        const std::uint32_t from = nc_{0}_cstart[c];\n"
        "        const std::uint32_t to = nc_{0}_cstart[c + 1U];\n"
        "        if (from == to) {{\n"
        "            return false;  // an empty clause can never be satisfied by any walk\n"
        "        }}\n"
        "        // The variable-choice rule. Everything above this line is shared by all four\n"
        "        // variants; the rule is the only thing they disagree about.\n"
        "        const std::uint32_t chosen =\n"
        "            nc_{0}_choose(s, from, to, flip, noise, rng);\n"
        "        s.age[chosen] = flip + 1ULL;\n"
        "{1}"
        "        nc_{0}_flip(s, chosen);\n"
        "    }}\n"
        "    return s.unsat.empty();\n"
        "}}\n\n",
        e, adapt, initial_noise, adapt_state);

    out += std::format(
        "// No walker succeeded. The largest index, so a minimum reduction discards it without\n"
        "// needing a special case.\n"
        "inline constexpr std::uint32_t nc_{0}_no_walker = 0xFFFFFFFFU;\n\n"
        "// The result of a solve. `model` is meaningful only when `found`.\n"
        "struct {0}_result {{\n"
        "    bool found{{false}};\n"
        "    std::uint32_t walker{{nc_{0}_no_walker}};  // which walk succeeded\n"
        "    std::vector<std::uint8_t> model;          // one byte per variable\n"
        "}};\n\n"
        "// Runs walkers [first, first + count) in this thread and returns the LOWEST-INDEXED one\n"
        "// that succeeded.\n"
        "[[nodiscard]] inline auto {0}_solve_range(std::uint32_t first, std::uint32_t count,\n"
        "                                         std::uint64_t max_flips,\n"
        "                                         std::uint32_t noise_percent,\n"
        "                                         std::uint64_t base_seed) -> {0}_result {{\n"
        "    {0}_result out;\n"
        "    nc_{0}_scratch s;\n"
        "    for (std::uint32_t w = first; w < first + count; ++w) {{\n"
        "        // Each walker's seed is derived from the base and its own index, so a walker's\n"
        "        // trajectory depends on nothing but those two -- not on the thread it ran on,\n"
        "        // nor on how many walkers there were.\n"
        "        const std::uint64_t seed =\n"
        "            base_seed + (static_cast<std::uint64_t>(w) * 0x9E3779B97F4A7C15ULL);\n"
        "        if (nc_{0}_walk(s, seed, max_flips, noise_percent)) {{\n"
        "            out.found = true;\n"
        "            out.walker = w;\n"
        "            out.model = s.assign;\n"
        "            return out;\n"
        "        }}\n"
        "    }}\n"
        "    return out;\n"
        "}}\n\n",
        e);

    if (opts.emit_parallel) {
        out += std::format(
            "// Every walker, across `threads` workers.\n"
            "//\n"
            "// Walkers are dealt to threads in contiguous blocks and each thread reports its own\n"
            "// lowest success; the reduction then takes the lowest of those. The result is the\n"
            "// lowest-indexed successful walker overall, which does not depend on the thread count\n"
            "// or on which thread finished first -- so a run on one core and a run on sixty-four\n"
            "// return the same model.\n"
            "[[nodiscard]] inline auto {0}_solve_parallel(std::uint32_t walkers,\n"
            "                                            std::uint32_t threads,\n"
            "                                            std::uint64_t max_flips,\n"
            "                                            std::uint32_t noise_percent,\n"
            "                                            std::uint64_t base_seed) -> {0}_result {{\n"
            "    const std::uint32_t total_walkers = walkers == 0U ? 1U : walkers;\n"
            "    const std::uint32_t wanted = threads == 0U ? 1U : threads;\n"
            "    const std::uint32_t workers = wanted > total_walkers ? total_walkers : wanted;\n"
            "    const std::uint32_t per = (total_walkers + workers - 1U) / workers;\n"
            "    std::vector<{0}_result> found(workers);\n"
            "    {{\n"
            "        std::vector<std::jthread> ws;\n"
            "        ws.reserve(workers);\n"
            "        for (std::uint32_t t = 0; t < workers; ++t) {{\n"
            "            const std::uint32_t first = t * per;\n"
            "            if (first >= total_walkers) {{\n"
            "                continue;\n"
            "            }}\n"
            "            const std::uint32_t count =\n"
            "                (first + per > total_walkers) ? (total_walkers - first) : per;\n"
            "            ws.emplace_back([&found, t, first, count, max_flips, noise_percent,\n"
            "                             base_seed]() {{\n"
            "                found[t] = {0}_solve_range(first, count, max_flips, noise_percent,\n"
            "                                           base_seed);\n"
            "            }});\n"
            "        }}\n"
            "    }}\n"
            "    {0}_result best;\n"
            "    for (std::uint32_t t = 0; t < workers; ++t) {{\n"
            "        if (found[t].found && found[t].walker < best.walker) {{\n"
            "            best = found[t];\n"
            "        }}\n"
            "    }}\n"
            "    return best;\n"
            "}}\n\n",
            e);
    }

    out += std::format(
        "// Every walker on this thread.\n"
        "[[nodiscard]] inline auto {0}_solve(std::uint32_t walkers, std::uint64_t max_flips,\n"
        "                                   std::uint32_t noise_percent,\n"
        "                                   std::uint64_t base_seed) -> {0}_result {{\n"
        "    return {0}_solve_range(0U, walkers, max_flips, noise_percent, base_seed);\n"
        "}}\n",
        e);
    return out;
}

// ---------------------------------------------------------------------------
// WalkSAT — CUDA.
// ---------------------------------------------------------------------------

[[nodiscard]] auto emit_cuda_walksat(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    const FlatFormula f = flatten(cnf);
    std::string out;

    out += std::format(
        "// Generated by nimblecas.sat_compile. Do not edit.\n"
        "//\n"
        "// WalkSAT/SKC for one fixed formula -- {} variables, {} clauses -- with ONE THREAD PER\n"
        "// WALKER. Thousands of independent random walks run at once, which is the shape this\n"
        "// algorithm has always wanted and the reason it suits a GPU at all.\n"
        "//\n"
        "// The threads DIVERGE, and that is expected rather than a defect: each walk visits its\n"
        "// own clauses and flips its own variables. What makes it work anyway is that there is no\n"
        "// communication and no synchronisation -- a diverged warp still makes progress on every\n"
        "// lane, and the only shared write is one atomic at the end.\n"
        "//\n"
        "// INCOMPLETE: exhibits a model or reports nothing. It never proves unsatisfiability.\n"
        "//\n"
        "// SCRATCH IS CALLER-ALLOCATED because each walker needs its own counts and its own\n"
        "// unsatisfied set -- (nvars + 3 * nclauses) words per walker. Sizing that on the host,\n"
        "// where the failure is a clear allocation error, beats discovering it inside a kernel.\n\n"
        "#include <cstdint>\n\n"
        "{}",
        cnf.num_vars, cnf.clauses.size(), device_buffer_text);

    // __managed__ rather than __constant__: the tables run to tens of kilobytes for a real
    // formula and would overflow the 64 KB constant bank, and unified memory lets the HOST read
    // the same arrays -- so a caller can verify a returned model without a second copy of the
    // formula.
    out += emit_tables(cnf, f, e, /*device=*/true);

    out += std::format(
        "__device__ __forceinline__ unsigned long long nc_{0}_mix(unsigned long long z) {{\n"
        "    z += 0x9E3779B97F4A7C15ULL;\n"
        "    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;\n"
        "    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;\n"
        "    return z ^ (z >> 31);\n"
        "}}\n\n"
        "__device__ __forceinline__ unsigned long long nc_{0}_next(unsigned long long& s) {{\n"
        "    unsigned long long x = s;\n"
        "    x ^= x >> 12;\n"
        "    x ^= x << 25;\n"
        "    x ^= x >> 27;\n"
        "    s = x;\n"
        "    return x * 0x2545F4914F6CDD1DULL;\n"
        "}}\n\n"
        "// The clauses in which variable v occurs with the given sign.\n"
        "__device__ inline nc_span<const unsigned> nc_{0}_clauses_of(unsigned v, bool positive) {{\n"
        "    const nc_span<const unsigned> all =\n"
        "        positive ? nc_span<const unsigned>(nc_{0}_occp) : nc_span<const unsigned>(nc_{0}_occn);\n"
        "    const nc_span<const unsigned> starts =\n"
        "        positive ? nc_span<const unsigned>(nc_{0}_opstart)\n"
        "                 : nc_span<const unsigned>(nc_{0}_onstart);\n"
        "    const unsigned next = v + 1u;\n"
        "    return all.subspan(starts[v], starts[next] - starts[v]);\n"
        "}}\n\n"
        "// Words of scratch one walker needs. The host multiplies by the walker count.\n"
        "inline unsigned long long {0}_scratch_words() {{\n"
        "    return static_cast<unsigned long long>({1}) + 3ULL * static_cast<unsigned long long>({2});\n"
        "}}\n\n",
        e, cnf.num_vars, cnf.clauses.size());

    out += std::format(
        "// `out_walker` is one element, set to 0xFFFFFFFF before the launch; `out_model` holds\n"
        "// nvars bytes.\n"
        "__global__ void {0}_kernel(unsigned walkers, unsigned long long max_flips,\n"
        "                           unsigned noise_percent, unsigned long long base_seed,\n"
        "                           nc_span<unsigned> scratch, nc_span<unsigned> out_walker,\n"
        "                           nc_span<unsigned char> out_model) {{\n"
        "    const unsigned w = blockIdx.x * blockDim.x + threadIdx.x;\n"
        "    if (w >= walkers) {{\n"
        "        return;\n"
        "    }}\n"
        "    const unsigned long long per = {1}ULL + 3ULL * {2}ULL;\n"
        "    const nc_span<unsigned> mine = scratch.subspan(w * per, per);\n"
        "    const nc_span<unsigned> assign = mine.first({1}u);\n"
        "    const nc_span<unsigned> tcount = mine.subspan({1}u, {2}u);\n"
        "    const nc_span<unsigned> unsat = mine.subspan({1}u + {2}u, {2}u);\n"
        "    const nc_span<unsigned> unsat_at = mine.last({2}u);\n"
        "    unsigned nunsat = 0;\n\n"
        "    unsigned long long rng =\n"
        "        nc_{0}_mix(base_seed + static_cast<unsigned long long>(w) * 0x9E3779B97F4A7C15ULL) | 1ULL;\n"
        "    for (unsigned v = 0; v < nc_{0}_nvars; ++v) {{\n"
        "        assign[v] = static_cast<unsigned>(nc_{0}_next(rng) & 1ULL);\n"
        "    }}\n"
        "    for (unsigned c = 0; c < nc_{0}_nclauses; ++c) {{\n"
        "        unsigned t = 0;\n"
        "        for (unsigned i = nc_{0}_cstart[c]; i < nc_{0}_cstart[c + 1u]; ++i) {{\n"
        "            const int lit = nc_{0}_lits[i];\n"
        "            const unsigned v = static_cast<unsigned>(lit < 0 ? -lit : lit) - 1u;\n"
        "            t += ((lit > 0) == (assign[v] != 0u)) ? 1u : 0u;\n"
        "        }}\n"
        "        tcount[c] = t;\n"
        "        if (t == 0u) {{\n"
        "            unsat_at[c] = nunsat;\n"
        "            unsat[nunsat++] = c;\n"
        "        }}\n"
        "    }}\n\n"
        "    for (unsigned long long flip = 0; flip < max_flips && nunsat > 0u; ++flip) {{\n"
        "        const unsigned c = unsat[nc_{0}_next(rng) % nunsat];\n"
        "        const unsigned from = nc_{0}_cstart[c];\n"
        "        const unsigned to = nc_{0}_cstart[c + 1u];\n"
        "        if (from == to) {{\n"
        "            return;\n"
        "        }}\n"
        "        unsigned best_v = 0;\n"
        "        unsigned best_break = 0xFFFFFFFFu;\n"
        "        int freebie = 0;\n"
        "        for (unsigned i = from; i < to; ++i) {{\n"
        "            const int lit = nc_{0}_lits[i];\n"
        "            const unsigned v = static_cast<unsigned>(lit < 0 ? -lit : lit) - 1u;\n"
        "            unsigned b = 0;\n"
        "            for (const unsigned cc : nc_{0}_clauses_of(v, assign[v] != 0u)) {{\n"
        "                b += (tcount[cc] == 1u) ? 1u : 0u;\n"
        "            }}\n"
        "            if (b < best_break || (b == best_break && v < best_v)) {{\n"
        "                best_break = b;\n"
        "                best_v = v;\n"
        "            }}\n"
        "            if (b == 0u) {{\n"
        "                freebie = 1;\n"
        "            }}\n"
        "        }}\n"
        "        unsigned chosen = best_v;\n"
        "        if (freebie == 0 && (nc_{0}_next(rng) % 100ULL) < noise_percent) {{\n"
        "            const unsigned idx =\n"
        "                from + static_cast<unsigned>(nc_{0}_next(rng) % (to - from));\n"
        "            const int lit = nc_{0}_lits[idx];\n"
        "            chosen = static_cast<unsigned>(lit < 0 ? -lit : lit) - 1u;\n"
        "        }}\n\n"
        "        const unsigned was = assign[chosen];\n"
        "        assign[chosen] = was ^ 1u;\n"
        "        // First the clauses that gain a true literal, then those that lose one.\n"
        "        for (const unsigned cc : nc_{0}_clauses_of(chosen, was == 0u)) {{\n"
        "            if (tcount[cc]++ == 0u) {{\n"
        "                const unsigned at = unsat_at[cc];\n"
        "                const unsigned last = unsat[--nunsat];\n"
        "                unsat[at] = last;\n"
        "                unsat_at[last] = at;\n"
        "            }}\n"
        "        }}\n"
        "        for (const unsigned cc : nc_{0}_clauses_of(chosen, was != 0u)) {{\n"
        "            if (--tcount[cc] == 0u) {{\n"
        "                unsat_at[cc] = nunsat;\n"
        "                unsat[nunsat++] = cc;\n"
        "            }}\n"
        "        }}\n"
        "    }}\n\n"
        "    if (nunsat == 0u) {{\n"
        "        // atomicMin, so the reported walker is the LOWEST that succeeded rather than\n"
        "        // whichever warp got there first -- the same rule the CPU emission uses, which is\n"
        "        // what lets the two be compared directly.\n"
        "        const unsigned prev = atomicMin(&out_walker.front(), w);\n"
        "        if (w < prev) {{\n"
        "            for (unsigned v = 0; v < nc_{0}_nvars; ++v) {{\n"
        "                out_model[v] = static_cast<unsigned char>(assign[v]);\n"
        "            }}\n"
        "        }}\n"
        "    }}\n"
        "}}\n\n",
        e, cnf.num_vars, cnf.clauses.size());

    out += std::format(
        "// Host wrapper. `found` stores the winning walker's index in `winner`. `exhausted` means\n"
        "// that no walk succeeded, which is UNKNOWN and never unsatisfiable. `failed` is a CUDA\n"
        "// error. `host_model` holds nvars bytes, or none when only the index is wanted.\n"
        "//\n"
        "// A NOTE ON THE MODEL WRITE-BACK. The winner is decided by atomicMin, but a lower walker\n"
        "// can finish after a higher one has already written its model, so the model in\n"
        "// `out_model` is the last writer's rather than strictly the winner's. Both satisfy the\n"
        "// formula, and the caller is expected to verify whichever it gets; if the exact\n"
        "// lowest-walker model is required, re-run that single walker on the host, whose seed is\n"
        "// a pure function of (base_seed, walker).\n"
        "[[nodiscard]] inline auto {0}_solve_cuda(unsigned walkers, unsigned long long max_flips,\n"
        "                                         unsigned noise_percent,\n"
        "                                         unsigned long long base_seed,\n"
        "                                         nc_span<unsigned char> host_model,\n"
        "                                         unsigned& winner, int block = 128)\n"
        "    -> nc_outcome {{\n"
        "    constexpr unsigned none = 0xFFFFFFFFu;\n"
        "    const nc_device_buffer<unsigned> scratch(walkers * {0}_scratch_words());\n"
        "    const nc_device_buffer<unsigned> walker(1);\n"
        "    // The managed tables cannot be read here: without a device they have no address.\n"
        "    const nc_device_buffer<unsigned char> model({1}ULL);\n"
        "    unsigned lowest[1] = {{none}};\n"
        "    if (!scratch || !walker || !model || !walker.upload(lowest)) {{\n"
        "        return nc_outcome::failed;\n"
        "    }}\n"
        "    const int grid = static_cast<int>((walkers + block - 1) / block);\n"
        "    {0}_kernel<<<grid, block>>>(walkers, max_flips, noise_percent, base_seed,\n"
        "                                scratch.view(), walker.view(), model.view());\n"
        "    if (!nc_kernels_ran() || !walker.download(lowest)) {{\n"
        "        return nc_outcome::failed;\n"
        "    }}\n"
        "    if (lowest[0] == none) {{\n"
        "        return nc_outcome::exhausted;\n"
        "    }}\n"
        "    if (!host_model.empty() && !model.download(host_model)) {{\n"
        "        return nc_outcome::failed;\n"
        "    }}\n"
        "    winner = lowest[0];\n"
        "    return nc_outcome::found;\n"
        "}}\n",
        e, cnf.num_vars);
    return out;
}

// ---------------------------------------------------------------------------
// WalkSAT — Triton.
// ---------------------------------------------------------------------------

// WHAT TRITON GETS, AND WHY IT IS NOT THE WALK.
//
// A random walk is control flow: a data-dependent gather, a divergent branch, and a dynamic list
// that grows and shrinks. Triton is built for dense tensor kernels, and expressing a walk in it
// would produce something slower than the CUDA emission while being far harder to read. Emitting
// it anyway, so the target list looks complete, would be the sort of box-ticking this repository
// exists not to do.
//
// What IS tensor-shaped is the Monte Carlo part: draw many random assignments at once and score
// every clause under every one of them. That is a dense (assignments x clauses) reduction, it is
// exactly what Triton is good at, and it is genuinely useful -- restart scoring is how a portfolio
// picks promising starting points, and it is the step that dominates when restarts are frequent.
// So Triton gets the scorer, and the header says plainly that the flip loop belongs elsewhere.
[[nodiscard]] auto emit_triton_walksat(const Cnf& cnf, const CompileOptions& opts) -> std::string {
    const std::string& e = opts.entry;
    const FlatFormula f = flatten(cnf);

    const auto py_list = [](std::string_view name, const auto& values) {
        std::string out = std::format("{} = [", name);
        for (const std::size_t i : std::views::iota(std::size_t{0}, values.size())) {
            if (i % 20 == 0) {
                out += "\n    ";
            }
            out += std::format("{}, ", values[i]);
        }
        out += "\n]\n";
        return out;
    };

    std::string out;
    out += std::format(
        "# Generated by nimblecas.sat_compile. Do not edit.\n"
        "#\n"
        "# MONTE CARLO RESTART SCORING for one fixed formula: {} variables, {} clauses.\n"
        "#\n"
        "# This is deliberately NOT the walk. A random walk is control flow -- a data-dependent\n"
        "# gather, a divergent branch, and a list that grows and shrinks -- and Triton is built for\n"
        "# dense tensor kernels. Expressing the walk here would be slower than the CUDA emission\n"
        "# and much harder to read, so it is not attempted; use the CUDA target for the walk.\n"
        "#\n"
        "# What Triton is genuinely good at is the Monte Carlo step: draw many random assignments\n"
        "# and score every clause under every one of them at once. That is a dense\n"
        "# (samples x clauses) reduction, and it is the step that dominates when restarts are\n"
        "# frequent -- a portfolio uses it to pick promising starting points before walking.\n"
        "#\n"
        "# score_kernel returns, per sample, the NUMBER OF UNSATISFIED CLAUSES. Zero means the\n"
        "# sample is already a model.\n\n"
        "import triton\n"
        "import triton.language as tl\n\n"
        "NC_VARS = {}\n"
        "NC_CLAUSES = {}\n\n",
        cnf.num_vars, cnf.clauses.size(), cnf.num_vars, cnf.clauses.size());

    out += py_list(std::format("NC_{}_LITS", e), f.lits);
    out += py_list(std::format("NC_{}_CSTART", e), f.cstart);

    out += std::format(
        "\n\n@triton.jit\n"
        "def {0}_score_kernel(assign_ptr, lits_ptr, cstart_ptr, out_ptr,\n"
        "                     n_samples, n_vars, n_clauses,\n"
        "                     BLOCK: tl.constexpr):\n"
        "    \"\"\"One program per sample; counts that sample's unsatisfied clauses.\n\n"
        "    assign_ptr is (n_samples, n_vars) of int32 in {{0, 1}}.\n"
        "    out_ptr is (n_samples,) of int32.\n"
        "    \"\"\"\n"
        "    sample = tl.program_id(0)\n"
        "    if sample >= n_samples:\n"
        "        return\n"
        "    row = assign_ptr + sample * n_vars\n"
        "    unsat = 0\n"
        "    c = 0\n"
        "    while c < n_clauses:\n"
        "        start = tl.load(cstart_ptr + c)\n"
        "        end = tl.load(cstart_ptr + c + 1)\n"
        "        # A clause is short, so its literals are read as one small tile.\n"
        "        offs = start + tl.arange(0, BLOCK)\n"
        "        active = offs < end\n"
        "        lit = tl.load(lits_ptr + offs, mask=active, other=0)\n"
        "        var = tl.abs(lit) - 1\n"
        "        val = tl.load(row + var, mask=active, other=0)\n"
        "        # The literal is true when its sign agrees with the variable's value.\n"
        "        pos = lit > 0\n"
        "        is_true = active & ((pos & (val == 1)) | ((~pos) & (val == 0)))\n"
        "        any_true = tl.sum(is_true.to(tl.int32), axis=0)\n"
        "        unsat += tl.where(any_true > 0, 0, 1)\n"
        "        c += 1\n"
        "    tl.store(out_ptr + sample, unsat)\n\n\n"
        "def {0}_sample_and_score(n_samples=4096, seed=0, device='cuda', BLOCK=16):\n"
        "    \"\"\"Draws n_samples random assignments, scores them, and returns\n"
        "    (assignments, unsatisfied_counts) sorted best-first.\n\n"
        "    A count of zero is a model. Anything else is a starting point for a walk.\n"
        "    \"\"\"\n"
        "    import torch\n"
        "    g = torch.Generator(device=device)\n"
        "    g.manual_seed(seed)\n"
        "    assign = torch.randint(0, 2, (n_samples, NC_VARS), dtype=torch.int32,\n"
        "                           device=device, generator=g)\n"
        "    lits = torch.tensor(NC_{0}_LITS, dtype=torch.int32, device=device)\n"
        "    cstart = torch.tensor(NC_{0}_CSTART, dtype=torch.int32, device=device)\n"
        "    out = torch.zeros((n_samples,), dtype=torch.int32, device=device)\n"
        "    {0}_score_kernel[(n_samples,)](assign, lits, cstart, out,\n"
        "                                   n_samples, NC_VARS, NC_CLAUSES, BLOCK=BLOCK)\n"
        "    order = torch.argsort(out)\n"
        "    return assign[order], out[order]\n",
        e);
    return out;
}

}  // namespace

// ---------------------------------------------------------------------------
// Public surface.
// ---------------------------------------------------------------------------

auto is_compilable(const Cnf& cnf) -> Result<void> {
    return is_compilable_for(cnf, Strategy::exhaustive);
}

auto is_compilable_for(const Cnf& cnf, Strategy strategy) -> Result<void> {
    if (cnf.num_vars == 0) {
        return make_error<void>(MathError::domain_error);
    }
    // The variable cap belongs to the ENUMERATOR, not to SAT. Exhaustive search numbers every
    // assignment in a 64-bit word, so it runs out at 63 variables; a random walk never numbers an
    // assignment at all and has no such limit. Applying one cap to both would have made the
    // walker refuse exactly the formulas it exists to solve.
    if (strategy == Strategy::exhaustive && cnf.num_vars > max_variables) {
        return make_error<void>(MathError::domain_error);
    }
    for (const std::vector<std::int64_t>& clause : cnf.clauses) {
        for (const std::int64_t lit : clause) {
            if (lit == 0) {
                return make_error<void>(MathError::domain_error);
            }
            const std::size_t v = var_of(lit);
            if (v == 0 || v > cnf.num_vars) {
                return make_error<void>(MathError::domain_error);
            }
        }
    }
    return {};
}

auto compile(const Cnf& cnf, const CompileOptions& opts) -> Result<std::string> {
    auto ok = is_compilable_for(cnf, opts.strategy);
    if (!ok) {
        return make_error<std::string>(ok.error());
    }
    if (!is_identifier(opts.entry)) {
        return make_error<std::string>(MathError::domain_error);
    }
    if (opts.strategy == Strategy::walksat &&
        (opts.walkers == 0 || opts.noise_percent > 100)) {
        return make_error<std::string>(MathError::domain_error);
    }
    if (opts.strategy == Strategy::walksat) {
        switch (opts.target) {
            case Target::cpp:
                return emit_cpp_walksat(cnf, opts);
            case Target::cuda:
                return emit_cuda_walksat(cnf, opts);
            case Target::triton:
                return emit_triton_walksat(cnf, opts);
        }
        return make_error<std::string>(MathError::domain_error);
    }
    switch (opts.target) {
        case Target::cpp:
            return emit_cpp(cnf, opts);
        case Target::cuda:
            return emit_cuda(cnf, opts);
        case Target::triton:
            return emit_triton(cnf, opts);
    }
    return make_error<std::string>(MathError::domain_error);
}

auto reference_solve(const Cnf& cnf, std::uint64_t max_blocks)
    -> Result<std::optional<std::uint64_t>> {
    using Answer = std::optional<std::uint64_t>;
    auto ok = is_compilable(cnf);
    if (!ok) {
        return make_error<Answer>(ok.error());
    }
    const std::uint64_t blocks =
        cnf.num_vars <= 6 ? 1ULL : (1ULL << (cnf.num_vars - lane_patterns.size()));
    if (blocks > max_blocks) {
        return make_error<Answer>(MathError::not_converged);
    }
    // Fewer than six variables do not fill a block, so lanes above 2^n stand for assignments that
    // do not exist and must not be reported as solutions.
    const std::uint64_t valid_lanes =
        cnf.num_vars >= 6 ? ~0ULL : (1ULL << (1ULL << cnf.num_vars)) - 1ULL;

    for (const std::uint64_t b : std::views::iota(std::uint64_t{0}, blocks)) {
        std::uint64_t sat = valid_lanes;
        for (const std::vector<std::int64_t>& clause : cnf.clauses) {
            std::uint64_t c = 0;
            for (const std::int64_t lit : clause) {
                const std::size_t i = var_of(lit) - 1;
                const std::uint64_t w = i < lane_patterns.size()
                                            ? lane_patterns[i]
                                            : (0ULL - ((b >> (i - lane_patterns.size())) & 1ULL));
                c |= lit < 0 ? ~w : w;
            }
            sat &= c;
            if (sat == 0) {
                break;
            }
        }
        if (sat != 0) {
            return Answer{(b << 6U) | static_cast<std::uint64_t>(std::countr_zero(sat))};
        }
    }
    return Answer{std::nullopt};
}


auto reference_walksat(const Cnf& cnf, std::uint32_t walkers, std::uint64_t max_flips,
                       std::uint32_t noise_percent, std::uint64_t base_seed) -> Result<WalkResult> {
    auto ok = is_compilable_for(cnf, Strategy::walksat);
    if (!ok) {
        return make_error<WalkResult>(ok.error());
    }
    if (walkers == 0 || noise_percent > 100) {
        return make_error<WalkResult>(MathError::domain_error);
    }

    const FlatFormula f = flatten(cnf);
    const std::size_t nv = cnf.num_vars;
    const std::size_t nc = cnf.clauses.size();

    // The same generators the emitted code carries, so a walk here and a walk there are the same
    // sequence of moves rather than two algorithms that merely resemble each other.
    const auto mix = [](std::uint64_t z) -> std::uint64_t {
        z += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31U);
    };
    const auto next = [](std::uint64_t& s) -> std::uint64_t {
        std::uint64_t x = s;
        x ^= x >> 12U;
        x ^= x << 25U;
        x ^= x >> 27U;
        s = x;
        return x * 0x2545F4914F6CDD1DULL;
    };

    std::vector<std::uint8_t> assign(nv, 0);
    std::vector<std::uint32_t> true_count(nc, 0);
    std::vector<std::uint32_t> unsat;
    std::vector<std::uint32_t> unsat_at(nc, 0);
    unsat.reserve(nc);

    const auto set_unsat = [&](std::uint32_t c) {
        unsat_at[c] = static_cast<std::uint32_t>(unsat.size());
        unsat.push_back(c);
    };
    const auto clear_unsat = [&](std::uint32_t c) {
        const std::uint32_t at = unsat_at[c];
        const std::uint32_t last = unsat.back();
        unsat[at] = last;
        unsat_at[last] = at;
        unsat.pop_back();
    };
    const auto break_count = [&](std::uint32_t v) -> std::uint32_t {
        const bool val = assign[v] != 0;
        const std::vector<std::uint32_t>& list = val ? f.occ_pos : f.occ_neg;
        const std::vector<std::uint32_t>& start = val ? f.op_start : f.on_start;
        std::uint32_t broken = 0;
        for (std::uint32_t i = start[v]; i < start[v + 1]; ++i) {
            broken += true_count[list[i]] == 1 ? 1U : 0U;
        }
        return broken;
    };
    const auto flip = [&](std::uint32_t v) {
        const bool was = assign[v] != 0;
        assign[v] = static_cast<std::uint8_t>(was ? 0 : 1);
        const std::vector<std::uint32_t>& losing = was ? f.occ_pos : f.occ_neg;
        const std::vector<std::uint32_t>& lstart = was ? f.op_start : f.on_start;
        const std::vector<std::uint32_t>& gaining = was ? f.occ_neg : f.occ_pos;
        const std::vector<std::uint32_t>& gstart = was ? f.on_start : f.op_start;
        for (std::uint32_t i = gstart[v]; i < gstart[v + 1]; ++i) {
            const std::uint32_t c = gaining[i];
            if (true_count[c]++ == 0) {
                clear_unsat(c);
            }
        }
        for (std::uint32_t i = lstart[v]; i < lstart[v + 1]; ++i) {
            const std::uint32_t c = losing[i];
            if (--true_count[c] == 0) {
                set_unsat(c);
            }
        }
    };

    WalkResult result;
    for (const std::uint32_t w : std::views::iota(std::uint32_t{0}, walkers)) {
        ++result.walkers_run;
        std::uint64_t rng =
            mix(base_seed + static_cast<std::uint64_t>(w) * 0x9E3779B97F4A7C15ULL) | 1ULL;
        for (std::size_t v = 0; v < nv; ++v) {
            assign[v] = static_cast<std::uint8_t>(next(rng) & 1ULL);
        }
        unsat.clear();
        for (std::size_t c = 0; c < nc; ++c) {
            std::uint32_t t = 0;
            for (std::uint32_t i = f.cstart[c]; i < f.cstart[c + 1]; ++i) {
                const std::int32_t lit = f.lits[i];
                const auto v = static_cast<std::uint32_t>(var_of(lit) - 1);
                t += ((lit > 0) == (assign[v] != 0)) ? 1U : 0U;
            }
            true_count[c] = t;
            if (t == 0) {
                set_unsat(static_cast<std::uint32_t>(c));
            }
        }

        bool solved = unsat.empty();
        for (std::uint64_t step = 0; step < max_flips && !solved; ++step) {
            const auto pick = static_cast<std::size_t>(next(rng) % unsat.size());
            const std::uint32_t c = unsat[pick];
            const std::uint32_t from = f.cstart[c];
            const std::uint32_t to = f.cstart[c + 1];
            if (from == to) {
                break;  // an empty clause is unsatisfiable by any walk; this one is finished
            }
            std::uint32_t best_v = 0;
            std::uint32_t best_break = std::numeric_limits<std::uint32_t>::max();
            bool freebie = false;
            for (std::uint32_t i = from; i < to; ++i) {
                const auto v = static_cast<std::uint32_t>(var_of(f.lits[i]) - 1);
                const std::uint32_t b = break_count(v);
                if (b < best_break || (b == best_break && v < best_v)) {
                    best_break = b;
                    best_v = v;
                }
                if (b == 0) {
                    freebie = true;
                }
            }
            std::uint32_t chosen = best_v;
            if (!freebie && (next(rng) % 100ULL) < noise_percent) {
                const std::uint32_t idx =
                    from + static_cast<std::uint32_t>(next(rng) % static_cast<std::uint64_t>(to - from));
                chosen = static_cast<std::uint32_t>(var_of(f.lits[idx]) - 1);
            }
            flip(chosen);
            solved = unsat.empty();
        }

        if (solved) {
            result.found = true;
            result.walker = w;
            result.model.assign(nv, false);
            for (std::size_t v = 0; v < nv; ++v) {
                result.model[v] = assign[v] != 0;
            }
            // The FIRST walker to succeed is also the lowest-indexed, because walkers run in
            // order here. The emitted parallel code reaches the same answer by reduction rather
            // than by ordering, which is what lets the two be compared.
            return result;
        }
    }
    return result;
}
auto model_of(std::uint64_t assignment, std::size_t num_vars) -> std::vector<bool> {
    std::vector<bool> model(num_vars, false);
    for (const std::size_t i : std::views::iota(std::size_t{0}, num_vars)) {
        model[i] = ((assignment >> i) & 1ULL) != 0ULL;
    }
    return model;
}

}  // namespace nimblecas::sat_compile
