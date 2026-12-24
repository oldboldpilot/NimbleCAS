// NimbleCAS Prolog compiler — Prolog clauses to C++, CUDA and Triton SOURCE.
// @author Olumuyiwa Oluwasanmi
//
// The interpreter in `nimblecas.logic` is general: it runs any Horn program, with backtracking,
// unification and a mutable database. That generality is exactly what makes it slow, and most
// of it is unnecessary for the programs people actually want to run fast — a numeric predicate
// over integers, called a million times.
//
// This module compiles that case to SOURCE TEXT you can hand to a real compiler:
//
//   * `Target::cpp`     — C++23 the repo's own clang++-23 build accepts, so a compiled
//                          predicate links into an ordinary library alongside everything else.
//   * `Target::cuda`    — a `__device__` function plus a `__global__` kernel that maps it over
//                          a batch, for nvcc.
//   * `Target::triton`  — a `@triton.jit` kernel, elementwise over int64 tensors.
//
// WHAT IT WILL AND WILL NOT COMPILE — the honest part, because a compiler that silently
// mis-compiles is worse than one that refuses.
//
// The compilable subset is INTEGER, MODED, DETERMINISTIC Prolog:
//   * every argument is an integer, and the caller states each argument's MODE (input or
//     output) — modes are not guessed, because guessing one wrong changes what the program
//     means rather than how fast it runs;
//   * head arguments are integer constants or distinct variables;
//   * bodies contain only `is/2`, the arithmetic comparisons, `true`, `!`, and calls to other
//     compilable predicates;
//   * every variable is bound before it is read.
// Anything else — a compound term, an unbound output that no goal binds, a call to `findall`,
// a database update, a non-integer constant — is refused with a MathError. It is NOT partially
// compiled and it is NOT quietly handed back to the interpreter.
//
// A callee's modes are read off its CALL SITE, and one function is emitted per name and arity,
// so a predicate reached in two different mode patterns — asked for an answer at one site and
// asked to check one at another — is refused too. Compiling the second call as the first made
// it overwrite a bound variable and report success.
//
// Additionally, `Target::triton` refuses RECURSION: a Triton kernel is a flat elementwise
// program over a block of lanes, with no call stack to recurse on. A call to a non-recursive
// predicate is a different matter -- it needs a stack only to be RE-ENTERED -- so those are
// INLINED, and the target takes any program whose call graph is acyclic. Saying so is better
// than emitting something that looks like a kernel and deadlocks.
//
// THE GENERATED CODE IS HELD TO THE SAME STANDARD AS THIS REPO'S OWN. Trailing return types,
// `[[nodiscard]]`, no exceptions, no raw pointers — and, most importantly, Rule 32: the emitted
// arithmetic is OVERFLOW-CHECKED. A compiler that turns a checked interpreter into unchecked
// native code has not made the program faster, it has made it wrong. Every emitted predicate
// returns a bool that is false when it fails OR when its arithmetic could not be represented,
// which is the same distinction the interpreter draws between failure and an honest error.

export module nimblecas.logic_compile;

import std;
import nimblecas.core;
import nimblecas.logic;

export namespace nimblecas::logic_compile {

// The language to emit.
enum class Target : std::uint8_t { cpp, cuda, triton };

[[nodiscard]] constexpr auto to_string_view(Target t) noexcept -> std::string_view {
    switch (t) {
        case Target::cpp:    return "cpp";
        case Target::cuda:   return "cuda";
        case Target::triton: return "triton";
    }
    return "cpp";
}

// Whether an argument is supplied by the caller or computed by the predicate. There is no
// "either" — a moded compiler that has to discover the mode at run time is an interpreter.
enum class ArgMode : std::uint8_t { input, output };

// The predicate to compile, and the mode of each of its arguments.
struct PredicateSignature {
    std::string name;
    std::vector<ArgMode> modes;

    [[nodiscard]] auto arity() const -> std::size_t { return modes.size(); }
};

// The integer width the generated code computes in.
//
// This is a REAL choice, not a knob: a Prolog program that overflows 64 bits does not compute a
// different answer at 128, it computes the SAME answer that 64 bits could not hold. Widening is
// therefore about which programs the compiler can serve, and the honest positions are:
//
//   * `bits64`      — `std::int64_t`, every operation pre-checked. The default.
//   * `bits128`     — `__int128`, checked with the compiler's overflow builtins. Still BOUNDED:
//                     an operation leaving the range is an overflow, not a wrong answer. This is
//                     the same position `nimblecas.int128` takes, in the same words.
//   * `arbitrary`   — `nimblecas::BigInt`, where addition, subtraction and multiplication CANNOT
//                     fail because arbitrary precision cannot overflow, and only division can.
//
// Not every width fits every target, and `compile` refuses the combinations that do not rather
// than emitting something that wraps — see the notes on `CompileOptions::target`.
enum class Width : std::uint8_t { bits64, bits128, arbitrary, decimal128 };

[[nodiscard]] constexpr auto to_string_view(Width w) noexcept -> std::string_view {
    switch (w) {
        case Width::bits64:     return "bits64";
        case Width::bits128:    return "bits128";
        case Width::arbitrary:  return "arbitrary";
        case Width::decimal128: return "decimal128";
    }
    return "bits64";
}

// How to compile.
//
// WIDTH AND TARGET DO NOT COMBINE FREELY, and the refusals are deliberate:
//   * Triton accepts `bits64` only. Its type lattice tops out at `tl.int64` — there is no
//     `tl.int128` and no arbitrary-precision tensor dtype — so any wider request is refused
//     rather than silently narrowed.
//   * CUDA accepts `bits64` and `bits128`. `__int128` compiles under nvcc but has no PTX
//     backing, so it is SYNTHESISED from 64-bit pieces; the generated header says so. Arbitrary
//     precision is refused outright: `BigInt` allocates a `std::vector` per operation and
//     device code cannot.
//   * C++ accepts all three. `arbitrary` emits a MODULE-importing translation unit (it imports
//     `nimblecas.bigint`) rather than a standalone one, because BigInt has no header form —
//     that is a real difference in how the output is built, and it is stated in the output.
// How solutions are delivered.
//
// `deterministic` compiles a predicate to a function returning its FIRST solution — the right
// shape for arithmetic, and the wrong one for anything that can succeed more than once.
// `continuation` compiles it to a function taking a callback invoked once per solution, so a
// nondeterministic predicate compiles honestly instead of being truncated to its first answer.
enum class Style : std::uint8_t { deterministic, continuation };

struct CompileOptions {
    Target target{Target::cpp};
    Width width{Width::bits64};
    // Digits after the decimal point when `width` is `decimal128`, and meaningless otherwise.
    // Two is the minor unit of most currencies; a scale outside 0..18 is refused, because
    // 10^scale has to be a value the arithmetic can hold and still leave room to compute in.
    std::int32_t decimal_scale{2};
    Style style{Style::deterministic};
    // Compile a self tail call to a loop. On by default; the flag exists so the two forms can
    // be compared, not because recursion is ever preferable.
    bool tail_call_optimise{true};
    // Emit a BATCH entry point applying the predicate across many inputs, plus the SIMD
    // checked-arithmetic kernels it rests on.
    //
    // Lanes are INDEPENDENT — one call of the predicate per input, sharing nothing — so the
    // batch is a pure map and its result cannot depend on how the work was split. That is what
    // makes it safe to run across threads and what makes the parallel form testable against the
    // serial one.
    //
    // Only meaningful for `Target::cpp`: CUDA already emits a batch kernel of its own, and a
    // Triton kernel IS a batch by construction.
    bool emit_batch{false};
};

// Compiles `entry` (and every predicate it calls) out of `program` into source text for
// `target`.
//
// Returns `MathError::not_implemented` when the program is outside the compilable subset —
// with the whole program refused rather than the compilable part emitted, because a header
// containing half a program is a trap. Returns `MathError::domain_error` when the signature
// does not describe the program: a predicate that is not defined, an arity mismatch, or an
// output argument no clause ever binds.
[[nodiscard]] auto compile(const Program& program, const PredicateSignature& entry,
                           const CompileOptions& options) -> Result<std::string>;

// The common case: 64-bit, tail calls optimised.
[[nodiscard]] auto compile(const Program& program, const PredicateSignature& entry, Target target)
    -> Result<std::string>;

// Whether `entry` is compilable for `target`, without producing the source. Useful for
// deciding whether to compile or to interpret, and it returns the SAME error `compile` would,
// so the two can never disagree about what is supported.
[[nodiscard]] auto is_compilable(const Program& program, const PredicateSignature& entry,
                                 Target target) -> Result<void>;

}  // namespace nimblecas::logic_compile
