// NimbleCAS the probabilistic method: non-constructive existence proofs (ROADMAP
// §7.18, "The Probabilistic Method"; Alon & Spencer).
// @author Olumuyiwa Oluwasanmi
//
// This module turns the classical existence arguments of the probabilistic method
// into EXACT, SOUND decision procedures over the rationals Q. Each entry point takes
// the exact numeric ingredients of an argument (an expectation, a list of bad-event
// probabilities, a variance, a dependency degree, ...) and returns a VERDICT together
// with the exact rational quantity the verdict rests on. It builds ON TOP of the tail
// inequalities of nimblecas.probdist (Markov / Chebyshev), which supply the analytic
// justification; this module supplies the existence layer — the step from "the bound
// is < 1" to "therefore a good configuration EXISTS".
//
// Honesty boundary (Rule 32 — nothing throws; a fallible step returns a MathError,
// and a positive existence certificate is NEVER a plausible-but-wrong verdict):
//
//   * first_moment / union_bound / second_moment / asymmetric-LLL / Ramsey are pure
//     EXACT rational (or exact BigInt) inequality checks. When the sufficient
//     hypothesis holds the verdict `exists` is a genuine proof; when it does not, the
//     verdict is `not_certified` — an honest "this argument does not apply", NEVER a
//     claim that no good configuration exists. The reported quantity (the summed
//     probability, the Chebyshev ratio, the per-event slack, the Ramsey threshold) is
//     the exact value, so the caller can audit the verdict independently.
//
//   * SYMMETRIC LOVÁSZ LOCAL LEMMA — the honesty crux. The symmetric LLL certifies
//     simultaneous avoidability of all bad events when  e · p · (d+1) ≤ 1, where e is
//     Euler's number, which is TRANSCENDENTAL and therefore NOT representable in Q.
//     We never compare against a fabricated rational "e". Instead we carry a rigorous
//     rational ENCLOSURE  e_lo < e < e_hi  (proven from the decimal expansion of e)
//     and decide three ways on the exact rational constraint c = p·(d+1):
//       - if  c · e_hi ≤ 1  then  e·c < e_hi·c ≤ 1, so the LLL hypothesis holds with
//         room to spare  ->  verdict `exists` (SOUND: e·p·(d+1) < 1 genuinely).
//       - if  c · e_lo > 1  then  e·c > e_lo·c > 1, so the hypothesis provably FAILS
//         ->  verdict `condition_fails` (no existence claim; the lemma is silent).
//       - otherwise c lies in the thin rational sliver around 1/e that the enclosure
//         cannot resolve  ->  verdict `indeterminate` (reported honestly, never guessed).
//     Because 1/e is irrational no rational c can hit the boundary exactly, so the
//     `indeterminate` band is only as wide as (e_hi − e_lo); tighten the enclosure to
//     shrink it. A positive certificate is thus ALWAYS sound.
//
// All comparisons are exact: Rationals are compared by __int128 cross-multiplication
// (both denominators are canonically positive), so no int64 product is ever formed and
// truncated. Where an exact quantity would leave int64 (a Rational product/quotient),
// the underlying overflow-checked Rational arithmetic surfaces MathError::overflow and
// this module propagates it rather than wrapping.

export module nimblecas.probmethod;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Verdicts.
// ---------------------------------------------------------------------------

// The two-state verdict shared by every exact-rational existence argument. `exists`
// is a SOUND non-constructive proof that a configuration with the desired property is
// present; `not_certified` means the sufficient hypothesis of THIS argument is not
// met — it is NOT a proof that no such configuration exists.
enum class Existence : std::uint8_t {
    exists,
    not_certified,
};

// The three-state verdict of the symmetric Lovász Local Lemma. Distinct from
// `Existence` because the transcendental constant e forces an honest middle state:
//   exists          — e·p·(d+1) < 1 proven via the rational enclosure of e (avoidable).
//   condition_fails — e·p·(d+1) > 1 proven; the LLL sufficient condition does not hold.
//   indeterminate   — p·(d+1) sits in the thin gap around 1/e the enclosure can't decide.
enum class LovaszVerdict : std::uint8_t {
    exists,
    condition_fails,
    indeterminate,
};

[[nodiscard]] constexpr auto to_string_view(Existence v) noexcept -> std::string_view {
    switch (v) {
        case Existence::exists:        return "exists";
        case Existence::not_certified: return "not_certified";
    }
    return "unknown";
}

[[nodiscard]] constexpr auto to_string_view(LovaszVerdict v) noexcept -> std::string_view {
    switch (v) {
        case LovaszVerdict::exists:          return "exists";
        case LovaszVerdict::condition_fails: return "condition_fails";
        case LovaszVerdict::indeterminate:   return "indeterminate";
    }
    return "unknown";
}

// ---------------------------------------------------------------------------
// Result records — each carries the verdict and the exact quantity it rests on.
// ---------------------------------------------------------------------------

// first_moment_exists: for a non-negative INTEGER counting variable X (the number of
// "bad" events that occur), if E[X] < 1 then P(X = 0) > 0, so an outcome with X = 0 —
// a configuration avoiding every bad event — EXISTS. `attains_at_least_mean` and
// `attains_at_most_mean` record the (unconditional) averaging argument: some outcome
// has X ≥ E[X] and some outcome has X ≤ E[X]; both are always true for any variable
// with a finite mean, independent of the E[X] < 1 test.
struct FirstMoment {
    Existence verdict;               // exists  iff  expected_value < 1
    Rational expected_value;         // E[X], echoed back
    bool attains_at_least_mean;      // ∃ω: X(ω) ≥ E[X]  (averaging; always true)
    bool attains_at_most_mean;       // ∃ω: X(ω) ≤ E[X]  (averaging; always true)
};

// union_bound_exists: if the summed probability of the bad events is < 1 then, with
// positive probability, none of them occurs, so a good configuration EXISTS.
struct UnionBound {
    Existence verdict;               // exists  iff  total_probability < 1
    Rational total_probability;      // Σ_i P(bad_i), exact
};

// second_moment_positive: by Chebyshev, P(X = 0) ≤ Var(X)/E[X]^2. If that ratio is
// < 1 (equivalently Var(X) < E[X]^2) then P(X > 0) > 0, so an outcome with X > 0 —
// a configuration realising at least one desired object — EXISTS.
struct SecondMoment {
    Existence verdict;               // exists  iff  prob_zero_bound < 1
    Rational prob_zero_bound;        // the exact bound  P(X = 0) ≤ Var/E[X]^2
};

// lovasz_symmetric: the symmetric LLL. `constraint` is the exact rational c = p·(d+1);
// the lemma certifies simultaneous avoidability when e·c ≤ 1. See the honesty note at
// the top of this file for how the transcendental e is handled soundly.
struct LovaszSymmetric {
    LovaszVerdict verdict;
    Rational constraint;             // p·(d+1); the LLL asks whether e·constraint ≤ 1
};

// lovasz_asymmetric: the general (asymmetric) LLL with per-event weights x_i ∈ (0,1).
// The weights certify simultaneous avoidability iff, for every event i,
//   P(A_i) ≤ x_i · Π_{j ~ i} (1 − x_j).
// `slack[i]` is the exact margin  x_i·Π(1−x_j) − P(A_i)  (≥ 0 exactly where event i's
// inequality holds); `first_violation` is the index of the first event that fails the
// inequality, or probs.size() when every event passes.
struct LovaszAsymmetric {
    Existence verdict;               // exists  iff  every per-event inequality holds
    std::vector<Rational> slack;     // per-event  x_i·Π(1−x_j) − P(A_i)
    std::size_t first_violation;     // first failing index, or probs.size() if none
};

// ramsey_lower_bound: the first-moment Ramsey bound. A uniformly random 2-colouring of
// the edges of K_n has expected number of monochromatic K_k equal to
//   C(n,k) · 2^{1 − C(k,2)}.
// When that is < 1 — equivalently  C(n,k) < 2^{C(k,2) − 1}  — some colouring has none,
// so R(k,k) > n. `largest_n` is the greatest n for which this holds; `threshold` is the
// exact BigInt 2^{C(k,2) − 1} the binomial is compared against.
struct RamseyLowerBound {
    std::int64_t k;
    std::int64_t largest_n;          // R(k,k) > largest_n
    BigInt threshold;                // 2^{C(k,2) − 1}
};

// ---------------------------------------------------------------------------
// Rigorous rational enclosure of Euler's number e = 2.718281828459045235...
// ---------------------------------------------------------------------------
// e_lower_bound() < e < e_upper_bound(), both proven from the decimal expansion of e
// (itself a rigorous truncation of the convergent series e = Σ 1/n!). Exposed so the
// symmetric-LLL verdict can be audited: a certified `exists` always has p·(d+1) ≤
// 1/e_upper_bound() < 1/e, hence e·p·(d+1) < 1 genuinely.
[[nodiscard]] auto e_lower_bound() -> Rational;   // 2718281/1000000
[[nodiscard]] auto e_upper_bound() -> Rational;   // 2718282/1000000

// ---------------------------------------------------------------------------
// The existence procedures.
// ---------------------------------------------------------------------------

// First-moment / expectation argument. `expected_value` = E[X] for a non-negative
// integer counting variable; it must be ≥ 0 (domain_error otherwise).
[[nodiscard]] auto first_moment_exists(const Rational& expected_value) -> Result<FirstMoment>;

// Union bound over bad-event probabilities. Each probability must lie in [0, 1]
// (domain_error otherwise); an empty span sums to 0 (vacuously `exists`). Propagates
// MathError::overflow if the exact rational sum leaves int64.
[[nodiscard]] auto union_bound_exists(std::span<const Rational> probs) -> Result<UnionBound>;

// Second-moment method via Chebyshev. `mean` = E[X] must be > 0 (domain_error for
// mean ≤ 0, which also guards the E[X] = 0 division); `variance` = Var(X) must be ≥ 0.
// Propagates overflow from the exact Var / E[X]^2 arithmetic.
[[nodiscard]] auto second_moment_positive(const Rational& mean, const Rational& variance)
    -> Result<SecondMoment>;

// Symmetric Lovász Local Lemma. `p` (each bad event's probability, in [0, 1]) and
// `d` (the dependency degree, ≥ 0) with e·p·(d+1) ≤ 1 ⇒ all bad events are
// simultaneously avoidable. domain_error for p ∉ [0,1] or d < 0; overflow if p·(d+1)
// leaves int64. See the honesty note for the sound handling of e.
[[nodiscard]] auto lovasz_symmetric(const Rational& p, std::int64_t d)
    -> Result<LovaszSymmetric>;

// General / asymmetric Lovász Local Lemma. `probs[i]` = P(A_i) ∈ [0,1]; `dependency[i]`
// lists the neighbours j ~ i (indices in [0, n), j ≠ i) that A_i depends on;
// `x_weights[i]` = x_i ∈ (0,1) strictly. Returns whether the weights certify
// simultaneous avoidability, with the exact per-event slack. domain_error on a size
// mismatch, an out-of-range neighbour, a probability outside [0,1], or a weight outside
// the open interval (0,1); overflow from the exact product/difference arithmetic.
[[nodiscard]] auto lovasz_asymmetric(std::span<const Rational> probs,
                                     const std::vector<std::vector<int>>& dependency,
                                     std::span<const Rational> x_weights)
    -> Result<LovaszAsymmetric>;

// Does the first-moment Ramsey argument certify R(k,k) > n for this particular (n, k)?
// True iff C(n,k) < 2^{C(k,2) − 1} (exact BigInt comparison). domain_error for k < 2
// or n < 0; overflow for k > 11585, where the threshold has more than 2^26 bits.
[[nodiscard]] auto ramsey_certifies(std::int64_t n, std::int64_t k) -> Result<bool>;

// The largest n for which the first-moment argument certifies R(k,k) > n. Requires
// k ≥ 2 (domain_error otherwise). Exact, by bisection: about 64 binomials C(n, k). overflow
// for k > 116, where that n is not below 2^63.
[[nodiscard]] auto ramsey_lower_bound(std::int64_t k) -> Result<RamseyLowerBound>;

}  // namespace nimblecas
