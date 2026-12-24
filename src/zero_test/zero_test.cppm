// A three-valued, exact-or-rigorous zero test for expressions, built over the engines that already
// decide pieces of the question so there is one answer and no duplicate.
// @author Olumuyiwa Oluwasanmi
//
// decide_zero(e) returns one of three verdicts, never a guess:
//   * `zero`      -- a PROOF that e is identically 0 wherever it is defined, from an exact normal form
//                    over a tower of fields: the numeric square-root numbers of nimblecas.square_roots,
//                    the rational / trigonometric / hyperbolic / square-root normal form of
//                    nimblecas.tensor_algebra::prove_zero, strengthened here by first canonicalising the
//                    radicals (pulling the rational square factor out of every square root so that two
//                    roots whose radicands differ by a rational square -- sqrt(8) and 2*sqrt(2), or
//                    sqrt((2 - x^2)/2) and sqrt(2 - x^2)/sqrt(2) -- become the SAME element and cancel);
//   * `nonzero`   -- a PROOF that e is not 0: either the normal form refutes it at a sample point, or a
//                    rigorous enclosure of e at a rational point excludes 0 (the enclosure rounds
//                    outward, so an excluded 0 is a genuine proof);
//   * `undecided` -- neither was reached. The decision then carries NUMERICAL EVIDENCE: the value of e
//                    at a sample point and the half-width of its rigorous enclosure there. Agreement
//                    with 0 to many digits is evidence, not a proof, and is reported as such.
//
// HONESTY. `zero` and `nonzero` are proofs; `undecided` is explicitly not. The exact normal form is a
// decision only over the class it covers (the Risch structure theorem for independent exponentials and
// logarithms, and half/multiple angles as one element, are not yet in it -- those stay `undecided`);
// the rigorous enclosure separates a value from 0 only down to the working precision (double here, a
// higher precision when nimblecas.big_elementary is available). division_by_zero when a denominator of
// e is identically zero.

export module nimblecas.zero_test;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

enum class ZeroVerdict : std::uint8_t {
    zero,       // proved identically zero
    nonzero,    // proved not identically zero
    undecided,  // neither proved; see the evidence
};
[[nodiscard]] auto to_string_view(ZeroVerdict v) -> std::string_view;

// The outcome of a zero test. For `nonzero` and `undecided`, `sample_value` and `sample_radius` hold a
// rigorous enclosure [sample_value - sample_radius, sample_value + sample_radius] of e at one sample
// point (when one could be evaluated); for `undecided` that is the numerical evidence. For `zero` they
// are 0. `proved` is true exactly for `zero` and `nonzero`.
struct ZeroDecision {
    ZeroVerdict verdict{ZeroVerdict::undecided};
    bool proved{false};
    double sample_value{0.0};
    double sample_radius{0.0};
};

// Decide whether e is identically zero. Never throws; never returns a guess.
[[nodiscard]] auto decide_zero(const Expr& e) -> Result<ZeroDecision>;

// Convenience: true only when decide_zero PROVES e is zero (a sound `is zero?`), false otherwise
// (including undecided). The counterpart to the honest three-valued decide_zero for callers that only
// act on a proof.
[[nodiscard]] auto is_zero_proved(const Expr& e) -> bool;

// Canonicalise the square roots in e by pulling the rational square factor out of every radicand, so
// that roots proportional by a rational square share one radical. Exact: an equal expression on the
// principal branch. Exposed because it is the step that lets a later exact comparison succeed.
[[nodiscard]] auto canonical_radicals(const Expr& e) -> Expr;

}  // namespace nimblecas
