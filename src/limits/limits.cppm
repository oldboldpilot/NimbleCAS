// NimbleCAS symbolic limits / L'Hopital (ROADMAP 7).
// @author Olumuyiwa Oluwasanmi
//
// This module computes EXACT symbolic limits for a deliberately narrow, decidable
// class of expressions. It is NOT a general limit oracle: anything it cannot decide
// soundly returns an honest MathError rather than a guessed value (Rule 32).
//
// WHAT IS HANDLED
//   * Continuity / direct substitution. If substituting var := point and simplifying
//     yields a finite constant with no hidden division-by-zero, that constant IS the
//     limit (elementary functions are continuous on their domain).
//   * Removable 0/0 indeterminacies at a finite point via iterated L'Hopital. The
//     expression is split into a quotient num/den (a product whose negatively-powered
//     factors form the denominator); when num(point) = den(point) = 0 we replace
//     num/den by num'/den' and retry, up to a HARD cap (kLHopitalCap) after which we
//     return not_implemented rather than loop forever.
//   * Rational functions at +/-infinity by comparing leading polynomial degrees:
//       deg(num) <  deg(den)  -> 0
//       deg(num) == deg(den)  -> exact ratio of leading coefficients (over Q)
//       deg(num) >  deg(den)  -> a signed infinity (see convention below)
//
// INFINITY CONVENTION
//   Signed infinities are represented as the nullary function markers
//       +infinity  ==  apply("inf", {})
//       -infinity  ==  apply("neg_inf", {})
//   These are the ONLY places this module ever emits an "infinity"; a finite limit is
//   always a ConstantNode. limit() also accepts either marker as its `point` argument
//   and forwards to limit_at_infinity().
//
// HONESTY / OUT OF SCOPE (all return a MathError, never a wrong value)
//   * Oscillatory / essential singularities (e.g. sin(1/x) as x->0)          -> not_implemented
//   * A genuine pole at a finite point, num(point) != 0 and den(point) = 0
//     (no finite two-sided limit)                                            -> domain_error
//   * Non-rational behaviour at infinity that is not L'Hopital-reducible here -> not_implemented
//   * Multivariate / symbolic-coefficient forms whose value or sign we cannot
//     pin down to a constant                                                 -> not_implemented
//   * Limits that genuinely depend on one-sided direction. `LimitDirection` is
//     accepted for API completeness; for the decidable class above the two-sided
//     value equals both one-sided values, so it is returned for any direction, and
//     direction-sensitive cases fall into the pole/not_implemented branches.
//   * Any int64 overflow in exact rational arithmetic                        -> overflow
//
// SIZE LIMITS: at infinity the degree of a polynomial may not exceed 4096. Where leading terms
// cancel inside a sum the sum is expanded, which is done only up to degree 64; beyond either
// limit the answer is not_implemented.
//
// Everything numeric stays exact over the integers / Q; a double constant only ever
// arises if the input already carried one.

export module nimblecas.limits;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

export namespace nimblecas {

// Direction of approach for a finite-point limit. See the header note on honesty:
// the decidable class is direction-independent, so `dir` is accepted but does not
// change a successfully-computed finite value.
enum class LimitDirection : std::uint8_t { both, left, right };

// Limit of f as var -> point (a finite constant, or an infinity marker which is
// forwarded to limit_at_infinity). Returns the exact limit value, or an honest
// MathError for anything outside the decidable class documented above.
[[nodiscard]] auto limit(const Expr& f, std::string_view var, const Expr& point,
                         LimitDirection dir = LimitDirection::both) -> Result<Expr>;

// Limit of f as var -> +infinity (positive == true) or -infinity (positive == false).
// Handles rational functions in `var` exactly; other forms return not_implemented.
[[nodiscard]] auto limit_at_infinity(const Expr& f, std::string_view var,
                                     bool positive = true) -> Result<Expr>;

}  // namespace nimblecas
