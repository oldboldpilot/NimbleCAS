// NimbleCAS Pade approximants (ROADMAP 7.4/7.5 resummation).
// @author Olumuyiwa Oluwasanmi
//
// The [m/n] Pade approximant of a formal power series s = c_0 + c_1 x + ... is the
// rational function P(x)/Q(x) with deg P <= m, deg Q <= n, normalised so Q(0) = 1,
// whose Maclaurin expansion agrees with s through the term x^{m+n}. It is the
// workhorse of asymptotic resummation: where a truncated Taylor polynomial diverges
// past its radius of convergence, the rational Pade form frequently continues to
// track the underlying function (and can reproduce it exactly when the function is
// itself rational, recovering P and Q up to the Q(0)=1 normalisation).
//
// Everything is computed exactly over Q. Q's unknown coefficients q_1..q_n (with
// q_0 = 1 fixed) come from the n linear equations that force the coefficients of
// x^{m+1}..x^{m+n} in the product Q*s to vanish; this is a Toeplitz n x n system
// A q = b assembled from the series coefficients and solved by the exact rational
// solver over the unbounded rationals. P is then read off directly from the low-order coefficients of Q*s.
// A degenerate (singular) system means the requested approximant does not exist and
// surfaces as MathError::domain_error, propagated from the solver (Rule 32 railway).

export module nimblecas.pade;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.powerseries;

export namespace nimblecas {

// The largest denominator degree solved for, and the largest numerator degree: beyond either,
// MathError::not_implemented.
inline constexpr std::size_t kMaxPadeDenominator = 48;
inline constexpr std::size_t kMaxPadeNumerator = 4096;

// Compute the [m/n] Pade approximant of the truncated power series `s`, returning the
// pair (P, Q) of numerator and denominator as RationalPoly in ascending-degree
// coefficient order, with Q normalised to constant term 1 (Q(0) = 1).
//
// Requirements and failure modes (all MathError::domain_error):
//   * `s.order() >= m + n + 1` — the coefficients c_0..c_{m+n} must all be present;
//     a shorter series cannot pin down an [m/n] approximant.
//   * The n x n Toeplitz system for q_1..q_n must be nonsingular; a singular system
//     (the approximant of this order is degenerate / does not exist) propagates the
//     domain_error.
// The solve cannot overflow; MathError::overflow means a coefficient of P or Q does not fit
// an int64 rational.
//
// The n = 0 case is handled directly: Q = 1 and P is simply the degree-m truncation
// of the series (p_k = c_k for k = 0..m), with no linear system to solve.
[[nodiscard]] auto pade(const PowerSeries& s, std::size_t m, std::size_t n)
    -> Result<std::pair<RationalPoly, RationalPoly>>;

}  // namespace nimblecas
