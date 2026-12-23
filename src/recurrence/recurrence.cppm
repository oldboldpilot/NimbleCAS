// NimbleCAS linear homogeneous constant-coefficient recurrences (ROADMAP 7.9).
// @author Olumuyiwa Oluwasanmi
//
// A first slice of difference equations / recurrence relations. Given a linear
// homogeneous recurrence with constant rational coefficients
//
//     a_n = c_0 a_{n-1} + c_1 a_{n-2} + ... + c_{k-1} a_{n-k}   (k = order),
//
// its behaviour is governed by the characteristic polynomial
//
//     x^k - c_0 x^{k-1} - c_1 x^{k-2} - ... - c_{k-1}
//
// (monic, degree k). Each distinct root r of this polynomial, with multiplicity m,
// contributes a family of basis solutions r^n, n r^n, ..., n^{m-1} r^n to the general
// closed form a_n = sum over roots of (polynomial of degree m-1 in n) * r^n; the
// coefficients of those polynomials are fixed by the initial conditions.
//
// SCOPE: only the RATIONAL-characteristic-root case is fully resolved here. The rational
// roots (with multiplicities) are found exactly via nimblecas.roots::rational_roots on
// the characteristic polynomial, and all_roots_rational() reports whether the polynomial
// splits completely over Q (so the closed form is expressible with rational bases alone).
// When it does not — the Fibonacci recurrence x^2 - x - 1 is the canonical example, whose
// roots are the irrational golden-ratio conjugates — the closed form requires irrational
// or complex roots. Radical / RootOf closed forms for that case are a planned extension
// (mirroring the same documented limitation in nimblecas.roots) and are not produced here;
// characteristic_roots() then returns only the rational roots (possibly none).
//
// Two consumers of that spectral data are provided on top:
//
//   * closed_form() assembles the explicit solution a_n = sum over roots of
//     (c_{i,0} + c_{i,1} n + ... + c_{i,m_i-1} n^{m_i-1}) r_i^n as a symbolic Expr in n,
//     pinning the constants c_{i,j} by solving the (confluent-Vandermonde) linear system
//     from the initial conditions EXACTLY over Q. This needs the roots, so it is only
//     available in the rational-root case: when the characteristic polynomial does not
//     split over Q (the Fibonacci recurrence x^2 - x - 1 is the canonical example) it
//     returns MathError::not_implemented rather than emitting a wrong closed form.
//
//   * generating_function() returns the ordinary generating function G(x) = P(x)/Q(x)
//     with Q(x) = 1 - c_0 x - c_1 x^2 - ... - c_{k-1} x^k (the reflected characteristic
//     polynomial) and P(x) fixed by the initial conditions. This is exact and does NOT
//     need the roots, so — unlike the closed form — it is produced even when the roots
//     are irrational (its advantage): the Fibonacci GF is x / (1 - x - x^2).
//
// Following the rest of the engine, arithmetic is exact and overflow-checked and every
// fallible step is threaded through Result (Rule 32).

module;
#include <cassert>

export module nimblecas.recurrence;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.roots;
import nimblecas.symbolic;
import nimblecas.matrix;

export namespace nimblecas {

// The highest order closed_form solves; a longer recurrence is not_implemented.
inline constexpr std::size_t kMaxClosedFormOrder = 32;

// The characteristic polynomial x^k - c_0 x^{k-1} - c_1 x^{k-2} - ... - c_{k-1} of the
// order-k recurrence a_n = c_0 a_{n-1} + ... + c_{k-1} a_{n-k}, returned as a monic
// RationalPoly of degree k. The coefficients are given low-order first, so coeffs[0] is
// c_0 (the a_{n-1} weight) and coeffs.back() is c_{k-1} (the a_{n-k} weight). Empty
// coeffs describe no recurrence and are rejected with MathError::domain_error. Fails only
// on overflow of the exact rational negation.
[[nodiscard]] auto characteristic_polynomial(std::span<const Rational> coeffs)
    -> Result<RationalPoly>;

// The distinct RATIONAL characteristic roots of the recurrence, each paired with its
// multiplicity (>= 1), obtained by running rational_roots() on the characteristic
// polynomial. A distinct rational root r of multiplicity m contributes the basis terms
// r^n, n r^n, ..., n^{m-1} r^n to the general solution. Roots are returned in no
// particular order. Irrational / complex roots are NOT returned (see the module header on
// scope): for a recurrence whose characteristic polynomial does not split over Q this
// yields only the rational part, possibly the empty vector. Empty coeffs ->
// MathError::domain_error.
[[nodiscard]] auto characteristic_roots(std::span<const Rational> coeffs)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>>;

// Whether the characteristic polynomial splits completely over Q — i.e. whether the sum
// of the rational-root multiplicities equals the order k. When true, the closed form is
// fully expressible with rational bases and characteristic_roots() accounts for every
// root. When false, the remaining roots are irrational or complex and the closed form
// needs radical / RootOf machinery that is a planned extension. Empty coeffs ->
// MathError::domain_error.
[[nodiscard]] auto all_roots_rational(std::span<const Rational> coeffs) -> Result<bool>;

// The explicit closed-form solution a(n) of the order-k recurrence
// a_n = c_0 a_{n-1} + ... + c_{k-1} a_{n-k} with the given initial conditions
// a_0, ..., a_{k-1} (initial[i] = a_i), returned as a symbolic Expr in the symbol "n".
//
// When the characteristic polynomial splits over Q (all_roots_rational), each distinct
// rational root r_i of multiplicity m_i contributes a term
// (c_{i,0} + c_{i,1} n + ... + c_{i,m_i-1} n^{m_i-1}) r_i^n; the k constants c_{i,j} are
// determined EXACTLY by solving the confluent-Vandermonde linear system whose row n
// (n = 0..k-1) enforces a(n) = a_n. The returned Expr is a(n) = sum over roots of those
// terms.
//
// `coeffs` is the recurrence coefficient list {c_0, ..., c_{k-1}} (low-order first, as in
// characteristic_polynomial) and `initial` must hold EXACTLY k = coeffs.size() initial
// conditions {a_0, ..., a_{k-1}}. Errors:
//   * empty `coeffs`, or initial.size() != coeffs.size()  -> MathError::domain_error;
//   * characteristic polynomial does NOT split over Q (irrational / complex roots, e.g.
//     Fibonacci x^2 - x - 1)                               -> MathError::not_implemented
//     (honest: no wrong closed form is emitted — use generating_function instead);
//   * overflow of the exact rational arithmetic, or a singular solve  -> propagated.
[[nodiscard]] auto closed_form(std::span<const Rational> coeffs,
                               std::span<const Rational> initial) -> Result<Expr>;

// The ordinary generating function G(x) = sum_{n>=0} a_n x^n of the recurrence, returned
// in exact rational form as G(x) = numerator / denominator with
//   denominator = Q(x) = 1 - c_0 x - c_1 x^2 - ... - c_{k-1} x^k   (degree k)
//   numerator   = P(x) = sum_{m=0}^{k-1} ( a_m - sum_{j=1}^{m} c_{j-1} a_{m-j} ) x^m.
// Q is the reflected characteristic polynomial; P is fixed by the initial conditions so
// that G*Q agrees with the sequence. This is EXACT and needs no roots, so it is produced
// even when the characteristic polynomial does not split over Q — its advantage over the
// closed form (the Fibonacci GF is x / (1 - x - x^2)).
struct GeneratingFunction {
    RationalPoly numerator;    // P(x)
    RationalPoly denominator;  // Q(x) = 1 - c_0 x - ... - c_{k-1} x^k
};

// See GeneratingFunction. `coeffs` = {c_0, ..., c_{k-1}} (low-order first); `initial` must
// hold EXACTLY k = coeffs.size() initial conditions. Empty `coeffs` or a mismatched
// `initial` length -> MathError::domain_error; overflow of the exact rational negation /
// convolution is propagated.
[[nodiscard]] auto generating_function(std::span<const Rational> coeffs,
                                       std::span<const Rational> initial)
    -> Result<GeneratingFunction>;

}  // namespace nimblecas
