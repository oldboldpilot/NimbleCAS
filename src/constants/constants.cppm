// NimbleCAS arbitrary-precision mathematical constants (pi, e, gamma, ln2, ...).
// @author Olumuyiwa Oluwasanmi
//
// The classical constants of analysis -- pi, Euler's number e, the Euler-Mascheroni
// constant gamma, ln2, ln10, sqrt2, the golden ratio, and Catalan's constant G -- are
// transcendental or irrational: NONE of them has an exact representation over the
// rationals, so there is no "exact" BigInt/Rational answer to return. The honest
// deliverable is therefore a high-precision BigFloat that is correctly rounded to the
// caller's requested precision. This module is the NUMERIC high-precision provider; a
// SYMBOLIC pi/e (a leaf that stays exact inside an expression tree) belongs to the
// symbolic layer, not here.
//
// PRECISION DISCIPLINE (every entry point):
//   * The caller asks for `prec` significant bits. We compute at an ELEVATED working
//     precision work = prec + 32 + O(log2 prec) guard bits (see working_precision):
//     the fixed 32 bits absorb the final rounding, and the log-sized slack absorbs the
//     per-term round-off accumulated over the O(prec) series terms. The final result is
//     rounded once to `prec` with BigFloat::with_precision, so it is accurate to ~prec
//     bits. This is a rounded floating-point value, NOT an exact number.
//   * STOPPING RULE (shared by every series): keep an explicit threshold epsilon = 2^-work
//     (epsilon_at) and stop as soon as the magnitude of the newly added term drops below
//     epsilon -- at that point the untruncated tail is below the working ULP and cannot
//     affect the rounded result. (The Brent-McMillan sum for gamma has terms that RISE to
//     a peak near k = N before decaying, so its stop test additionally requires k > N.)
//
// ALGORITHMS:
//   e            Sum_{n>=0} 1/n!, the reciprocal factorial maintained by dividing the
//                previous term by n.
//   pi           Machin's formula pi = 16*arctan(1/5) - 4*arctan(1/239) with
//                arctan(1/x) = Sum_{n>=0} (-1)^n / ((2n+1) x^(2n+1)), a running 1/x^2 power.
//   ln2          2*atanh(1/3) = 2*Sum_{n>=0} 1/((2n+1) 3^(2n+1)).
//   ln10         3*ln2 + 2*atanh(1/9): 3*ln2 = ln8 and 2*atanh(1/9) = ln(5/4), so the sum
//                is ln(8 * 5/4) = ln10 exactly.
//   sqrt2        BigFloat::sqrt(2) (correctly rounded integer-sqrt of the scaled mantissa).
//   golden_ratio (1 + sqrt(5)) / 2 (algebraic, via BigFloat::sqrt).
//   catalan      G = (pi/8) ln(2+sqrt3) + (3/8) Sum_{n>=0} 1/((2n+1)^2 C(2n,n)). The binomial
//                series converges ~2 bits/term (C(2n,n) ~ 4^n); ln(2+sqrt3) is evaluated as
//                (2/sqrt3) Sum_{n>=0} 1/((2n+1) 3^n) since atanh(1/sqrt3) = ln(2+sqrt3)/2.
//                This replaces the plain Sum (-1)^n/(2n+1)^2, which converges only linearly.
//   gamma        Brent-McMillan algorithm B1: with N ~ ceil(work * ln2 / 4) (so the tail
//                error ~ pi*e^(-4N) < 2^-work), gamma = S/I - ln(N) where
//                t_k = (N^k/k!)^2, I = Sum_{k>=0} t_k, S = Sum_{k>=0} t_k H_k, H_k the k-th
//                harmonic number, and ln(N) uses the argument-reduced atanh log below.
//
// Railway-oriented (Rule 32): every entry point returns Result<BigFloat>; a non-positive
// precision yields domain_error, and every underlying BigFloat Result error is propagated.

export module nimblecas.constants;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;

export namespace nimblecas {

// Each computes the named constant to ~`prec` significant bits as a correctly-rounded
// BigFloat. prec must be > 0 (else domain_error). See the module header for the algorithm
// and stopping rule behind each one.
// not_implemented above 65536 bits: the series take time quadratic in prec.
[[nodiscard]] auto e(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto pi(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto ln2(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto ln10(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto sqrt2(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto golden_ratio(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto catalan_constant(std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto euler_mascheroni(std::int64_t prec) -> Result<BigFloat>;

}  // namespace nimblecas
