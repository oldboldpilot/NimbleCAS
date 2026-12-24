// NimbleCAS unbounded invariant factors / minimal polynomial over Q, on BigRational.
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision mirror of nimblecas.frobenius. Where that module carries
// int64 Rational / RationalPoly coefficients and reports MathError::overflow the moment a
// numerator or denominator saturates, this module carries BigRational / BigRationalPoly
// coefficients and has NO such ceiling. It exists because the int64
// nimblecas.frobenius::minimal_polynomial overflows on the rational multiplication matrices
// that arise in splitting-field primitive-element searches: the intermediate Smith-normal-
// form arithmetic (and the final coefficients themselves) can dwarf the ~9.22e18 int64
// envelope. On the bignum tier those values are the exact elements of Q they mathematically
// are, so the search never has to abandon a candidate because the arithmetic ran out of room.
//
// The engine is identical to the int64 tier: the Smith normal form (SNF) of the
// characteristic matrix x*I - A over the principal ideal domain Q[x]. Reducing x*I - A by
// Q[x] row/column operations (the polynomial-degree Euclidean valuation drives the pivoting)
// to a diagonal diag(d_1, ..., d_n) with d_1 | d_2 | ... | d_n (each monic) exposes the
// invariant factors as the non-constant d_i. Their product is the characteristic polynomial,
// the divisibility chain is what makes the result canonical, and the last (largest) factor is
// the minimal polynomial.
//
// Honesty (Rule 32): every result is either exact over Q or an honest MathError. A non-square
// matrix is a domain_error. Unlike the int64 tier there is NO overflow path to propagate:
// BigRational's add/subtract/multiply are infallible (arbitrary precision cannot overflow),
// so the polynomial add/subtract/multiply used below are likewise infallible. The only
// fallible primitives are BigRationalPoly::divide (zero divisor) and monic (zero leading
// coefficient); here the divisor is always the current nonzero pivot, so neither can actually
// fire, but the Result is threaded through for an honest, uniform surface. This module returns
// the invariant factors / minimal polynomial only, NOT any change-of-basis matrix.

export module nimblecas.bigfrobenius;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;

export namespace nimblecas {

// The work budget: entry coefficients of the elimination grow quickly with the order. A matrix
// of order above kMaxInvariantSize, or whose nonzero entries take more than kMaxInvariantBits
// bits in total, is MathError::not_implemented.
inline constexpr std::size_t kMaxInvariantSize = 12;
inline constexpr std::size_t kMaxInvariantBits = 2000;

// The invariant factors f_1 | f_2 | ... | f_k of A: monic polynomials over Q[x], each
// dividing the next, in ascending order (f_1 the smallest degree, f_k the minimal
// polynomial). Their product is the characteristic polynomial, so the degrees sum to n.
// Computed exactly via the Smith normal form of x*I - A over Q[x] on BigRational, so it
// NEVER overflows. The 0x0 matrix has no invariant factors (an empty list). Requires a
// square matrix (domain_error otherwise); not_implemented beyond the work budget above.
[[nodiscard]] auto invariant_factors(const BigMatrix& a) -> Result<std::vector<BigRationalPoly>>;

// The minimal polynomial of A: the monic generator of the ideal of polynomials that
// annihilate A, equal to the last (largest) invariant factor. For the 0x0 matrix the
// empty-product convention gives the constant polynomial 1. Requires a square matrix.
// Exact: overflow cannot arise on this bignum tier. not_implemented beyond the work budget.
[[nodiscard]] auto minimal_polynomial(const BigMatrix& a) -> Result<BigRationalPoly>;

}  // namespace nimblecas
