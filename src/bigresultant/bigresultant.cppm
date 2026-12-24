// NimbleCAS resultant and discriminant over the unbounded rationals Q[x] (BigRational).
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision analogue of nimblecas.resultant. Where that module
// carries int64 Rational coefficients and surfaces a saturated numerator or denominator as
// MathError::overflow, this one carries BigRational coefficients and has NO such ceiling:
// it is the field-norm substrate for a bignum Trager splitting-field path, where the
// intermediate resultant values routinely exceed the int64 envelope.
//
// The resultant res(A, B) of two polynomials is the product of lc(A)^deg B, lc(B)^deg A
// and all pairwise differences of their roots; it vanishes exactly when A and B share a
// root (a common factor). This module computes it over the coefficient field Q via the
// Euclidean remainder sequence, using the recurrence
//
//     res(A, B) = (-1)^{deg A * deg B} * lc(B)^{deg A - deg R} * res(B, R),   R = A mod B,
//
// with the base case res(A, c) = c^{deg A} for a constant c. Because BigRational's
// magnitude-combining operations (add, subtract, multiply, negate) and the polynomial
// operations built on them are INFALLIBLE (arbitrary precision cannot overflow), the sign
// folding and the lc-power accumulation here never fail. The only fallible step is the
// Euclidean division, which can only report a zero divisor. MathError::overflow is NEVER
// produced — that is the entire point of the bignum tier.

export module nimblecas.bigresultant;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

// Resultant res(a, b) in Q. Zero when a and b share a factor (or either is the zero
// polynomial). res(constant, constant) is 1 (the empty product). Never overflows.
[[nodiscard]] auto resultant(const BigRationalPoly& a, const BigRationalPoly& b)
    -> Result<BigRational>;

// Discriminant disc(a) = (-1)^{n(n-1)/2} / lc(a) * res(a, a'), n = deg a. It vanishes
// exactly when a has a repeated root. A constant or linear polynomial has discriminant 1.
[[nodiscard]] auto discriminant(const BigRationalPoly& a) -> Result<BigRational>;

}  // namespace nimblecas
