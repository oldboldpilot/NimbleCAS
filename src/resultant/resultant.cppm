// NimbleCAS resultant and discriminant over the rationals Q[x] (ROADMAP 7.17).
// @author Olumuyiwa Oluwasanmi
//
// The resultant res(A, B) of two polynomials is the product of lc(A)^deg B, lc(B)^deg A
// and all pairwise differences of their roots; it vanishes exactly when A and B share a
// root (a common factor). It is the algebraic substrate for §7.17's subresultant PRS and
// multivariate GCD, for the discriminant, and for the Rothstein-Trager resultant that
// drives the logarithmic part of rational-function integration (§7.19).
//
// This module computes the resultant over the coefficient field Q via the Euclidean
// remainder sequence, using the recurrence
//
//     res(A, B) = (-1)^{deg A * deg B} * lc(B)^{deg A - deg R} * res(B, R),   R = A mod B,
//
// with the base case res(A, c) = c^{deg A} for a constant c. Every operation is exact and
// overflow-checked: an int64 coefficient limit surfaces as MathError::overflow (Rule 32).

export module nimblecas.resultant;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// Resultant res(a, b) in Q. Zero when a and b share a factor (or either is the zero
// polynomial). res(constant, constant) is 1 (the empty product).
[[nodiscard]] auto resultant_int64(const RationalPoly& a, const RationalPoly& b) -> Result<Rational>;

// Discriminant disc(a) = (-1)^{n(n-1)/2} / lc(a) * res(a, a'), n = deg a. It vanishes
// exactly when a has a repeated root. A constant or linear polynomial has discriminant 1.
[[nodiscard]] auto discriminant_int64(const RationalPoly& a) -> Result<Rational>;

}  // namespace nimblecas
