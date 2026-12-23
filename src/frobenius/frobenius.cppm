// NimbleCAS Frobenius / rational canonical form (RCF) over the rationals, Q (ROADMAP 7.10).
// @author Olumuyiwa Oluwasanmi
//
// The rational canonical form (a.k.a. Frobenius normal form) of a square matrix A over Q
// is the block-diagonal matrix RCF(A) = diag(C(f_1), ..., C(f_k)), where f_1 | f_2 | ...
// | f_k are the INVARIANT FACTORS of A (monic polynomials over Q[x], each dividing the
// next, with product equal to the characteristic polynomial and f_k equal to the minimal
// polynomial) and C(f) is the companion matrix of f. Unlike the Jordan form, the RCF is
// EXACT over Q: it never needs the eigenvalues, so it is computable with no field
// extension and no floating point -- the entire computation stays inside Q[x].
//
// The engine of this module is the Smith normal form (SNF) of the characteristic matrix
// x*I - A over the principal ideal domain Q[x]. Reducing x*I - A by Q[x] row/column
// operations (the polynomial-degree Euclidean valuation drives the pivoting) to a
// diagonal diag(d_1, ..., d_n) with d_1 | d_2 | ... | d_n (each monic) exposes the
// invariant factors as the non-constant d_i. Because SNF preserves the determinant up to
// a unit and each d_i is normalised monic, the product of the d_i equals the monic
// characteristic polynomial exactly -- the divisibility chain is what makes the result
// canonical rather than merely block-companion.
//
// Honesty (Rule 32): every result is either exact over Q or an honest MathError. A
// non-square matrix is a domain_error; any int64 numerator/denominator overflow from the
// underlying Rational / RationalPoly arithmetic is propagated as overflow. This module
// returns the canonical form together with the invariant factors, NOT the transforming
// change-of-basis matrix P (RCF(A) = P^{-1} A P): computing P exactly is a separate,
// harder task, and returning a plausible-but-wrong P would violate the honesty invariant,
// so it is deliberately omitted rather than faked.

export module nimblecas.frobenius;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;

export namespace nimblecas {

// The invariant factors f_1 | f_2 | ... | f_k of A: monic polynomials over Q[x], each
// dividing the next, in ascending order (f_1 the smallest degree, f_k the minimal
// polynomial). Their product is the characteristic polynomial, so the degrees sum to n.
// Computed exactly via the Smith normal form of x*I - A over Q[x], by nimblecas.bigfrobenius
// over the unbounded rationals. The 0x0 matrix has no invariant factors (an empty list).
// Requires a square matrix (domain_error otherwise). overflow when a factor does not fit an
// int64 rational; not_implemented beyond bigfrobenius's work budget.
[[nodiscard]] auto invariant_factors_int64(const Matrix& a) -> Result<std::vector<RationalPoly>>;

// The minimal polynomial of A: the monic generator of the ideal of polynomials that
// annihilate A, equal to the last (largest) invariant factor. For the 0x0 matrix the
// empty-product convention gives the constant polynomial 1. Requires a square matrix.
[[nodiscard]] auto minimal_polynomial_int64(const Matrix& a) -> Result<RationalPoly>;

// The companion matrix C(p) of a polynomial p of degree n >= 1, in the right-column form:
// ones on the sub-diagonal and the negated coefficients of the monic form of p down the
// last column. Its characteristic polynomial is exactly the monic form of p. The zero
// polynomial and any constant (degree 0) polynomial are a domain_error; a non-monic p is
// accepted and normalised to monic first.
[[nodiscard]] auto companion_matrix(const RationalPoly& p) -> Result<Matrix>;

// The rational canonical (Frobenius) form of A: the block-diagonal matrix
// diag(C(f_1), ..., C(f_k)) of the companion matrices of the invariant factors. Exact
// over Q. The 0x0 matrix maps to itself. Requires a square matrix (domain_error
// otherwise); overflow is propagated. NOTE: this returns the canonical form only -- the
// transforming matrix P with RCF(A) = P^{-1} A P is NOT computed (see the module header).
// Without a limit on the numbers: rational_canonical of nimblecas.abelian_group, and with P
// invariant_rational_form of nimblecas.normal_forms.
[[nodiscard]] auto rational_canonical_form_int64(const Matrix& a) -> Result<Matrix>;

}  // namespace nimblecas
