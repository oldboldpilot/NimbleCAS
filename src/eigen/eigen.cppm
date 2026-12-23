// NimbleCAS eigenvalues (ROADMAP 7.10 dependency).
// @author Olumuyiwa Oluwasanmi
//
// Exact spectral primitives over Q: the characteristic polynomial, the rational
// eigenvalues (those eigenvalues that happen to be rational), and a basis for the
// eigenspace of a given rational eigenvalue.
//
// characteristic_polynomial_int64 uses the Faddeev-LeVerrier algorithm, which needs only
// Matrix multiply/scale/trace/add over Rational -- no symbolic matrix entries and no
// symbolic determinant of (lambda*I - A). It produces the monic polynomial
// p(lambda) = det(lambda*I - A) of degree n, with coefficients c_0..c_n (c_n = 1).
//
// rational_eigenvalues_int64 returns only the RATIONAL roots of that polynomial together with
// their multiplicities. Irrational or complex eigenvalues are deliberately NOT returned:
// representing them exactly needs algebraic-number support, which is out of scope. This
// is an honest exact slice of the spectrum, not an approximation.
//
// eigenvectors_for computes a basis for the null space (kernel) of (A - lambda*I) by
// exact Rational row reduction (RREF), yielding one basis null-vector per free column.

export module nimblecas.eigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.roots;

export namespace nimblecas {

// The characteristic polynomial p(lambda) = det(lambda*I - A), monic of degree n, with
// coefficients c_0..c_n (c_n = 1) in ascending order (coefficient(i) is the coefficient
// of lambda^i). Computed by the Faddeev-LeVerrier recurrence over Rational, so the whole
// computation stays inside exact rational arithmetic. Requires a square matrix (otherwise
// domain_error). Computed by nimblecas.bigeigen over the unbounded rationals, so overflow means
// that a coefficient does not fit; bigeigen's work budget applies. For the 0x0 matrix the empty product convention gives the constant
// polynomial 1. Any overflow/undefined error from the underlying arithmetic is propagated.
[[nodiscard]] auto characteristic_polynomial_int64(const Matrix& a) -> Result<RationalPoly>;

// The rational eigenvalues of A: the rational roots of the characteristic polynomial,
// each paired with its algebraic multiplicity (root, multiplicity). Eigenvalues that are
// irrational or complex are NOT included -- exact algebraic numbers are out of scope, so
// this returns only the rational portion of the spectrum. Requires a square matrix.
[[nodiscard]] auto rational_eigenvalues_int64(const Matrix& a)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>>;

// A basis for the eigenspace of A belonging to `eigenvalue`: a basis for the null space
// (kernel) of (A - eigenvalue*I), obtained by exact Rational row reduction. There is one
// basis vector per free column; each returned inner vector has length n. If the eigenvalue
// is not actually an eigenvalue (the kernel is trivial) the result is empty. Requires a
// square matrix (otherwise domain_error).
[[nodiscard]] auto eigenvectors_for(const Matrix& a, const Rational& eigenvalue)
    -> Result<std::vector<std::vector<Rational>>>;

}  // namespace nimblecas
