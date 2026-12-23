// NimbleCAS exact characteristic polynomials and rational eigenvalues over BigRational.
// @author Olumuyiwa Oluwasanmi
//
// This module answers two exact linear-algebra questions about a square BigMatrix over Q,
// with no rounding and no overflow ceiling (BigRational is the unbounded exact tier — see
// nimblecas.bigrational):
//
//   1. characteristic_polynomial(A) — the coefficients of p(x) = det(xI - A), computed
//      EXACTLY via the FADDEEV-LEVERRIER algorithm. That algorithm is the right fit for the
//      big tier because every step it needs is one BigMatrix/BigRational already supports
//      exactly: a matrix multiply, a trace (a sum of diagonal entries), and a division by a
//      small positive integer k in {1, ..., n}. No eigen-solver, no floating point, no
//      characteristic-matrix symbolic expansion — just the field operations of Q, each of
//      which BigRational performs without overflow. The returned polynomial is MONIC and
//      given LOW-DEGREE-FIRST (coefficient of x^j at index j), matching the coefficient
//      convention used across the engine (e.g. nimblecas.roots / RationalPoly).
//
//   2. rational_eigenvalues(A) — the RATIONAL eigenvalues with multiplicity, i.e. the
//      rational roots of that characteristic polynomial, found via the RATIONAL ROOT THEOREM
//      + deflation, implemented directly over BigInt/BigRational so it never overflows.
//
// Two cheap, exact byproducts of the same Faddeev-LeVerrier sweep are also exposed:
// determinant(A) = (-1)^n * p(0), and inverse(A) = -M_n / c_n (the last Faddeev matrix
// scaled by the reciprocal of the constant term), which fails with domain_error when A is
// singular.
//
// ---------------------------------------------------------------------------------------
// HONESTY BOUNDARY (true in behaviour, not just in this comment):
//   * The characteristic polynomial IS the full, exact answer: every eigenvalue (rational,
//     irrational, or complex) is a root of it, and all n+1 coefficients are exact elements
//     of Q.
//   * rational_eigenvalues returns ONLY the RATIONAL eigenvalues. Irrational eigenvalues
//     (surds, e.g. the +/-sqrt(2) of [[0,1],[2,0]]) and complex eigenvalues (e.g. the +/-i
//     of the rotation [[0,1],[-1,0]]) are NOT extracted — no radicals, no RootOf, no complex
//     field. Such an eigenvalue simply does not appear in the returned list. The caller can
//     always tell whether the spectrum was fully rational by summing the returned
//     multiplicities and comparing against n: a total below n means some eigenvalues are
//     irrational or complex and were (honestly) omitted. This is NOT a full eigendecomposition.
//   * Divisor enumeration inside the rational-root search is trial division over BigInt, so
//     it is exact but its cost grows with the size of the constant / leading coefficient's
//     prime factors. It is fast when those are small (the typical CAS case); a characteristic
//     polynomial whose constant term is a large semiprime is a pathological slow case, not an
//     incorrect one.

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

export module nimblecas.bigeigen;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;

export namespace nimblecas {

// The work budget: a matrix of order above kMaxBigEigenSize, or whose entries take more than
// kMaxBigEigenBits bits in total, is MathError::not_implemented in every function here.
inline constexpr std::size_t kMaxBigEigenSize = 24;
inline constexpr std::size_t kMaxBigEigenBits = 4000;

// The exact characteristic polynomial p(x) = det(xI - A), as its BigRational coefficients
// LOW-DEGREE-FIRST: the returned vector r has size n + 1 with r[j] the coefficient of x^j,
// and is always MONIC (r[n] == 1). Computed by Faddeev-LeVerrier (see the module header).
// A non-square matrix yields MathError::domain_error; the 0x0 matrix yields the constant
// polynomial {1} (its empty-product characteristic polynomial).
[[nodiscard]] auto characteristic_polynomial(const BigMatrix& a)
    -> Result<std::vector<BigRational>>;

// The exact determinant as the Faddeev-LeVerrier byproduct det(A) = (-1)^n * p(0), where
// p(0) is the constant term of the characteristic polynomial. Agrees with
// BigMatrix::determinant (which uses fraction-free Bareiss); both are exact. Non-square
// input yields domain_error; the 0x0 determinant is the empty product 1.
[[nodiscard]] auto determinant(const BigMatrix& a) -> Result<BigRational>;

// The exact inverse as the Faddeev-LeVerrier byproduct A^{-1} = -M_n / c_n, where M_n is
// the final Faddeev matrix and c_n = p(0) is the constant term. A SINGULAR matrix (c_n == 0,
// equivalently det(A) == 0) has no inverse and yields MathError::domain_error; a non-square
// matrix likewise yields domain_error. The 0x0 matrix inverts to the 0x0 matrix.
[[nodiscard]] auto inverse(const BigMatrix& a) -> Result<BigMatrix>;

// The RATIONAL eigenvalues of A, each paired with its multiplicity (>= 1), sorted ascending
// by eigenvalue. These are exactly the rational roots of the characteristic polynomial, read
// off its linear factors by nimblecas.bigfactor (whose budgets apply). See the module header's
// HONESTY BOUNDARY: irrational and complex eigenvalues are NOT returned, so the sum of the
// reported multiplicities is n iff the spectrum is entirely rational (and is < n otherwise).
// A non-square matrix yields MathError::domain_error; the 0x0 matrix yields an empty list.
[[nodiscard]] auto rational_eigenvalues(const BigMatrix& a)
    -> Result<std::vector<std::pair<BigRational, std::int64_t>>>;

}  // namespace nimblecas
