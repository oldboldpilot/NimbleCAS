// NimbleCAS special matrices & LU decomposition (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi
//
// Exact LU decomposition over the field Q, plus a family of structural predicates that
// recognise the shape of a matrix (symmetric, triangular, banded, Toeplitz, ...). Because
// entries are Rational, every pivot, multiplier, and comparison is exact: the LU factors
// reconstruct P*A = L*U identically (not "up to rounding"), and a matrix is reported
// symmetric only when A(i,j) equals A(j,i) as fractions with no tolerance involved.
//
// The decomposition is Doolittle elimination with partial pivoting: L is unit
// lower-triangular (1s on its diagonal), U is upper-triangular, `permutation` records the
// row order applied to A, and `sign` is the determinant of that permutation (+1/-1). Over
// exact arithmetic any nonzero pivot serves, so we take the first nonzero entry at or below
// the diagonal. A column that is entirely zero at/below the pivot means the matrix is
// singular and no unit-lower/upper factorisation with the standard normalisation exists,
// which surfaces as MathError::domain_error.

export module nimblecas.matdecomp;

import std;
import nimblecas.core;
import nimblecas.matrix;

export namespace nimblecas {

// The largest order lu_decompose factorises.
inline constexpr std::size_t kMaxLuSize = 32;

// ---------------------------------------------------------------------------
// LuDecomposition — the result of lu_decompose: P*A = L*U.
// ---------------------------------------------------------------------------
// `l` is unit lower-triangular (l(i,i) == 1, l(i,j) == 0 for j > i), `u` is
// upper-triangular (u(i,j) == 0 for i > j). `permutation` is the row order applied to A:
// permutation[i] is the index of the original row of A that now sits in position i, so
// (P*A) row i equals A row permutation[i]. `sign` is det(P), i.e. +1 for an even number of
// row swaps and -1 for an odd number.
struct LuDecomposition {
    Matrix l;
    Matrix u;
    std::vector<std::size_t> permutation;
    int sign;
};

// Exact LU decomposition with partial pivoting: computes P, L, U with P*A = L*U.
//
// Requires A square (domain_error otherwise). Uses Doolittle elimination over Rational,
// selecting at each column the first nonzero pivot at or below the diagonal and recording
// the row swap in `permutation` (flipping `sign` each time). If an entire column at/below
// the pivot is zero, A is singular and no standard unit-lower/upper factorisation exists,
// so the call fails with domain_error. Elimination runs over the unbounded rationals, so overflow
// means that an entry of L or U does not fit an int64 rational. An order above kMaxLuSize is
// not_implemented.
[[nodiscard]] auto lu_decompose(const Matrix& a) -> Result<LuDecomposition>;

// --- structure predicates (exact, over Rational) ---------------------------
//
// Predicates that imply squareness (symmetric, skew-symmetric, diagonal, triangular,
// tridiagonal, Hessenberg, identity) return false for a non-square input. is_toeplitz and
// is_banded also accept rectangular matrices.

// A(i,j) == A(j,i) for all i, j.
[[nodiscard]] auto is_symmetric(const Matrix& a) -> bool;

// A(i,j) == -A(j,i) for all i, j (forcing a zero diagonal).
[[nodiscard]] auto is_skew_symmetric(const Matrix& a) -> bool;

// Every off-diagonal entry is zero.
[[nodiscard]] auto is_diagonal(const Matrix& a) -> bool;

// Every entry below the main diagonal is zero (A(i,j) == 0 for i > j).
[[nodiscard]] auto is_upper_triangular(const Matrix& a) -> bool;

// Every entry above the main diagonal is zero (A(i,j) == 0 for i < j).
[[nodiscard]] auto is_lower_triangular(const Matrix& a) -> bool;

// Zero outside the main diagonal and the first sub/super-diagonals (|i - j| <= 1).
[[nodiscard]] auto is_tridiagonal(const Matrix& a) -> bool;

// A(i,j) == 0 whenever j < i - lower_bandwidth or j > i + upper_bandwidth. Rectangular
// matrices are accepted; the unsigned subtraction i - lower_bandwidth is guarded.
[[nodiscard]] auto is_banded(const Matrix& a, std::size_t lower_bandwidth,
                             std::size_t upper_bandwidth) -> bool;

// Zero below the first subdiagonal (A(i,j) == 0 for i > j + 1).
[[nodiscard]] auto is_upper_hessenberg(const Matrix& a) -> bool;

// Zero above the first superdiagonal (A(i,j) == 0 for j > i + 1).
[[nodiscard]] auto is_lower_hessenberg(const Matrix& a) -> bool;

// Constant along every diagonal: A(i,j) == A(i-1,j-1) for all i, j >= 1. Rectangular
// matrices are accepted.
[[nodiscard]] auto is_toeplitz(const Matrix& a) -> bool;

// Square with 1s on the diagonal and 0s elsewhere.
[[nodiscard]] auto is_identity(const Matrix& a) -> bool;

}  // namespace nimblecas
