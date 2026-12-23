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
import nimblecas.ratpoly;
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

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

// Is entry (i, j) of A equal to the given integer constant?
[[nodiscard]] auto entry_is(const Matrix& a, std::size_t i, std::size_t j, std::int64_t v)
    -> bool {
    return a.at(i, j) == Rational::from_int(v);
}

}  // namespace

// --- LU decomposition -------------------------------------------------------


// --- structure predicates ---------------------------------------------------

auto is_symmetric(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            if (!(a.at(i, j) == a.at(j, i))) {
                return false;
            }
        }
    }
    return true;
}

auto is_skew_symmetric(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        // Diagonal must be zero: A(i,i) == -A(i,i) forces A(i,i) == 0.
        if (!a.at(i, i).is_zero()) {
            return false;
        }
        for (std::size_t j = i + 1; j < n; ++j) {
            auto neg = a.at(j, i).negate();
            if (!neg || !(a.at(i, j) == *neg)) {
                return false;
            }
        }
    }
    return true;
}

auto is_diagonal(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_upper_triangular(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {  // strictly below the diagonal
            if (!a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_lower_triangular(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {  // strictly above the diagonal
            if (!a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_tridiagonal(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // Zero outside the main diagonal and the first sub/super-diagonals.
            const std::size_t diff = (i > j) ? (i - j) : (j - i);
            if (diff > 1 && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_banded(const Matrix& a, std::size_t lower_bandwidth, std::size_t upper_bandwidth)
    -> bool {
    const std::size_t rows = a.rows();
    const std::size_t cols = a.cols();
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            // Below the lower band: j < i - lower_bandwidth (guard the unsigned subtraction).
            const bool below = (i > lower_bandwidth) && (j < i - lower_bandwidth);
            // Above the upper band: j > i + upper_bandwidth.
            const bool above = (j > i) && (j - i > upper_bandwidth);
            if ((below || above) && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_upper_hessenberg(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i > j + 1 && !a.at(i, j).is_zero()) {  // below the first subdiagonal
                return false;
            }
        }
    }
    return true;
}

auto is_lower_hessenberg(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (j > i + 1 && !a.at(i, j).is_zero()) {  // above the first superdiagonal
                return false;
            }
        }
    }
    return true;
}

auto is_toeplitz(const Matrix& a) -> bool {
    const std::size_t rows = a.rows();
    const std::size_t cols = a.cols();
    for (std::size_t i = 1; i < rows; ++i) {
        for (std::size_t j = 1; j < cols; ++j) {
            if (!(a.at(i, j) == a.at(i - 1, j - 1))) {
                return false;
            }
        }
    }
    return true;
}

auto is_identity(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::int64_t expected = (i == j) ? 1 : 0;
            if (!entry_is(a, i, j, expected)) {
                return false;
            }
        }
    }
    return true;
}

}  // namespace nimblecas
