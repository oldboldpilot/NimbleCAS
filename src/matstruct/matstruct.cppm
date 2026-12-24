// NimbleCAS structured matrices & exact-over-Q factorizations (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi
//
// This module adds the *structured* side of dense linear algebra to the exact-rational
// stack: builders that assemble block/diagonal shapes, predicates that recognise those
// shapes, and the two symmetric factorizations that stay inside the field Q.
//
// -------------------------------------------------------------------------------------
// HONESTY BOUNDARY (this is load-bearing, not a disclaimer).
// -------------------------------------------------------------------------------------
// Everything in this module is EXACT over the rationals — every pivot, multiplier, and
// comparison is a reduced int64 fraction with no rounding, exactly as in matrix.cppm and
// matdecomp.cppm. Concretely:
//
//   * ldlt_decompose computes A = L * D * L^T with L unit-lower-triangular and D diagonal.
//     This is the exact-over-Q analogue of Cholesky: it takes NO square roots, so L and D
//     are exact rational matrices and L*D*L^T reconstructs A identically. (Classical
//     Cholesky A = G*G^T pushes sqrt(D_ii) into G, which is irrational in general.)
//
//   * cholesky_exact returns a genuine A = G*G^T with lower-triangular G ONLY when every
//     LDL^T pivot D_ii is a positive PERFECT RATIONAL SQUARE (then G = L * diag(sqrt D)).
//     When some D_ii is positive but not a perfect square, sqrt(D_ii) is irrational and no
//     exact rational G exists: we return domain_error rather than silently rounding. A
//     numerically-rounded Cholesky (accepting sqrt of any positive pivot) is the job of a
//     bigfloat / arbitrary-precision-float layer, NOT this exact-rational module.
//
//   * hessenberg_form reduces A to upper-Hessenberg by RATIONAL elementary similarity
//     (Gaussian-style, non-orthogonal): H = N * A * N^{-1} where N is a product of exact
//     rational Gauss/permutation transforms. H is upper-Hessenberg and SIMILAR to A, so it
//     has the SAME characteristic polynomial (same eigenvalues, determinant, trace). This
//     is deliberately NOT the orthogonal Householder Hessenberg (Q^T A Q with Q orthogonal)
//     — orthogonal reduction needs sqrt for the reflector norms and lands outside Q. The
//     rational similarity form is the honest exact counterpart and is all that a purely
//     rational spectral pipeline (e.g. characteristic_polynomial) needs.
//
//   * is_symmetric_positive_definite decides positive-definiteness EXACTLY through the sign
//     of the LDL^T pivots (A symmetric and every D_ii > 0), over big rationals. No
//     eigenvalue estimation, no tolerance.
//
//   * A block-diagonal (or block-upper-triangular) matrix has determinant equal to the
//     product of its diagonal blocks' determinants — exact, and directly verifiable via
//     Matrix::determinant() on the assembled matrix.
//
// The structural predicates that already live in matdecomp.cppm (is_diagonal, is_symmetric,
// is_upper_hessenberg, ...) are NOT duplicated here; this module reuses them via
// `import nimblecas.matdecomp` and only adds the block-structure predicates and the
// LDL^T-based positive-definiteness test.

export module nimblecas.matstruct;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.matrix;
import nimblecas.matdecomp;  // reuse is_symmetric et al. (no duplicated predicates)

export namespace nimblecas {

// The largest number of rows or columns the builders assemble; beyond it, not_implemented.
inline constexpr std::size_t kMaxStructDim = 4096;

// ---------------------------------------------------------------------------
// LdltDecomposition — the result of ldlt_decompose: A = L * D * L^T.
// ---------------------------------------------------------------------------
// `l` is unit lower-triangular (l(i,i) == 1, l(i,j) == 0 for j > i). `d` is a diagonal
// matrix holding the pivots D_ii on its diagonal (0 off-diagonal). Reconstruction is
// L * D * L^T, exact over Rational.
struct LdltDecomposition {
    Matrix l;
    Matrix d;
};

// --- structured builders (all exact over Rational) -------------------------

// The n x n diagonal matrix with `entries` on the main diagonal (0 elsewhere), where
// n == entries.size(). An empty list yields the 0x0 matrix. Fails only if the internal
// row assembly fails (never for a well-formed square shape).
[[nodiscard]] auto diagonal(const std::vector<Rational>& entries) -> Result<Matrix>;

// The block-diagonal matrix diag(blocks[0], blocks[1], ...): each block is placed on the
// diagonal with zeros elsewhere. The result is (sum of block rows) x (sum of block cols);
// blocks need not be square (though a square result — required for a determinant — needs
// square blocks). An empty list yields the 0x0 matrix. Fails with overflow if the summed
// dimensions would wrap std::size_t.
[[nodiscard]] auto block_diagonal(const std::vector<Matrix>& blocks) -> Result<Matrix>;

// A block-upper-triangular matrix assembled from an upper-triangular grid of blocks given
// in jagged form: block_rows[i] lists the blocks of block-row i starting at block-column i,
// so block_rows[i][0] is the (i,i) DIAGONAL block and block_rows[i][t] is the (i, i+t)
// block. Block-row i must therefore supply exactly (k - i) blocks, where k is the number of
// block-rows. Diagonal blocks must be SQUARE (so the assembled matrix is square); an
// off-diagonal (i, i+t) block must have as many rows as the (i,i) diagonal block and as
// many columns as the (i+t, i+t) diagonal block. Blocks strictly below the block-diagonal
// are implicitly zero. Shape violations fail with domain_error; summed-dimension overflow
// fails with overflow. An empty grid yields the 0x0 matrix.
[[nodiscard]] auto block_upper_triangular(const std::vector<std::vector<Matrix>>& block_rows)
    -> Result<Matrix>;

// --- block-structure predicates (exact; the scalar-shape predicates live in matdecomp) ---

// Is A block-diagonal for the given partition `block_sizes` (which must sum to n for a
// square n x n A)? Every entry whose row and column fall in different diagonal blocks must
// be exactly zero. A non-square matrix, or a partition that does not sum to n, yields false.
[[nodiscard]] auto is_block_diagonal(const Matrix& a, const std::vector<std::size_t>& block_sizes)
    -> bool;

// Is A block-upper-triangular for the given partition `block_sizes`? Every entry whose row
// block index exceeds its column block index (strictly below the block-diagonal) must be
// exactly zero; entries on or above the block-diagonal are unconstrained. A non-square
// matrix, or a partition that does not sum to n, yields false.
[[nodiscard]] auto is_block_upper_triangular(const Matrix& a,
                                             const std::vector<std::size_t>& block_sizes) -> bool;

// Is A symmetric positive definite? Decided EXACTLY: A must be symmetric and every pivot of
// its elimination positive, computed over big rationals so that no entry size changes the
// answer. A non-symmetric matrix, a zero pivot (semidefinite or singular) or a negative pivot
// yields false.
[[nodiscard]] auto is_symmetric_positive_definite(const Matrix& a) -> bool;

// --- exact symmetric factorizations ----------------------------------------

// Exact rational LDL^T: A = L * D * L^T with L unit-lower-triangular and D diagonal, taking
// no square roots. Requires A square and symmetric (domain_error otherwise). This is the
// no-pivoting factorization; if a zero pivot D_jj == 0 is encountered a symmetric pivot
// (row/column interchange) would be required to continue, which this exact form does not
// perform, so it fails with domain_error. Entry-arithmetic overflow propagates as overflow.
[[nodiscard]] auto ldlt_decompose(const Matrix& a) -> Result<LdltDecomposition>;

// Exact Cholesky A = G * G^T with G lower-triangular, available ONLY when A is symmetric
// positive definite AND every LDL^T pivot D_ii is a perfect rational square. In that case
// G = L * diag(sqrt(D_ii)) is exact over Q. If A is not symmetric or the factorization hits
// a zero pivot, fails with domain_error (as ldlt_decompose does). If a pivot is <= 0
// (not positive definite) or positive but NOT a perfect rational square (sqrt(D_ii) is
// irrational, so no exact rational G exists), fails with domain_error: the exact-rational
// path deliberately refuses to round. A rounded Cholesky belongs to a bigfloat layer.
[[nodiscard]] auto cholesky_exact(const Matrix& a) -> Result<Matrix>;

// Exact rational upper-Hessenberg reduction by elementary similarity: returns H = N*A*N^{-1}
// (N a product of exact rational Gauss/permutation transforms) that is upper-Hessenberg and
// SIMILAR to A — same characteristic polynomial, eigenvalues, determinant and trace. This is
// the Gaussian (non-orthogonal) reduction; it is NOT the orthogonal Householder Hessenberg
// (which needs sqrt and leaves Q). Requires A square (domain_error otherwise). Entry
// overflow propagates as overflow.
[[nodiscard]] auto hessenberg_form(const Matrix& a) -> Result<Matrix>;

}  // namespace nimblecas
