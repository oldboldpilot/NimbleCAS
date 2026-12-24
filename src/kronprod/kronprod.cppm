// NimbleCAS Kronecker product and related structured matrix products, over Q (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi
//
// Structured products of exact rational matrices — every entry is a Rational (a reduced
// int64 fraction), so the Kronecker product, Kronecker sum, direct sum, Hadamard product
// and the vec / unvec reshapings all carry NO rounding error whatsoever. The result of
// A (x) B is the block matrix it mathematically is, not a double that happens to be close.
//
// Following the rest of the engine, arithmetic is overflow-checked (Rule 32): every entry
// product flows through Rational's checked multiply, so an int64 numerator or denominator
// that would overflow surfaces as MathError::overflow rather than silently wrapping. A
// result whose total row/column count would overflow std::size_t likewise surfaces as
// MathError::overflow rather than allocating a wrapped-around buffer. Shape violations
// (non-square where a square is required, mismatched dimensions, a non-column argument to
// unvec) surface as MathError::domain_error. There is no approximation anywhere here: the
// module is exact and complete over Q.
//
// The vec convention is COLUMN-MAJOR, matching the Lyapunov / Stein vec-trick used inside
// nimblecas.analysis: vec(A) stacks the columns of A top to bottom, so for an m x n matrix
// the entry A(i, j) lands at row (j * m + i) of the resulting (m*n) x 1 column vector. The
// mixed-product identity vec(A X B) = (B^T (x) A) vec(X) holds with this convention.

export module nimblecas.kronprod;

import std;
import nimblecas.core;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Kronecker product A (x) B.
// ---------------------------------------------------------------------------
// For A of shape m x n and B of shape p x q, the result is the (m*p) x (n*q) block matrix
// whose (i, j) block is a_ij * B; equivalently, the entry at (i*p + k, j*q + l) equals
// A(i, j) * B(k, l). This mirrors the internal kron() helper in nimblecas.analysis exactly
// (there specialised to square operands). Fails with overflow if an entry product wraps
// int64, or if the (m*p) x (n*q) dimensions would overflow std::size_t.
[[nodiscard]] auto kronecker_product(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// Kronecker sum A (+) B = A (x) I_n + I_m (x) B.
// ---------------------------------------------------------------------------
// Defined for square operands: A is m x m and B is n x n. The result is the (m*n) x (m*n)
// matrix A (x) I_n + I_m (x) B. A non-square A or B yields domain_error; entry overflow or
// a dimension overflow yields overflow.
[[nodiscard]] auto kronecker_sum(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// Direct sum diag(A, B).
// ---------------------------------------------------------------------------
// The block-diagonal matrix with A in the top-left and B in the bottom-right, zeros
// elsewhere: shape (rows(A)+rows(B)) x (cols(A)+cols(B)). Fails with overflow only if the
// summed dimensions would overflow std::size_t. Never a shape error — any two matrices
// have a direct sum.
[[nodiscard]] auto direct_sum(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// Hadamard (elementwise) product A (o) B.
// ---------------------------------------------------------------------------
// The entrywise product: result(i, j) = A(i, j) * B(i, j). A and B must share the same
// shape, else domain_error; an entry product that wraps int64 yields overflow.
[[nodiscard]] auto hadamard_product(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// vec / unvec — column-major vectorisation.
// ---------------------------------------------------------------------------
// vec(A) stacks the columns of the m x n matrix A into a single (m*n) x 1 column: the entry
// A(i, j) lands at row (j * m + i). Fails with overflow only if m*n overflows std::size_t.
[[nodiscard]] auto vec(const Matrix& a) -> Result<Matrix>;

// unvec(v, rows) is the inverse of vec: v must be a single column (cols() == 1) whose
// length is a multiple of `rows` (with rows > 0 unless v is empty), and the result is the
// rows x (len/rows) matrix M with M(i, j) = v(j * rows + i, 0). A non-column v, a length
// not divisible by `rows`, or rows == 0 with a non-empty v yields domain_error.
[[nodiscard]] auto unvec(const Matrix& v, std::size_t rows) -> Result<Matrix>;

}  // namespace nimblecas
