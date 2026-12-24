// NimbleCAS numeric singular value decomposition (one-sided Jacobi) and polar
// decomposition, plus the exact A^T*A slice of the singular spectrum (ROADMAP 7.2x).
// @author Olumuyiwa Oluwasanmi
//
// HONESTY BOUNDARY (Rule 32).
//
//   The thin SVD (svd) and the polar decomposition (polar) below are NUMERIC (double
//   precision). A real m x n matrix's singular values are the square roots of the
//   eigenvalues of A^T*A, and those eigenvalues are in general irrational, so no EXACT
//   SVD over Q exists for almost every input -- faking one would violate the honesty
//   invariant. The numeric path is computed by ONE-SIDED JACOBI rotation directly on A
//   (never by forming A^T*A and eigendecomposing it, which would square A's condition
//   number and roughly halve the attainable accuracy). Results are accurate to ~tol
//   relative and independently verifiable: svd_residual / polar_residual recompute the
//   Frobenius reconstruction error, and nimblecas.qrschur::orthonormality_defect (reused
//   by the tests, not by this module) recomputes ||U^T*U - I||_F. Exhausting max_sweeps
//   without a clean sweep returns MathError::not_converged and NOTHING else -- never a
//   partial or silently-inaccurate factor.
//
//   The exact companion API stays honestly inside Q: gram_matrix computes A^T*A exactly
//   (overflow-checked Rational, via nimblecas.matrix), and exact_singular_value_squares
//   returns the RATIONAL eigenvalues of A^T*A -- i.e. the rational sigma^2 values, with
//   multiplicity, descending -- via nimblecas.eigen::rational_eigenvalues_int64. This is a
//   SLICE of the spectrum: irrational sigma^2 are honestly ABSENT from the result, never
//   approximated and dressed up as exact. No function in this module ever returns an
//   exact irrational singular value.

export module nimblecas.svd;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Numeric thin SVD: A = U * diag(sigma) * V^T, k = min(rows, cols).
// ---------------------------------------------------------------------------
// `u` is rows x k row-major with orthonormal columns, `v` is cols x k row-major with
// orthonormal columns, and `singular_values` (length k) is sorted DESCENDING and
// non-negative. NUMERIC: accurate to ~tol relative, never exact.
struct NumericSvd {
    std::size_t rows{};
    std::size_t cols{};
    std::vector<double> u;
    std::vector<double> singular_values;
    std::vector<double> v;
};

// Thin numeric SVD of the rows x cols matrix given row-major in `a` (length rows*cols),
// by one-sided Jacobi rotation. `tol` is the largest cosine left between two columns (not
// below 4 epsilon, which rounding leaves in any case); `max_sweeps` caps the number of
// cyclic sweeps. A negative or NaN `tol` is domain_error.
//
// Deterministic: a fixed ascending pair order (p < q) each sweep, a stable descending
// sort of the singular values (with U/V columns carried along under the same
// permutation), and a fixed sign convention (see below) eliminate the usual sign/order
// nondeterminism of Jacobi-family SVD. A singular value that is zero (or has underflowed
// against the largest entry) has no left vector of its own; its U column is completed to a
// unit vector orthogonal to every other accepted U column by deterministic Gram-Schmidt
// against the standard basis e0, e1, ... in index order (never left as 0, never NaN).
// Every column's sign is then fixed by requiring its largest-magnitude entry (lowest
// index on ties) to be non-negative, negating that U column AND the paired V column
// together when it is not.
//
// Fails with domain_error when a.size() != rows*cols or an entry is not finite, overflow
// when the rows*cols / rows*k / cols*k index arithmetic would wrap or a singular value
// exceeds the double range, and not_converged when max_sweeps sweeps
// all still find a rotation to apply (an honest "not solved" signal -- nothing partial is
// returned). A 0x0 (or any rows*cols == 0) input yields an empty (k = 0) decomposition.
[[nodiscard]] auto svd(std::span<const double> a, std::size_t rows, std::size_t cols,
                       double tol = 1e-12, std::size_t max_sweeps = 60) -> Result<NumericSvd>;

// Numeric SVD of a Matrix, converting every entry to double first. LOSSY: this leaves
// the exact rational regime entirely -- use gram_matrix / exact_singular_value_squares
// below to stay exact. domain_error / overflow propagate the same as the span overload.
[[nodiscard]] auto svd(const Matrix& a, double tol = 1e-12, std::size_t max_sweeps = 60)
    -> Result<NumericSvd>;

// ---------------------------------------------------------------------------
// Numeric polar decomposition (square only): A = U * P.
// ---------------------------------------------------------------------------
// `u` (n x n) is orthogonal and `p` (n x n) is symmetric positive semidefinite (P^2 =
// A^T*A), both row-major. NUMERIC.
struct NumericPolar {
    std::size_t n{};
    std::vector<double> u;
    std::vector<double> p;
};

// Polar decomposition A = U*P of the SQUARE n x n matrix given row-major in `a` (length
// n*n), built from the thin SVD (U*V^T, V*diag(sigma)*V^T symmetrised). Fails with
// domain_error when a.size() != n*n (including any attempt to feed a non-square shape
// through this square-only entry point), propagates svd's overflow / not_converged.
// A 0x0 input yields an empty decomposition.
// Overflow also when an entry of P is beyond a double.
[[nodiscard]] auto polar(std::span<const double> a, std::size_t n, double tol = 1e-12,
                         std::size_t max_sweeps = 60) -> Result<NumericPolar>;

// ---------------------------------------------------------------------------
// Residual / verification helpers (numeric).
// ---------------------------------------------------------------------------

// Frobenius residual ||U*diag(sigma)*V^T - A||_F of a NumericSvd against the original
// row-major A (length d.rows*d.cols). domain_error on any size mismatch, overflow when
// the index arithmetic would wrap. Overflow also when the residual is not a finite double.
[[nodiscard]] auto svd_residual(const NumericSvd& d, std::span<const double> a)
    -> Result<double>;

// Frobenius residual ||U*P - A||_F of a NumericPolar against the original row-major A
// (length d.n*d.n). domain_error on any size mismatch.
// Overflow when the residual is not a finite double.
[[nodiscard]] auto polar_residual(const NumericPolar& d, std::span<const double> a)
    -> Result<double>;

// ---------------------------------------------------------------------------
// Exact companions over Q.
// ---------------------------------------------------------------------------

// The exact Gram matrix A^T*A (overflow-checked Rational, via Matrix::transpose /
// Matrix::multiply). domain_error / overflow propagate from those.
[[nodiscard]] auto gram_matrix(const Matrix& a) -> Result<Matrix>;

// The RATIONAL eigenvalues of A^T*A -- i.e. the exact rational squared singular values
// sigma^2 -- each paired with its algebraic multiplicity, sorted DESCENDING. This is a
// SLICE: an irrational sigma^2 (the common case) is honestly ABSENT, never approximated.
// Propagates gram_matrix's errors and nimblecas.eigen::rational_eigenvalues_int64' errors.
[[nodiscard]] auto exact_singular_value_squares(const Matrix& a)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>>;

// ---------------------------------------------------------------------------
// Matrix norms that need the singular values (backlog BL-002d). NUMERIC, computed from
// svd() above -- not from a second SVD. The entry-wise and induced 1/inf norms, which need
// no singular values, are in nimblecas.special (matrix_frobenius_norm, matrix_norm_1,
// matrix_norm_inf). Bodies in svd_norms.cpp (Code Policy Rule 72).
// ---------------------------------------------------------------------------

// Induced (spectral) 2-norm ||A||_2 = sigma_max. Errors as svd(); 0 for an empty matrix.
[[nodiscard]] auto matrix_norm_2(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double>;
// Nuclear (trace) norm sum(sigma_i) = Schatten-1.
[[nodiscard]] auto nuclear_norm(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double>;
// Schatten-p norm (sum sigma_i^p)^(1/p) for 1 <= p < inf; p = +inf gives sigma_max and
// p = 2 the Frobenius norm. p < 1 (not a norm) or NaN is domain_error.
[[nodiscard]] auto schatten_norm(std::span<const double> a, std::size_t rows, std::size_t cols,
                                 double p) -> Result<double>;

}  // namespace nimblecas
