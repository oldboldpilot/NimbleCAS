// NimbleCAS QR decomposition and real Schur (quasi-triangular) form (ROADMAP 7.2x).
// @author Olumuyiwa Oluwasanmi
//
// This module answers two related factorisation questions and is scrupulous about which
// answers are EXACT (over the field Q) and which are NUMERIC (double-precision), because a
// truly orthonormal QR of a rational matrix is, in general, NOT representable over Q at all
// (the column 2-norms are irrational). Rather than fake it, the two regimes are separated.
//
// HONESTY BOUNDARY (Rule 32).
//
//   (1) exact_orthogonal_qr  — EXACT over Q, but ORTHOGONAL (not orthonormal). Classical
//       Gram-Schmidt produces A = Q * R where Q's columns are mutually orthogonal but NOT
//       unit length, so Qᵀ·Q is DIAGONAL (its diagonal entries are the exact rational
//       squared pseudo-norms ⟨qₖ,qₖ⟩) and R is upper-triangular with a UNIT diagonal.
//       Every entry of Q and R is an exact Rational; the reconstruction Q·R == A holds
//       identically, not "up to rounding". A rank-deficient input (a column linearly
//       dependent on the earlier ones) makes some pseudo-norm ⟨qₖ,qₖ⟩ = 0; the algorithm
//       would then divide by that zero, so it returns an honest domain_error instead of a
//       bogus factor. This is the ONLY QR that can be exact, and it is deliberately labelled
//       "orthogonal", never "orthonormal".
//
//   (2) numeric_qr — NUMERIC (double). Householder QR of a real matrix: Q is genuinely
//       ORTHONORMAL (Qᵀ·Q = I to rounding) and R is upper-triangular, with Q·R ≈ A. The
//       result is a double approximation accurate to ~machine epsilon, never presented as
//       exact. Rank deficiency is NOT an error here — a zero pivot column simply leaves a
//       zero on R's diagonal; Q stays orthonormal and Q·R ≈ A regardless.
//
//   (3) real_schur — NUMERIC (double). Real Schur form A = Q·T·Qᵀ with Q orthogonal and T
//       quasi-upper-triangular (1×1 blocks for real eigenvalues, 2×2 blocks for
//       complex-conjugate pairs), by orthogonal (Householder) Hessenberg reduction followed
//       by the Francis double-shift QR iteration with deflation, the orthogonal
//       transformations accumulated into Q. The iteration is the one nimblecas.numeigen's
//       eigenvalues_qr runs (without Q, after a cheaper reduction by elimination).
//       A block that fails to
//       deflate within max_iter sweeps returns MathError::not_implemented — the honest
//       "not solved" signal, never a partial or garbage T. T's eigenvalues (read off its
//       1×1/2×2 blocks by schur_eigenvalues) agree with nimblecas.numeigen::eigenvalues_qr.
//
// Every factorisation is residual-checkable: qr_residual / schur_residual recompute
// ‖Q·R − A‖_F and ‖Q·T·Qᵀ − A‖_F, and orthonormality_defect recomputes ‖QᵀQ − I‖_F, so a
// caller can independently verify the numeric results (and the exact Q·R == A via Matrix).

export module nimblecas.qrschur;

import std;
import nimblecas.core;
import nimblecas.matrix;

export namespace nimblecas {

// Sizes beyond these are refused: the work grows with the cube of the dimension.
inline constexpr std::size_t kMaxSchurSize = 1000;
inline constexpr std::size_t kMaxQrRows = 2000;
inline constexpr std::size_t kMaxSchurIterations = 10'000;

// ---------------------------------------------------------------------------
// (1) Exact orthogonal decomposition over Q — A = Q * R (Gram-Schmidt).
// ---------------------------------------------------------------------------
// `q` is m×n with MUTUALLY ORTHOGONAL columns: Qᵀ·Q is diagonal, its k-th diagonal entry
// being the exact rational squared pseudo-norm ⟨qₖ,qₖ⟩ (NOT 1 — the columns are not
// normalised, because unit-normalising would leave Q). `r` is n×n upper-triangular with a
// unit diagonal (r(k,k) == 1). The reconstruction Q·R equals A exactly over Q.
struct ExactOrthogonalQr {
    Matrix q;  // m×n, columns mutually orthogonal (Qᵀ·Q diagonal, exact over Q)
    Matrix r;  // n×n, upper-triangular, unit diagonal
};

// Exact Gram-Schmidt orthogonal decomposition A = Q·R over Q. Q has mutually orthogonal
// columns (Qᵀ·Q diagonal) and R is upper-triangular with unit diagonal; Q·R == A exactly.
//
// Fails with domain_error when A is rank-deficient (some column lies in the span of the
// earlier ones, giving a zero pseudo-norm the algorithm would divide by) — including every
// wide m<n matrix and every matrix with a zero row-space such as a 0×n one. Entry-arithmetic
// overflow over int64 propagates as overflow. A 0×0 (or m×0) input yields empty Q, R.
[[nodiscard]] auto exact_orthogonal_qr(const Matrix& a) -> Result<ExactOrthogonalQr>;

// ---------------------------------------------------------------------------
// (2) Numeric Householder QR (double) — A = Q * R, Q orthonormal.
// ---------------------------------------------------------------------------
// `q` is the m×m orthonormal factor (Qᵀ·Q = I to rounding) and `r` is the m×n
// upper-triangular factor, both row-major, with Q·R ≈ A. NUMERIC: accurate to ~machine
// epsilon, not exact.
struct NumericQr {
    std::size_t rows{};       // m
    std::size_t cols{};       // n
    std::vector<double> q;  // m×m orthonormal, row-major
    std::vector<double> r;  // m×n upper-triangular, row-major
};

// Numeric Householder QR of the m×n real matrix given row-major in `a` (length m·n).
// Returns an orthonormal Q (m×m) and upper-triangular R (m×n) with Q·R ≈ A. Handles
// rank-deficient and wide (m<n) inputs without error (a zero pivot column just yields a
// zero on R's diagonal). Fails with domain_error when a.size() != m·n, overflow when the
// m·m / m·n index arithmetic would wrap. A 0×0 input yields empty factors.
// domain_error also for a non-finite entry, not_implemented for more than kMaxQrRows rows,
// overflow when an entry of R is beyond a double.
[[nodiscard]] auto numeric_qr(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<NumericQr>;

// ---------------------------------------------------------------------------
// (3) Numeric real Schur form (double) — A = Q * T * Qᵀ.
// ---------------------------------------------------------------------------
// `q` is orthogonal (n×n) and `t` is the quasi-upper-triangular real Schur form: 1×1
// diagonal blocks carry real eigenvalues, 2×2 blocks (with a non-negligible subdiagonal
// entry) carry complex-conjugate eigenvalue pairs. Row-major; NUMERIC.
struct NumericSchur {
    std::size_t n{};          // matrix dimension
    std::vector<double> q;  // n×n orthogonal Schur vectors, row-major
    std::vector<double> t;  // n×n quasi-upper-triangular real Schur form, row-major
};

// Numeric real Schur decomposition A = Q·T·Qᵀ of the n×n real matrix given row-major in `a`
// (length n·n): orthogonal Householder Hessenberg reduction, then Francis double-shift QR
// with deflation, accumulating the orthogonal transformations into Q. `tol` sets the
// relative subdiagonal deflation threshold, `max_iter` caps the QR sweeps per deflated
// block. Fails with domain_error when a.size() != n·n, overflow when n·n would wrap, and
// not_implemented when a block does not converge within max_iter (an honest "not solved"
// signal — never a partial/garbage T). A 0×0 input yields an empty decomposition.
// domain_error also for a non-finite entry or a negative or NaN tol; a tol below epsilon
// counts as epsilon, max_iter beyond kMaxSchurIterations as that, and more than
// kMaxSchurSize rows are not_implemented. overflow when an entry of T is beyond a double.
[[nodiscard]] auto real_schur(std::span<const double> a, std::size_t n, double tol = 1e-12,
                              std::size_t max_iter = 1000) -> Result<NumericSchur>;

// Eigenvalues read off the 1×1 and 2×2 diagonal blocks of a real Schur form. A 2×2 block is
// recognised when its subdiagonal entry exceeds `tol` relative to the block's diagonal
// magnitude; it yields a real pair or a complex-conjugate pair by the quadratic formula.
// These agree (to numerical accuracy) with nimblecas.numeigen::eigenvalues_qr on the same
// matrix. Fails with domain_error when s.t.size() != s.n·s.n.
// domain_error also for a non-finite entry of T or a negative or NaN tol; overflow when an
// eigenvalue is beyond a double.
[[nodiscard]] auto schur_eigenvalues(const NumericSchur& s, double tol = 1e-9)
    -> Result<std::vector<std::complex<double>>>;

// ---------------------------------------------------------------------------
// Residual / verification helpers (numeric).
// ---------------------------------------------------------------------------

// Frobenius residual ‖Q·R − A‖_F of a NumericQr against the original row-major A (length
// rows·cols). domain_error on any size mismatch.
// The residuals and the defect are overflow when they are not finite doubles.
[[nodiscard]] auto qr_residual(const NumericQr& d, std::span<const double> a) -> Result<double>;

// Frobenius residual ‖Q·T·Qᵀ − A‖_F of a NumericSchur against the original row-major A
// (length n·n). domain_error on any size mismatch.
[[nodiscard]] auto schur_residual(const NumericSchur& s, std::span<const double> a)
    -> Result<double>;

// Orthonormality defect ‖Qᵀ·Q − I‖_F of a row-major rows×cols matrix Q (0 iff the columns
// are exactly orthonormal). domain_error when q.size() != rows·cols.
[[nodiscard]] auto orthonormality_defect(std::span<const double> q, std::size_t rows,
                                         std::size_t cols) -> Result<double>;

}  // namespace nimblecas

export namespace nimblecas {
namespace detail {

// The library's one real Hessenberg QR iteration (Francis double shift), behind real_schur and
// numeigen's eigenvalues_qr. h is an n x n upper Hessenberg matrix, row-major, finite, with
// entries of moderate size. With v holding an n x n matrix, h ends as the quasi-triangular real
// Schur form and the rotations are accumulated into v. With v empty only the eigenvalues are
// wanted: the work is kept to the active block and h is left without meaning. Returns the
// eigenvalues in the order of the diagonal; not_implemented when a block takes more than max_iter
// sweeps.
[[nodiscard]] auto hessenberg_qr(std::vector<double>& h, std::vector<double>& v, std::size_t n,
                                 double tol, std::size_t max_iter)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace detail
}  // namespace nimblecas
