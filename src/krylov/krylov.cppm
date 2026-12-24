// NimbleCAS Krylov subspace methods (ROADMAP §7.2 — iterative linear algebra).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected (Result<T>) railway error handling via
// make_error, no exceptions, [[nodiscard]] everywhere.
//
// ===========================================================================
//  THE HONESTY BOUNDARY — exact-over-Q vs numerical-over-doubles
// ===========================================================================
// This module deliberately splits into two halves, and the split is mathematically
// principled, not cosmetic:
//
//   EXACT over the rationals Q (no rounding, no square roots, terminates):
//     * conjugate_gradient / conjugate_gradient_steps — Conjugate Gradient for a
//       SYMMETRIC POSITIVE-DEFINITE (SPD) Rational matrix. CG is built entirely from
//       inner products, scalar divisions, and axpy updates. It contains NO square
//       root, so over Q every intermediate stays an exact reduced fraction. For an
//       n x n SPD system it reaches the EXACT solution in at most n iterations
//       (finite termination — a theorem, not a tolerance).
//     * krylov_basis — the exact power basis {b, Ab, A^2 b, ...} over Q.
//     * arnoldi_rational / lanczos_rational — Krylov projections built with a
//       rational, UNNORMALISED Gram-Schmidt. We orthogonalise by scaling with the
//       inner-product values <q_i, q_i> (a rational), NEVER by the norm sqrt(<q_i,q_i>)
//       (an irrational). The resulting basis is exactly orthogonal over Q but its
//       vectors are NOT unit vectors. The projected operator is exact: an upper
//       Hessenberg matrix (Arnoldi) or a tridiagonal matrix (symmetric Lanczos) with
//       a UNIT subdiagonal. The classical NORMALISED Arnoldi/Lanczos that yields an
//       orthoNORMAL basis and a SYMMETRIC tridiagonal needs sqrt and is therefore
//       only available numerically (see lanczos_ritz / arnoldi_hessenberg below).
//
//   NUMERICAL over doubles (iterative, round-off present, convergence NOT guaranteed):
//     * cg, gmres (restarted, Givens rotations), minres, bicgstab — solvers for SPD,
//       general, large, or non-symmetric / indefinite systems where an exact rational
//       method is inapplicable or impractical. They return {x, iterations, residual,
//       converged}. Running out of iterations is reported as converged == false; it
//       is NOT an error — only genuinely invalid input (an empty system) is a
//       domain_error.
//     * csr_matvec — a matrix-free MatVec factory over a sparse CSR triple, the
//       numerical counterpart of dense_matvec.
//     * lanczos_ritz / arnoldi_hessenberg — the NORMALISED Lanczos/Arnoldi used to
//       estimate eigenvalues. The returned Ritz values are APPROXIMATIONS of a subset
//       of the spectrum, not exact eigenvalues.
//
// If a routine lives in the exact half its result is bit-for-bit correct; if it lives
// in the numerical half its result is an approximation. This comment is the contract.

export module nimblecas.krylov;

import std;
import nimblecas.core;
import nimblecas.ratpoly;   // Rational
import nimblecas.matrix;    // Matrix (exact dense linear algebra over Q)

// ===========================================================================
//  Public (exported) types.
// ===========================================================================
export namespace nimblecas {

// Limits on stored vectors and on work. A power basis longer than kMaxKrylovDim is
// not_implemented; max_iter and restart are cut to the other two; a Hessenberg matrix is
// not_implemented beyond kMaxKrylovDim.
inline constexpr std::size_t kMaxKrylovDim = 1000;
inline constexpr std::size_t kMaxKrylovIterations = 100'000;

// --- EXACT: Conjugate Gradient result carrying the step count -----------------
// solution is the exact n x 1 Rational solution vector; steps is the number of CG
// iterations actually performed (guaranteed <= n for an SPD system).
struct ExactCGResult {
    Matrix solution;
    std::size_t steps{0};
};

// --- EXACT: unnormalised rational Arnoldi factorisation -----------------------
// basis            : the mutually orthogonal (over Q) but UNNORMALISED vectors q_0..q_{k-1}.
// gram_diagonal    : the scaling values <q_i, q_i> used in place of norms (all > 0).
// hessenberg       : the k x k exact upper-Hessenberg projected operator H, with unit
//                    subdiagonal entries. Satisfies A q_j = sum_{i<=j} H[i][j] q_i + q_{j+1}.
// breakdown        : true iff an invariant Krylov subspace was reached (q_k == 0) before
//                    m steps — then A basis == basis * hessenberg holds EXACTLY.
struct RationalArnoldi {
    std::vector<std::vector<Rational>> basis;
    std::vector<Rational> gram_diagonal;
    Matrix hessenberg;
    bool breakdown{false};
};

// --- EXACT: unnormalised rational symmetric Lanczos factorisation -------------
// For a SYMMETRIC Rational matrix the Hessenberg collapses to tridiagonal.
// alpha        : the k diagonal entries H[j][j].
// superdiagonal: the k-1 superdiagonal entries H[j-1][j].
// The subdiagonal is the unit (all-ones) sequence, so tridiagonal is NOT symmetric —
// it is the exact companion-style projection over Q. tridiagonal is the full k x k Matrix.
struct RationalLanczos {
    std::vector<std::vector<Rational>> basis;
    std::vector<Rational> alpha;
    std::vector<Rational> superdiagonal;
    Matrix tridiagonal;
    bool breakdown{false};
};

// --- NUMERICAL: a matrix-free operator y <- A x over doubles ------------------
// The iterative solvers never see the matrix, only its action. Build one from a dense
// buffer with dense_matvec, or supply any std::function (e.g. a sparse/stencil apply).
using MatVec = std::function<void(std::span<const double> x, std::span<double> y)>;

// --- NUMERICAL: outcome of an iterative double solver -------------------------
// residual is the TRUE ||b - A x||_2 recomputed at return (not merely the recursive
// estimate). converged == (residual <= tol * ||b||); false simply means "ran out of
// iterations / stalled", which is a legitimate outcome, not an error.
struct IterativeResult {
    std::vector<double> x;
    std::size_t iterations{0};
    double residual{0.0};
    bool converged{false};
};

// --- NUMERICAL: dense normalised-Arnoldi Hessenberg (eigenvalue estimation) ---
// h is the dim x dim row-major upper-Hessenberg matrix H = V^T A V from the classical
// (orthoNORMAL) Arnoldi process. Its eigenvalues are the Arnoldi Ritz values — spectral
// APPROXIMATIONS. Extracting them needs a general (non-symmetric) eigensolver, which is
// out of this module's scope; the symmetric case is served directly by lanczos_ritz.
struct DoubleHessenberg {
    std::vector<double> h;
    std::size_t dim{0};
};
}  // export namespace nimblecas

// ===========================================================================
//  Public (exported) API.
// ===========================================================================
export namespace nimblecas {

// ---------------------------------------------------------------------------
//  EXACT over Q — Conjugate Gradient for an SPD Rational system.
// ---------------------------------------------------------------------------
// Solves A x = b EXACTLY for a symmetric positive-definite Rational matrix A and an
// n x 1 Rational column b. CG uses only <.,.> inner products, scalar divisions, and
// axpy, so there is no sqrt and the arithmetic stays in Q; the solution is reached in
// at most n steps. Fails with domain_error when A is not square, not symmetric, b has
// the wrong shape, or a breakdown reveals A is not positive definite (a direction with
// p^T A p <= 0, or non-termination within n steps).
[[nodiscard]] auto conjugate_gradient_steps(const Matrix& A, const Matrix& b)
    -> Result<ExactCGResult>;

// Convenience wrapper returning just the exact Rational solution vector.
[[nodiscard]] auto conjugate_gradient(const Matrix& A, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
//  EXACT over Q — the power Krylov basis {b, Ab, A^2 b, ..., A^{m-1} b}.
// ---------------------------------------------------------------------------
// Returns the first m Krylov vectors exactly. Fails with domain_error when A is not
// square or b does not match its dimension.
[[nodiscard]] auto krylov_basis(const Matrix& A, std::span<const Rational> b, std::size_t m)
    -> Result<std::vector<std::vector<Rational>>>;

// ---------------------------------------------------------------------------
//  EXACT over Q — unnormalised rational Arnoldi (upper Hessenberg projection).
// ---------------------------------------------------------------------------
// Builds up to min(m, n) mutually orthogonal (over Q) but UNNORMALISED Krylov vectors
// and the exact upper-Hessenberg projected operator. m == 0 yields an empty result.
[[nodiscard]] auto arnoldi_rational(const Matrix& A, std::span<const Rational> b, std::size_t m)
    -> Result<RationalArnoldi>;

// ---------------------------------------------------------------------------
//  EXACT over Q — unnormalised rational symmetric Lanczos (tridiagonal projection).
// ---------------------------------------------------------------------------
// Requires a SYMMETRIC Rational matrix (domain_error otherwise). The Hessenberg
// projection collapses to tridiagonal; this returns its diagonal and superdiagonal
// exactly (the subdiagonal being the unit sequence). NOTE: the classical Lanczos with
// an orthoNORMAL basis and a SYMMETRIC tridiagonal needs sqrt and is unavailable over Q
// — see lanczos_ritz for the numerical, normalised variant.
[[nodiscard]] auto lanczos_rational(const Matrix& A, std::span<const Rational> b, std::size_t m)
    -> Result<RationalLanczos>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — dense operator factory.
// ---------------------------------------------------------------------------
// Wraps an n x n row-major dense buffer as a MatVec. The buffer is COPIED into the
// returned closure so it stays valid independently of the caller's storage.
[[nodiscard]] auto dense_matvec(std::span<const double> mat, std::size_t n) -> MatVec;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — CSR sparse operator factory.
// ---------------------------------------------------------------------------
// Wraps a compressed-sparse-row matrix as a MatVec: y[i] = sum_{k in row i}
// values[k] * x[col_indices[k]]. PRECONDITION (documented, not silently patched): a
// well-formed CSR triple — row_offsets has n+1 entries and is monotone
// non-decreasing and non-negative, col_indices/values share row_offsets.back()
// entries, and every col_indices[k] lies in [0, n). Validation runs ONCE, here at
// construction, not on every matvec call, so the returned closure stays a plain
// Theta(nnz) sparse apply like dense_matvec is a plain Theta(n^2) dense apply.
// Malformed input is never clamped or partially applied (that would silently answer
// a different, wrong system): csr_matvec, like dense_matvec when mat does not hold n x n
// entries, instead returns an operator that answers NaN, which the solvers report as
// domain_error and the Ritz routines as overflow.
[[nodiscard]] auto csr_matvec(std::span<const int> row_offsets, std::span<const int> col_indices,
                              std::span<const double> values, std::size_t n) -> MatVec;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — restarted GMRES with Givens rotations.
// ---------------------------------------------------------------------------
// General (possibly non-symmetric) systems. tol is RELATIVE to ||b||. Returns
// converged == false (not an error) when the iteration budget is exhausted; a
// domain_error is reserved for an empty system, a non-finite b or tol, a negative tol, an
// empty operator or one that answers NaN; overflow for an x or residual beyond a double. The
// same holds for minres, cg and bicgstab.
[[nodiscard]] auto gmres(const MatVec& A, std::span<const double> b, double tol = 1e-10,
                         std::size_t max_iter = 1000, std::size_t restart = 30)
    -> Result<IterativeResult>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — MINRES (symmetric, possibly indefinite).
// ---------------------------------------------------------------------------
// Paige-Saunders MINRES. tol is RELATIVE to ||b||. Out of iterations => converged==false.
[[nodiscard]] auto minres(const MatVec& A, std::span<const double> b, double tol = 1e-10,
                          std::size_t max_iter = 1000) -> Result<IterativeResult>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — Conjugate Gradient (symmetric positive-definite A).
// ---------------------------------------------------------------------------
// The classical numerical CG, matrix-free via MatVec. tol is RELATIVE to ||b||. The
// TRUE residual ||b - A x||_2 is recomputed at return via residual_norm — never the
// recursive r.r used to drive the iteration, which can look deceptively tiny after
// round-off even though the true residual is not (the honesty rule this module's
// header calls out explicitly). converged == false is a legitimate outcome — the
// iteration budget ran out, or A is not SPD and the recursive residual stalled or a
// direction collapsed (p^T A p == 0) — never an error; only an empty system is a
// domain_error. A non-SPD/indefinite A is never reported as converged unless the
// true residual genuinely satisfies the tolerance.
[[nodiscard]] auto cg(const MatVec& A, std::span<const double> b, double tol = 1e-10,
                      std::size_t max_iter = 1000) -> Result<IterativeResult>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — BiCGSTAB (general non-symmetric).
// ---------------------------------------------------------------------------
// tol is RELATIVE to ||b||. Breakdown (rho or omega collapsing to zero) stops the
// iteration and is reported as converged == false, not as an error.
[[nodiscard]] auto bicgstab(const MatVec& A, std::span<const double> b, double tol = 1e-10,
                            std::size_t max_iter = 1000) -> Result<IterativeResult>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — normalised Arnoldi Hessenberg (non-symmetric A).
// ---------------------------------------------------------------------------
// Runs min(m, n) steps of the classical orthoNORMAL Arnoldi and returns the dim x dim
// upper-Hessenberg H = V^T A V. Its eigenvalues are the Arnoldi Ritz values — spectral
// APPROXIMATIONS whose extraction needs a general eigensolver (out of scope here).
[[nodiscard]] auto arnoldi_hessenberg(const MatVec& A, std::span<const double> v0, std::size_t m)
    -> Result<DoubleHessenberg>;

// ---------------------------------------------------------------------------
//  NUMERICAL over doubles — Lanczos Ritz-value estimation (symmetric A).
// ---------------------------------------------------------------------------
// Runs min(m, n) steps of the classical NORMALISED Lanczos on a symmetric operator and
// returns the eigenvalues of the resulting tridiagonal matrix — the Ritz values, sorted
// ascending. These are APPROXIMATIONS of a subset of A's spectrum (extreme eigenvalues
// emerge first), NOT exact eigenvalues. Fails with domain_error on an empty system or a
// zero starting vector, and not_implemented if the tridiagonal QL iteration stalls.
[[nodiscard]] auto lanczos_ritz(const MatVec& A, std::span<const double> v0, std::size_t m)
    -> Result<std::vector<double>>;
}  // export namespace nimblecas
