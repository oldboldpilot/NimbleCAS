// NimbleCAS operator theory & C0-semigroups (finite-dimensional realization).
// @author Olumuyiwa Oluwasanmi
//
// Functional analysis and one-parameter operator semigroups, realized in the tractable
// FINITE-DIMENSIONAL (matrix-operator) setting over the exact rationals Q. A square rational
// matrix A is read as a bounded linear operator on Q^n; the associated C0-semigroup is
// T(t) = e^{tA}, the flow of the abstract Cauchy problem du/dt = A u, u(0) = u0.
//
// WHAT IS EXACT AND WHAT IS NOT.
//   * EXACT over Q (no rounding whatsoever):
//       - the resolvent R(lambda, A) = (lambda*I - A)^{-1} (via Matrix::inverse over Q),
//       - the RATIONAL part of the spectrum (rational eigenvalues + multiplicities),
//       - the induced operator 1-norm and inf-norm (max abs column / row sums),
//       - the adjoint (transpose for a real rational operator),
//       - the Sylvester solve A X + X B = C and its Lyapunov special case B = A^T,
//       - the dissipativity verdict (A + A^T negative semidefinite) and the Hurwitz verdict
//         (spectrum in the open left half-plane) -- both decided from characteristic-
//         polynomial coefficient signs, so they settle irrational/complex spectra too.
//   * INHERITED from nimblecas.matexp (exact iff nilpotent, else an exact-RATIONAL
//     truncation of the transcendental e^{tA}):
//       - the semigroup T(t) = e^{tA} and everything built on it: the Cauchy solution
//         T(t)u0, the semigroup-property check T(s+t) = T(s)T(t), variation of constants,
//         and the abstract-PDE helper. For a nilpotent generator with enough Taylor terms
//         these are genuinely exact; otherwise they are the honest rational truncation and
//         are labelled as such -- never a claim of the transcendental truth.
//   * SPECTRUM HONESTY: irrational/complex eigenvalues are NOT extracted (that needs
//     algebraic-number support, out of scope). Spectrum results report whether the rational
//     eigenvalues account for the whole spectrum ("fully extracted") or not.
//
// TWO IDENTITIES DOCUMENTED HERE (stated, used to structure the API):
//   * Generator / Cauchy problem: u(t) = T(t) u0 solves u' = A u, u(0) = u0, and
//     d/dt T(t)|_{t=0} = A (A is the infinitesimal generator).
//   * Resolvent as Laplace transform: for Re(lambda) greater than the spectral abscissa,
//         R(lambda, A) = (lambda*I - A)^{-1} = \int_0^\infty e^{-lambda t} T(t) dt,
//     connecting the resolvent (exact over Q) to the semigroup (transcendental in general).
//
// SCOPE. This is the finite-dimensional / matrix realization of semigroup theory. Genuine
// infinite-dimensional functional analysis -- unbounded operators, Banach-space C0-
// semigroups, domains and cores, spectral theory of differential operators -- is OUT OF
// SCOPE and is not claimed. The abstract-PDE helper only consumes an already-discretized
// (finite-dimensional) generator matrix, e.g. a spatial discretization from nimblecas.pde.

export module nimblecas.semigroup;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Spectrum report (rational slice, honest about the rest).
// ---------------------------------------------------------------------------
// `rational_values` pairs each rational eigenvalue with its algebraic multiplicity;
// `rational_count` is the sum of those multiplicities and `dimension` is n. When
// `fully_extracted` is true (rational_count == dimension) the rational eigenvalues are the
// WHOLE spectrum; otherwise part of the spectrum is irrational/complex and not represented.
struct Spectrum {
    std::vector<std::pair<Rational, std::int64_t>> rational_values;
    std::int64_t rational_count{0};
    std::int64_t dimension{0};
    bool fully_extracted{false};
};

// Spectral radius rho(A) = max |eigenvalue|. When `exact` is true (spectrum fully rational)
// `value` is the EXACT spectral radius. When `exact` is false part of the spectrum is not
// over Q, so `value` is instead a guaranteed rational UPPER BOUND on rho(A) -- the smaller of
// the induced 1-norm and inf-norm (rho(A) <= ||A|| for any submultiplicative norm) -- never
// a claim of the exact radius.
struct SpectralRadius {
    Rational value;
    bool exact{false};
};

// ---------------------------------------------------------------------------
// Operator / functional-analysis tools (all EXACT over Q).
// ---------------------------------------------------------------------------

// The resolvent R(lambda, A) = (lambda*I - A)^{-1}, computed EXACTLY over Q. Requires A
// square (else domain_error). At a spectral value of A -- i.e. when lambda is an eigenvalue,
// so (lambda*I - A) is singular -- the inverse does not exist and this surfaces as
// domain_error (propagated from Matrix::inverse). Overflow is propagated.
[[nodiscard]] auto resolvent(const Matrix& a, const Rational& lambda) -> Result<Matrix>;

// The rational slice of the spectrum of A (see Spectrum). Requires A square (else
// domain_error). Exact over Q; irrational/complex eigenvalues are reported as not fully
// extracted rather than approximated.
[[nodiscard]] auto spectrum(const Matrix& a) -> Result<Spectrum>;

// The spectral radius (see SpectralRadius): exact max |rational eigenvalue| when the spectrum
// is fully rational, otherwise a rational upper bound. Requires A square (else domain_error).
[[nodiscard]] auto spectral_radius(const Matrix& a) -> Result<SpectralRadius>;

// The adjoint operator. For a real rational operator the adjoint is the TRANSPOSE, which is
// what this returns exactly. (For a complex operator the adjoint is the conjugate-transpose;
// complex matrices live in nimblecas.cmatrix and are out of scope for this real-Q module.)
[[nodiscard]] auto adjoint(const Matrix& a) -> Result<Matrix>;

// The induced operator 1-norm ||A||_1 = max over columns j of sum_i |A(i,j)| (max absolute
// column sum), exact over Q. Defined for any shape; the empty matrix has norm 0. Overflow
// is propagated.
[[nodiscard]] auto operator_norm_1(const Matrix& a) -> Result<Rational>;

// The induced operator inf-norm ||A||_inf = max over rows i of sum_j |A(i,j)| (max absolute
// row sum), exact over Q. Defined for any shape; the empty matrix has norm 0. Overflow is
// propagated.
[[nodiscard]] auto operator_norm_inf(const Matrix& a) -> Result<Rational>;

// ---------------------------------------------------------------------------
// C0-semigroup generated by A: T(t) = e^{tA}.
// ---------------------------------------------------------------------------

// The semigroup operator T(t) = e^{tA}, computed as the truncated Taylor series of (t*A)
// with `terms` terms (via nimblecas.matexp). Requires A square and terms >= 1 (else
// domain_error). EXACT iff A is nilpotent and terms is at least its nilpotency index (t != 0
// preserves nilpotency; t == 0 gives T(0) = I exactly for any terms >= 1); otherwise an exact
// RATIONAL truncation of the transcendental e^{tA}. Overflow is propagated.
[[nodiscard]] auto semigroup(const Matrix& a, const Rational& t, std::int64_t terms)
    -> Result<Matrix>;

// The abstract Cauchy problem du/dt = A u, u(0) = u0: returns u(t) = T(t) u0. Requires A
// square (n x n), u0 an n x 1 column, and terms >= 1 (else domain_error). Exactness inherits
// semigroup()'s contract. Overflow is propagated.
[[nodiscard]] auto cauchy_solution(const Matrix& a, const Matrix& u0, const Rational& t,
                                   std::int64_t terms) -> Result<Matrix>;

// Verify the SEMIGROUP PROPERTY T(s+t) = T(s) T(t) at the given s, t (T(0) = I is the s=t=0
// case). Returns true iff the truncated operators satisfy it EXACTLY: for a nilpotent A with
// terms >= its nilpotency index this holds; for a truncated non-nilpotent A the identity is
// only approximate and this honestly returns false. Requires A square and terms >= 1 (else
// domain_error).
[[nodiscard]] auto verify_semigroup_property(const Matrix& a, const Rational& s,
                                             const Rational& t, std::int64_t terms)
    -> Result<bool>;

// Abstract-PDE connection. A linear evolution PDE u_t = L[u] becomes the abstract Cauchy
// problem u' = A u once L is replaced by its finite-dimensional spatial discretization A (the
// generator), e.g. from nimblecas.pde. Given that discretized generator and initial data u0,
// this returns the semigroup solution T(t) u0 -- identical to cauchy_solution, named for the
// PDE context. Requires A square (n x n), u0 an n x 1 column, terms >= 1 (else domain_error).
[[nodiscard]] auto pde_semigroup_solution(const Matrix& generator, const Matrix& u0,
                                          const Rational& t, std::int64_t terms)
    -> Result<Matrix>;

// ---------------------------------------------------------------------------
// Hille-Yosida / Lumer-Phillips (finite-dimensional realization).
// ---------------------------------------------------------------------------
// Every matrix A generates a C0-semigroup (the finite-dimensional Hille-Yosida statement),
// so the interesting content is the CONTRACTION / decay conditions, decided EXACTLY.

// Whether A is DISSIPATIVE: its symmetric part is negative semidefinite, A + A^T <= 0
// (equivalently x^T(A + A^T)x <= 0 for all x). Decided EXACTLY by testing that the symmetric
// matrix -(A + A^T) is POSITIVE semidefinite via a characteristic-polynomial coefficient-sign
// test: a real symmetric S with char. poly sum c_k lambda^k (monic, degree n) is positive
// semidefinite iff (-1)^{n+k} c_k >= 0 for all k. Like Routh-Hurwitz this settles irrational
// eigenvalues without root finding. Requires A square (else domain_error).
[[nodiscard]] auto is_dissipative(const Matrix& a) -> Result<bool>;

// Whether A generates a CONTRACTION semigroup (||T(t)|| <= 1 for all t >= 0). By Lumer-
// Phillips (finite-dimensional realization) this is exactly dissipativity, so this delegates
// to is_dissipative and returns an EXACT verdict. Requires A square (else domain_error).
[[nodiscard]] auto is_contraction_generator(const Matrix& a) -> Result<bool>;

// Whether A is HURWITZ: every eigenvalue has strictly negative real part, so ||T(t)|| -> 0
// as t -> infinity (uniform exponential stability). Decided EXACTLY by the Routh-Hurwitz
// criterion (via nimblecas.dynamics), so it settles irrational/complex spectra. Requires A
// square with n >= 1 (else domain_error).
[[nodiscard]] auto is_hurwitz(const Matrix& a) -> Result<bool>;

// ---------------------------------------------------------------------------
// Operator equations.
// ---------------------------------------------------------------------------

// Solve the SYLVESTER equation A X + X B = C EXACTLY over Q by vectorization: with column-
// stacking vec, (I_n (x) A + B^T (x) I_m) vec(X) = vec(C), an (m*n) x (m*n) exact rational
// linear system. Requires A square (m x m), B square (n x n), and C of shape m x n (else
// domain_error). The system is singular -- propagated as domain_error from the solve -- iff
// A and -B share an eigenvalue (no unique solution). Overflow is propagated.
[[nodiscard]] auto sylvester_solve(const Matrix& a, const Matrix& b, const Matrix& c)
    -> Result<Matrix>;

// The Lyapunov special case B = A^T: solve A X + X A^T = C EXACTLY over Q. Requires A square
// (n x n) and C of shape n x n (else domain_error). Singular iff A and -A^T share an
// eigenvalue (i.e. lambda_i + lambda_j = 0 for some eigenvalues), propagated as domain_error.
[[nodiscard]] auto lyapunov_equation(const Matrix& a, const Matrix& c) -> Result<Matrix>;

// VARIATION OF CONSTANTS for u' = A u + f(s), u(0) = u0, with a polynomial forcing
// f(s) = sum_j forcing[j] * s^j (each forcing[j] an n x 1 vector; an empty list means the
// homogeneous problem f = 0). Returns the closed form
//     u(t) = T(t) u0 + \int_0^t T(t-s) f(s) ds,
// with every operator series truncated at `terms` terms. EXACT iff A is nilpotent and terms
// is at least its nilpotency index (then every series is finite and the integral is closed-
// form over Q); otherwise the honest exact-rational truncation. A series ends at its first zero
// term, so any larger number of terms gives the same answer. Requires A square (n x n),
// u0 and each forcing[j] of shape n x 1, and terms >= 1 (else domain_error). Overflow is
// propagated. (Exponential forcing and other non-polynomial f are out of scope here and are
// left to the symbolic layer -- pass a polynomial or use the unevaluated form.)
[[nodiscard]] auto variation_of_constants(const Matrix& a, const Matrix& u0,
                                          const std::vector<Matrix>& forcing, const Rational& t,
                                          std::int64_t terms) -> Result<Matrix>;

}  // namespace nimblecas
