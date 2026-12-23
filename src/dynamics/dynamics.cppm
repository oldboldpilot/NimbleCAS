// NimbleCAS dynamical-systems stability (ROADMAP 7.10).
// @author Olumuyiwa Oluwasanmi
//
// Exact stability analysis of linear/affine autonomous systems dx/dt = A x (+ b),
// built entirely on top of the rational eigen substrate. Three entry points:
//
//   fixed_point_affine(A, b)     -- the equilibrium of x |-> A x + b, i.e. the exact
//                                   solution of (I - A) x = b over Q.
//   is_asymptotically_stable(A)  -- true iff every eigenvalue of A has strictly negative
//                                   real part, decided EXACTLY from the characteristic
//                                   polynomial via the Routh-Hurwitz criterion. Because it
//                                   works on coefficients (no root finding), it settles the
//                                   irrational/complex spectra that rational-root testing
//                                   over Q cannot -- e.g. the pure imaginary pair of a
//                                   rotation. That is precisely why Routh-Hurwitz is used.
//   classify_equilibrium(A)      -- a stable, human-readable classification string.
//   classify_phase_portrait(A)   -- the full 2x2 trace-determinant phase-portrait verdict
//                                   (node/saddle/center/spiral/star/degenerate), decided
//                                   EXACTLY from the signs of the rational trace T, det D
//                                   and discriminant delta = T^2 - 4D, plus whether delta
//                                   is a perfect rational square. Eigenvalues are reported
//                                   exactly when rational and otherwise left honestly
//                                   symbolic -- never decimalised.
//   classify_linear_stability(A) -- a coarser nD (n >= 1) verdict (sink/source/saddle/
//                                   borderline) from the Routh-Hurwitz first-column
//                                   sign-change count. It does NOT claim a full spiral/node
//                                   taxonomy in nD -- that needs eigenvalues -- and reports
//                                   the imaginary-axis case honestly as `borderline`.
//
// Everything stays inside exact Rational arithmetic; every fallible step is threaded on
// the Result railway and dimension violations surface as MathError::domain_error.

export module nimblecas.dynamics;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;

export namespace nimblecas {

// The equilibrium (fixed point) of the affine map x |-> A x + b, i.e. the exact solution
// of (I - A) x = b. `A` must be square (n x n) and `b` an n x 1 column matrix, otherwise
// domain_error. A non-isolated equilibrium -- where (I - A) is singular -- propagates as
// domain_error from the underlying solve. On success the returned n x 1 column is x.
[[nodiscard]] auto fixed_point_affine(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// Whether the continuous-time system dx/dt = A x is asymptotically stable: true iff every
// eigenvalue of A has strictly negative real part (Hurwitz). Decided EXACTLY from the
// characteristic polynomial of A via the Routh-Hurwitz criterion -- the Routh array is
// built with exact numbers of any size and the system is Hurwitz-stable iff every entry
// of the array's first column is nonzero and shares the leading term's (positive) sign.
// No root finding is involved, so this decides irrational/complex spectra too.
//
// Edge cases, both of which mean at least one root lies on or right of the imaginary axis
// and so are reported as NOT asymptotically stable (false): a zero in the first column
// (whether or not the rest of that row is nonzero), and a fully-zero row (imaginary-axis
// roots). Requires a square matrix with n >= 1, else domain_error.
[[nodiscard]] auto is_asymptotically_stable(const Matrix& a) -> Result<bool>;

// A human-readable classification of the equilibrium at the origin of dx/dt = A x.
//
// When ALL eigenvalues are rational (their multiplicities from rational_eigenvalues_int64 sum to
// n) the sign pattern gives an exact verdict. A positive eigenvalue means instability
// regardless of the rest, so positive dominates a zero (marginal) eigenvalue:
//   - both a positive and a negative eigenvalue -> "saddle"
//   - all non-negative, some positive, no zero  -> "unstable node"
//   - all non-negative, some positive, a zero   -> "unstable (with marginal direction)"
//   - all non-positive, some negative, no zero  -> "stable node"
//   - all non-positive, some negative, a zero   -> "marginally stable"
//   - all eigenvalues zero (or n == 0)          -> "degenerate/marginal"
// A zero eigenvalue with fewer eigenvectors than its multiplicity makes solutions grow like a
// power of t: then the last three are "unstable (defective zero eigenvalue)" instead.
//
// Otherwise part of the spectrum is irrational/complex and cannot be seen over Q, so the
// verdict falls back to the Routh-Hurwitz result:
//   - asymptotically stable            -> "asymptotically stable (spiral/node)"
//   - not asymptotically stable        -> "unstable or marginal (non-rational spectrum)"
// (Rational eigenvalues cannot detect complex conjugate pairs, so "center"/"focus" is
// never claimed from them.) Requires a square matrix, else domain_error.
[[nodiscard]] auto classify_equilibrium(const Matrix& a) -> Result<std::string>;

// ---------------------------------------------------------------------------
// Exact phase-portrait classification of the origin of dx/dt = A x.
// ---------------------------------------------------------------------------

// Whether the rational r is the exact square of a rational: r >= 0 and, in lowest terms
// r = p/q (q > 0), both p and q are perfect squares of integers (then sqrt(r) = sqrt(p)/
// sqrt(q) is rational). EXACT over Q: an internal integer sqrt is only a search seed --
// every candidate is confirmed by exact overflow-guarded multiplication -- so no floating
// point ever decides the verdict. A negative r is never a (real) square.
[[nodiscard]] auto is_perfect_square(const Rational& r) -> bool;

// The qualitative type of a 2x2 equilibrium at the origin, read off the trace-determinant
// plane. Let T = tr(A), D = det(A), delta = T^2 - 4D (all exact rationals):
enum class PhaseType : std::uint8_t {
    saddle,           // D < 0: real eigenvalues of opposite sign
    node,             // D > 0, delta > 0: real distinct eigenvalues of one common sign
    spiral,           // D > 0, delta < 0, T != 0: complex pair with nonzero real part (focus)
    center,           // D > 0, delta < 0, T == 0: purely imaginary pair
    star,             // D > 0, delta == 0, A = lambda*I: repeated eigenvalue, diagonalizable
    degenerate_node,  // D > 0, delta == 0, A defective: repeated eigenvalue, one eigenvector
    non_isolated,     // D == 0: a line (or plane) of equilibria -- not isolated
};

// The stability verdict attached to a classification.
enum class Stability : std::uint8_t {
    stable,            // asymptotically stable: every eigenvalue has negative real part
    unstable,          // at least one eigenvalue has positive real part
    neutrally_stable,  // a center: purely imaginary pair, orbits neither grow nor decay
    marginal,          // non-isolated / borderline: bounded but not asymptotically stable
};

// The exact 2x2 phase-portrait verdict. T, D and delta are exact rationals. Eigenvalues
// are reported exactly ONLY when they are rational; otherwise the corresponding optionals
// are left empty rather than decimalised (the honesty boundary of Rule 32):
//   - real eigenvalues (delta >= 0): lambda1 = (T - sqrt(delta))/2, lambda2 = (T + sqrt(
//     delta))/2 are filled iff delta is a perfect square (lambda1 == lambda2 when delta==0).
//   - complex eigenvalues (delta < 0): the pair is real_part +/- imag_part*i; real_part =
//     T/2 is always exact, while imag_part = sqrt(-delta)/2 is filled iff -delta is a
//     perfect square. `eigenvalues_rational` is true exactly when the filled data is complete.
struct PhasePortrait {
    PhaseType type{};
    Stability stability{};
    Rational trace;          // T = tr(A)
    Rational determinant;    // D = det(A)
    Rational discriminant;   // delta = T^2 - 4D
    bool complex_eigenvalues{};   // delta < 0
    bool repeated_eigenvalue{};   // delta == 0
    bool eigenvalues_rational{};  // exact rational eigenvalue data is present below
    std::optional<Rational> lambda1;    // real case: (T - sqrt(delta))/2
    std::optional<Rational> lambda2;    // real case: (T + sqrt(delta))/2
    std::optional<Rational> real_part;  // complex case: T/2 (always exact)
    std::optional<Rational> imag_part;  // complex case: sqrt(-delta)/2 when rational
    std::string description;            // a human-readable one-liner
};

// The full 2x2 phase-portrait classification of dx/dt = A x at the origin. Requires a
// 2x2 matrix (square with n == 2), else domain_error. Everything is decided from the exact
// signs of T, D, delta and from is_perfect_square(delta); no root finding, no floating point.
[[nodiscard]] auto classify_phase_portrait(const Matrix& a) -> Result<PhasePortrait>;

// The coarse nD (n >= 1) stability class of dx/dt = A x, from the characteristic
// polynomial's Routh-Hurwitz first-column sign-change count.
enum class LinearStability : std::uint8_t {
    sink,        // every eigenvalue has Re < 0 (asymptotically stable)
    source,      // every eigenvalue has Re > 0
    saddle,      // mixed: some Re > 0 and some Re < 0, none on the imaginary axis
    borderline,  // an eigenvalue on (or a root configuration symmetric about) the imaginary
                 // axis: the Routh array degenerates and the precise sink/source/saddle
                 // verdict is NOT decidable from the array alone -- resolving it needs the
                 // actual (possibly irrational/complex) eigenvalues.
};

struct StabilityClassification {
    std::size_t dimension{};
    LinearStability verdict{};
    std::int64_t rhp_count{};      // # eigenvalues with Re > 0 when known, else -1 (borderline)
    bool asymptotically_stable{};  // verdict == sink
};

// Classify dx/dt = A x coarsely for any n >= 1. Requires a square matrix with n >= 1, else
// domain_error. This is EXACT for the hyperbolic (regular Routh array) case: sink/source/
// saddle are decided from the exact sign-change count. When the array degenerates -- the
// imaginary-axis / symmetric-root case -- it reports `borderline` honestly rather than
// guessing a center-vs-defective-vs-unstable verdict that needs the actual spectrum. It
// does NOT attempt the full spiral/node/star taxonomy in nD; use classify_phase_portrait
// for the detailed 2x2 verdict.
[[nodiscard]] auto classify_linear_stability(const Matrix& a) -> Result<StabilityClassification>;

// Human-readable names for the classification enums.
[[nodiscard]] auto to_string(PhaseType t) -> std::string_view;
[[nodiscard]] auto to_string(Stability s) -> std::string_view;
[[nodiscard]] auto to_string(LinearStability s) -> std::string_view;

// ---------------------------------------------------------------------------
// Spectral stability of conservative (Hamiltonian / gyroscopic) linearisations.
//
// A linear Hamiltonian system can never be asymptotically stable -- its spectrum is
// symmetric under λ -> -λ -- so Routh-Hurwitz always reports `borderline` for it. The
// question that matters is SPECTRAL (linear) stability: is every eigenvalue on the
// imaginary axis? For an EVEN characteristic polynomial p(λ) = q(λ²) that holds, with
// every eigenvalue simple, exactly when q has deg q distinct real roots, all strictly
// negative (each such root s gives the pair λ = ±i sqrt(-s)). This is Routh's classical
// criterion for the Lagrange points and the intermediate-axis theorem for a rigid body.
// It is decided EXACTLY by Sturm counting (roots::count_real_roots) -- no root finding.
// ---------------------------------------------------------------------------
enum class SpectralStability : std::uint8_t {
    stable,      // every eigenvalue purely imaginary and simple (a linear centre)
    unstable,    // some eigenvalue has positive real part
    degenerate,  // every eigenvalue on the imaginary axis but one is repeated or zero: the
                 // linear test is inconclusive (it depends on the Jordan structure)
};

struct EvenSpectrum {
    SpectralStability verdict{};
    RationalPoly reduced;           // q(s) with p(λ) = q(λ²)
    std::size_t negative_roots{};   // distinct real roots of q in (-∞, 0)
    bool square_free{};             // q has no repeated root
};

// Classify the spectrum of an EVEN characteristic polynomial (odd coefficients zero, degree
// >= 2); otherwise domain_error.
[[nodiscard]] auto classify_even_spectrum(const RationalPoly& charpoly) -> Result<EvenSpectrum>;

// The same verdict for a square matrix whose characteristic polynomial is even (a linear
// Hamiltonian or gyroscopic system); a non-even characteristic polynomial is domain_error.
[[nodiscard]] auto classify_hamiltonian_linearisation(const Matrix& a) -> Result<EvenSpectrum>;

[[nodiscard]] auto to_string(SpectralStability s) -> std::string_view;

}  // namespace nimblecas

// Internal: shared by the implementation units.
namespace nimblecas {

// The number of eigenvalues of `a` with a positive real part, from the Routh array of its characteristic
// polynomial. `regular` is false when the first column has a zero: an eigenvalue is on the imaginary axis or
// has its mirror image in it, and `rhp` has no meaning. Defined in stability.cpp.
struct RouthCount {
    bool regular;
    std::int64_t rhp;
};
[[nodiscard]] auto routh_rhp_count(const Matrix& a) -> Result<RouthCount>;

}  // namespace nimblecas
