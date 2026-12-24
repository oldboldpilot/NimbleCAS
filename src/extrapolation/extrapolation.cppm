// NimbleCAS sequence acceleration / extrapolation (ROADMAP §7).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] everywhere.
//
// Richardson extrapolation, Romberg integration, Aitken's Δ² process and Wynn's
// epsilon algorithm are all RATIONAL LINEAR COMBINATIONS of their inputs. The key
// consequence for a CAS is HONESTY about exactness:
//
// ── HONESTY BOUNDARY (documented and enforced by the API split) ─────────────────────
//   * On EXACT rational inputs (a `Rational` sequence, or a rational integrand sampled
//     at rational abscissae) every routine here is EXACT over Q — the outputs are pure
//     reduced fractions produced by add/sub/mul/div of rationals, with NO rounding.
//     These are the `*_exact` / `Rational`-overload paths.
//   * On `double`-valued functions the same algebra runs in IEEE-754 and is therefore
//     NUMERICAL. Extrapolation ACCELERATES convergence ONLY when the assumed asymptotic
//     error expansion actually holds (i.e. the data is smooth); for rough or noisy data
//     it can AMPLIFY error rather than remove it. No universal-acceleration claim is made.
//   * A stalled sequence makes the Aitken/epsilon denominator (Δ², or an ε difference)
//     ZERO. That is reported as MathError::domain_error on the railway — never a wrong
//     result, never a silent NaN.
//
// Every failure travels the railway (Result<T> / MathError); nothing throws. All exact
// paths are overflow-checked through Rational's own guarded arithmetic (Rule 32).

export module nimblecas.extrapolation;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;   // Rational — exact reduced int64 fraction

export namespace nimblecas {

// Limits. The table methods (richardson_tableau, wynn_epsilon, levin_*, theta, rho) take at
// most 2048 terms and euler_transform 1024; richardson_derivative takes at most 60 levels and
// romberg 24, since level i costs 2^i evaluations. Beyond these the answer is not_implemented.
// The double forms refuse a NaN or infinite argument or sample (domain_error) and report a
// result that leaves the range of a double as overflow. An empty function is domain_error.

// ---------------------------------------------------------------------------
// Function-sampling callbacks.
// ---------------------------------------------------------------------------
// Numerical scalar function R -> R (IEEE-754).
using RealFunction = std::function<double(double)>;
// Exact scalar function Q -> Q, on the railway (so an integrand undefined at a point,
// or one that overflows int64, can report it rather than fabricate a value).
using ExactFunction = std::function<Result<Rational>(const Rational&)>;

// ---------------------------------------------------------------------------
// Extrapolation tableaux (lower-triangular). table[i] has length i+1; column j is
// the j-th extrapolation level and `best` is the fully-extrapolated corner
// table[n-1][n-1].
// ---------------------------------------------------------------------------
struct RationalTableau {
    std::vector<std::vector<Rational>> table;  // EXACT over Q
    Rational best;
};
struct DoubleTableau {
    std::vector<std::vector<double>> table;    // NUMERICAL (IEEE-754)
    double best{};
};

// ===========================================================================
// RICHARDSON EXTRAPOLATION.
// ===========================================================================
// Given A(h) = A + c_1 h^p + c_2 h^{2p} + ... a single step combines A(h) and the
// refined A(h/r) to cancel the leading h^p term:
//     A_new = (r^p A(h/r) - A(h)) / (r^p - 1).
// EXACT over Q (r, p integers -> r^p integer -> a rational linear combination). The
// refinement ratio r must be >= 2 and the leading order p >= 1 (else domain_error).
[[nodiscard]] auto richardson_step(const Rational& a_h, const Rational& a_hr,
                                   std::int64_t r, std::int64_t p) -> Result<Rational>;
// NUMERICAL double form; r may be any real > 1 and p any real > 0 (uses std::pow).
[[nodiscard]] auto richardson_step(double a_h, double a_hr, double r, double p) -> Result<double>;

// Full iterated Richardson/Neville tableau over a sequence of approximations
// a = [A(h_0), A(h_0/r), A(h_0/r^2), ...] (successive refinement by the factor r),
// with successive error orders p, 2p, 3p, ... The recurrence per column j >= 1 is
//     T[i][j] = T[i][j-1] + (T[i][j-1] - T[i-1][j-1]) / (r^{p j} - 1).
// EXACT over Q. Fails with domain_error on an empty sequence, r < 2, or p < 1, and
// propagates Rational overflow.
[[nodiscard]] auto richardson_tableau(std::span<const Rational> a, std::int64_t r,
                                      std::int64_t p) -> Result<RationalTableau>;
// NUMERICAL double form; requires r > 1 and p > 0.
[[nodiscard]] auto richardson_tableau(std::span<const double> a, double r, double p)
    -> Result<DoubleTableau>;

// Richardson-accelerated numerical derivative. Central differences
// D(h) = (f(x+h) - f(x-h)) / (2h) have an error expansion in EVEN powers h^2, h^4, ...
// so the tableau is built with refinement r = 2 and leading order p = 2 on
// D(h_0), D(h_0/2), ..., D(h_0/2^levels). `best` is the extrapolated estimate.
// NUMERICAL: accelerates for smooth f, but very small h eventually loses accuracy to
// cancellation — extrapolating from a moderate h_0 is the point of the method.
[[nodiscard]] auto richardson_derivative(const RealFunction& f, double x, double h0,
                                         std::size_t levels) -> Result<DoubleTableau>;
// EXACT form for a rational function sampled at rational points: for a polynomial (or
// any rational f whose central-difference error expansion terminates) enough levels
// recover the derivative value EXACTLY over Q.
[[nodiscard]] auto richardson_derivative_exact(const ExactFunction& f, const Rational& x,
                                               const Rational& h0, std::size_t levels)
    -> Result<RationalTableau>;

// ===========================================================================
// ROMBERG INTEGRATION — Richardson applied to the composite trapezoidal rule.
// ===========================================================================
// Build R[i][0] = T(h_i), the composite trapezoid on 2^i sub-intervals of [a,b]
// (successive halving, reusing the previous level's points), then Richardson columns
// with r = 2, p = 2 (the Euler–Maclaurin error is even in h). `best` = R[levels][levels].
// The double form is NUMERICAL. Fails with domain_error on b < a.
[[nodiscard]] auto romberg(const RealFunction& f, double a, double b, std::size_t levels)
    -> Result<DoubleTableau>;
// EXACT form: when the integrand is rational-valued at the (rational) trapezoid
// abscissae the whole tableau is EXACT over Q — e.g. ∫_0^1 x^2 dx resolves to 1/3 after
// the first Richardson column (that column is Simpson's rule, exact for cubics). Fails
// with domain_error on b < a and propagates Rational overflow / any error from f.
[[nodiscard]] auto romberg_exact(const ExactFunction& f, const Rational& a, const Rational& b,
                                 std::size_t levels) -> Result<RationalTableau>;

// ===========================================================================
// AITKEN'S Δ² PROCESS — accelerate a linearly-convergent sequence.
// ===========================================================================
// x_n' = x_n - (Δx_n)^2 / (Δ² x_n),  Δx_n = x_{n+1}-x_n,  Δ² x_n = x_{n+2}-2x_{n+1}+x_n.
// Returns the accelerated sequence (length n-2). EXACT over Q. Fails with domain_error
// if the input has fewer than 3 terms, or if any Δ² x_n == 0 (a stalled window — the
// denominator would vanish; reported, never divided).
[[nodiscard]] auto aitken(std::span<const Rational> x) -> Result<std::vector<Rational>>;
// NUMERICAL double form (guards an exact-zero Δ²; a merely tiny Δ² is the noise-
// amplification regime the honesty note warns about, not an error).
[[nodiscard]] auto aitken(std::span<const double> x) -> Result<std::vector<double>>;

// ===========================================================================
// SHANKS TRANSFORMATION / WYNN'S EPSILON ALGORITHM.
// ===========================================================================
// The epsilon table on a sequence of partial sums s = [S_0, S_1, ..., S_{N-1}]:
//   ε_{-1}^{(n)} = 0,  ε_0^{(n)} = S_n,
//   ε_{k+1}^{(n)} = ε_{k-1}^{(n+1)} + 1 / (ε_k^{(n+1)} - ε_k^{(n)}).
// The even-order columns hold the accelerated estimates (ε_2 is the Shanks transform,
// generalising Aitken). Returns the deepest even-column entry — the most accelerated
// value. EXACT over Q. Fails with domain_error if N < 3, or if any ε difference in the
// recurrence is 0 (a stalled sequence — division by zero, reported not performed).
[[nodiscard]] auto wynn_epsilon(std::span<const Rational> s) -> Result<Rational>;
// NUMERICAL double form (guards an exact-zero ε difference).
[[nodiscard]] auto wynn_epsilon(std::span<const double> s) -> Result<double>;
[[nodiscard]] auto wynn_epsilon(std::span<const std::complex<double>> s) -> Result<std::complex<double>>;

// ===========================================================================
// LEVIN TRANSFORMS (u-, t-, v-).
// ===========================================================================
// Nonlinear sequence transforms built from the partial sums s_n and an explicit
// remainder estimate ω_n. With the sequence viewed as 1-indexed (first partial sum is
// s_1, term Δs_n = s_n - s_{n-1}) the three classic remainder estimates are:
//   * t:  ω_n = Δs_n                              (Levin t-transform),
//   * u:  ω_n = n · Δs_n                          (Levin u-transform),
//   * v:  ω_n = Δs_n · Δs_{n+1} / (Δs_n - Δs_{n+1})   (Levin v-transform).
// Each returns the top-order transform 𝓛_{k}^{(0)} = Σ_j w_j s_j/ω_j / Σ_j w_j/ω_j with
// w_j = (-1)^j C(k,j) (j+1)^{k-1} — a pure RATIONAL LINEAR-FRACTIONAL combination, hence
// EXACT over Q on rational inputs. These are among the most powerful accelerators for
// BOTH linearly and logarithmically convergent series, but like every nonlinear
// transform they carry NO universal-convergence guarantee: on data that violates the
// implied remainder model they may fail to accelerate (or, in double, amplify rounding).
// Fails with domain_error on too-short input (t/u need >= 2 terms, v needs >= 3), a zero
// remainder estimate ω_n, or a vanishing final denominator; propagates Rational overflow.
[[nodiscard]] auto levin_t(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto levin_u(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto levin_v(std::span<const Rational> s) -> Result<Rational>;
// NUMERICAL double forms (same contract; the model-violation caveat above applies).
[[nodiscard]] auto levin_t(std::span<const double> s) -> Result<double>;
[[nodiscard]] auto levin_u(std::span<const double> s) -> Result<double>;
[[nodiscard]] auto levin_v(std::span<const double> s) -> Result<double>;

// ===========================================================================
// EULER TRANSFORMATION of an alternating series.
// ===========================================================================
// For an alternating series Σ_{k>=0} (-1)^k a_k with magnitudes a = [a_0, ..., a_{N-1}],
// the Euler transform reweights by iterated forward differences:
//   E = Σ_{k=0}^{N-1} D_k / 2^{k+1},   D_k = Σ_{i=0}^{k} (-1)^i C(k,i) a_i.
// EXACT over Q (only halvings and integer-binomial-weighted rational sums — no division
// by a data-dependent quantity, so it never stalls). Fails with domain_error only on an
// empty input; propagates Rational overflow (large binomials). NUMERICAL in the double
// form. Accelerates alternating series well; it is not meant for same-sign series (use
// van_wijngaarden first).
[[nodiscard]] auto euler_transform(std::span<const Rational> a) -> Result<Rational>;
[[nodiscard]] auto euler_transform(std::span<const double> a) -> Result<double>;

// ===========================================================================
// THETA ALGORITHM (Brezinski).
// ===========================================================================
// θ_{-1}^{(n)} = 0, θ_0^{(n)} = s_n, and
//   θ_{2k+1}^{(n)} = θ_{2k-1}^{(n+1)} + 1 / Δθ_{2k}^{(n)},
//   θ_{2k+2}^{(n)} = θ_{2k}^{(n+1)} + (Δθ_{2k}^{(n+1)} · Δθ_{2k+1}^{(n+1)}) / Δ²θ_{2k+1}^{(n)},
// where Δ acts on the upper index. The even columns hold the accelerated estimates;
// θ returns the deepest even-column entry. More robust than Wynn ε for some sequences,
// but still a nonlinear transform with NO universal-convergence guarantee. EXACT over Q.
// Needs >= 4 terms for θ_2 (else domain_error). A vanishing denominator STOPS the table
// early and returns the best even column already formed; it is a domain_error only if no
// acceleration column (beyond θ_0) could be formed at all.
[[nodiscard]] auto theta(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto theta(std::span<const double> s) -> Result<double>;

// ===========================================================================
// RHO ALGORITHM (Wynn), for LOGARITHMICALLY convergent sequences.
// ===========================================================================
// ρ_{-1}^{(n)} = 0, ρ_0^{(n)} = s_n, and
//   ρ_{k+1}^{(n)} = ρ_{k-1}^{(n+1)} + (x_{n+k+1} - x_n) / (ρ_k^{(n+1)} - ρ_k^{(n)}),
// with the auxiliary abscissae taken as the index positions x_n = n by default, so the
// step x_{n+k+1} - x_n reduces to the integer (k+1). The even columns hold the estimates;
// ρ returns the deepest even-column entry. Designed for logarithmic convergence (where
// ε/Aitken struggle); still nonlinear, no universal guarantee. EXACT over Q. Needs >= 3
// terms (else domain_error). Same stall policy as theta: a zero denominator stops the
// table and returns the best even column, domain_error only if none was formed.
[[nodiscard]] auto rho(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto rho(std::span<const double> s) -> Result<double>;

// ===========================================================================
// VAN WIJNGAARDEN TRANSFORMATION.
// ===========================================================================
// Condenses a slowly-convergent series of POSITIVE terms Σ_{n>=1} a_n (input a = [a_1,
// ..., a_N], 1-indexed) into an alternating series Σ_{k>=1} (-1)^{k-1} b_k with the SAME
// sum, where b_k = Σ_{j>=0} 2^j a_{2^j k} (each b_k truncated to the terms available in
// the input). Returns the magnitudes b = [b_1, ..., b_N]; feed them straight into
// euler_transform (whose Σ (-1)^k b_{k+1} matches the (-1)^{k-1} sign pattern). EXACT over
// Q (only powers of two and rational sums — never divides). Fails with domain_error on an
// empty input; propagates overflow if an index 2^j k exceeds int64.
[[nodiscard]] auto van_wijngaarden(std::span<const Rational> a) -> Result<std::vector<Rational>>;
[[nodiscard]] auto van_wijngaarden(std::span<const double> a) -> Result<std::vector<double>>;

}  // namespace nimblecas
