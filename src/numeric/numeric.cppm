// NimbleCAS numeric module: real-root finders for polynomials (ROADMAP §7.14).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions).
//
// This is a NUMERIC module: polynomials are represented by their double-precision
// coefficients in ascending order (low degree first), passed as std::span<const
// double>. It is deliberately self-contained and does NOT depend on the exact
// nimblecas.polynomial module — §7.14 is about floating-point solvers.

export module nimblecas.numeric;

import std;
import nimblecas.core;

// Not exported: the limits and the argument check the finders share.

export namespace nimblecas::numeric {

// ---------------------------------------------------------------------------
// Internal evaluation helpers (Horner's scheme).
// ---------------------------------------------------------------------------

// Evaluates p(x) = c[0] + c[1] x + ... + c[n-1] x^(n-1) by Horner's scheme.
// An empty coefficient span denotes the zero polynomial, whose value is 0.
[[nodiscard]] auto eval(std::span<const double> c, double x) noexcept -> double;

// Evaluates p'(x) for the same ascending-order coefficient span. The derivative
// coefficients are d[k-1] = k * c[k], differentiated on the fly so no temporary
// buffer is allocated. The zero and constant polynomials both have derivative 0.
[[nodiscard]] auto eval_derivative(std::span<const double> c, double x) noexcept -> double;

// ---------------------------------------------------------------------------
// Root finders. All return the located root, or a MathError:
//   * domain_error  — empty coefficients, or a bracket with no sign change.
//   * not_implemented — failed to converge within max_iter, or a (near-)zero
//                       derivative / secant denominator stalled the iteration,
//                       or max_iter is above a million, or durand_kerner's degree
//                       or its max_iter * degree^2 work is past the limit.
// A coefficient or starting point that is not finite, or a tolerance that is not a
// finite number >= 0, is domain_error.
// ---------------------------------------------------------------------------

// Newton-Raphson: x_{n+1} = x_n - p(x_n) / p'(x_n). Converges when |p(x)| <= tol
// or the step magnitude falls below tol.
[[nodiscard]] auto newton(std::span<const double> coeffs, double x0, double tol,
                          int max_iter) -> Result<double>;

// Bisection: requires a sign change on [a, b] (p(a)*p(b) <= 0), then halves the
// bracket until it is narrower than tol and returns the midpoint.
[[nodiscard]] auto bisection(std::span<const double> coeffs, double a, double b,
                             double tol) -> Result<double>;

// Secant: derivative-free Newton variant using a finite-difference slope from the
// two most recent iterates. Same convergence/failure contract as newton.
[[nodiscard]] auto secant(std::span<const double> coeffs, double x0, double x1,
                          double tol, int max_iter) -> Result<double>;

// ---------------------------------------------------------------------------
// Durand-Kerner (Weierstrass) simultaneous all-roots iteration.
// ---------------------------------------------------------------------------
// Finds ALL roots (real and complex) of a polynomial at once, rather than one
// bracketed real root at a time. Given the same ascending double coefficients,
// it normalizes to a monic polynomial, seeds `deg` distinct guesses on a circle
// about the root centroid, and applies the Weierstrass correction
//   z_k <- z_k - p(z_k) / prod_{j != k} (z_k - z_j)
// simultaneously across all k until the largest correction falls below tol.
//
// HONESTY (this is a NUMERICAL, double-precision solver):
//   * The returned roots are tol-accurate, NOT exact: convergence is declared
//     when the max Weierstrass step magnitude <= tol, so each root carries an
//     O(tol) error and the returned values are floating-point approximations.
//   * The set is UNORDERED; a real polynomial's complex roots emerge in
//     near-conjugate pairs but are not forced to be exact conjugates.
//   * Plain Weierstrass assumes SIMPLE (distinct) roots. A genuine multiple root
//     makes two iterates collide, the product denominator underflows to 0, and
//     the honest result is not_implemented (never a fabricated value). Very
//     clustered roots may likewise fail to reach tol within max_iter.
//   * A non-finite intermediate (overflow/NaN) also yields not_implemented.
// This complements the companion-matrix eigenvalue path in `numeigen`.
[[nodiscard]] auto durand_kerner(std::span<const double> coeffs, double tol, int max_iter)
    -> Result<std::vector<std::complex<double>>>;
}  // namespace nimblecas::numeric
