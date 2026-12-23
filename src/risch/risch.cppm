// Risch integration: the transcendental elementary case and the standard special-function
// antiderivatives, with every result checked by differentiation.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY (Rule 32). `integrate` NEVER returns an antiderivative it has not verified: a candidate F
// is returned only after differentiate(F) is shown equal to the integrand by the zero test of
// nimblecas.expr_operators (vanishes). Everything it cannot build and verify is not_implemented, so
// a returned value is always correct, and the absence of a value is never a claim that none exists.
//
// SCOPE.
//   * Elementary: the class of nimblecas.symint (linearity, the power rule, elementary functions of a
//     linear argument, and rational functions over Q via Hermite reduction and Rothstein-Trager) is
//     tried first.
//   * The exponential case: int p(x) e^{q(x)} dx for p a rational function and q a polynomial, solved
//     through the polynomial Risch differential equation `solve_rde`. When q is linear or the
//     differential equation has a polynomial solution the antiderivative is elementary; when q is
//     quadratic and it does not, the answer is an error function (erf for a negative leading
//     coefficient, erfi for a positive one); a higher-degree q with no polynomial solution has no
//     elementary antiderivative and no antiderivative among the special functions here.
//   * The named special-function antiderivatives, each recognised by its integrand and verified:
//     the exponential integral Ei (int e^{a x + b}/(x - r) dx), the logarithmic integral li
//     (int 1/ln(a x + b) dx), the sine and cosine integrals Si and Ci and their hyperbolic
//     counterparts Shi and Chi (int sin(a x)/x dx and the rest), and the dilogarithm
//     (int -ln(1 - a x)/x dx = dilog(a x)).
//
// Everything outside these classes is not_implemented: this is NOT a complete decision procedure for
// elementariness, and `integral_class` says `unknown` wherever it cannot decide.

export module nimblecas.risch;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// What an integrand's antiderivative is, as far as this module can decide.
enum class IntegralKind : std::uint8_t {
    elementary,        // an elementary antiderivative was found and verified
    special_function,  // no elementary one, but one using erf/erfi/Ei/li/Si/Ci/Shi/Chi/dilog, verified
    nonelementary,     // proved to have no antiderivative among the elementary and the above functions
    unknown,           // outside the scope above; neither built nor refuted
};

// An antiderivative of f with respect to `var` (no constant of integration), verified by
// differentiation. The result may contain the special functions listed in the file header. Returns
// MathError::not_implemented for an integrand outside the supported classes (including one proved
// non-elementary: no value exists to return). Never returns an unverified expression.
[[nodiscard]] auto risch_integrate(const Expr& f, std::string_view var) -> Result<Expr>;

// How f integrates: `elementary` / `special_function` when `integrate` builds and verifies an
// antiderivative of that kind, `nonelementary` for the recognised non-elementary forms
// (int e^{q} with q a polynomial of degree >= 2 and no polynomial solution of the Risch equation
// that is not a quadratic error-function case, int e^{a x}/(x - r), int 1/ln(x), int sin(a x)/x and
// the like), and `unknown` otherwise. Errors only on a malformed integrand.
[[nodiscard]] auto integral_class(const Expr& f, std::string_view var) -> Result<IntegralKind>;

// The polynomial solution y of the Risch differential equation y' + coefficient * y = rhs, where
// `coefficient` and `rhs` are polynomials in `var` over Q and y is sought as a polynomial in `var`.
// This is the core of the exponential case: int p e^{q} dx = y e^{q} exactly when y' + q' y = p.
// Returns the unique polynomial y (the constant of integration is fixed to 0 when `coefficient` is
// 0), or MathError::not_implemented when no polynomial solution exists or an argument is not a
// polynomial in `var` with rational coefficients. domain_error when `var` is empty.
[[nodiscard]] auto solve_rde(const Expr& coefficient, const Expr& rhs, std::string_view var)
    -> Result<Expr>;

}  // namespace nimblecas
