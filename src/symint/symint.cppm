// NimbleCAS Expr-level symbolic integration, int f dx (ROADMAP 7.19+).
// @author Olumuyiwa Oluwasanmi
//
// integrate(f, var) computes an indefinite antiderivative (no +C) of an expression
// with respect to a variable, over a deliberately small but *honest* class of
// integrands. Everything outside that class returns MathError::not_implemented — the
// engine never guesses an antiderivative it cannot justify (Rule 32). The guarantee is
// concrete: every antiderivative this module returns differentiates back to the
// integrand under nimblecas.diff, so a caller can always verify a result exactly.
//
// Supported integrand class:
//   * Linearity            int (c*g + h) dx = c*int g dx + int h dx; constant factors
//                          (free_of var) are pulled outside the integral.
//   * Power rule           int (a*x+b)^n dx = (a*x+b)^(n+1) / (a*(n+1)) for constant
//                          n != -1; the n == -1 case is (1/a) ln(a*x+b).
//   * Elementary table     exp/sin/cos/sinh/cosh with a LINEAR inner argument a*x+b,
//                          divided by a (linear u-substitution only).
//   * Inverse-trig forms   int 1/(x^2 + k^2) dx = (1/k) atan(x/k) and
//                          int 1/sqrt(k^2 - x^2) dx = asin(x/k) for integer k.
//   * Rational functions   a ratio of polynomials in var is bridged to the exact
//                          rational integrator (nimblecas.integrate) via
//                          nimblecas.polyexpr, yielding rational + logarithmic parts.
//
// The elementary-function spellings (exp, ln, sin, cos, sinh, cosh, atan, asin) are
// exactly those the nimblecas.diff derivative table inverts, so differentiate() is a
// left inverse of integrate() on the supported class.

export module nimblecas.symint;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// Indefinite integral int f dx (no constant of integration). Returns
// MathError::not_implemented when f lies outside the supported integrand class above.
[[nodiscard]] auto integrate(const Expr& f, std::string_view var) -> Result<Expr>;

// Definite integral int_a^b f dx, evaluated as F(b) - F(a) for an antiderivative F.
// Propagates not_implemented from the indefinite step, and is also not_implemented unless the
// integrand is shown to stay integrable between the limits: a pole there (or a logarithm or
// root leaving its domain) would make F(b) - F(a) a wrong number. The test is exact and needs
// rational limits and polynomial bases with rational coefficients; an integrand that is finite
// everywhere (no negative or fractional powers) takes any limits. An infinite limit is
// not_implemented.
[[nodiscard]] auto integrate_definite(const Expr& f, std::string_view var, const Expr& a,
                                      const Expr& b) -> Result<Expr>;

}  // namespace nimblecas
