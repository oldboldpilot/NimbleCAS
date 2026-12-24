// NimbleCAS table-driven symbolic Laplace transform (ROADMAP 7.6).
// @author Olumuyiwa Oluwasanmi
//
// laplace_transform(f, t, s) computes F(s) = L{f(t)} by LINEARITY over a small
// table of elementary forms in the variable t:
//
//   L{c}        = c / s                    (c free of t)
//   L{t^n}      = n! / s^(n+1)             (n a non-negative integer)
//   L{e^(a t)}  = 1 / (s - a)              (a free of t)
//   L{sin(a t)} = a / (s^2 + a^2)          (a a constant)
//   L{cos(a t)} = s / (s^2 + a^2)          (a a constant)
//   L{delta(t - a)} = e^(-a s)             (Dirac delta; L{delta(t)} = 1)
//   L{u(t - a)}     = e^(-a s) / s         (Heaviside step; L{u(t)} = 1/s)
//   L{f + g}    = L{f} + L{g}              (linearity)
//   L{c g}      = c L{g}                   (c a constant factor, free of t)
//
// The transform is assembled unevaluated from Expr factories and then reduced by
// simplify() to a canonical form. Anything outside the table yields
// MathError::not_implemented; a factorial overflow yields MathError::overflow, so
// the operation is total (Rule 32 — no exceptions).
//
// inverse_laplace(F, s, t) inverts the RATIONAL-function class exactly: F is read as
// a ratio of polynomials in s over Q, partial-fraction decomposed via nimblecas.pfd,
// and each term inverted through the standard table (real poles 1/(s-a)^k, irreducible
// quadratics, distinct real quadratics that factor over Q). A denominator factor the
// table does not cover — a higher-degree irreducible, repeated complex poles, or an
// irrational real pole — yields MathError::not_implemented: an honest boundary, never a
// wrong inverse.

export module nimblecas.laplace;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// F(s) = L{f(t)}. The transform variable is `t` (the argument name in f) and the
// image variable is `s`. Elementary forms are recognised by structure; unmatched
// input returns MathError::not_implemented.
// delta(t + c) and u(t + c) with a number c > 0 transform to 0 and 1/s; a symbolic shift is read
// as a delay.
[[nodiscard]] auto laplace_transform(const Expr& f, std::string_view t, std::string_view s)
    -> Result<Expr>;

// f(t) = L^{-1}{F(s)} for F in the rational-function class over Q: a ratio of
// polynomials in the image variable `s`. `s` is the image variable (the symbol
// appearing in F) and `t` is the time variable of the result. F is decomposed by
// partial fractions and each term inverted through the elementary table. A polynomial
// part of degree 0 (an improper F with a constant excess) inverts to a Dirac delta
// c·delta(t); a higher-degree polynomial part (delta derivatives), a denominator factor
// of degree > 2, repeated complex poles, or an irrational real pole all yield
// MathError::not_implemented. A non-rational F (an unmatched symbol, an inexact real
// coefficient, or a transcendental subexpression) is likewise not_implemented.
// A power or product is expanded up to degree 1000; beyond that the answer is not_implemented.
[[nodiscard]] auto inverse_laplace(const Expr& F, std::string_view s, std::string_view t)
    -> Result<Expr>;

}  // namespace nimblecas
