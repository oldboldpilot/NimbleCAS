// Exact numbers as constants of an expression.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.expr_operators.exact;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

export namespace nimblecas {

// The constant. overflow when it does not fit an expression, which holds 64-bit numbers.
[[nodiscard]] auto exact_expr(const Rational& q) -> Result<Expr>;
[[nodiscard]] auto exact_expr(const BigRational& q) -> Result<Expr>;

}  // namespace nimblecas
