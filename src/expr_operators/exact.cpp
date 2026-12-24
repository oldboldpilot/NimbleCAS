// Implementation of nimblecas.expr_operators.exact.
// @author Olumuyiwa Oluwasanmi

module nimblecas.expr_operators.exact;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

namespace nimblecas {

auto exact_expr(const Rational& q) -> Result<Expr> {
    return q.denominator() == 1 ? Result<Expr>{Expr::integer(q.numerator())} : Expr::rational(q.numerator(), q.denominator());
}
auto exact_expr(const BigRational& q) -> Result<Expr> {
    const auto num = q.numerator().to_i64();
    const auto den = q.denominator().to_i64();
    return num && den ? Rational::make(*num, *den).and_then([](const Rational& r) { return exact_expr(r); }) : make_error<Expr>(MathError::overflow);
}

}  // namespace nimblecas
