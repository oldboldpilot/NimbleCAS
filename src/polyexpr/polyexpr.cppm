// NimbleCAS bridge between symbolic Expr and dense Polynomial (ROADMAP 7.20).
// @author Olumuyiwa Oluwasanmi
//
// to_polynomial extracts a univariate, integer-coefficient Polynomial in `var` from an
// expression, failing (MathError::not_implemented) when the expression is not such a
// polynomial (another symbol, a non-integer constant, a non-constant or negative
// exponent, or a function). from_polynomial rebuilds a sum-of-monomials Expr.

export module nimblecas.polyexpr;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.polynomial;

export namespace nimblecas {

// A power that expands beyond degree 10000 is not_implemented.
[[nodiscard]] auto to_polynomial(const Expr& u, std::string_view var) -> Result<Polynomial>;
[[nodiscard]] auto from_polynomial(const Polynomial& p, std::string_view var) -> Expr;

// GCD of two univariate polynomial expressions in `var`, returned as an Expr.
[[nodiscard]] auto polynomial_gcd(const Expr& a, const Expr& b, std::string_view var)
    -> Result<Expr>;

// Square-free factorization of a polynomial expression: (factor Expr, multiplicity).
[[nodiscard]] auto square_free_factor(const Expr& u, std::string_view var)
    -> Result<std::vector<std::pair<Expr, std::int64_t>>>;

}  // namespace nimblecas
