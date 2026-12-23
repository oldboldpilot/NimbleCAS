// The arithmetic operators for expressions, and the questions that symbolic modules ask of them.
// @author Olumuyiwa Oluwasanmi
//
// The operators only build the tree; nothing is simplified.

export module nimblecas.expr_operators;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

[[nodiscard]] auto operator+(const Expr& a, const Expr& b) -> Expr;
[[nodiscard]] auto operator-(const Expr& a, const Expr& b) -> Expr;
[[nodiscard]] auto operator*(const Expr& a, const Expr& b) -> Expr;
[[nodiscard]] auto operator/(const Expr& a, const Expr& b) -> Expr;
[[nodiscard]] auto operator-(const Expr& a) -> Expr;

// The constant. overflow when it does not fit an expression, which holds 64-bit numbers.
[[nodiscard]] auto exact_expr(const Rational& q) -> Result<Expr>;
[[nodiscard]] auto exact_expr(const BigRational& q) -> Result<Expr>;

// exp(e).
[[nodiscard]] auto exp_of(const Expr& e) -> Expr;

// An equal expression in which integer powers are taken into products and powers, a function and its
// inverse cancel, exp(a + c ln u) is u^c exp(a) and ln(u exp(a)) is a + ln u. Equal for real arguments where e is defined; the
// result may be defined at more points. Simplified.
[[nodiscard]] auto elementary_form(const Expr& e) -> Result<Expr>;

// True when e is proved to be 0 wherever it is defined. False says nothing.
[[nodiscard]] auto vanishes(const Expr& e) -> bool;

// The value of an expression that does not depend on `name`, written without it. Nothing when that
// is not proved.
[[nodiscard]] auto constant_in(const Expr& e, std::string_view name) -> std::optional<Expr>;

// e as a polynomial in the variables: exponents to coefficients, without zero terms. The coefficients
// may be any expressions free of the variables. domain_error when e is not written as a polynomial;
// not_implemented above degree 64 or 20000 terms.
using PolynomialTerms = std::map<std::vector<std::size_t>, Expr>;
[[nodiscard]] auto polynomial_terms(const Expr& e, std::span<const std::string> variables) -> Result<PolynomialTerms>;

// e as a sum of terms coefficient * x^power * exp(rate x), with coefficients and rates free of x, no two
// terms alike and none that is 0. domain_error when e is not written in this way; not_implemented above
// power 64 or 20000 terms.
struct PolynomialExponential {
    Expr coefficient;
    std::size_t power;
    Expr rate;
};
[[nodiscard]] auto exponential_terms(const Expr& e, std::string_view name) -> Result<std::vector<PolynomialExponential>>;
// The mean of e over a normal law of the variable `name`, for such an e. A variance is not checked for its sign.
[[nodiscard]] auto gaussian_mean(const Expr& e, std::string_view name, const Expr& mean, const Expr& variance) -> Result<Expr>;

}  // namespace nimblecas
