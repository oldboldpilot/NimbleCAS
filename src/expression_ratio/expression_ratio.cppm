// Expressions read as whole numbers, rational numbers, linear forms and ratios of polynomials over Q, and
// rational numbers written as expressions.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.expression_ratio;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;

export namespace nimblecas {

// The number of a constant, not_implemented for a double and for everything that is not a constant.
[[nodiscard]] auto rational_value(const Expr& e) -> Result<Rational>;

// The number of a constant that is whole and exact.
[[nodiscard]] auto whole_value(const Expr& e) -> std::optional<std::int64_t>;

// r as a constant.
[[nodiscard]] auto rational_constant(const Rational& r) -> Result<Expr>;

// a when e is a x, and c when e is x + c, with a or c free of the symbol x. The form has to be there as it stands:
// 2 (x + 1) and x + x are neither.
[[nodiscard]] auto linear_factor(const Expr& e, const Expr& x) -> std::optional<Expr>;
[[nodiscard]] auto shift_from(const Expr& e, const Expr& x) -> std::optional<Expr>;

// The numerator and the denominator, not reduced.
struct PolynomialQuotient {
    RationalPoly num;
    RationalPoly den;
};

// The highest degree that quotient_of expands to.
inline constexpr std::int64_t kMaxQuotientDegree = 1000;

// e as a ratio of polynomials in the variable: sums, products and whole powers of it and of rational constants.
// division_by_zero for a negative power of 0; not_implemented for everything else and above kMaxQuotientDegree.
[[nodiscard]] auto quotient_of(const Expr& e, std::string_view variable) -> Result<PolynomialQuotient>;

}  // namespace nimblecas
