// Expressions as values of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.symbolic;

import std;
import nimblecas.symbolic;
import nimblecas.library;

export namespace nimblecas {

template <>
inline constexpr ValueKind kKindOf<Expr> = ValueKind::expression;

// An expression, or a number as one.
[[nodiscard]] auto as_expression(const Value& value) -> std::optional<Expr>;

template <>
struct Conversion<Expr> {
    static constexpr std::string_view name = "an expression";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Expr> { return as_expression(v); }
    [[nodiscard]] static auto to(const Expr& x) -> Value;  // a number when it is one
};

}  // namespace nimblecas
