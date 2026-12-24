// Implementation of nimblecas.symconst.
// @author Olumuyiwa Oluwasanmi

module nimblecas.symconst;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.constants;
import nimblecas.bigfloat;

namespace nimblecas {
namespace {

// Dependent-false helper so a non-exhaustive std::visit chain fails to compile rather
// than run off the end of a non-void lambda (matches the guard used across the engine).
template <typename...>
inline constexpr bool always_false = false;

// The four canonical reserved spellings, in static storage so returned string_views are
// always valid regardless of the lifetime of any particular Expr.
inline constexpr std::string_view name_pi = "pi";
inline constexpr std::string_view name_e = "e";
inline constexpr std::string_view name_gamma = "gamma";
inline constexpr std::string_view name_phi = "phi";

// Guard bits added on top of the caller's requested precision: intermediate BigFloat
// operations (and the leaf constants themselves) are carried at this elevated precision
// and the final value is rounded once to `prec`, so the leading digits are stable.
inline constexpr std::int64_t guard_bits = 64;

// Map a reserved constant name to its numeric provider in nimblecas.constants, evaluated
// at `prec` bits. A name outside the reserved set is not a numeric constant here.
[[nodiscard]] auto named_constant_value(std::string_view name, std::int64_t prec)
    -> Result<BigFloat> {
    if (name == name_pi) {
        return pi(prec);
    }
    if (name == name_e) {
        return e(prec);
    }
    if (name == name_gamma) {
        return euler_mascheroni(prec);
    }
    if (name == name_phi) {
        return golden_ratio(prec);
    }
    return make_error<BigFloat>(MathError::not_implemented);
}

// If `exponent` is an integer literal (an int64 constant, or a canonical rational p/1),
// return that integer; otherwise std::nullopt. Only integer powers are numerically
// tractable here without introducing roots, so anything else stays not_implemented.
[[nodiscard]] auto integer_exponent(const Expr& exponent) -> std::optional<std::int64_t> {
    auto ec = as<ConstantNode>(exponent.node().value);
    if (!ec) {
        return std::nullopt;
    }
    const auto& val = (*ec)->value;
    if (std::holds_alternative<std::int64_t>(val)) {
        return std::get<std::int64_t>(val);
    }
    if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(val)) {
        const auto [p, q] = std::get<std::pair<std::int64_t, std::int64_t>>(val);
        if (q == 1) {  // rationals are canonicalised, so q == 1 means the integer p
            return p;
        }
    }
    return std::nullopt;
}

// base^n for an integer n at `work` precision, by exponentiation-by-squaring. A negative
// exponent is |n| positive powers followed by a reciprocal (which surfaces
// division_by_zero when base is 0). INT64_MIN is rejected (overflow) because its
// magnitude is not representable as a positive std::int64_t.
[[nodiscard]] auto integer_power(const BigFloat& base, std::int64_t n, std::int64_t work)
    -> Result<BigFloat> {
    if (n == std::numeric_limits<std::int64_t>::min()) {
        return make_error<BigFloat>(MathError::overflow);
    }
    const bool negative = n < 0;
    auto magnitude = static_cast<std::uint64_t>(negative ? -n : n);

    auto acc = BigFloat::from_i64(1, work);  // n == 0 -> 1
    if (!acc) {
        return acc;
    }
    BigFloat result = *acc;
    BigFloat square = base;
    while (magnitude > 0) {
        if ((magnitude & 1U) != 0U) {
            auto r = result.multiply(square, work);
            if (!r) {
                return r;
            }
            result = *r;
        }
        magnitude >>= 1U;
        if (magnitude > 0) {
            auto s = square.multiply(square, work);
            if (!s) {
                return s;
            }
            square = *s;
        }
    }
    if (!negative) {
        return result;
    }
    auto one = BigFloat::from_i64(1, work);
    if (!one) {
        return one;
    }
    return one->divide(result, work);  // base^(-|n|); base == 0 -> division_by_zero
}

// Recursive numeric evaluator over the constant-only fragment grammar. Forward-declared
// because Add/Mul/Power recurse into it before its definition.
[[nodiscard]] auto eval_node(const Expr& u, std::int64_t work) -> Result<BigFloat>;

// A ConstantNode's stored number (int64, IEEE double, or exact rational) as a BigFloat.
[[nodiscard]] auto eval_constant(const ConstantNode& c, std::int64_t work) -> Result<BigFloat> {
    return std::visit(
        [work]<typename V>(const V& v) -> Result<BigFloat> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return BigFloat::from_i64(v, work);
            } else if constexpr (std::is_same_v<V, double>) {
                return BigFloat::from_double(v, work);
            } else {  // std::pair<std::int64_t, std::int64_t> — an exact rational p/q
                auto num = BigFloat::from_i64(v.first, work);
                if (!num) {
                    return num;
                }
                auto den = BigFloat::from_i64(v.second, work);
                if (!den) {
                    return den;
                }
                return num->divide(*den, work);
            }
        },
        c.value);
}

auto eval_node(const Expr& u, std::int64_t work) -> Result<BigFloat> {
    return std::visit(
        [work]<typename T>(const T& n) -> Result<BigFloat> {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                // A reserved constant leaf resolves numerically; any other symbol is a
                // free variable with no numeric value (not_implemented).
                return named_constant_value(n.name, work);
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                return eval_constant(n, work);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                auto acc = BigFloat::from_i64(0, work);  // empty sum -> 0
                if (!acc) {
                    return acc;
                }
                for (const Expr& term : n.terms) {
                    auto value = eval_node(term, work);
                    if (!value) {
                        return value;
                    }
                    auto sum = acc->add(*value, work);
                    if (!sum) {
                        return sum;
                    }
                    acc = sum;
                }
                return acc;
            } else if constexpr (std::is_same_v<T, MulNode>) {
                auto acc = BigFloat::from_i64(1, work);  // empty product -> 1
                if (!acc) {
                    return acc;
                }
                for (const Expr& factor : n.factors) {
                    auto value = eval_node(factor, work);
                    if (!value) {
                        return value;
                    }
                    auto prod = acc->multiply(*value, work);
                    if (!prod) {
                        return prod;
                    }
                    acc = prod;
                }
                return acc;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto exp = integer_exponent(n.exponent);
                if (!exp) {
                    return make_error<BigFloat>(MathError::not_implemented);
                }
                auto base = eval_node(n.base, work);
                if (!base) {
                    return base;
                }
                return integer_power(*base, *exp, work);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                // Numeric evaluation of function applications (sin, exp, ...) belongs to a
                // later numeric-evaluation layer, not to this constant bridge.
                return make_error<BigFloat>(MathError::not_implemented);
            } else {
                static_assert(always_false<T>, "eval_node: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

}  // namespace

// --- factories -----------------------------------------------------------------------

auto pi() -> Expr { return Expr::symbol(std::string(name_pi)); }
auto e() -> Expr { return Expr::symbol(std::string(name_e)); }
auto euler_gamma() -> Expr { return Expr::symbol(std::string(name_gamma)); }
auto golden_ratio() -> Expr { return Expr::symbol(std::string(name_phi)); }

// --- recognition ---------------------------------------------------------------------

auto is_named_constant(const Expr& u) -> bool { return named_constant_name(u).has_value(); }

auto named_constant_name(const Expr& u) -> std::optional<std::string_view> {
    auto s = as<SymbolNode>(u.node().value);
    if (!s) {
        return std::nullopt;
    }
    const std::string_view name = (*s)->name;
    if (name == name_pi) {
        return name_pi;
    }
    if (name == name_e) {
        return name_e;
    }
    if (name == name_gamma) {
        return name_gamma;
    }
    if (name == name_phi) {
        return name_phi;
    }
    return std::nullopt;
}

// --- numeric bridge ------------------------------------------------------------------

auto evaluate_constant(const Expr& u, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    // A single named-constant leaf resolves straight to its constants value at the
    // requested precision: the constants provider is already correctly rounded to
    // `prec`, so we skip the guard-bit elevation and avoid a second (double) rounding.
    if (auto name = named_constant_name(u)) {
        return named_constant_value(*name, prec);
    }
    // A compound expression is evaluated at elevated precision then rounded once.
    // Guard the working-precision addition against signed-int64 overflow (a `prec`
    // near INT64_MAX would otherwise wrap — matching the module's overflow discipline).
    if (prec > std::numeric_limits<std::int64_t>::max() - guard_bits) {
        return make_error<BigFloat>(MathError::overflow);
    }
    const std::int64_t work = prec + guard_bits;  // elevated working precision
    auto value = eval_node(u, work);
    if (!value) {
        return value;
    }
    return value->with_precision(prec);  // round once to the requested precision
}

auto evaluate_constant_double(const Expr& u) -> Result<double> {
    // 96 bits (~29 decimal digits) comfortably exceeds a double's 53-bit mantissa.
    auto value = evaluate_constant(u, 96);
    if (!value) {
        return make_error<double>(value.error());
    }
    return value->to_double();
}

}  // namespace nimblecas
