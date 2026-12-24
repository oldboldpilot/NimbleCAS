// Implementation of nimblecas.library.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.symbolic;

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.library.bigrational;

namespace nimblecas {

auto as_expression(const Value& value) -> std::optional<Expr> {
    if (const auto e = value.get<Expr>()) {
        return e;
    }
    if (const auto x = value.get<double>()) {
        return Expr::real(*x);
    }
    const auto exact = exact_number(value);
    if (!exact) {
        return std::nullopt;
    }
    const auto num = Conversion<std::int64_t>::from(Conversion<BigInt>::to(exact->numerator()));
    const auto den = Conversion<std::int64_t>::from(Conversion<BigInt>::to(exact->denominator()));
    if (!num || !den) {
        return std::nullopt;
    }
    if (*den == 1) {
        return Expr::integer(*num);
    }
    const auto out = Expr::rational(*num, *den);
    return out ? std::optional{*out} : std::nullopt;
}

auto Conversion<Expr>::to(const Expr& x) -> Value {
    if (!std::holds_alternative<ConstantNode>(x.node().value)) {
        return Value{x};
    }
    return std::visit(
        []<class T>(const T& c) -> Value {
            if constexpr (std::same_as<T, double>) {
                return Value{c};
            } else if constexpr (std::same_as<T, std::int64_t>) {
                return Conversion<std::int64_t>::to(c);
            } else {
                const auto q = BigRational::make(BigInt::from_i64(c.first), BigInt::from_i64(c.second));
                return q ? to_value(*q) : Value{};
            }
        },
        std::get<ConstantNode>(x.node().value).value);
}

}  // namespace nimblecas
