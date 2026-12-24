// Implementation of nimblecas.fuzz_exact.values.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.values;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;

namespace nimblecas::fuzz {
namespace {

[[nodiscard]] auto moderate(const BigRational& v) -> bool {
    static const BigInt limit = BigInt::from_u64(10).pow(400);
    return v.numerator().abs() < limit && v.denominator() < limit;
}

// Squaring and multiplying, giving up as soon as a factor grows too large. Every factor met is
// no larger than the power itself, so (x^a)^b and x^(a b) have a value together.
[[nodiscard]] auto raised(const BigRational& base, const BigRational& exponent)
    -> std::optional<BigRational> {
    std::int64_t n = 0;
    const std::string text = exponent.numerator().to_string();
    const auto read = parse_number(text, n);
    if (!exponent.is_integer() || read.ec != std::errc{}) {
        return std::nullopt;
    }
    if (base.is_zero()) {
        return n > 0 ? std::optional{BigRational{}} : std::nullopt;
    }
    BigRational square = n < 0 ? *base.reciprocal() : base;
    BigRational out = BigRational::from_int(1);
    for (std::uint64_t e = n < 0 ? 0ULL - static_cast<std::uint64_t>(n)
                                 : static_cast<std::uint64_t>(n);
         e > 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            out = out.multiply(square);
        }
        if (e > 1) {
            square = square.multiply(square);
        }
        if (!moderate(out) || !moderate(square)) {
            return std::nullopt;
        }
    }
    return out;
}

}  // namespace

auto exact_value(const Expr& e, const std::function<std::optional<BigRational>(const std::string&)>& value_of)
    -> std::optional<BigRational> {
    const auto value = std::visit(
        [&](const auto& n) -> std::optional<BigRational> {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, SymbolNode>) {
                return value_of(n.name);
            } else if constexpr (std::same_as<Node, ConstantNode>) {
                if (const auto i = as<std::int64_t>(n.value)) {
                    return BigRational::from_int(**i);
                }
                if (const auto r = as<std::pair<std::int64_t, std::int64_t>>(n.value)) {
                    const auto q = BigRational::make(BigInt::from_i64((*r)->first),
                                                     BigInt::from_i64((*r)->second));
                    return q ? std::optional{*q} : std::nullopt;
                }
                return std::nullopt;  // a double is not exact
            } else if constexpr (std::same_as<Node, AddNode> || std::same_as<Node, MulNode>) {
                constexpr bool sum = std::same_as<Node, AddNode>;
                const auto& operands = [&]() -> const std::vector<Expr>& {
                    if constexpr (sum) {
                        return n.terms;
                    } else {
                        return n.factors;
                    }
                }();
                auto out = BigRational::from_int(sum ? 0 : 1);
                for (const Expr& operand : operands) {
                    const auto v = exact_value(operand, value_of);
                    if (!v) {
                        return std::nullopt;
                    }
                    out = sum ? out.add(*v) : out.multiply(*v);
                    if (!moderate(out)) {
                        return std::nullopt;
                    }
                }
                return out;
            } else if constexpr (std::same_as<Node, PowerNode>) {
                const auto base = exact_value(n.base, value_of);
                const auto exponent = exact_value(n.exponent, value_of);
                return base && exponent ? raised(*base, *exponent) : std::nullopt;
            } else {
                auto out = BigRational::from_int(
                    static_cast<std::int64_t>(std::hash<std::string>{}(n.name) % 97) + 2);
                for (const Expr& operand : n.args) {
                    const auto v = exact_value(operand, value_of);
                    if (!v) {
                        return std::nullopt;
                    }
                    const auto bottom = v->multiply(*v).add(BigRational::from_int(1));
                    out = *v->add(out).divide(bottom);
                }
                return out;
            }
        },
        e.node().value);
    return value && moderate(*value) ? value : std::nullopt;
}

auto exact_value(const Expr& e, const BigRational& x, const BigRational& y)
    -> std::optional<BigRational> {
    return exact_value(e, [&](const std::string& name) {
        return name == "x" ? std::optional{x} : name == "y" ? std::optional{y} : std::nullopt;
    });
}

}  // namespace nimblecas::fuzz
