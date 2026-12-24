// Implementation of nimblecas.fuzz_exact.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.symbolic;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.symbolic;

namespace nimblecas::fuzz {

namespace {

[[nodiscard]] auto draw_expression(Source& s, int depth) -> Expr {
    const auto child = [&] { return draw_expression(s, depth - 1); };
    if (depth <= 0 || s.chance(0.25)) {
        switch (s.below(6)) {
            case 0:
            case 1:
                return Expr::symbol("x");
            case 2:
                return Expr::symbol("y");
            case 3:
                return Expr::rational(static_cast<std::int64_t>(s.below(19)) - 9,
                                      static_cast<std::int64_t>(s.below(9)) + 1)
                    .value_or(Expr::integer(0));
            default:
                return Expr::integer(static_cast<std::int64_t>(s.below(13)) - 4);
        }
    }
    switch (s.below(8)) {
        case 0:
        case 1:
        case 2: {
            auto a = child();
            auto b = child();
            return Expr::sum({std::move(a), std::move(b)});
        }
        case 3:
        case 4: {
            auto a = child();
            auto b = child();
            return Expr::product({std::move(a), std::move(b)});
        }
        case 5:
            return Expr::power(child(), Expr::integer(static_cast<std::int64_t>(s.below(6)) - 2));
        case 6:
            return Expr::power(child(), child());
        default: {
            static constexpr std::array<std::string_view, 6> kNames{"sin", "cos",  "exp",
                                                                    "log", "sqrt", "atan"};
            return Expr::apply(std::string{kNames.at(s.below(kNames.size()))}, {child()});
        }
    }
}

// The parts of an expression are simpler than it.
[[nodiscard]] auto parts(const Expr& e) -> std::vector<Expr> {
    std::vector<Expr> out;
    if (e.size() > 1) {
        out = {Expr::integer(0), Expr::integer(1), Expr::symbol("x")};
    }
    std::visit(
        [&](const auto& node) {
            if constexpr (requires { node.terms; }) {
                out.append_range(node.terms);
            } else if constexpr (requires { node.factors; }) {
                out.append_range(node.factors);
            } else if constexpr (requires { node.args; }) {
                out.append_range(node.args);
            } else if constexpr (requires { node.base; node.exponent; }) {
                out.push_back(node.base);
                out.push_back(node.exponent);
            }
        },
        e.node().value);
    return out;
}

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

auto expressions(int depth) -> Domain<Expr> {
    return {.draw = [depth](Source& s) { return draw_expression(s, depth); }, .simpler = parts};
}

}  // namespace nimblecas::fuzz
