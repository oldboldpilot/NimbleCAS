// Fuzz tests for nimblecas.diff (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is forward-mode differentiation in floating point, written here: each node
// carries its value and its derivative. The symbolic derivative must evaluate to the same number.

import std;
import nimblecas.core;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

struct Dual {
    double value;
    double slope;
    double size;  // the largest magnitude met on the way, which bounds the rounding
};

auto dual(double value, double slope, double size) -> std::optional<Dual> {
    if (!std::isfinite(value) || !std::isfinite(slope)) {
        return std::nullopt;
    }
    return Dual{value, slope, std::max({size, std::abs(value), std::abs(slope)})};
}

// f(u) and f'(u) for every function diff has a rule for and evalnum can evaluate.
auto elementary(std::string_view name, double u) -> std::optional<std::pair<double, double>> {
    using P = std::pair<double, double>;
    const double q = std::sqrt(std::abs(1.0 - u * u));
    if (name == "sin") return P{std::sin(u), std::cos(u)};
    if (name == "cos") return P{std::cos(u), -std::sin(u)};
    if (name == "tan") return P{std::tan(u), 1.0 / (std::cos(u) * std::cos(u))};
    if (name == "cot") return P{1.0 / std::tan(u), -1.0 / (std::sin(u) * std::sin(u))};
    if (name == "sec") return P{1.0 / std::cos(u), std::sin(u) / (std::cos(u) * std::cos(u))};
    if (name == "csc") return P{1.0 / std::sin(u), -std::cos(u) / (std::sin(u) * std::sin(u))};
    if (name == "asin") return P{std::asin(u), 1.0 / q};
    if (name == "acos") return P{std::acos(u), -1.0 / q};
    if (name == "atan") return P{std::atan(u), 1.0 / (1.0 + u * u)};
    if (name == "acot") return P{std::numbers::pi / 2 - std::atan(u), -1.0 / (1.0 + u * u)};
    if (name == "asec") {
        return P{std::acos(1.0 / u), 1.0 / (std::abs(u) * std::sqrt(u * u - 1.0))};
    }
    if (name == "acsc") {
        return P{std::asin(1.0 / u), -1.0 / (std::abs(u) * std::sqrt(u * u - 1.0))};
    }
    if (name == "sinh") return P{std::sinh(u), std::cosh(u)};
    if (name == "cosh") return P{std::cosh(u), std::sinh(u)};
    if (name == "tanh") return P{std::tanh(u), 1.0 / (std::cosh(u) * std::cosh(u))};
    if (name == "coth") return P{1.0 / std::tanh(u), -1.0 / (std::sinh(u) * std::sinh(u))};
    if (name == "sech") return P{1.0 / std::cosh(u), -std::tanh(u) / std::cosh(u)};
    if (name == "csch") return P{1.0 / std::sinh(u), -1.0 / (std::sinh(u) * std::tanh(u))};
    if (name == "asinh") return P{std::asinh(u), 1.0 / std::sqrt(1.0 + u * u)};
    if (name == "acosh") return P{std::acosh(u), 1.0 / std::sqrt(u * u - 1.0)};
    if (name == "atanh") return P{std::atanh(u), 1.0 / (1.0 - u * u)};
    if (name == "acoth") return P{std::atanh(1.0 / u), 1.0 / (1.0 - u * u)};
    if (name == "asech") return P{std::acosh(1.0 / u), -1.0 / (u * q)};
    if (name == "acsch") {
        return P{std::asinh(1.0 / u), -1.0 / (std::abs(u) * std::sqrt(1.0 + u * u))};
    }
    if (name == "exp") return P{std::exp(u), std::exp(u)};
    if (name == "log" || name == "ln") return P{std::log(u), 1.0 / u};
    if (name == "log10") return P{std::log10(u), 1.0 / (u * std::numbers::ln10)};
    if (name == "log2") return P{std::log2(u), 1.0 / (u * std::numbers::ln2)};
    if (name == "sqrt") return P{std::sqrt(u), 0.5 / std::sqrt(u)};
    if (name == "erf") {
        return P{std::erf(u), 2.0 * std::numbers::inv_sqrtpi * std::exp(-u * u)};
    }
    if (name == "erfc") {
        return P{std::erfc(u), -2.0 * std::numbers::inv_sqrtpi * std::exp(-u * u)};
    }
    return std::nullopt;
}

constexpr std::array<std::string_view, 29> kNames{
    "sin",   "cos",   "tan",   "cot",   "sec",   "csc",   "asin",  "acos",  "atan",  "acot",
    "asec",  "acsc",  "sinh",  "cosh",  "tanh",  "coth",  "sech",  "csch",  "asinh", "acosh",
    "atanh", "acoth", "asech", "acsch", "exp",   "ln",    "log10", "sqrt",  "erf"};

auto evaluate(const Expr& e, double x, double y) -> std::optional<Dual> {
    return std::visit(
        [&](const auto& n) -> std::optional<Dual> {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, SymbolNode>) {
                return n.name == "x" ? dual(x, 1.0, 0.0) : dual(y, 0.0, 0.0);
            } else if constexpr (std::same_as<Node, ConstantNode>) {
                const auto v = eval_double(e, "x", x);
                return v ? dual(*v, 0.0, 0.0) : std::nullopt;
            } else if constexpr (std::same_as<Node, AddNode>) {
                std::optional<Dual> out = Dual{0.0, 0.0, 0.0};
                for (const Expr& term : n.terms) {
                    const auto t = evaluate(term, x, y);
                    if (!t || !out) {
                        return std::nullopt;
                    }
                    out = dual(out->value + t->value, out->slope + t->slope,
                               std::max(out->size, t->size));
                }
                return out;
            } else if constexpr (std::same_as<Node, MulNode>) {
                std::optional<Dual> out = Dual{1.0, 0.0, 0.0};
                for (const Expr& factor : n.factors) {
                    const auto f = evaluate(factor, x, y);
                    if (!f || !out) {
                        return std::nullopt;
                    }
                    out = dual(out->value * f->value,
                               out->slope * f->value + out->value * f->slope,
                               std::max(out->size, f->size));
                }
                return out;
            } else if constexpr (std::same_as<Node, PowerNode>) {
                const auto base = evaluate(n.base, x, y);
                const auto exponent = evaluate(n.exponent, x, y);
                if (!base || !exponent) {
                    return std::nullopt;
                }
                const double b = base->value;
                const double k = exponent->value;
                if (b == 0.0 && k <= 0.0) {
                    return std::nullopt;  // 0^0 has no value, as in simplify
                }
                const double value = std::pow(b, k);
                double slope = base->slope == 0.0 ? 0.0 : k * std::pow(b, k - 1.0) * base->slope;
                if (exponent->slope != 0.0) {
                    slope += value * std::log(b) * exponent->slope;
                }
                return dual(value, slope, std::max(base->size, exponent->size));
            } else {
                const auto inner = evaluate(n.args.front(), x, y);
                if (!inner) {
                    return std::nullopt;
                }
                const auto f = elementary(n.name, inner->value);
                if (!f) {
                    return std::nullopt;
                }
                return dual(f->first, f->second * inner->slope, inner->size);
            }
        },
        e.node().value);
}

auto draw(fuzz::Source& s, int depth) -> Expr {
    const auto child = [&] { return draw(s, depth - 1); };
    if (depth <= 0 || s.chance(0.2)) {
        const std::array<Expr, 5> leaves{Expr::symbol("x"), Expr::symbol("x"), Expr::symbol("y"),
                                         Expr::integer(static_cast<std::int64_t>(s.below(7)) - 3),
                                         *Expr::rational(1, 2)};
        return leaves.at(s.below(leaves.size()));
    }
    switch (s.below(5)) {
        case 0: {
            auto a = child();
            return Expr::sum({std::move(a), child()});
        }
        case 1: {
            auto a = child();
            return Expr::product({std::move(a), child()});
        }
        case 2:
            return Expr::power(child(), Expr::integer(static_cast<std::int64_t>(s.below(7)) - 3));
        case 3: {
            auto a = child();
            return Expr::power(std::move(a), child());
        }
        default:
            return Expr::apply(std::string{kNames.at(s.below(kNames.size()))}, {child()});
    }
}

auto trees() -> fuzz::Domain<Expr> {
    auto domain = fuzz::expressions(3);  // for its way of shrinking
    domain.draw = [](fuzz::Source& s) { return draw(s, 3); };
    return domain;
}

// Whether some part of u is zero here: the general rules divide by the base of a power and take
// its logarithm, and may refuse there although u itself has a derivative.
auto has_a_zero_part(const Expr& u, double x, double y) -> bool {
    const auto v = eval_double(u, {{"x", x}, {"y", y}});
    if (v && *v == 0.0) {
        return true;
    }
    return std::visit(
        [&](const auto& n) -> bool {
            const auto any = [&](const std::vector<Expr>& parts) {
                return std::ranges::any_of(
                    parts, [&](const Expr& e) { return has_a_zero_part(e, x, y); });
            };
            if constexpr (requires { n.terms; }) {
                return any(n.terms);
            } else if constexpr (requires { n.factors; }) {
                return any(n.factors);
            } else if constexpr (requires { n.args; }) {
                return any(n.args);
            } else if constexpr (requires { n.base; n.exponent; }) {
                return any({n.base, n.exponent});
            } else {
                return false;
            }
        },
        u.node().value);
}

auto derivative_value(const Expr& u, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    const double x = 0.3 * static_cast<double>(i) + 0.05;
    const double y = 0.3 * static_cast<double>(j) + 0.1;
    const auto expected = evaluate(u, x, y);
    const auto d = differentiate(u, "x");
    if (!d) {
        // ln of a constant 0 and the like have no derivative to give; nor has atanh(x^-2 x^2), which is
        // atanh(1), though the rounded argument may be less than 1.
        const auto exact = simplify(u).and_then([&](const Expr& e) { return eval_double(e, {{"x", x}, {"y", y}}); });
        return expected && exact && std::isfinite(*exact) && !has_a_zero_part(u, x, y) && d.error() != MathError::overflow
                   ? fuzz::Verdict{std::format("refused: {}", to_string_view(d.error()))}
                   : fuzz::skip();
    }
    if (!expected || !(expected->size < 1e5)) {
        return fuzz::skip();
    }
    const auto found = eval_double(*d, {{"x", x}, {"y", y}});
    if (!found) {
        return fuzz::skip();  // the rule divides by u or takes ln u where the reference need not
    }
    const double scale = std::max(1.0, expected->size);
    return std::abs(*found - expected->slope) <= 1e-6 * scale
               ? fuzz::pass()
               : fuzz::Verdict{std::format("d/dx {} = {} gives {} instead of {}", u.to_string(),
                                           d->to_string(), *found, expected->slope)};
}

// Every function with a rule, at arguments inside its domain.
auto table_entry(std::int64_t which, std::int64_t i) -> fuzz::Verdict {
    const auto name = std::string{kNames.at(static_cast<std::size_t>(which))};
    // acosh, asec and acsc need |u| > 1; asin, acos, atanh and asech need |u| < 1.
    const bool outside = name == "acosh" || name == "asec" || name == "acsc" || name == "acoth";
    const auto x = Expr::symbol("x");
    const auto argument = Expr::product({*Expr::rational(outside ? 3 : 1, 7), x});
    const auto u = Expr::apply(name, {argument});
    const double at = (outside ? 2.5 : 0.25) * static_cast<double>(i);
    const auto expected = evaluate(u, at, 0.0);
    const auto d = differentiate(u, "x");
    if (!d) {
        return "refused";
    }
    const auto found = eval_double(*d, "x", at);
    if (!expected) {
        return fuzz::skip();
    }
    return found && std::abs(*found - expected->slope) <=
                        1e-9 * std::max(1.0, std::abs(expected->slope))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("d/dx {} = {}", u.to_string(), d->to_string())};
}

}  // namespace

auto main() -> int {
    const auto p = fuzz::integers(-7, 7);
    return fuzz::Suite("fuzz: nimblecas.diff", 3000)
        .function("differentiate",
                  [](const Expr& u) { return differentiate(u, "x"); }, fuzz::expressions(3))
        .law("differentiate_value", derivative_value, trees(), p, p)
        .law("differentiate_table", table_entry,
             fuzz::integers(0, static_cast<std::int64_t>(kNames.size()) - 1), p)
        .run();
}
