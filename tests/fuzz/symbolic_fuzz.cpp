// Fuzz tests for nimblecas.symbolic (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Trees are compared with a traversal written here, and substitution is checked against exact
// evaluation: substituting r for x and evaluating is evaluating with x bound to the value of r.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto children(const Expr& e) -> std::vector<Expr> {
    return std::visit(
        [](const auto& n) -> std::vector<Expr> {
            if constexpr (requires { n.terms; }) {
                return n.terms;
            } else if constexpr (requires { n.factors; }) {
                return n.factors;
            } else if constexpr (requires { n.args; }) {
                return n.args;
            } else if constexpr (requires { n.base; n.exponent; }) {
                return {n.base, n.exponent};
            } else {
                return {};
            }
        },
        e.node().value);
}

// A copy that shares no node with the original.
auto rebuilt(const Expr& e) -> Expr {
    std::vector<Expr> parts;
    for (const Expr& child : children(e)) {
        parts.push_back(rebuilt(child));
    }
    return std::visit(
        [&](const auto& n) -> Expr {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, SymbolNode>) {
                return Expr::symbol(n.name);
            } else if constexpr (std::same_as<Node, ConstantNode>) {
                if (const auto i = as<std::int64_t>(n.value)) {
                    return Expr::integer(**i);
                }
                if (const auto d = as<double>(n.value)) {
                    return Expr::real(**d);
                }
                const auto r = as<std::pair<std::int64_t, std::int64_t>>(n.value);
                return *Expr::rational((*r)->first, (*r)->second);
            } else if constexpr (std::same_as<Node, AddNode>) {
                return Expr::sum(parts);
            } else if constexpr (std::same_as<Node, MulNode>) {
                return Expr::product(parts);
            } else if constexpr (std::same_as<Node, PowerNode>) {
                return Expr::power(parts.front(), parts.back());
            } else {
                return Expr::apply(n.name, parts);
            }
        },
        e.node().value);
}

auto nodes(const Expr& e) -> std::size_t {
    std::size_t count = 1;
    for (const Expr& child : children(e)) {
        count += nodes(child);
    }
    return count;
}

auto contains(const Expr& u, const Expr& t) -> bool {
    return u.to_string() == t.to_string() ||
           std::ranges::any_of(children(u), [&](const Expr& c) { return contains(c, t); });
}

auto identity(const Expr& u, const Expr& v) -> fuzz::Verdict {
    const auto copy = rebuilt(u);
    if (!copy.is_equivalent_to(u) || !(copy == u) ||
        copy.structural_hash() != u.structural_hash() || hash_value(copy) != hash_value(u) ||
        copy.to_string() != u.to_string() || u.size() != nodes(u)) {
        return "a copy differs";
    }
    // The text of these trees determines them.
    return holds(u.is_equivalent_to(v) == (u.to_string() == v.to_string()),
                 "equality and text disagree");
}

auto builders(const Expr& a, const Expr& b) -> fuzz::Verdict {
    return holds(a.add(b) == Expr::sum({a, b}) && a.mul(b) == Expr::product({a, b}) &&
                     a.pow(b) == Expr::power(a, b) && a.add(b).size() == a.size() + b.size() + 1 &&
                     Expr::apply("f", {a, b}).to_string() ==
                         "f(" + a.to_string() + ", " + b.to_string() + ")",
                 "a builder");
}

auto leaves(std::int64_t n, std::int64_t d, double r) -> fuzz::Verdict {
    if (Expr::integer(n).to_string() != std::format("{}", n) ||
        Expr::real(r).to_string() != std::format("{}", r) || Expr::symbol("x").size() != 1) {
        return "a leaf";
    }
    const auto q = Expr::rational(n, d);
    constexpr auto low = std::numeric_limits<std::int64_t>::min();
    if (d == 0) {
        return holds(!q && q == std::unexpected(MathError::division_by_zero), "a zero denominator");
    }
    if (!q) {
        return holds(q == std::unexpected(MathError::overflow) && (n == low || d == low), "refused");
    }
    const bool constant = std::holds_alternative<ConstantNode>(q->node().value);
    const auto value = fuzz::exact_value(*q, BigRational{}, BigRational{});
    const auto expected = BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
    const auto text = q->to_string();
    return holds(constant && value && *value == *expected &&
                     text == std::format("{}/{}", expected->numerator().to_string(),
                                         expected->denominator().to_string()),
                 "not n/d in lowest terms");
}

auto substitution(const Expr& u, const Expr& t, const Expr& r) -> fuzz::Verdict {
    if (free_of(u, t) == contains(u, t)) {
        return "free_of";
    }
    const auto s = substitute(u, t, r);
    if (free_of(u, t)) {
        return holds(s == u, "changed an expression that is free of the target");
    }
    if (u == t) {
        return holds(s == r, "did not replace the whole");
    }
    return holds(!(t.size() == 1 && r.size() == 1 && !(t == r)) || free_of(s, t),
                 "left an occurrence behind");
}

auto substitution_value(const Expr& u, const Expr& r, std::int64_t x, std::int64_t y)
    -> fuzz::Verdict {
    const auto a = BigRational::from_int(x);
    const auto b = BigRational::from_int(y);
    const auto inner = fuzz::exact_value(r, a, b);
    if (!inner) {
        return fuzz::skip();
    }
    const auto expected = fuzz::exact_value(u, *inner, b);
    const auto found = fuzz::exact_value(substitute(u, Expr::symbol("x"), r), a, b);
    if (!expected) {
        return fuzz::skip();
    }
    return holds(found && *found == *expected, "substitution changed the value");
}

auto parenthesized(const std::string& text, bool needed) -> std::string {
    return needed ? "(" + text + ")" : text;
}

// The printed form, by recursion and written apart from the library.
auto printed(const Expr& e) -> std::string {
    std::vector<std::string> parts;
    for (const Expr& child : children(e)) {
        parts.push_back(printed(child));
    }
    const auto joined = [&parts](std::string_view separator) {
        std::string out;
        for (const auto& part : parts) {
            out += (out.empty() ? std::string{} : std::string{separator}) + part;
        }
        return out;
    };
    return std::visit(
        [&](const auto& n) -> std::string {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, SymbolNode>) {
                return n.name;
            } else if constexpr (std::same_as<Node, ConstantNode>) {
                if (const auto r = as<std::pair<std::int64_t, std::int64_t>>(n.value)) {
                    return std::format("{}/{}", (*r)->first, (*r)->second);
                }
                const auto i = as<std::int64_t>(n.value);
                return i ? std::format("{}", **i) : std::format("{}", **as<double>(n.value));
            } else if constexpr (std::same_as<Node, AddNode>) {
                return "(" + joined(" + ") + ")";
            } else if constexpr (std::same_as<Node, MulNode>) {
                return "(" + joined(" * ") + ")";
            } else if constexpr (std::same_as<Node, PowerNode>) {
                const bool constant = std::holds_alternative<ConstantNode>(n.base.node().value);
                const auto& base = parts.front();
                const bool base_parens = std::holds_alternative<PowerNode>(n.base.node().value) ||
                                         (constant && (base.starts_with('-') || base.contains('/')));
                const bool exponent_parens = std::holds_alternative<ConstantNode>(n.exponent.node().value) &&
                                             parts.back().contains('/');
                return parenthesized(base, base_parens) + "^" + parenthesized(parts.back(), exponent_parens);
            } else {
                return n.name + "(" + joined(", ") + ")";
            }
        },
        e.node().value);
}

auto printed_order(const Expr& a, const Expr& b, const Expr& shared) -> fuzz::Verdict {
    // Pairs that begin alike, so that the order is decided late.
    for (const auto& [u, v] : {std::pair{a, b}, std::pair{Expr::sum({shared, a}), Expr::sum({shared, b})},
                               std::pair{Expr::product({shared, a, b}), Expr::product({rebuilt(shared), a})}}) {
        const auto left = printed(u);
        const auto right = printed(v);
        if (u.to_string() != left || v.to_string() != right) {
            return "the text";
        }
        if (compare_printed(u, v) != left <=> right || compare_printed(v, u) != right <=> left) {
            return "the order of the texts";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto e = fuzz::expressions(3);
    const auto small = fuzz::expressions(1);
    const auto point = fuzz::integers(-5, 5);
    return fuzz::Suite("fuzz: nimblecas.symbolic", 1500)
        .function("free_of", [](const Expr& u, const Expr& t) { return free_of(u, t); }, e, small)
        .function("substitute",
                  [](const Expr& u, const Expr& t, const Expr& r) { return substitute(u, t, r); },
                  e, small, small)
        .function("hash_value", [](const Expr& u) { return hash_value(u); }, e)
        .function("compare_printed", [](const Expr& a, const Expr& b) { return compare_printed(a, b) < 0; }, e, e)
        .law("printed_order", printed_order, e, e, small)
        .law("identity", identity, small, small)
        .law("builders", builders, e, e)
        .law("leaves", leaves, fuzz::coefficients(), fuzz::coefficients(), fuzz::any_real())
        .law("substitution", substitution, e, small, small)
        .law("substitution_value", substitution_value, e, e, point, point)
        .run();
}
