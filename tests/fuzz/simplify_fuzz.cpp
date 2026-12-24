// Fuzz tests for nimblecas.simplify (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Simplification must not change a value: where an expression is defined its simplified form is
// defined and equal. Integer powers are checked exactly, other powers in floating point at
// positive points.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.simplify;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto point(std::int64_t n) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(3));
}

auto preserves_value(const Expr& u, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    const auto x = point(i);
    const auto y = point(j);
    const auto before = fuzz::exact_value(u, x, y);
    const auto s = simplify(u);
    if (!s) {
        // A refusal is honest only for an expression that has no value, or for numbers past int64.
        return holds(!before || s == std::unexpected(MathError::overflow),
                     std::format("refused a defined expression: {}", to_string_view(s.error())));
    }
    if (!before) {
        return fuzz::skip();
    }
    const auto after = fuzz::exact_value(*s, x, y);
    return holds(after && *after == *before,
                 std::format("{} became {}", u.to_string(), s->to_string()));
}

auto idempotent(const Expr& u) -> fuzz::Verdict {
    const auto once = simplify(u);
    if (!once) {
        return fuzz::skip();
    }
    const auto twice = simplify(*once);
    return holds(twice && *twice == *once,
                 std::format("{} simplifies again to {}", once->to_string(),
                             twice ? twice->to_string() : "an error"));
}

// Reordering the operands of sums and products does not change the result.
auto reversed(const Expr& u) -> Expr {
    return std::visit(
        [&](const auto& n) -> Expr {
            using Node = std::remove_cvref_t<decltype(n)>;
            const auto turned = [](const std::vector<Expr>& v) {
                std::vector<Expr> out;
                for (const Expr& e : v | std::views::reverse) {
                    out.push_back(reversed(e));
                }
                return out;
            };
            if constexpr (std::same_as<Node, AddNode>) {
                return Expr::sum(turned(n.terms));
            } else if constexpr (std::same_as<Node, MulNode>) {
                return Expr::product(turned(n.factors));
            } else if constexpr (std::same_as<Node, PowerNode>) {
                return Expr::power(reversed(n.base), reversed(n.exponent));
            } else {
                return u;
            }
        },
        u.node().value);
}

auto order_independent(const Expr& u) -> fuzz::Verdict {
    const auto a = simplify(u);
    const auto b = simplify(reversed(u));
    if (!a || !b) {
        return fuzz::skip();
    }
    return holds(*a == *b,
                 std::format("{} and {} for reordered operands", a->to_string(), b->to_string()));
}

// Sums, products and powers over x, y and a few constants, so that like terms and like bases meet.
auto draw_algebraic(fuzz::Source& s, int depth, std::span<const Expr> leaves,
                    std::span<const Expr> exponents) -> Expr {
    const auto pick = [&](std::span<const Expr> from) {
        return from.subspan(s.below(from.size()), 1).front();
    };
    const auto child = [&] { return draw_algebraic(s, depth - 1, leaves, exponents); };
    if (depth <= 0 || s.chance(0.3)) {
        return pick(leaves);
    }
    const auto kind = s.below(3);
    if (kind == 2) {
        return Expr::power(child(), pick(exponents));
    }
    std::vector<Expr> parts;
    for (auto n = 2 + s.below(2); n > 0; --n) {
        parts.push_back(child());
    }
    return kind == 0 ? Expr::sum(std::move(parts)) : Expr::product(std::move(parts));
}

auto algebraic(std::vector<Expr> leaves, std::vector<Expr> exponents) -> fuzz::Domain<Expr> {
    auto domain = fuzz::expressions(3);  // for its way of shrinking
    domain.draw = [=](fuzz::Source& s) { return draw_algebraic(s, 3, leaves, exponents); };
    return domain;
}

auto near(const Expr& u, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    const std::unordered_map<std::string, double> at{{"x", 0.25 * static_cast<double>(i)},
                                                     {"y", 0.25 * static_cast<double>(j)}};
    const auto before = eval_double(u, at);
    const auto s = simplify(u);
    if (!before || !s || !(std::abs(*before) < 1e6)) {
        return fuzz::skip();
    }
    const auto after = eval_double(*s, at);
    return holds(after && std::abs(*after - *before) <=
                              1e-6 * std::max(1.0, std::abs(*before)),
                 std::format("{} became {}", u.to_string(), s->to_string()));
}

// Sums and products of so many operands that the groups are found by a table. Operand i is the
// symbol v mod 30 with the weight v / 30, and the weights of each symbol are added here.
auto many_operands_combine(const std::vector<std::int64_t>& drawn) -> fuzz::Verdict {
    std::map<std::int64_t, std::int64_t> weights;
    std::vector<Expr> terms;
    std::vector<Expr> factors;
    const auto symbol = [](std::int64_t which) { return Expr::symbol(std::format("s{}", which)); };
    for (const std::int64_t v : drawn) {
        const std::int64_t weight = v / 30 - 3;
        const std::int64_t which = v % 30;
        weights[which] += weight;
        terms.push_back(Expr::product({Expr::integer(weight), symbol(which)}));
        factors.push_back(Expr::power(symbol(which), Expr::integer(weight)));
    }
    std::vector<Expr> sum;
    std::vector<Expr> product;
    for (const auto& [which, weight] : weights) {
        if (weight != 0) {
            const Expr w = Expr::integer(weight);
            sum.push_back(weight == 1 ? symbol(which) : Expr::product({w, symbol(which)}));
            product.push_back(weight == 1 ? symbol(which) : Expr::power(symbol(which), w));
        }
    }
    const auto same = [](const Expr& input, const std::vector<Expr>& expected, bool adds) {
        std::vector<std::string> texts;
        const auto found = simplify(input);
        if (!found) {
            return false;
        }
        if (expected.size() < 2) {
            return *found == (expected.empty() ? Expr::integer(adds ? 0 : 1) : expected.front());
        }
        for (const Expr& e : expected) {
            texts.push_back(e.to_string());
        }
        std::ranges::sort(texts);
        std::string joined;
        for (const std::string& t : texts) {
            joined += (joined.empty() ? "(" : adds ? " + " : " * ") + t;
        }
        return found->to_string() == joined + ")";
    };
    return same(Expr::sum(terms), sum, true) && same(Expr::product(factors), product, false)
               ? fuzz::pass()
               : fuzz::Verdict{"operands did not combine"};
}

}  // namespace

auto main() -> int {
    const auto half = [](std::int64_t n) { return *Expr::rational(n, 2); };
    const auto x = Expr::symbol("x");
    const auto y = Expr::symbol("y");
    const auto integer = [](std::int64_t n) { return Expr::integer(n); };
    const auto whole = algebraic({x, x, y, integer(-1), integer(0), integer(1), integer(2),
                                  half(1), half(-3)},
                                 {integer(-2), integer(-1), integer(0), integer(1), integer(2),
                                  integer(3), x});
    const auto fractional = algebraic({x, x, y, integer(2), integer(3), half(1)},
                                      {half(1), half(-1), half(3), integer(-1), integer(2), y});
    // Constants at the ends of int64, where folding must report overflow and not wrap.
    const auto wide = algebraic(
        {x, integer(std::numeric_limits<std::int64_t>::max()),
         integer(std::numeric_limits<std::int64_t>::min()), integer(3037000500), half(3)},
        {integer(-1), integer(1), integer(2), integer(63),
         integer(std::numeric_limits<std::int64_t>::min())});
    const auto any = fuzz::mixed(whole, fuzz::expressions(3), 0.4);
    const auto p = fuzz::integers(-6, 6);
    const auto positive = fuzz::integers(1, 9);
    return fuzz::Suite("fuzz: nimblecas.simplify", 2000)
        .function("simplify", simplify, any)
        .law("preserves_value", preserves_value, any, p, p)
        .law("preserves_value_wide", preserves_value, wide, p, p)
        .law("preserves_value_near", near, fractional, positive, positive)
        .law("idempotent", idempotent, any)
        .law("order_independent", order_independent, any)
        .law("many_operands_combine", many_operands_combine, fuzz::vectors_of(fuzz::integers(0, 209), 0, 90))
        .run();
}
