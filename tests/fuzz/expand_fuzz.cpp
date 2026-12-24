// Fuzz tests for nimblecas.expand (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Expansion must not change a value, and its result must be a sum of monomials. The modular
// forms are checked at points that satisfy the relations: r = 5 where r^2 = x^2 + y^2 and
// (x, y) = (3k, 4k).

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.expand;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto point(std::int64_t n) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(3));
}

auto same_value(const Expr& u, const Result<Expr>& v, const BigRational& x, const BigRational& y)
    -> fuzz::Verdict {
    const auto before = fuzz::exact_value(u, x, y);
    if (!v) {
        return holds(!before || v == std::unexpected(MathError::overflow),
                     std::format("refused a defined expression: {}", to_string_view(v.error())));
    }
    if (!before) {
        return fuzz::skip();
    }
    const auto after = fuzz::exact_value(*v, x, y);
    return holds(after && *after == *before,
                 std::format("{} became {}", u.to_string(), v->to_string()));
}

auto preserves_value(const Expr& u, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    return same_value(u, expand(u), point(i), point(j));
}

// (c x + d)^n with d = 0 or 1: every coefficient can be written, so nothing may be refused.
auto linear_power(std::int64_t c, bool one, std::int64_t n, std::int64_t i) -> fuzz::Verdict {
    const Expr monomial = Expr::product({Expr::integer(c), Expr::symbol("x")});
    const Expr u = Expr::power(one ? Expr::sum({monomial, Expr::integer(1)}) : monomial, Expr::integer(n));
    const auto v = expand(u);
    return v ? same_value(u, v, point(i), point(0)) : fuzz::Verdict{std::format("refused {}", u.to_string())};
}

auto positive_integer(const Expr& e) -> std::optional<std::int64_t> {
    if (!std::holds_alternative<ConstantNode>(e.node().value)) {
        return std::nullopt;
    }
    const auto& c = std::get<ConstantNode>(e.node().value);
    if (!std::holds_alternative<std::int64_t>(c.value)) {
        return std::nullopt;
    }
    const auto i = std::get<std::int64_t>(c.value);
    return i >= 0 ? std::optional{i} : std::nullopt;
}

// No product has a sum among its factors, and no sum or product is raised to a small whole
// power: every term is a monomial in the symbols and the opaque parts.
auto distributed(const Expr& e) -> bool {
    return std::visit(
        [](const auto& n) -> bool {
            if constexpr (requires { n.terms; }) {
                return std::ranges::all_of(n.terms, distributed);
            } else if constexpr (requires { n.factors; }) {
                return std::ranges::all_of(n.factors, [](const Expr& f) {
                    return !std::holds_alternative<AddNode>(f.node().value) && distributed(f);
                });
            } else if constexpr (requires { n.args; }) {
                return std::ranges::all_of(n.args, distributed);
            } else if constexpr (requires { n.base; n.exponent; }) {
                const auto k = positive_integer(n.exponent);
                const bool compound = std::holds_alternative<AddNode>(n.base.node().value) ||
                                      std::holds_alternative<MulNode>(n.base.node().value);
                // Above 64 a power is documented to stay as it is.
                return !(compound && k && *k >= 1 && *k <= 64) && distributed(n.base) &&
                       distributed(n.exponent);
            } else {
                return true;
            }
        },
        e.node().value);
}

auto fully_expanded(const Expr& u) -> fuzz::Verdict {
    const auto v = expand(u);
    if (!v) {
        return fuzz::skip();
    }
    const auto again = expand(*v);
    if (!distributed(*v)) {
        return std::format("{} is left as {}", u.to_string(), v->to_string());
    }
    return holds(again && *again == *v, "expanding again changes it");
}

// Sums, products and whole powers of x, y, r and small constants.
auto draw(fuzz::Source& s, int depth, std::span<const Expr> leaves, std::int64_t top) -> Expr {
    const auto child = [&] { return draw(s, depth - 1, leaves, top); };
    if (depth <= 0 || s.chance(0.25)) {
        return leaves.subspan(s.below(leaves.size()), 1).front();
    }
    const auto kind = s.below(3);
    if (kind == 2) {
        const auto k = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(top) + 3)) - 2;
        return Expr::power(child(), Expr::integer(k));
    }
    auto a = child();
    auto b = child();
    return kind == 0 ? Expr::sum({std::move(a), std::move(b)})
                     : Expr::product({std::move(a), std::move(b)});
}

auto polynomials(std::vector<Expr> leaves, std::int64_t top) -> fuzz::Domain<Expr> {
    auto domain = fuzz::expressions(3);  // for its way of shrinking
    domain.draw = [=](fuzz::Source& s) { return draw(s, 3, leaves, top); };
    return domain;
}

auto radicand() -> Expr {
    const auto square = [](const std::string& name) {
        return Expr::power(Expr::symbol(name), Expr::integer(2));
    };
    return Expr::sum({square("x"), square("y")});
}

auto relations() -> std::vector<SquareRelation> {
    return {SquareRelation{.symbol = "r", .square = radicand()}};
}

// r is bound to 5k by substituting it, since x and y are 3k and 4k.
auto at_the_triple(const Expr& u, std::int64_t k) -> std::optional<BigRational> {
    const auto bound = substitute(u, Expr::symbol("r"), Expr::integer(5 * k));
    return fuzz::exact_value(bound, BigRational::from_int(3 * k), BigRational::from_int(4 * k));
}

auto degree_in_r_is_reduced(const Expr& e) -> bool {
    if (std::holds_alternative<PowerNode>(e.node().value)) {
        const auto& p = std::get<PowerNode>(e.node().value);
        const auto k = positive_integer(p.exponent);
        if (p.base == Expr::symbol("r") && k && *k >= 2) {
            return false;
        }
    }
    return std::visit(
        [](const auto& n) -> bool {
            if constexpr (requires { n.terms; }) {
                return std::ranges::all_of(n.terms, degree_in_r_is_reduced);
            } else if constexpr (requires { n.factors; }) {
                return std::ranges::all_of(n.factors, degree_in_r_is_reduced);
            } else {
                return true;
            }
        },
        e.node().value);
}

auto modulo(const Expr& u, std::int64_t k) -> fuzz::Verdict {
    const auto given = relations();
    const auto v = expand_modulo(u, given);
    const auto before = at_the_triple(u, k);
    if (!v) {
        return holds(!before || v == std::unexpected(MathError::overflow), "refused a defined expression");
    }
    if (!degree_in_r_is_reduced(*v)) {
        return std::format("r^2 is left in {}", v->to_string());
    }
    if (!before) {
        return fuzz::skip();
    }
    const auto after = at_the_triple(*v, k);
    return holds(after && *after == *before,
                 std::format("{} became {}", u.to_string(), v->to_string()));
}

// u - expand(u) + (r^2 - x^2 - y^2) w is zero by construction, and adding 1 makes it non-zero.
auto zero_test(const Expr& u, const Expr& w) -> fuzz::Verdict {
    const auto v = expand(u);
    if (!v) {
        return fuzz::skip();
    }
    const auto r2 = Expr::power(Expr::symbol("r"), Expr::integer(2));
    const auto relation = Expr::sum({r2, Expr::product({Expr::integer(-1), radicand()})});
    const auto zero = Expr::sum({u, Expr::product({Expr::integer(-1), *v}),
                                 Expr::product({relation, w})});
    const auto given = relations();
    const auto yes = is_zero_modulo(zero, given);
    const auto no = is_zero_modulo(Expr::sum({zero, Expr::integer(1)}), given);
    if (yes && !*yes) {
        return std::format("{} is zero", zero.to_string());
    }
    return holds(!(no && *no), "called a non-zero expression zero");
}

// Whatever is_zero_modulo calls zero vanishes at every point of the variety.
auto zero_is_zero(const Expr& u, std::int64_t k) -> fuzz::Verdict {
    const auto given = relations();
    const auto yes = is_zero_modulo(u, given);
    if (!yes || !*yes) {
        return fuzz::skip();
    }
    const auto value = at_the_triple(u, k);
    return holds(!value || value->is_zero(), "a non-zero expression was called zero");
}

auto radicals(const Expr& u, std::int64_t half, std::int64_t k) -> fuzz::Verdict {
    const auto root = Expr::power(radicand(), *Expr::rational(half, 2));
    const auto v = substitute_radical(Expr::sum({u, Expr::product({u, root})}), radicand(), "r");
    const auto value = at_the_triple(u, k);
    if (!value) {
        return fuzz::skip();
    }
    // sqrt(x^2 + y^2) = 5k for k > 0.
    const auto factor = BigRational::from_int(5 * k).pow(half);
    const auto after = at_the_triple(v, k);
    return holds(factor && after && *after == value->add(value->multiply(*factor)),
                 std::format("became {}", v.to_string()));
}

// A relation must name each symbol once, with a square free of every relation symbol.
auto bad_relations(const Expr& square) -> fuzz::Verdict {
    const std::vector<SquareRelation> given{{.symbol = "x", .square = square}};
    const std::vector<SquareRelation> twice{{.symbol = "r", .square = Expr::integer(2)},
                                            {.symbol = "r", .square = Expr::integer(3)}};
    const auto v = expand_modulo(Expr::symbol("x"), given);
    const bool refused = !v && v == std::unexpected(MathError::domain_error);
    return holds(refused == !free_of(square, Expr::symbol("x")) &&
                     !expand_modulo(square, twice),
                 "a relation was wrongly accepted or refused");
}

}  // namespace

auto main() -> int {
    const auto x = Expr::symbol("x");
    const auto y = Expr::symbol("y");
    const auto r = Expr::symbol("r");
    const auto integer = [](std::int64_t n) { return Expr::integer(n); };
    const auto whole = polynomials(
        {x, x, y, integer(-1), integer(1), integer(2), *Expr::rational(1, 2),
         Expr::apply("sin", {x})},
        4);
    const auto with_root = polynomials({x, y, r, r, integer(-1), integer(1), integer(2)}, 4);
    const auto huge = polynomials(
        {x, integer(std::numeric_limits<std::int64_t>::max()), integer(3037000500)}, 64);
    const auto any = fuzz::mixed(whole, fuzz::expressions(3), 0.3);
    const auto p = fuzz::integers(-6, 6);
    const auto k = fuzz::integers(1, 4);
    return fuzz::Suite("fuzz: nimblecas.expand", 1000)
        .function("expand", expand, any)
        .function("expand_modulo",
                  [](const Expr& u) { return expand_modulo(u, relations()); }, with_root)
        .function("is_zero_modulo",
                  [](const Expr& u) { return is_zero_modulo(u, relations()); }, with_root)
        .function("substitute_radical",
                  [](const Expr& u) { return substitute_radical(u, radicand(), "r"); }, any)
        .law("preserves_value", preserves_value, any, p, p)
        .law("preserves_value_wide", preserves_value, huge, p, p)
        .law("linear_power", linear_power, fuzz::integers(-10'000'000'000, 10'000'000'000),
             fuzz::one_of(std::vector{true, false}), fuzz::integers(0, 30), fuzz::integers(-4, 4))
        .law("fully_expanded", fully_expanded, any)
        .law("expand_modulo", modulo, with_root, k)
        .law("is_zero_modulo", zero_test, with_root, whole)
        .law("zero_is_zero", zero_is_zero, with_root, k)
        .law("substitute_radical", radicals, whole, fuzz::integers(-3, 4), k)
        .law("bad_relations", bad_relations, whole)
        .run();
}
