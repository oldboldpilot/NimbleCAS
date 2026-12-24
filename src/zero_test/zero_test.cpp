// The implementation of nimblecas.zero_test.
// @author Olumuyiwa Oluwasanmi

module nimblecas.zero_test;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.square_roots;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.rewrite;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

// A rational constant value, if e is one (a double is not exact).
[[nodiscard]] auto rational_value(const Expr& e) -> std::optional<BigRational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return BigRational::from_int(v->get());
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return BigRational::make(BigInt::from_i64(r->get().first), BigInt::from_i64(r->get().second)).value_or(BigRational{});
    }
    return std::nullopt;
}

// The rational numeric factor of a single term (the product of its constant factors, or the term
// itself when it is a constant, or 1 otherwise).
[[nodiscard]] auto term_coefficient(const Expr& t) -> BigRational {
    if (const auto value = rational_value(t)) {
        return *value;
    }
    if (const auto mul = get_ref<MulNode>(t.node().value)) {
        BigRational product = BigRational::from_int(1);
        for (const Expr& factor : mul->get().factors) {
            if (const auto value = rational_value(factor)) {
                product = product.multiply(*value);
            }
        }
        return product;
    }
    return BigRational::from_int(1);
}

// gcd of two non-negative rationals a/b, c/d = gcd(a,c) / lcm(b,d).
[[nodiscard]] auto rational_gcd(const BigRational& a, const BigRational& b) -> BigRational {
    if (a.is_zero()) {
        return b;
    }
    if (b.is_zero()) {
        return a;
    }
    const BigInt num = BigInt::gcd(a.numerator().abs(), b.numerator().abs());
    const BigInt common = BigInt::gcd(a.denominator(), b.denominator());
    const BigInt den = a.denominator().divide(common).value_or(a.denominator()).multiply(b.denominator());  // lcm
    return BigRational::make(num, den).value_or(BigRational::from_int(1));
}

// The positive rational content of e: the gcd of its additive terms' numeric factors. 1 when e has no
// rational scale to pull (a single symbol, a function, etc.).
[[nodiscard]] auto rational_content(const Expr& e) -> BigRational {
    const auto terms = [&] {
        const auto add = get_ref<AddNode>(e.node().value);
        return add ? add->get().terms : std::vector<Expr>{e};
    }();
    BigRational content;  // zero
    for (const Expr& t : terms) {
        content = rational_gcd(content, term_coefficient(t));
    }
    return content.sign() < 0 ? content.negate() : content;
}

[[nodiscard]] auto number_expr(const BigRational& r) -> Expr { return exact_expr(r).value_or(Expr::integer(0)); }

// sqrt(radicand) canonicalised: pull the rational content c out, sqrt(c*prim) = sqrt(c) * sqrt(prim),
// and reduce sqrt(c) (a square root of a rational) by square_root_form, so proportional radicands share
// the primitive sqrt(prim). Returns nothing when there is nothing to pull (content 0 or 1).
[[nodiscard]] auto canonical_sqrt(const Expr& radicand) -> std::optional<Expr> {
    const BigRational content = rational_content(radicand);
    if (content.is_zero()) {
        return Expr::integer(0);  // sqrt(0) == 0
    }
    if (content == BigRational::from_int(1)) {
        return std::nullopt;  // already primitive
    }
    const auto inverse = content.reciprocal();
    if (!inverse) {
        return std::nullopt;
    }
    const auto primitive = simplify(Expr::product({radicand, number_expr(*inverse)}));  // radicand / content
    if (!primitive) {
        return std::nullopt;
    }
    const auto root_c = square_root_form(Expr::apply("sqrt", {number_expr(content)}));  // coeff * sqrt(squarefree)
    if (!root_c) {
        return std::nullopt;
    }
    if (primitive->is_equivalent_to(Expr::integer(1))) {
        return *root_c;  // the radicand was a pure rational square-root number; no sqrt(1) atom
    }
    return Expr::product({*root_c, Expr::apply("sqrt", {*primitive})});
}

}  // namespace

auto canonical_radicals(const Expr& e) -> Expr {
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            const auto each = [](const std::vector<Expr>& items) {
                std::vector<Expr> out;
                out.reserve(items.size());
                for (const Expr& item : items) {
                    out.push_back(canonical_radicals(item));
                }
                return out;
            };
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return e;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return Expr::sum(each(n.terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return Expr::product(each(n.factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const Expr base = canonical_radicals(n.base);
                const auto half = Expr::rational(1, 2);
                if (half && n.exponent.is_equivalent_to(*half)) {
                    if (const auto pulled = canonical_sqrt(base)) {
                        return *pulled;
                    }
                }
                return Expr::power(base, canonical_radicals(n.exponent));
            } else {  // FunctionNode
                if (n.name == "sqrt" && n.args.size() == 1) {
                    const Expr arg = canonical_radicals(n.args.front());
                    if (const auto pulled = canonical_sqrt(arg)) {
                        return *pulled;
                    }
                    return Expr::apply("sqrt", {arg});
                }
                return Expr::apply(n.name, each(n.args));
            }
        },
        e.node().value);
}

namespace {

// The free symbols of e (excluding the constants pi, e, i), for sampling.
auto free_symbols(const Expr& e, std::set<std::string>& out) -> void {
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                if (n.name != "pi" && n.name != "e" && n.name != "i") {
                    out.insert(n.name);
                }
            } else if constexpr (std::is_same_v<T, AddNode>) {
                for (const Expr& t : n.terms) {
                    free_symbols(t, out);
                }
            } else if constexpr (std::is_same_v<T, MulNode>) {
                for (const Expr& f : n.factors) {
                    free_symbols(f, out);
                }
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                free_symbols(n.base, out);
                free_symbols(n.exponent, out);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                for (const Expr& a : n.args) {
                    free_symbols(a, out);
                }
            }
        },
        e.node().value);
}

// A rigorous enclosure of e at one sample assignment that excludes 0, as (value, radius), or nothing.
// Several points are tried; the first that both evaluates and separates from 0 is returned, else the
// tightest evaluated enclosure is returned for evidence (even if it contains 0).
[[nodiscard]] auto sample_enclosure(const Expr& e) -> std::optional<Enclosure> {
    static constexpr std::array<double, 8> values{0.3137, 0.7071, 1.2345, 1.8312, 2.6457, 0.5772, 3.3019, 0.4142};
    std::set<std::string> names;
    free_symbols(e, names);
    std::optional<Enclosure> evidence;
    for (std::size_t point = 0; point < values.size(); ++point) {
        Bindings bindings;
        std::size_t next = point;
        for (const std::string& name : names) {
            bindings.emplace(name, values.at(next % values.size()));
            next += 3;
        }
        const auto enclosed = enclose(e, bindings);
        if (!enclosed) {
            continue;
        }
        if (std::abs(enclosed->value) > enclosed->radius) {
            return *enclosed;  // separated from 0: a proof of nonzero
        }
        if (!evidence || enclosed->radius < evidence->radius) {
            evidence = *enclosed;
        }
    }
    return evidence;
}

}  // namespace

auto to_string_view(ZeroVerdict v) -> std::string_view {
    switch (v) {
        case ZeroVerdict::zero:      return "zero";
        case ZeroVerdict::nonzero:   return "nonzero";
        case ZeroVerdict::undecided: return "undecided";
    }
    return "undecided";
}

auto decide_zero(const Expr& e) -> Result<ZeroDecision> {
    // Fold integer multiple and sum angles to functions of a bare argument (cos(2x) -> cos^2 - sin^2),
    // so a multiple-angle identity becomes one the normal form decides; then canonicalise the radicals.
    const Expr folded = expand_trig(e).value_or(e);
    const Expr canon = canonical_radicals(folded);
    // A number built only from rational square roots decides exactly.
    if (is_square_root_number(canon)) {
        if (const auto form = square_root_form(canon)) {
            if (form->is_equivalent_to(Expr::integer(0))) {
                return ZeroDecision{.verdict = ZeroVerdict::zero, .proved = true};
            }
            return ZeroDecision{.verdict = ZeroVerdict::nonzero, .proved = true};  // a nonzero exact real
        }
    }
    // The exact normal-form tower.
    return prove_zero(canon).transform([&](Proof p) {
        if (p == Proof::yes) {
            return ZeroDecision{.verdict = ZeroVerdict::zero, .proved = true};
        }
        const auto sample = sample_enclosure(canon);
        const bool separated = sample && std::abs(sample->value) > sample->radius;
        const ZeroVerdict verdict = (p == Proof::no || separated) ? ZeroVerdict::nonzero : ZeroVerdict::undecided;
        return ZeroDecision{.verdict = verdict,
                            .proved = verdict == ZeroVerdict::nonzero,
                            .sample_value = sample ? sample->value : 0.0,
                            .sample_radius = sample ? sample->radius : 0.0};
    });
}

auto is_zero_proved(const Expr& e) -> bool {
    return decide_zero(e).transform([](const ZeroDecision& d) { return d.verdict == ZeroVerdict::zero; }).value_or(false);
}

}  // namespace nimblecas
