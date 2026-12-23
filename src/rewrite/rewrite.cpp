// The implementation of nimblecas.rewrite.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rewrite;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.expr_operators;
import nimblecas.mvpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.pfd;
import nimblecas.factor;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

// A literal integer exponent, if e is exactly an integer constant (den 1).
[[nodiscard]] auto integer_value(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return v->get();
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return r->get().second == 1 ? std::optional{r->get().first} : std::nullopt;
    }
    return std::nullopt;
}

// A rational constant, if e is one.
[[nodiscard]] auto rational_value(const Expr& e) -> std::optional<BigRational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return BigRational::from_int(v->get());
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return BigRational::make(BigInt::from_i64(r->get().first), BigInt::from_i64(r->get().second))
            .value_or(BigRational{});
    }
    return std::nullopt;  // a double is not an exact rational
}

// The bridge between an Expr and polynomials in its atoms. An atom is a symbol or an opaque
// subexpression (a function application, or a power with a non-integer or symbolic exponent); equal
// atoms get one variable, so the same opaque value cancels against itself.
class Bridge {
public:
    [[nodiscard]] auto name_of(const Expr& e) -> std::string {
        const auto it = std::ranges::find(atoms_, e);
        if (it != atoms_.end()) {
            return variable_name(static_cast<std::size_t>(it - atoms_.begin()));
        }
        atoms_.push_back(e);
        return variable_name(atoms_.size() - 1);
    }

    // e as (numerator, denominator) polynomials in the atoms. not_implemented for a double or a
    // shape past the multiplication budget.
    [[nodiscard]] auto fraction(const Expr& e) -> Result<std::pair<MvPoly, MvPoly>> {
        return std::visit(
            [&]<typename T>(const T& n) -> Result<std::pair<MvPoly, MvPoly>> {
                if constexpr (std::is_same_v<T, ConstantNode>) {
                    const auto value = rational_value(e);
                    return value ? ok(MvPoly::constant(*value)) : refuse();
                } else if constexpr (std::is_same_v<T, SymbolNode>) {
                    return ok(MvPoly::variable(name_of(e)));
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    auto out = std::pair{MvPoly::zero(), MvPoly::one()};
                    for (const Expr& term : n.terms) {
                        auto part = fraction(term);
                        if (!part) {
                            return part;
                        }
                        auto combined = add(out, *part);
                        if (!combined) {
                            return combined;
                        }
                        out = *std::move(combined);
                    }
                    return out;
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    auto out = std::pair{MvPoly::one(), MvPoly::one()};
                    for (const Expr& factor : n.factors) {
                        auto part = fraction(factor);
                        if (!part) {
                            return part;
                        }
                        auto combined = multiply(out, *part);
                        if (!combined) {
                            return combined;
                        }
                        out = *std::move(combined);
                    }
                    return out;
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    return power(e, n);
                } else {
                    return ok(MvPoly::variable(name_of(e)));  // a function application is an atom
                }
            },
            e.node().value);
    }

    // The reduced fraction, with the gcd divided out and a positive leading denominator.
    [[nodiscard]] auto reduce(std::pair<MvPoly, MvPoly> f) const -> Result<std::pair<MvPoly, MvPoly>> {
        const auto& [num, den] = f;
        if (den.is_zero()) {
            return make_error<std::pair<MvPoly, MvPoly>>(MathError::division_by_zero);
        }
        if (num.is_zero()) {
            return std::pair{MvPoly::zero(), MvPoly::one()};
        }
        // A gcd of 0 is never reached (both nonzero); exact_divide by it is therefore exact.
        return mvgcd(num, den).and_then([&](const MvPoly& g) {
            return zip_results(exact_divide(num, g), exact_divide(den, g));
        }).transform([](std::pair<MvPoly, MvPoly> reduced) {
            if (reduced.second.leading_coeff().sign() < 0) {
                reduced.first = -reduced.first;
                reduced.second = -reduced.second;
            }
            return reduced;
        });
    }

    // A polynomial in the atoms back into an Expr. overflow when a coefficient exceeds an Expr.
    [[nodiscard]] auto to_expr(const MvPoly& p) const -> Result<Expr> {
        if (p.is_zero()) {
            return Expr::integer(0);
        }
        std::vector<Expr> terms;
        for (const MvTerm& term : p.terms()) {
            auto coefficient = exact_expr(term.coeff);
            if (!coefficient) {
                return coefficient;
            }
            std::vector<Expr> factors;
            if (!(*coefficient == Expr::integer(1)) || term.mon.is_one()) {
                factors.push_back(*coefficient);
            }
            for (const auto& [variable, power] : term.mon.powers) {
                const Expr atom = atoms_.at(index_of(variable));
                factors.push_back(power == 1 ? atom
                                             : Expr::power(atom, Expr::integer(static_cast<std::int64_t>(power))));
            }
            terms.push_back(factors.size() == 1 ? factors.front() : Expr::product(std::move(factors)));
        }
        return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
    }

private:
    [[nodiscard]] static auto ok(MvPoly p) -> Result<std::pair<MvPoly, MvPoly>> {
        return std::pair{std::move(p), MvPoly::one()};
    }
    [[nodiscard]] static auto refuse() -> Result<std::pair<MvPoly, MvPoly>> {
        return make_error<std::pair<MvPoly, MvPoly>>(MathError::not_implemented);
    }
    [[nodiscard]] static auto variable_name(std::size_t i) -> std::string {
        return std::format("g{}", i);
    }
    [[nodiscard]] static auto index_of(std::string_view name) -> std::size_t {
        std::size_t out = 0;
        std::ignore = parse_number(name.substr(1), out);
        return out;
    }

    [[nodiscard]] auto add(const std::pair<MvPoly, MvPoly>& a, const std::pair<MvPoly, MvPoly>& b) const
        -> Result<std::pair<MvPoly, MvPoly>> {
        // a.num/a.den + b.num/b.den = (a.num b.den + b.num a.den) / (a.den b.den).
        return zip_results(checked_multiply(a.first, b.second), checked_multiply(b.first, a.second),
                           checked_multiply(a.second, b.second))
            .transform([](const auto& parts) {
                const auto& [an, bn, den] = parts;
                return std::pair{an + bn, den};
            });
    }
    [[nodiscard]] auto multiply(const std::pair<MvPoly, MvPoly>& a, const std::pair<MvPoly, MvPoly>& b) const
        -> Result<std::pair<MvPoly, MvPoly>> {
        return zip_results(checked_multiply(a.first, b.first), checked_multiply(a.second, b.second))
            .transform([](const auto& parts) {
                const auto& [num, den] = parts;
                return std::pair{num, den};
            });
    }

    [[nodiscard]] auto power(const Expr& whole, const PowerNode& n) -> Result<std::pair<MvPoly, MvPoly>> {
        const auto k = integer_value(n.exponent);
        if (!k) {
            return ok(MvPoly::variable(name_of(whole)));  // a non-integer or symbolic power is an atom
        }
        auto base = fraction(n.base);
        if (!base) {
            return base;
        }
        const auto magnitude = static_cast<std::size_t>(*k < 0 ? -*k : *k);
        auto top = checked_pow(*k < 0 ? base->second : base->first, magnitude);
        auto bottom = checked_pow(*k < 0 ? base->first : base->second, magnitude);
        return zip_results(std::move(top), std::move(bottom)).transform([](auto parts) {
            auto& [t, b] = parts;
            return std::pair{std::move(t), std::move(b)};
        });
    }

    std::vector<Expr> atoms_;
};

}  // namespace

auto rational_form(const Expr& e) -> Result<RationalForm> {
    Bridge bridge;
    return bridge.fraction(e)
        .and_then([&](std::pair<MvPoly, MvPoly> f) { return bridge.reduce(std::move(f)); })
        .and_then([&](const std::pair<MvPoly, MvPoly>& f) {
            return zip_results(bridge.to_expr(f.first), bridge.to_expr(f.second));
        })
        .and_then([](const auto& parts) {
            return zip_results(simplify(std::get<0>(parts)), simplify(std::get<1>(parts)));
        })
        .transform([](const auto& parts) {
            return RationalForm{.numerator = std::get<0>(parts), .denominator = std::get<1>(parts)};
        });
}

auto together(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) {
        return f.denominator == Expr::integer(1)
                   ? f.numerator
                   : Expr::product({f.numerator, Expr::power(f.denominator, Expr::integer(-1))});
    });
}

auto cancel(const Expr& e) -> Result<Expr> { return together(e); }

auto numerator(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) { return f.numerator; });
}
auto denominator(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) { return f.denominator; });
}

namespace {

// A RationalPoly in var, if e is a polynomial in var whose coefficients are rational numbers.
[[nodiscard]] auto rational_poly_in(const Expr& e, std::string_view var) -> Result<RationalPoly> {
    const std::array variables{std::string{var}};
    return polynomial_terms(e, variables).and_then([](const PolynomialTerms& terms) -> Result<RationalPoly> {
        std::vector<Rational> coeffs;
        for (const auto& [exponents, coefficient] : terms) {
            const auto value = rational_value(coefficient);
            if (!value) {
                return make_error<RationalPoly>(MathError::not_implemented);  // a non-numeric coefficient
            }
            const auto num = value->numerator().to_i64();
            const auto den = value->denominator().to_i64();
            if (!num || !den) {
                return make_error<RationalPoly>(MathError::overflow);
            }
            const std::size_t degree = exponents.front();
            if (coeffs.size() <= degree) {
                coeffs.resize(degree + 1, Rational::from_int(0));
            }
            const auto made = Rational::make(*num, *den);
            if (!made) {
                return make_error<RationalPoly>(MathError::overflow);
            }
            coeffs.at(degree) = *made;
        }
        return RationalPoly::from_coeffs(std::move(coeffs));
    });
}

[[nodiscard]] auto rational_to_expr(const Rational& r) -> Expr {
    if (r.denominator() == 1) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator()).value_or(Expr::integer(0));
}

// A RationalPoly rebuilt as an Expr in var (rational coefficients kept exact).
[[nodiscard]] auto ratpoly_to_expr(const RationalPoly& p, std::string_view var) -> Expr {
    if (p.is_zero()) {
        return Expr::integer(0);
    }
    const Expr x = Expr::symbol(std::string{var});
    std::vector<Expr> terms;
    const auto coeffs = p.coefficients();
    for (std::size_t i = 0; i < coeffs.size(); ++i) {
        if (coeffs[i].is_zero()) {
            continue;
        }
        const Expr c = rational_to_expr(coeffs[i]);
        if (i == 0) {
            terms.push_back(c);
        } else {
            const Expr monomial = i == 1 ? x : Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)));
            terms.push_back(c == Expr::integer(1) ? monomial : Expr::product({c, monomial}));
        }
    }
    return terms.empty() ? Expr::integer(0) : terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

}  // namespace

auto apart(const Expr& e, std::string_view var) -> Result<Expr> {
    return rational_form(e).and_then([&](const RationalForm& f) {
        return zip_results(rational_poly_in(f.numerator, var), rational_poly_in(f.denominator, var));
    }).and_then([&](const auto& parts) {
        return partial_fractions(std::get<0>(parts), std::get<1>(parts));
    }).transform([&](const PartialFraction& pf) {
        std::vector<Expr> out;
        if (!pf.polynomial_part.is_zero()) {
            out.push_back(ratpoly_to_expr(pf.polynomial_part, var));
        }
        for (const PartialFractionTerm& term : pf.terms) {
            const Expr top = ratpoly_to_expr(term.numerator, var);
            const Expr base = ratpoly_to_expr(term.factor, var);
            out.push_back(Expr::product(
                {top, Expr::power(base, Expr::integer(-term.power))}));
        }
        return out.empty() ? Expr::integer(0) : out.size() == 1 ? out.front() : Expr::sum(std::move(out));
    });
}

namespace {

// e as a polynomial over its atoms (denominator folded in when it is a nonzero constant).
[[nodiscard]] auto polynomial_over_atoms(const Expr& e, Bridge& bridge) -> Result<MvPoly> {
    return bridge.fraction(e).and_then([](const std::pair<MvPoly, MvPoly>& f) -> Result<MvPoly> {
        if (!f.second.is_constant() || f.second.is_zero()) {
            return make_error<MvPoly>(MathError::not_implemented);  // a genuine denominator
        }
        const auto inverse = f.second.constant_value().reciprocal();
        return inverse ? Result<MvPoly>{f.first.scalar_mul(*inverse)} : make_error<MvPoly>(inverse.error());
    });
}

}  // namespace

auto collect(const Expr& e, std::span<const std::string> variables,
             const std::function<Result<Expr>(const Expr&)>& f) -> Result<Expr> {
    return polynomial_terms(e, variables).and_then([&](const PolynomialTerms& terms) -> Result<Expr> {
        std::vector<Expr> out;
        for (const auto& [exponents, coefficient] : terms) {
            auto mapped = f ? f(coefficient) : Result<Expr>{coefficient};
            if (!mapped) {
                return mapped;
            }
            std::vector<Expr> factors{*mapped};
            for (auto&& [name, power] : std::views::zip(variables, exponents)) {
                if (power > 0) {
                    factors.push_back(power == 1 ? Expr::symbol(name)
                                                 : Expr::power(Expr::symbol(name),
                                                               Expr::integer(static_cast<std::int64_t>(power))));
                }
            }
            out.push_back(factors.size() == 1 ? factors.front() : Expr::product(std::move(factors)));
        }
        return simplify(out.empty() ? Expr::integer(0) : out.size() == 1 ? out.front() : Expr::sum(std::move(out)));
    });
}

auto collect(const Expr& e, std::span<const std::string> variables) -> Result<Expr> {
    return collect(e, variables, {});
}

auto coefficient_list(const Expr& e, std::string_view var) -> Result<std::vector<Expr>> {
    const std::array variables{std::string{var}};
    return polynomial_terms(e, variables).and_then([](const PolynomialTerms& terms) -> Result<std::vector<Expr>> {
        std::vector<Expr> out;
        for (const auto& [exponents, coefficient] : terms) {
            const std::size_t degree = exponents.front();
            if (out.size() <= degree) {
                out.resize(degree + 1, Expr::integer(0));
            }
            out.at(degree) = coefficient;
        }
        return out;
    });
}

auto coefficient(const Expr& e, std::string_view var, std::size_t power) -> Result<Expr> {
    return coefficient_list(e, var).transform([&](const std::vector<Expr>& list) {
        return power < list.size() ? list.at(power) : Expr::integer(0);
    });
}

auto factor_polynomial(const Expr& e, std::string_view var) -> Result<Expr> {
    return rational_poly_in(e, var).and_then([&](const RationalPoly& p) -> Result<Expr> {
        if (p.is_zero()) {
            return Expr::integer(0);
        }
        if (p.degree() == 0) {
            return rational_to_expr(p.coefficient(0));
        }
        auto factored = factor_over_Q_int64(p);
        if (!factored) {
            return make_error<Expr>(factored.error() == MathError::domain_error ? MathError::not_implemented
                                                                                : factored.error());
        }
        // factor_over_Q gives primitive factors; the leftover rational scale makes the product equal p.
        Rational product_leading = Rational::from_int(1);
        std::vector<Expr> factors;
        for (const auto& [factor, multiplicity] : *factored) {
            const Expr base = ratpoly_to_expr(factor, var);
            factors.push_back(multiplicity == 1 ? base : Expr::power(base, Expr::integer(multiplicity)));
            for (std::int64_t i = 0; i < multiplicity; ++i) {
                auto scaled = product_leading.multiply(factor.coefficient(static_cast<std::size_t>(factor.degree())));
                if (!scaled) {
                    return make_error<Expr>(MathError::overflow);
                }
                product_leading = *scaled;
            }
        }
        return p.coefficient(static_cast<std::size_t>(p.degree())).divide(product_leading).transform([&](const Rational& scale) {
            if (!(scale == Rational::from_int(1))) {
                factors.insert(factors.begin(), rational_to_expr(scale));
            }
            return factors.size() == 1 ? factors.front() : Expr::product(std::move(factors));
        });
    });
}

auto factor_terms(const Expr& e) -> Result<Expr> {
    if (!get_ref<AddNode>(e.node().value)) {
        return e;  // not a sum
    }
    Bridge bridge;
    return polynomial_over_atoms(e, bridge).and_then([&](const MvPoly& p) -> Result<Expr> {
        if (p.is_zero() || p.terms().size() < 2) {
            return e;
        }
        // The rational content: gcd of the numerators over the lcm of the denominators, signed by
        // the leading coefficient.
        BigInt top;
        BigInt bottom = BigInt::from_i64(1);
        for (const MvTerm& term : p.terms()) {
            top = BigInt::gcd(top, term.coeff.numerator());
            const BigInt shared = BigInt::gcd(bottom, term.coeff.denominator());
            bottom = bottom.divide(shared).value_or(bottom).multiply(term.coeff.denominator());
        }
        auto content = BigRational::make(p.leading_coeff().sign() < 0 ? top.negate() : top, bottom);
        if (!content || content->is_zero()) {
            return e;
        }
        // The lowest power of each variable present in every term.
        Monomial common = p.terms().front().mon;
        for (const MvTerm& term : p.terms()) {
            Monomial next;
            for (const auto& [name, power] : common.powers) {
                if (const std::size_t have = std::min(power, term.mon.degree_in(name)); have > 0) {
                    next.powers.emplace_back(name, have);
                }
            }
            common = std::move(next);
        }
        const MvPoly factor = MvPoly::from_terms({MvTerm{common, *content}});
        return exact_divide(p, factor).and_then([&](const MvPoly& quotient) {
            return zip_results(bridge.to_expr(factor), bridge.to_expr(quotient));
        }).and_then([](const auto& parts) {
            return simplify(Expr::product({std::get<0>(parts), std::get<1>(parts)}));
        });
    });
}

auto complete_square(const Expr& e, std::string_view var) -> Result<Expr> {
    return coefficient_list(e, var).and_then([&](const std::vector<Expr>& c) -> Result<Expr> {
        if (c.size() != 3) {
            return make_error<Expr>(MathError::domain_error);  // not degree exactly 2 in var
        }
        const Expr x = Expr::symbol(std::string{var});
        const Expr a = c.at(2);
        const Expr b = c.at(1);
        const Expr c0 = c.at(0);
        const Expr shift = b / (Expr::integer(2) * a);         // b / (2a)
        const auto tail = simplify(c0 - b * b / (Expr::integer(4) * a));  // c - b^2/(4a)
        if (!tail) {
            return tail;
        }
        const Expr inner = x + shift;
        return Expr::sum({a * Expr::power(inner, Expr::integer(2)), *tail});
    });
}

namespace {

// A unary function application f(arg), if e is exactly that.
[[nodiscard]] auto unary_call(const Expr& e) -> std::optional<std::pair<std::string, Expr>> {
    const auto f = get_ref<FunctionNode>(e.node().value);
    if (f && f->get().args.size() == 1) {
        return std::pair{f->get().name, f->get().args.front()};
    }
    return std::nullopt;
}

// The additive terms of e (the terms of a sum, or {e}).
[[nodiscard]] auto summands(const Expr& e) -> std::vector<Expr> {
    if (const auto a = get_ref<AddNode>(e.node().value)) {
        return a->get().terms;
    }
    return {e};
}

// log(arg) expanded, assuming arg positive: a product splits into a sum, a power multiplies out.
[[nodiscard]] auto log_of(const std::string& name, const Expr& arg) -> Expr {
    const auto call = [&](const Expr& u) { return Expr::apply(name, {u}); };
    if (const auto mul = get_ref<MulNode>(arg.node().value)) {
        std::vector<Expr> out;
        for (const Expr& factor : mul->get().factors) {
            out.push_back(log_of(name, factor));
        }
        return Expr::sum(std::move(out));
    }
    if (const auto power = get_ref<PowerNode>(arg.node().value)) {
        return Expr::product({power->get().exponent, log_of(name, power->get().base)});
    }
    return call(arg);
}

// sin/cos of a sum of two parts.
[[nodiscard]] auto sin_sum(const Expr& a, const Expr& b) -> Expr;
[[nodiscard]] auto cos_sum(const Expr& a, const Expr& b) -> Expr;

[[nodiscard]] auto sine(const Expr& e) -> Expr;
[[nodiscard]] auto cosine(const Expr& e) -> Expr;

// sin of a sum, folded one term at a time. A bare (non-sum) argument is left as sin(argument); the
// caller (expand_trig) splits a multiple n*x into a sum before calling in.
auto sine(const Expr& e) -> Expr {
    const std::vector<Expr> terms = summands(e);
    if (terms.size() == 1) {
        return Expr::apply("sin", {e});
    }
    const Expr first = terms.front();
    const Expr rest = terms.size() == 2 ? terms[1] : Expr::sum(std::vector<Expr>(terms.begin() + 1, terms.end()));
    return sin_sum(first, rest);
}
auto cosine(const Expr& e) -> Expr {
    const std::vector<Expr> terms = summands(e);
    if (terms.size() == 1) {
        return Expr::apply("cos", {e});
    }
    const Expr first = terms.front();
    const Expr rest = terms.size() == 2 ? terms[1] : Expr::sum(std::vector<Expr>(terms.begin() + 1, terms.end()));
    return cos_sum(first, rest);
}
auto sin_sum(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({Expr::product({sine(a), cosine(b)}), Expr::product({cosine(a), sine(b)})});
}
auto cos_sum(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({Expr::product({cosine(a), cosine(b)}),
                      Expr::product({Expr::integer(-1), sine(a), sine(b)})});
}

// Multiple-angle expansion of a single argument n*x (n >= 2 integer), via sin/cos of the sum.
[[nodiscard]] auto split_multiple(const Expr& argument) -> std::optional<Expr> {
    const auto mul = get_ref<MulNode>(argument.node().value);
    if (!mul) {
        return std::nullopt;
    }
    for (std::size_t i = 0; i < mul->get().factors.size(); ++i) {
        const auto k = integer_value(mul->get().factors[i]);
        if (k && *k >= 2) {
            std::vector<Expr> rest;
            for (std::size_t j = 0; j < mul->get().factors.size(); ++j) {
                rest.push_back(j == i ? Expr::integer(*k - 1) : mul->get().factors[j]);
            }
            const Expr lower = Expr::product(std::move(rest));           // (n-1) x ...
            std::vector<Expr> unit;
            for (std::size_t j = 0; j < mul->get().factors.size(); ++j) {
                if (j != i) {
                    unit.push_back(mul->get().factors[j]);
                }
            }
            const Expr single = unit.size() == 1 ? unit.front() : Expr::product(std::move(unit));  // x
            return Expr::sum({lower, single});
        }
    }
    return std::nullopt;
}

// Rewrite the whole tree bottom-up with `node`, which transforms one node after its children have
// been rewritten.
template <typename Node>
[[nodiscard]] auto rewrite_tree(const Expr& e, const Node& node) -> Result<Expr> {
    return std::visit(
        [&]<typename T>(const T& n) -> Result<Expr> {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return node(e);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return try_transform(n.terms, [&](const Expr& t) { return rewrite_tree(t, node); })
                    .and_then([&](std::vector<Expr> terms) { return node(Expr::sum(std::move(terms))); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return try_transform(n.factors, [&](const Expr& f) { return rewrite_tree(f, node); })
                    .and_then([&](std::vector<Expr> factors) { return node(Expr::product(std::move(factors))); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return zip_results(rewrite_tree(n.base, node), rewrite_tree(n.exponent, node))
                    .and_then([&](const auto& parts) {
                        return node(Expr::power(std::get<0>(parts), std::get<1>(parts)));
                    });
            } else {
                return try_transform(n.args, [&](const Expr& a) { return rewrite_tree(a, node); })
                    .and_then([&](std::vector<Expr> args) { return node(Expr::apply(n.name, std::move(args))); });
            }
        },
        e.node().value);
}

}  // namespace

auto expand_log(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        if (const auto call = unary_call(u); call && (call->first == "ln" || call->first == "log")) {
            return log_of(call->first, call->second);
        }
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_power(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        if (const auto power = get_ref<PowerNode>(u.node().value)) {
            const Expr& base = power->get().base;
            const Expr& exponent = power->get().exponent;
            if (const auto mul = get_ref<MulNode>(base.node().value)) {
                std::vector<Expr> factors;
                for (const Expr& factor : mul->get().factors) {
                    factors.push_back(Expr::power(factor, exponent));
                }
                return Expr::product(std::move(factors));  // (a b)^c = a^c b^c
            }
            if (const auto inner = get_ref<PowerNode>(base.node().value)) {
                return Expr::power(inner->get().base, inner->get().exponent * exponent);  // (a^b)^c = a^(b c)
            }
        }
        if (const auto call = unary_call(u); call && (call->first == "ln" || call->first == "log")) {
            return log_of(call->first, call->second);  // log(a^b) = b log a, log(a b) = ...
        }
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_trig(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        const auto call = unary_call(u);
        if (!call) {
            return u;
        }
        const Expr argument = split_multiple(call->second).value_or(call->second);
        const bool compound = summands(argument).size() > 1;
        if (!compound) {
            return u;
        }
        if (call->first == "sin") {
            return sine(argument);
        }
        if (call->first == "cos") {
            return cosine(argument);
        }
        if (call->first == "tan") {
            return Expr::product({sine(argument), Expr::power(cosine(argument), Expr::integer(-1))});
        }
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_complex(const Expr& e) -> Result<Expr> { return cartesian_form(e); }

namespace {

// Rewrites that a sign assumption on a symbol licenses.
[[nodiscard]] auto apply_sign(const Expr& e, const std::map<std::string, int>& sign) -> Expr {
    const auto node = [&](const Expr& u) -> Result<Expr> {
        // abs(s) and sign(s) for a signed symbol.
        if (const auto call = unary_call(u)) {
            if (const auto s = get_ref<SymbolNode>(call->second.node().value)) {
                const auto it = sign.find(s->get().name);
                if (it != sign.end()) {
                    if (call->first == "abs") {
                        return it->second > 0 ? call->second : Expr::product({Expr::integer(-1), call->second});
                    }
                    if (call->first == "sign") {
                        return Expr::integer(it->second);
                    }
                }
            }
            // sqrt(s^2) for a signed symbol.
            if (call->first == "sqrt") {
                if (const auto power = get_ref<PowerNode>(call->second.node().value)) {
                    if (const auto s = get_ref<SymbolNode>(power->get().base.node().value);
                        s && power->get().exponent == Expr::integer(2)) {
                        const auto found = sign.find(s->get().name);
                        if (found != sign.end()) {
                            return found->second > 0 ? power->get().base
                                                     : Expr::product({Expr::integer(-1), power->get().base});
                        }
                    }
                }
            }
        }
        // (s^2)^(1/2) for a signed symbol.
        if (const auto power = get_ref<PowerNode>(u.node().value)) {
            const auto half = Expr::rational(1, 2);
            if (const auto inner = get_ref<PowerNode>(power->get().base.node().value);
                inner && half && power->get().exponent == *half && inner->get().exponent == Expr::integer(2)) {
                if (const auto s = get_ref<SymbolNode>(inner->get().base.node().value)) {
                    const auto found = sign.find(s->get().name);
                    if (found != sign.end()) {
                        return found->second > 0 ? inner->get().base
                                                 : Expr::product({Expr::integer(-1), inner->get().base});
                    }
                }
            }
        }
        return u;
    };
    return rewrite_tree(e, node).value_or(e);  // the node never errors
}

}  // namespace

auto simplify_assuming(const Expr& e, std::span<const Assumption> assumptions) -> Result<Expr> {
    Expr current = e;
    std::map<std::string, int> sign;
    for (const Assumption& fact : assumptions) {
        switch (fact.kind) {
            case AssumptionKind::equal:
                current = substitute(current, Expr::symbol(fact.symbol), fact.value);
                break;
            case AssumptionKind::positive:
                sign[fact.symbol] = 1;
                break;
            case AssumptionKind::negative:
                sign[fact.symbol] = -1;
                break;
            case AssumptionKind::nonzero:
                break;  // simplify already folds symbol^0 and symbol/symbol
        }
    }
    return simplify(current).and_then([&](const Expr& simplified) {
        return sign.empty() ? Result<Expr>{simplified} : simplify(apply_sign(simplified, sign));
    });
}

auto simplified_size(const Expr& e) -> Result<std::size_t> {
    return simplify(e).transform([](const Expr& s) { return s.size(); });
}

auto smaller_form(const Expr& a, const Expr& b) -> Result<Expr> {
    return zip_results(simplify(a), simplify(b)).transform([](const auto& parts) {
        const auto& [sa, sb] = parts;
        return sb.size() < sa.size() ? sb : sa;
    });
}

}  // namespace nimblecas
