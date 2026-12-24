// The implementation of nimblecas.laplace.
// @author Olumuyiwa Oluwasanmi

module nimblecas.laplace;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.ratpoly;  // Rational, RationalPoly — the coefficient field for the inverse
import nimblecas.pfd;      // partial_fractions — the inverse's rational-function decomposition
import nimblecas.rational_tools;
import nimblecas.expression_ratio;

namespace nimblecas {
namespace {

using Factors = std::vector<Expr>;

[[nodiscard]] auto not_in_table() -> Result<Expr> { return make_error<Expr>(MathError::not_implemented); }

[[nodiscard]] auto reciprocal(Expr e) -> Expr { return Expr::power(std::move(e), Expr::integer(-1)); }

[[nodiscard]] auto exponential(Expr rate, const Expr& x) -> Expr { return Expr::apply("exp", {Expr::product({std::move(rate), x})}); }

// 21! does not fit any more.
[[nodiscard]] auto factorial(std::int64_t n) -> Result<Rational> {
    return try_fold(std::views::iota(std::int64_t{2}, std::max(std::min(n, std::int64_t{21}), std::int64_t{1}) + 1), Rational::from_int(1),
                    [](const Rational& product, std::int64_t k) { return product.multiply(Rational::from_int(k)); });
}

// n! / s^(n + 1), for n >= 0
[[nodiscard]] auto transform_power_of_t(std::int64_t n, const Expr& s) -> Result<Expr> {
    return factorial(n).and_then(rational_constant).transform([&](Expr f) { return Expr::product({std::move(f), Expr::power(s, Expr::integer(-n - 1))}); });
}

[[nodiscard]] auto positive_constant(const Expr& e) -> bool {
    const auto c = as<ConstantNode>(e.node().value);
    const auto real = c ? as<double>((*c)->value) : std::nullopt;
    return real ? **real > 0.0 : rational_value(e).transform([](const Rational& r) { return r.numerator() > 0; }).value_or(false);
}

// An impulse or a step at t = -c.
[[nodiscard]] auto transform_delayed(bool impulse, const Expr& c, const Expr& s) -> Expr {
    // The integral starts at 0. Before that it sees a step that is already on, and no impulse.
    if (simplify(c).transform(positive_constant).value_or(false)) {
        return impulse ? Expr::integer(0) : reciprocal(s);
    }
    const Expr delay = c.is_equivalent_to(Expr::integer(0)) ? Expr::integer(1) : exponential(c, s);
    return impulse ? delay : Expr::product({delay, reciprocal(s)});
}

// exp, sin or cos of a t.
[[nodiscard]] auto transform_elementary(std::string_view name, const Expr& a, const Expr& s) -> Result<Expr> {
    if (name == "exp") {
        return reciprocal(Expr::sum({s, Expr::product({Expr::integer(-1), a})}));
    }
    if (name == "sin" || name == "cos") {
        const auto squared = [](const Expr& e) { return Expr::power(e, Expr::integer(2)); };
        return Expr::product({name == "sin" ? a : s, reciprocal(Expr::sum({squared(s), squared(a)}))});
    }
    return not_in_table();
}

[[nodiscard]] auto transform_function(const FunctionNode& f, const Expr& t, const Expr& s) -> Result<Expr> {
    if (f.args.size() != 1) {
        return not_in_table();
    }
    const Expr& argument = f.args.front();
    if (f.name == "dirac" || f.name == "heaviside") {
        const auto c = shift_from(argument, t);
        return c ? Result<Expr>{transform_delayed(f.name == "dirac", *c, s)} : not_in_table();
    }
    const auto a = linear_factor(argument, t);
    return a ? transform_elementary(f.name, *a, s) : not_in_table();
}

[[nodiscard]] auto transform(const Expr& f, const Expr& t, const Expr& s) -> Result<Expr>;

// Constants times one factor with t in it.
[[nodiscard]] auto transform_product(const Factors& factors, const Expr& t, const Expr& s) -> Result<Expr> {
    Factors constants;
    Factors variables;
    for (const Expr& factor : factors) {
        (free_of(factor, t) ? constants : variables).push_back(factor);
    }
    if (variables.size() != 1) {
        return not_in_table();
    }
    return transform(variables.front(), t, s).transform([&](Expr image) {
        constants.push_back(std::move(image));
        return Expr::product(std::move(constants));
    });
}

[[nodiscard]] auto transform(const Expr& f, const Expr& t, const Expr& s) -> Result<Expr> {
    if (free_of(f, t)) {
        return Expr::product({f, reciprocal(s)});
    }
    const auto& node = f.node().value;
    if (as<SymbolNode>(node)) {  // t itself, since f is not free of it
        return transform_power_of_t(1, s);
    }
    if (const auto power = as<PowerNode>(node)) {
        const auto n = (*power)->base.is_equivalent_to(t) ? whole_value((*power)->exponent) : std::nullopt;
        return n && *n >= 1 ? transform_power_of_t(*n, s) : not_in_table();
    }
    if (const auto function = as<FunctionNode>(node)) {
        return transform_function(**function, t, s);
    }
    if (const auto sum = as<AddNode>(node)) {
        return try_transform((*sum)->terms, [&](const Expr& term) { return transform(term, t, s); }).transform(Expr::sum);
    }
    const auto product = as<MulNode>(node);
    return product ? transform_product((*product)->factors, t, s) : not_in_table();
}

// c t^k e^(a t)
[[nodiscard]] auto exponential_term(const Rational& c, std::int64_t k, const Rational& a, const Expr& t) -> Result<Expr> {
    return zip_results(rational_constant(c), rational_constant(a)).transform(unpacked([&](Expr coefficient, Expr rate) {
        Factors factors{std::move(coefficient)};
        if (k > 0) {
            factors.push_back(Expr::power(t, Expr::integer(k)));
        }
        if (!a.is_zero()) {
            factors.push_back(exponential(std::move(rate), t));
        }
        return Expr::product(std::move(factors));
    }));
}

// The original of c / (s - a)^power: c t^(power - 1) e^(a t) / (power - 1)!
[[nodiscard]] auto invert_linear(const PartialFractionTerm& term, const Expr& t) -> Result<Expr> {
    const auto a = term.factor.coefficient(0).negate();
    const auto c = factorial(term.power - 1).and_then([&](const Rational& f) { return term.numerator.coefficient(0).divide(f); });
    return zip_results(a, c).and_then(unpacked([&](const Rational& pole, const Rational& coefficient) { return exponential_term(coefficient, term.power - 1, pole, t); }));
}

// b / sqrt(w), with the root when it is rational.
[[nodiscard]] auto over_root(const Rational& b, const Rational& w, const std::optional<Rational>& root) -> Result<Expr> {
    return root ? b.divide(*root).and_then(rational_constant)
                : zip_results(rational_constant(b), rational_constant(w), Expr::rational(-1, 2)).transform(unpacked([](Expr above, Expr square, Expr exponent) {
                      return Expr::product({std::move(above), Expr::power(std::move(square), std::move(exponent))});
                  }));
}

// sqrt(w) t
[[nodiscard]] auto root_times(const Rational& w, const std::optional<Rational>& root, const Expr& t) -> Result<Expr> {
    if (root == Rational::from_int(1)) {
        return t;
    }
    return (root ? rational_constant(*root) : zip_results(rational_constant(w), Expr::rational(1, 2)).transform(unpacked([](Expr square, Expr exponent) {
        return Expr::power(std::move(square), std::move(exponent));
    }))).transform([&](Expr omega) { return Expr::product({std::move(omega), t}); });
}

// The original of (c1 s + c0) / ((s + alpha)^2 + w) for w > 0, with omega = sqrt(w):
// e^(-alpha t) (c1 cos(omega t) + (c0 - c1 alpha) / omega sin(omega t)).
[[nodiscard]] auto invert_oscillation(const Rational& alpha, const Rational& w, const Rational& c1, const Rational& c0, const Expr& t) -> Result<Expr> {
    const auto root = exact_square_root(w);
    return (c0 - c1.multiply(alpha)).and_then([&](const Rational& b) {
        const auto rate = alpha.negate().and_then(rational_constant);
        return zip_results(root_times(w, root, t), rational_constant(c1), over_root(b, w, root), rate).transform(unpacked([&](const Expr& angle, Expr cosine, Expr sine, Expr decay) {
            std::vector<Expr> waves;
            if (!c1.is_zero()) {
                waves.push_back(Expr::product({std::move(cosine), Expr::apply("cos", {angle})}));
            }
            if (!b.is_zero()) {
                waves.push_back(Expr::product({std::move(sine), Expr::apply("sin", {angle})}));
            }
            const Expr sum = waves.empty() ? Expr::integer(0) : Expr::sum(std::move(waves));
            return alpha.is_zero() ? sum : Expr::product({exponential(std::move(decay), t), sum});
        }));
    });
}

// A denominator s^2 + p s + q without a double root is (s + alpha)^2 + w with alpha = p / 2.
[[nodiscard]] auto invert_quadratic(const PartialFractionTerm& term, const Expr& t) -> Result<Expr> {
    const auto alpha = term.factor.coefficient(1).divide(Rational::from_int(2));
    const auto w = term.factor.coefficient(0) - alpha * alpha;
    return zip_results(alpha, w).and_then(unpacked([&](const Rational& shift, const Rational& rest) {
        if (rest.numerator() > 0) {
            return invert_oscillation(shift, rest, term.numerator.coefficient(1), term.numerator.coefficient(0), t);
        }
        return simple_poles(term.numerator, term.factor).and_then([&](const std::array<RationalPole, 2>& poles) {
            return try_transform(poles, [&](const RationalPole& pole) { return exponential_term(pole.residue, 0, pole.at, t); }).transform(Expr::sum);
        });
    }));
}

[[nodiscard]] auto invert_term(const PartialFractionTerm& term, const Expr& t) -> Result<Expr> {
    const std::int64_t degree = term.factor.degree();
    if (degree == 1) {
        return invert_linear(term, t);
    }
    // Repeated complex poles and factors of a higher degree are not in the table.
    return degree == 2 && term.power == 1 ? invert_quadratic(term, t) : not_in_table();
}

// A constant is an impulse; a polynomial of a higher degree would need the derivatives of one.
[[nodiscard]] auto invert_polynomial(const RationalPoly& p, const Expr& t) -> Result<std::vector<Expr>> {
    using Terms = std::vector<Expr>;
    if (p.is_zero()) {
        return Terms{};
    }
    return p.degree() > 0 ? make_error<Terms>(MathError::not_implemented)
                          : rational_constant(p.coefficient(0)).transform([&](Expr c) { return Terms{Expr::product({std::move(c), Expr::apply("dirac", {t})})}; });
}

[[nodiscard]] auto invert(const PartialFraction& parts, const Expr& t) -> Result<Expr> {
    return invert_polynomial(parts.polynomial_part, t).and_then([&](std::vector<Expr> sum) {
        return try_for_each(parts.terms, [&](const PartialFractionTerm& term) {
            return invert_term(term, t).transform([&](Expr original) { sum.push_back(std::move(original)); });
        }).transform([&] { return sum.empty() ? Expr::integer(0) : Expr::sum(std::move(sum)); });
    });
}

}  // namespace

auto laplace_transform(const Expr& f, std::string_view t, std::string_view s) -> Result<Expr> {
    return transform(f, Expr::symbol(std::string(t)), Expr::symbol(std::string(s))).and_then([](const Expr& image) { return simplify(image); });
}

auto inverse_laplace(const Expr& F, std::string_view s, std::string_view t) -> Result<Expr> {
    return quotient_of(F, s)
        .and_then([](const PolynomialQuotient& q) { return partial_fractions(q.num, q.den); })
        .and_then([&](const PartialFraction& parts) { return invert(parts, Expr::symbol(std::string(t))); })
        .and_then([](const Expr& original) { return simplify(original); });
}

}  // namespace nimblecas
