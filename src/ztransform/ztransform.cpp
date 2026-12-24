// The implementation of nimblecas.ztransform.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ztransform;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.ratpoly;
import nimblecas.pfd;
import nimblecas.rational_tools;
import nimblecas.expression_ratio;

namespace nimblecas {
namespace {

using Factors = std::vector<Expr>;

[[nodiscard]] auto not_in_table() -> Result<Expr> { return make_error<Expr>(MathError::not_implemented); }

// (z - a)^k
[[nodiscard]] auto difference_power(const Expr& z, Expr a, std::int64_t k) -> Expr {
    return Expr::power(Expr::sum({z, Expr::product({Expr::integer(-1), std::move(a)})}), Expr::integer(k));
}

// c when e is n + c with a whole number c.
[[nodiscard]] auto whole_shift(const Expr& e, const Expr& n) -> std::optional<std::int64_t> {
    return shift_from(e, n).and_then([](const Expr& c) { return simplify(c).transform(whole_value).value_or(std::nullopt); });
}

// a when e is a^n with an a that is free of n.
[[nodiscard]] auto base_of_power(const Expr& e, const Expr& n) -> std::optional<Expr> {
    const auto power = as<PowerNode>(e.node().value);
    return power && free_of((*power)->base, n) && (*power)->exponent.is_equivalent_to(n) ? std::optional{(*power)->base} : std::nullopt;
}

// An impulse or a step at n = delay >= 0: z^-delay, or z^(1 - delay) / (z - 1).
[[nodiscard]] auto transform_delayed(bool impulse, std::int64_t delay, const Expr& z) -> Expr {
    const auto power_of_z = [&](std::int64_t k) { return k == 0 ? Expr::integer(1) : Expr::power(z, Expr::integer(k)); };
    return impulse ? power_of_z(-delay) : Expr::product({power_of_z(1 - delay), difference_power(z, Expr::integer(1), -1)});
}

// cos(w n) or sin(w n), over z^2 - 2 z cos(w) + 1.
[[nodiscard]] auto transform_wave(bool cosine, const Expr& w, const Expr& z) -> Expr {
    const Expr cos_w = Expr::apply("cos", {w});
    Expr below = Expr::sum({Expr::power(z, Expr::integer(2)), Expr::product({Expr::integer(-2), z, cos_w}), Expr::integer(1)});
    Expr above = cosine ? Expr::sum({z, Expr::product({Expr::integer(-1), cos_w})}) : Expr::apply("sin", {w});
    return Expr::product({z, std::move(above), Expr::power(std::move(below), Expr::integer(-1))});
}

[[nodiscard]] auto transform_function(const FunctionNode& f, const Expr& n, const Expr& z) -> Result<Expr> {
    if (f.args.size() != 1) {
        return not_in_table();
    }
    const Expr& argument = f.args.front();
    if (f.name == "dirac" || f.name == "heaviside") {
        const auto c = whole_shift(argument, n);
        const bool delayed = c && *c <= 0 && *c != std::numeric_limits<std::int64_t>::min();
        return delayed ? Result<Expr>{transform_delayed(f.name == "dirac", -*c, z)} : not_in_table();
    }
    const auto w = linear_factor(argument, n);
    return w && (f.name == "cos" || f.name == "sin") ? Result<Expr>{transform_wave(f.name == "cos", *w, z)} : not_in_table();
}

// n, n^2 or a^n
[[nodiscard]] auto transform_power(const Expr& e, const PowerNode& power, const Expr& n, const Expr& z) -> Result<Expr> {
    const auto k = power.base.is_equivalent_to(n) ? whole_value(power.exponent) : std::nullopt;
    if (k == 1) {
        return Expr::product({z, difference_power(z, Expr::integer(1), -2)});
    }
    if (k == 2) {
        return Expr::product({z, Expr::sum({z, Expr::integer(1)}), difference_power(z, Expr::integer(1), -3)});
    }
    const auto a = base_of_power(e, n);
    return a ? Result<Expr>{Expr::product({z, difference_power(z, *a, -1)})} : not_in_table();
}

[[nodiscard]] auto transform(const Expr& f, const Expr& n, const Expr& z) -> Result<Expr>;

// One factor with n in it, or n and a^n.
[[nodiscard]] auto transform_variables(const Factors& factors, const Expr& n, const Expr& z) -> Result<Expr> {
    if (factors.size() == 1) {
        return transform(factors.front(), n, z);
    }
    const bool with_n = factors.size() == 2 && std::ranges::any_of(factors, [&](const Expr& f) { return f.is_equivalent_to(n); });
    const auto a = with_n ? base_of_power(factors.front(), n).or_else([&] { return base_of_power(factors.back(), n); }) : std::nullopt;
    return a ? Result<Expr>{Expr::product({*a, z, difference_power(z, *a, -2)})} : not_in_table();
}

[[nodiscard]] auto transform_product(const Factors& factors, const Expr& n, const Expr& z) -> Result<Expr> {
    Factors constants;
    Factors variables;
    for (const Expr& factor : factors) {
        (free_of(factor, n) ? constants : variables).push_back(factor);
    }
    return transform_variables(variables, n, z).transform([&](Expr image) {
        constants.push_back(std::move(image));
        return Expr::product(std::move(constants));
    });
}

[[nodiscard]] auto transform(const Expr& f, const Expr& n, const Expr& z) -> Result<Expr> {
    if (free_of(f, n)) {
        return Expr::product({f, z, difference_power(z, Expr::integer(1), -1)});
    }
    const auto& node = f.node().value;
    if (as<SymbolNode>(node)) {  // n itself, since f is not free of it
        return Expr::product({z, difference_power(z, Expr::integer(1), -2)});
    }
    if (const auto power = as<PowerNode>(node)) {
        return transform_power(f, **power, n, z);
    }
    if (const auto function = as<FunctionNode>(node)) {
        return transform_function(**function, n, z);
    }
    if (const auto sum = as<AddNode>(node)) {
        return try_transform((*sum)->terms, [&](const Expr& term) { return transform(term, n, z); }).transform(Expr::sum);
    }
    const auto product = as<MulNode>(node);
    return product ? transform_product((*product)->factors, n, z) : not_in_table();
}

// The original of c z / (z - a)^power: c a^n, (c / a) n a^n, or an impulse at n = power - 1 for a = 0.
[[nodiscard]] auto invert_pole(const Rational& c, const Rational& a, std::int64_t power, const Expr& n) -> Result<Expr> {
    if (a.is_zero()) {
        return rational_constant(c).transform([&](Expr coefficient) {
            Expr at = power == 1 ? n : Expr::sum({n, Expr::integer(1 - power)});
            return Expr::product({std::move(coefficient), Expr::apply("dirac", {std::move(at)})});
        });
    }
    if (power > 2) {
        return not_in_table();
    }
    const auto coefficient = (power == 1 ? Result<Rational>{c} : c.divide(a)).and_then(rational_constant);
    return zip_results(coefficient, rational_constant(a)).transform(unpacked([&](Expr factor, Expr base) {
        Factors factors{std::move(factor), a == Rational::from_int(1) ? Expr::integer(1) : Expr::power(std::move(base), n)};
        if (power == 2) {
            factors.push_back(n);
        }
        return Expr::product(std::move(factors));
    }));
}

[[nodiscard]] auto invert_term(const PartialFractionTerm& term, const Expr& n) -> Result<Expr> {
    const std::int64_t degree = term.factor.degree();
    if (degree == 1) {
        const Rational leading = term.factor.coefficient(1);
        const auto pole = term.factor.coefficient(0).negate() / leading;
        const auto c = rational_power(leading, static_cast<std::size_t>(term.power)).and_then([&](const Rational& power) { return term.numerator.coefficient(0).divide(power); });
        return zip_results(c, pole).and_then(unpacked([&](const Rational& coefficient, const Rational& a) { return invert_pole(coefficient, a, term.power, n); }));
    }
    if (degree == 2 && term.power == 1) {
        return simple_poles(term.numerator, term.factor).and_then([&](const std::array<RationalPole, 2>& poles) {
            return try_transform(poles, [&](const RationalPole& pole) { return invert_pole(pole.residue, pole.at, 1, n); }).transform(Expr::sum);
        });
    }
    return not_in_table();
}

}  // namespace

auto z_transform(const Expr& f, std::string_view n, std::string_view z) -> Result<Expr> {
    if (n.empty() || z.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    return transform(f, Expr::symbol(std::string(n)), Expr::symbol(std::string(z))).and_then([](const Expr& image) { return simplify(image); });
}

auto inverse_ztransform(const Expr& F, std::string_view z, std::string_view n) -> Result<Expr> {
    if (z.empty() || n.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    // The table has F(z) / z.
    const auto over_z = [](const PolynomialQuotient& q) {
        return q.den.multiply(RationalPoly::monomial(Rational::from_int(1), 1)).and_then([&](const RationalPoly& den) { return partial_fractions(q.num, den); });
    };
    return quotient_of(F, z).and_then(over_z).and_then([&](const PartialFraction& parts) {
        if (!parts.polynomial_part.is_zero()) {
            return not_in_table();
        }
        return try_transform(parts.terms, [symbol = Expr::symbol(std::string(n))](const PartialFractionTerm& term) { return invert_term(term, symbol); })
            .and_then([](std::vector<Expr> sum) { return sum.empty() ? Result<Expr>{Expr::integer(0)} : simplify(Expr::sum(std::move(sum))); });
    });
}

}  // namespace nimblecas
