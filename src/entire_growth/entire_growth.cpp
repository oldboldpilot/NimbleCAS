// Order, type and genus of entire functions: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.entire_growth;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using Coefficients = std::vector<Expr>;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto ratio(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto quotient(const BigRational& a, const BigRational& b) -> BigRational { return a.divide(b).value_or(BigRational{}); }  // b is not 0
// The whole part of v >= 0.
auto whole_part(const BigRational& v) -> std::int64_t { return v.numerator().divide(v.denominator()).value_or(BigInt{}).to_i64().value_or(0); }

auto whole_number(const Expr& e) -> std::optional<std::int64_t> {
    const auto constant = get_ref<ConstantNode>(e.node().value);
    const auto n = constant ? get_ref<std::int64_t>(constant->get().value) : std::nullopt;
    return n ? std::optional{n->get()} : std::nullopt;
}
auto free_of_variable(const Expr& e, std::string_view var) -> bool { return free_of(e, Expr::symbol(std::string{var})); }
auto unknown(MathError) -> MathError { return MathError::not_implemented; }

// Whether a coefficient is 0; an error when that is not decided.
auto is_zero(const Expr& e) -> Result<bool> {
    return prove_complex_zero(e).and_then([](Proof p) { return p == Proof::undecided ? make_error<bool>(MathError::not_implemented) : Result<bool>{p == Proof::yes}; });
}
auto without_leading_zeros(Coefficients c) -> Result<Coefficients> {
    if (c.size() == 1) {
        return c;
    }
    return is_zero(c.back()).and_then([&](bool zero) -> Result<Coefficients> {
        if (!zero) {
            return c;
        }
        c.pop_back();
        return without_leading_zeros(std::move(c));
    });
}
// The coefficients of e in var from the lowest on, the last one not 0; {0} for 0.
auto coefficients_of(const Expr& e, std::string_view var) -> Result<Coefficients> {
    const std::array names{std::string{var}};
    return polynomial_terms(e, names).transform_error(unknown).and_then([](const PolynomialTerms& terms) {
        Coefficients out{Expr::integer(0)};
        for (const auto& [exponents, coefficient] : terms) {
            const std::size_t power = exponents.front();
            out.resize(std::max(out.size(), power + 1), Expr::integer(0));
            out[power] = coefficient;
        }
        return without_leading_zeros(std::move(out));
    });
}

// --- Reading an expression ----------------------------------------------------------------------------

auto known_functions() -> const std::map<std::string, EntireFunction, std::less<>>& {
    static const std::map<std::string, EntireFunction, std::less<>> known{
        {"sin", EntireFunction::sine}, {"cos", EntireFunction::cosine}, {"sinh", EntireFunction::sinh}, {"cosh", EntireFunction::cosh},
        {"reciprocal_gamma", EntireFunction::reciprocal_gamma}, {"airy_ai", EntireFunction::airy_ai}, {"airy_bi", EntireFunction::airy_bi},
        {"bessel_j", EntireFunction::bessel_j}, {"bessel_i", EntireFunction::bessel_i}, {"erf", EntireFunction::erf},
        {"erfc", EntireFunction::erfc}, {"jacobi_theta", EntireFunction::jacobi_theta}, {"riemann_xi", EntireFunction::riemann_xi}};
    return known;
}

class Reader {
public:
    explicit Reader(std::string_view var) : var_(var) {}

    // f^power into the factors.
    auto read(const Expr& f, std::int64_t power) -> Result<bool> {
        if (free_of_variable(f, var_)) {
            return is_zero(f).and_then([&](bool zero) -> Result<bool> {
                if (zero) {
                    return make_error<bool>(MathError::domain_error);
                }
                constant_ = constant_ * Expr::power(f, Expr::integer(power));
                return true;
            });
        }
        if (const auto product = get_ref<MulNode>(f.node().value)) {
            return std::ranges::fold_left(product->get().factors, Result<bool>{true}, [&](const Result<bool>& done, const Expr& factor) { return done.and_then([&](bool) { return read(factor, power); }); });
        }
        if (const auto node = get_ref<PowerNode>(f.node().value)) {
            const auto k = whole_number(node->get().exponent);
            const bool small = k && *k >= -1000 && *k <= 1000 && power >= -1000 && power <= 1000;
            return small ? read(node->get().base, power * *k) : make_error<bool>(MathError::not_implemented);
        }
        if (const auto call = get_ref<FunctionNode>(f.node().value)) {
            return read_function(call->get(), power);
        }
        if (power < 1) {
            return make_error<bool>(MathError::not_implemented);
        }
        return coefficients_of(f, var_).and_then([&](const Coefficients& c) { return is_zero(c.back()); }).and_then([&](bool zero) -> Result<bool> {
            if (zero) {
                return make_error<bool>(MathError::domain_error);
            }
            polynomial_ = polynomial_ * Expr::power(f, Expr::integer(power));
            return true;
        });
    }

    [[nodiscard]] auto factors() const -> Result<EntireFactors> {
        return zip_results(coefficients_of(polynomial_, var_), coefficients_of(exponent_, var_), simplify(constant_)).transform([&](const auto& parts) {
            const auto& [polynomial, exponent, constant] = parts;
            return EntireFactors{constant, polynomial, exponent, functions_};
        });
    }
    // Of the factors g(q) with an entire q that is no polynomial.
    [[nodiscard]] auto of_infinite_order() const noexcept -> std::size_t { return infinite_; }

private:
    // g(w)^power for a function g of positive order.
    auto add(EntireFunction g, std::vector<Expr> parameters, const Expr& w, std::int64_t power) -> Result<bool> {
        return compose(w, [&](const Coefficients& c) { functions_.push_back({g, std::move(parameters), c, power}); });
    }
    // Uses the coefficients of a polynomial w of degree 1 or more; another entire w is only counted.
    template <class Use>
    auto compose(const Expr& w, const Use& use) -> Result<bool> {
        return coefficients_of(w, var_)
            .and_then([&](const Coefficients& c) -> Result<bool> {
                // The variable has cancelled: whether the constant is 0 is not looked at.
                if (c.size() < 2) {
                    return make_error<bool>(MathError::not_implemented);
                }
                use(c);
                return true;
            })
            .or_else([&](MathError) -> Result<bool> {
                Reader inner{var_};
                return inner.read(w, 1).and_then([&](bool) { return inner.factors(); }).and_then([&](const EntireFactors& f) -> Result<bool> {
                    if (f.functions.empty() && f.exponent.size() < 2 && inner.of_infinite_order() == 0) {
                        return make_error<bool>(MathError::not_implemented);
                    }
                    ++infinite_;
                    return true;
                });
            });
    }

    auto read_function(const FunctionNode& call, std::int64_t power) -> Result<bool> {
        if (call.args.empty()) {
            return make_error<bool>(MathError::not_implemented);
        }
        const Expr& last = call.args.back();
        if (call.name == "exp" && call.args.size() == 1) {
            return compose(last, [&](const Coefficients&) { exponent_ = exponent_ + Expr::integer(power) * last; });
        }
        if (call.name == "gamma" && call.args.size() == 1) {
            return power < 0 ? add(EntireFunction::reciprocal_gamma, {}, last, -power) : make_error<bool>(MathError::domain_error);
        }
        const auto at = known_functions().find(call.name);
        if (at == known_functions().end() || power < 1) {
            return make_error<bool>(MathError::not_implemented);
        }
        switch (at->second) {
            case EntireFunction::bessel_j:
            case EntireFunction::bessel_i: return read_bessel(at->second, call, power);
            case EntireFunction::jacobi_theta: return read_theta(call, power);
            default: return call.args.size() == 1 ? add(at->second, {}, last, power) : make_error<bool>(MathError::not_implemented);
        }
    }
    auto read_bessel(EntireFunction g, const FunctionNode& call, std::int64_t power) -> Result<bool> {
        if (call.args.size() != 2) {
            return make_error<bool>(MathError::not_implemented);
        }
        const Expr& order = call.args.front();
        if (!whole_number(order)) {
            // A number that is not whole gives a branch point; a symbol says nothing.
            return make_error<bool>(get_ref<ConstantNode>(order.node().value) ? MathError::domain_error : MathError::not_implemented);
        }
        return add(g, {order}, call.args.back(), power);
    }
    auto read_theta(const FunctionNode& call, std::int64_t power) -> Result<bool> {
        if (call.args.size() != 3) {
            return make_error<bool>(MathError::not_implemented);
        }
        const auto kind = whole_number(call.args.front());
        const Expr& nome = call.args.back();
        if (!kind || *kind < 1 || *kind > 4 || !free_of_variable(nome, var_)) {
            return make_error<bool>(MathError::not_implemented);
        }
        return eval_complex(nome, {}).transform_error(unknown).and_then([&](std::complex<double> q) {
            // Too near to 0 or to the circle to tell in double precision counts as outside.
            return std::abs(q) > 1e-300 && std::abs(q) < 1.0 - 1e-12 ? add(EntireFunction::jacobi_theta, {call.args.front(), nome}, call.args[1], power) : make_error<bool>(MathError::domain_error);
        });
    }

    std::string var_;
    Expr constant_ = Expr::integer(1);
    Expr polynomial_ = Expr::integer(1);
    Expr exponent_ = Expr::integer(0);
    std::vector<EntireFactor> functions_;
    std::size_t infinite_ = 0;
};

auto read_all(const Expr& f, std::string_view var) -> Result<Reader> {
    if (var.empty()) {
        return make_error<Reader>(MathError::domain_error);
    }
    return simplify(f).and_then([&](const Expr& g) {
        Reader reader{var};
        return reader.read(g, 1).transform([&](bool) { return reader; });
    });
}

// --- Growth -------------------------------------------------------------------------------------------

auto order_of(EntireFunction g) -> BigRational {
    switch (g) {
        case EntireFunction::airy_ai:
        case EntireFunction::airy_bi: return ratio(3, 2);
        case EntireFunction::erf:
        case EntireFunction::erfc:
        case EntireFunction::jacobi_theta: return whole(2);
        default: return whole(1);
    }
}
auto type_of(const EntireFactor& f) -> GrowthType {
    switch (f.function) {
        case EntireFunction::reciprocal_gamma:
        case EntireFunction::riemann_xi: return {true, Expr::integer(0)};
        case EntireFunction::airy_ai:
        case EntireFunction::airy_bi: return {false, Expr::rational(2, 3).value_or(Expr::integer(0))};
        case EntireFunction::jacobi_theta: return {false, Expr::integer(-1) / Expr::apply("ln", {Expr::apply("abs", {f.parameters.back()})})};
        default: return {false, Expr::integer(1)};
    }
}
// |a| of a constant without parameters.
auto modulus_of(const Expr& a) -> Result<Expr> {
    return eval_complex(a, {}).transform_error(unknown).and_then([&](std::complex<double>) { return complex_parts(a); }).and_then([](const ComplexParts& p) -> Result<Expr> {
        if (p.im == Expr::integer(0)) {
            return eval_complex(p.re, {}).and_then([&](std::complex<double> v) { return simplify(v.real() < 0.0 ? -p.re : p.re); });
        }
        return real_form(Expr::power(p.re * p.re + p.im * p.im, Expr::rational(1, 2).value_or(Expr::integer(0))));
    });
}
auto power_of(const Expr& a, const BigRational& exponent) -> Result<Expr> {
    return exact_expr(exponent).and_then([&](const Expr& e) { return simplify(Expr::power(a, e)); });
}
auto degree_of(const Coefficients& c) -> std::int64_t { return std::max<std::int64_t>(std::ssize(c) - 1, 0); }

// tau |a|^rho for each power.
auto composed_type(const EntireFactor& g) -> Result<GrowthType> {
    const GrowthType inner = type_of(g);
    if (inner.infinite) {
        return inner;
    }
    return modulus_of(g.argument.back()).and_then([&](const Expr& a) { return power_of(a, order_of(g.function)); }).and_then([&](const Expr& a) {
        return simplify(Expr::integer(g.power) * inner.value * a);
    }).transform([](const Expr& v) { return GrowthType{false, v}; });
}

}  // namespace

auto entire_factors(const Expr& f, std::string_view var) -> Result<EntireFactors> {
    return read_all(f, var).and_then([](const Reader& reader) { return reader.of_infinite_order() > 0 ? make_error<EntireFactors>(MathError::not_implemented) : reader.factors(); });
}

auto growth_of_factors(const EntireFactors& f) -> Result<EntireGrowth> {
    if (!std::ranges::all_of(f.functions, [](const EntireFactor& g) { return g.argument.size() > 1 && g.power >= 1 && (g.function != EntireFunction::jacobi_theta || !g.parameters.empty()); })) {
        return make_error<EntireGrowth>(MathError::domain_error);
    }
    const auto order = [](const EntireFactor& g) { return order_of(g.function).multiply(whole(degree_of(g.argument))); };
    const std::int64_t exponential = degree_of(f.exponent);
    BigRational zeros;
    for (const EntireFactor& g : f.functions) {
        zeros = std::max(zeros, order(g));
    }
    const BigRational largest = std::max(zeros, whole(exponential));
    // The sum of |a_n|^-order diverges for the zeros, so that the least p is the whole part of their order.
    EntireGrowth out{{false, largest}, std::nullopt, std::max(exponential, whole_part(zeros)), zeros};
    const auto with_type = [&](const GrowthType& t) {
        out.type = t;
        return out;
    };
    const auto leading = f.functions | std::views::filter([&](const EntireFactor& g) { return order(g) == largest; }) | std::ranges::to<std::vector>();
    const bool exponential_leads = exponential > 0 && whole(exponential) == largest;
    if (leading.empty()) {
        return exponential_leads ? modulus_of(f.exponent.back()).transform([&](const Expr& a) { return with_type({false, a}); }) : Result<EntireGrowth>{out};  // a polynomial has no type
    }
    if (leading.size() > 1 || (exponential_leads && !type_of(leading.front()).infinite)) {
        return out;
    }
    return composed_type(leading.front()).transform(with_type);
}

auto growth_of_expr(const Expr& f, std::string_view var) -> Result<EntireGrowth> {
    return read_all(f, var).and_then([](const Reader& reader) -> Result<EntireGrowth> {
        if (reader.of_infinite_order() == 0) {
            return reader.factors().and_then(growth_of_factors);
        }
        // Two factors of infinite order can cancel, as exp(exp(z)) and exp(-exp(z)); one alone cannot.
        return reader.of_infinite_order() == 1 ? Result<EntireGrowth>{EntireGrowth{{true, {}}, std::nullopt, std::nullopt, std::nullopt}} : make_error<EntireGrowth>(MathError::not_implemented);
    });
}

// --- From coefficients and zeros ------------------------------------------------------------------------

auto growth_from_coefficient_ratio(const BigRationalPoly& numerator, const BigRationalPoly& denominator) -> Result<EntireGrowth> {
    const std::int64_t s = denominator.degree() - numerator.degree();
    if (denominator.is_zero() || numerator.is_zero() || s <= 0) {
        return make_error<EntireGrowth>(MathError::domain_error);
    }
    const BigRational k = quotient(numerator.leading_coefficient(), denominator.leading_coefficient());
    const BigRational order = ratio(1, s);
    return exact_expr(k.sign() < 0 ? k.negate() : k)
        .and_then([&](const Expr& a) { return power_of(a, order); })
        .and_then([&](const Expr& a) { return simplify(Expr::integer(s) * a); })
        .transform([&](const Expr& type) {
            // An order that is not whole is the exponent of convergence.
            return s > 1 ? EntireGrowth{{false, order}, GrowthType{false, type}, 0, order} : EntireGrowth{{false, order}, GrowthType{false, type}, std::nullopt, std::nullopt};
        });
}

auto growth_from_zero_power(const BigRational& power) -> Result<EntireGrowth> {
    if (power.sign() <= 0) {
        return make_error<EntireGrowth>(MathError::domain_error);
    }
    const BigRational order = quotient(whole(1), power);
    if (order > whole(1'000'000)) {
        return make_error<EntireGrowth>(MathError::not_implemented);
    }
    return EntireGrowth{{false, order}, std::nullopt, whole_part(order), order};
}

}  // namespace nimblecas
