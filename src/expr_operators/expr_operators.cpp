// The implementation of nimblecas.expr_operators.
// @author Olumuyiwa Oluwasanmi

module nimblecas.expr_operators;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.tensor_algebra;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxDegree = 64;
constexpr std::size_t kMaxTerms = 20000;

auto degree_of(const std::vector<std::size_t>& exponents) -> std::size_t {
    return std::ranges::fold_left(exponents, std::size_t{0}, std::plus{});
}

auto call_of(const Expr& e, std::string_view name) -> std::optional<Expr> {
    const auto call = get_ref<FunctionNode>(e.node().value);
    return call && call->get().args.size() == 1 && call->get().name == name ? std::optional{call->get().args.front()} : std::nullopt;
}
auto logarithm_of(const Expr& e) -> std::optional<Expr> {
    const auto natural = call_of(e, "ln");
    return natural ? natural : call_of(e, "log");
}

auto small_exponent(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c || !std::holds_alternative<std::int64_t>(c->get().value)) {
        return std::nullopt;
    }
    return std::get<std::int64_t>(c->get().value);
}

// exp(e) with the logarithms taken out: a term c ln(u) becomes the factor u^c.
auto exponential_form(const Expr& e) -> Expr {
    const auto sum = get_ref<AddNode>(e.node().value);
    std::vector<Expr> factors;
    std::vector<Expr> rest;
    for (const Expr& term : sum ? sum->get().terms : std::vector<Expr>{e}) {
        const auto product = get_ref<MulNode>(term.node().value);
        std::optional<Expr> inner;
        std::vector<Expr> scale;
        for (const Expr& factor : product ? product->get().factors : std::vector<Expr>{term}) {
            const auto found = inner ? std::nullopt : logarithm_of(factor);
            if (found) {
                inner = found;
            } else {
                scale.push_back(factor);
            }
        }
        if (inner) {
            factors.push_back(Expr::power(*inner, Expr::product(std::move(scale))));
        } else {
            rest.push_back(term);
        }
    }
    if (!rest.empty()) {
        factors.push_back(exp_of(Expr::sum(std::move(rest))));
    }
    return Expr::product(std::move(factors));
}

// ln(e) with the exponential factors taken out.
auto logarithm_form(const std::string& name, const Expr& e) -> Expr {
    const auto product = get_ref<MulNode>(e.node().value);
    if (!product) {
        return Expr::apply(name, {e});
    }
    std::vector<Expr> terms;
    std::vector<Expr> rest;
    for (const Expr& factor : product->get().factors) {
        if (const auto argument = call_of(factor, "exp")) {
            terms.push_back(*argument);
        } else {
            rest.push_back(factor);
        }
    }
    if (!rest.empty()) {
        terms.push_back(Expr::apply(name, {Expr::product(std::move(rest))}));
    }
    return Expr::sum(std::move(terms));
}

// One step for a node whose parts are in the form already.
auto rewritten_power(const Expr& base, const Expr& exponent) -> Expr {
    if (const auto n = small_exponent(exponent)) {
        if (const auto product = get_ref<MulNode>(base.node().value)) {
            std::vector<Expr> factors;
            for (const Expr& factor : product->get().factors) {
                factors.push_back(rewritten_power(factor, exponent));
            }
            return Expr::product(std::move(factors));
        }
        if (const auto power = get_ref<PowerNode>(base.node().value)) {
            return Expr::power(power->get().base, power->get().exponent * exponent);
        }
        if (const auto argument = call_of(base, "exp")) {
            return exp_of(*argument * exponent);
        }
        return Expr::power(base, exponent);
    }
    // An exponential is positive, so it leaves any power.
    const Expr flat = expand(base).value_or(base);
    if (const auto product = get_ref<MulNode>(flat.node().value)) {
        std::vector<Expr> rest;
        std::vector<Expr> powers;
        for (const Expr& factor : product->get().factors) {
            if (const auto argument = call_of(factor, "exp")) {
                powers.push_back(*argument * exponent);
            } else {
                rest.push_back(factor);
            }
        }
        if (!powers.empty()) {
            return Expr::power(Expr::product(std::move(rest)), exponent) * exp_of(Expr::sum(std::move(powers)));
        }
    }
    return Expr::power(base, exponent);
}
auto rewritten_call(const std::string& name, const Expr& argument) -> Expr {
    // Pairs outer, inner with outer(inner(u)) = u for every real u where the left side is defined.
    static const std::set<std::pair<std::string, std::string>> cancel{
        {"ln", "exp"},     {"log", "exp"},    {"sin", "asin"},   {"cos", "acos"},   {"tan", "atan"},  {"sinh", "asinh"},
        {"asinh", "sinh"}, {"cosh", "acosh"}, {"tanh", "atanh"}, {"atanh", "tanh"}};
    if (const auto inner = get_ref<FunctionNode>(argument.node().value);
        inner && inner->get().args.size() == 1 && cancel.contains({name, inner->get().name})) {
        return inner->get().args.front();
    }
    if (name == "ln" || name == "log") {
        return logarithm_form(name, argument);
    }
    return name == "exp" ? exponential_form(argument) : Expr::apply(name, {argument});
}

auto rewritten(const Expr& e) -> Result<Expr> {
    const auto all = [](const std::vector<Expr>& parts) -> Result<std::vector<Expr>> {
        std::vector<Expr> out;
        return try_for_each(parts, [&](const Expr& part) -> Result<void> {
            return rewritten(part).transform([&](const auto& next) { out.push_back(next); });
        }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
    };
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        return all(sum->get().terms).transform([](std::vector<Expr> terms) { return Expr::sum(std::move(terms)); });
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        return all(product->get().factors).transform([](std::vector<Expr> factors) { return Expr::product(std::move(factors)); });
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        return all({power->get().base, power->get().exponent}).and_then([](const std::vector<Expr>& parts) {
            return simplify(rewritten_power(parts.front(), parts.back()));
        });
    }
    if (const auto call = get_ref<FunctionNode>(e.node().value); call && call->get().args.size() == 1) {
        // Expanded, so that a logarithm below a common factor is seen.
        return rewritten(call->get().args.front()).and_then(expand).and_then([&](const Expr& argument) {
            return simplify(rewritten_call(call->get().name, argument));
        });
    }
    return e;
}

auto product_of(const PolynomialTerms& a, const PolynomialTerms& b) -> Result<PolynomialTerms> {
    PolynomialTerms out;
    for (const auto& [m, c] : a) {
        for (const auto& [n, d] : b) {
            std::vector<std::size_t> exponents;
            std::ranges::transform(m, n, std::back_inserter(exponents), std::plus{});
            if (degree_of(exponents) > kMaxDegree || out.size() > kMaxTerms) {
                return make_error<PolynomialTerms>(MathError::not_implemented);
            }
            const auto [place, fresh] = out.try_emplace(std::move(exponents), c * d);
            if (!fresh) {
                place->second = place->second + c * d;
            }
        }
    }
    return out;
}

auto collect(const Expr& e, std::span<const std::string> variables) -> Result<PolynomialTerms> {
    const std::vector<std::size_t> none(variables.size(), 0);
    if (std::ranges::all_of(variables, [&](const std::string& name) { return free_of(e, Expr::symbol(name)); })) {
        return PolynomialTerms{{none, e}};
    }
    if (const auto symbol = get_ref<SymbolNode>(e.node().value)) {
        auto exponents = none;
        for (auto&& [power, name] : std::views::zip(exponents, variables)) {
            power = name == symbol->get().name ? 1 : 0;
        }
        return PolynomialTerms{{exponents, Expr::integer(1)}};
    }
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        PolynomialTerms out;
        return try_for_each(sum->get().terms, [&](const Expr& term) -> Result<void> {
            return collect(term, variables).transform([&](const auto& part) {
                for (const auto& [m, c] : part) {
                    const auto [place, fresh] = out.try_emplace(m, c);
                    if (!fresh) {
                        place->second = place->second + c;
                    }
                }
            });
        }).and_then([&]() -> Result<PolynomialTerms> { return std::move(out); });
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        Result<PolynomialTerms> out{PolynomialTerms{{none, Expr::integer(1)}}};
        for (const Expr& factor : product->get().factors) {
            out = out.and_then([&](const PolynomialTerms& so_far) {
                return collect(factor, variables).and_then([&](const PolynomialTerms& next) { return product_of(so_far, next); });
            });
        }
        return out;
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        const auto n = small_exponent(power->get().exponent);
        if (!n || *n < 0) {
            return make_error<PolynomialTerms>(MathError::domain_error);
        }
        if (*n > static_cast<std::int64_t>(kMaxDegree)) {
            return make_error<PolynomialTerms>(MathError::not_implemented);
        }
        return collect(power->get().base, variables).and_then([&](const PolynomialTerms& base) {
            Result<PolynomialTerms> out{PolynomialTerms{{none, Expr::integer(1)}}};
            for (std::int64_t i = 0; i < *n; ++i) {
                out = out.and_then([&](const PolynomialTerms& so_far) { return product_of(so_far, base); });
            }
            return out;
        });
    }
    return make_error<PolynomialTerms>(MathError::domain_error);
}

auto merge_term(std::vector<PolynomialExponential>& terms, const PolynomialExponential& next) -> void {
    const auto same = std::ranges::find_if(terms, [&](const PolynomialExponential& t) {
        return t.power == next.power && (t.rate == next.rate || vanishes(t.rate - next.rate));
    });
    if (same == terms.end()) {
        terms.push_back(next);
    } else {
        same->coefficient = same->coefficient + next.coefficient;
    }
}

auto collect_exponentials(const Expr& e, const Expr& x) -> Result<std::vector<PolynomialExponential>> {
    using Terms = std::vector<PolynomialExponential>;
    const Expr zero = Expr::integer(0);
    const auto times = [](const Terms& a, const Terms& b) -> Result<Terms> {
        Terms out;
        return try_for_each(a, [&](const auto& entry) -> Result<void> {
            const auto& [c, n, k] = entry;
            return try_for_each(b, [&](const auto& entry) -> Result<void> {
                const auto& [d, m, l] = entry;
                if (n + m > kMaxDegree || out.size() > kMaxTerms) {
                    return make_error<void>(MathError::not_implemented);
                }
                return simplify(k + l).transform([&](const auto& rate) { merge_term(out, {.coefficient = c * d, .power = n + m, .rate = rate}); });
            });
        }).and_then([&]() -> Result<Terms> { return std::move(out); });
    };
    const Terms one{{.coefficient = Expr::integer(1), .power = 0, .rate = zero}};
    if (free_of(e, x)) {
        return Terms{{.coefficient = e, .power = 0, .rate = zero}};
    }
    if (e == x) {
        return Terms{{.coefficient = Expr::integer(1), .power = 1, .rate = zero}};
    }
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        Terms out;
        return try_for_each(sum->get().terms, [&](const Expr& term) -> Result<void> {
            return collect_exponentials(term, x).transform([&](auto part) { std::ranges::for_each(part, [&](const PolynomialExponential& t) { merge_term(out, t); }); });
        }).and_then([&]() -> Result<std::vector<PolynomialExponential>> { return std::move(out); });
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        Result<Terms> out{one};
        for (const Expr& factor : product->get().factors) {
            out = out.and_then([&](const Terms& so_far) {
                return collect_exponentials(factor, x).and_then([&](const Terms& next) { return times(so_far, next); });
            });
        }
        return out;
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        const auto n = small_exponent(power->get().exponent);
        if (!n || *n < 0) {
            return make_error<Terms>(MathError::domain_error);
        }
        if (*n > static_cast<std::int64_t>(kMaxDegree)) {
            return make_error<Terms>(MathError::not_implemented);
        }
        return collect_exponentials(power->get().base, x).and_then([&](const Terms& base) {
            Result<Terms> out{one};
            for (std::int64_t i = 0; i < *n; ++i) {
                out = out.and_then([&](const Terms& so_far) { return times(so_far, base); });
            }
            return out;
        });
    }
    if (const auto argument = call_of(e, "exp")) {
        const std::vector<std::string> name{get_ref<SymbolNode>(x.node().value)->get().name};
        return polynomial_terms(*argument, name).and_then([&](const PolynomialTerms& terms) -> Result<Terms> {
            const auto part = [&](std::size_t n) {
                const auto found = terms.find({n});
                return found == terms.end() ? zero : found->second;
            };
            if (!terms.empty() && terms.rbegin()->first.front() > 1) {
                return make_error<Terms>(MathError::domain_error);
            }
            return Terms{{.coefficient = exp_of(part(0)), .power = 0, .rate = part(1)}};
        });
    }
    return make_error<Terms>(MathError::domain_error);
}

}  // namespace

auto operator+(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, b}); }
auto operator-(const Expr& a) -> Expr { return Expr::product({Expr::integer(-1), a}); }
auto operator-(const Expr& a, const Expr& b) -> Expr { return a + -b; }
auto operator*(const Expr& a, const Expr& b) -> Expr { return Expr::product({a, b}); }
auto operator/(const Expr& a, const Expr& b) -> Expr { return a * Expr::power(b, Expr::integer(-1)); }

auto exact_expr(const Rational& q) -> Result<Expr> {
    return q.denominator() == 1 ? Result<Expr>{Expr::integer(q.numerator())} : Expr::rational(q.numerator(), q.denominator());
}
auto exact_expr(const BigRational& q) -> Result<Expr> {
    return BigRationalPoly::constant(q).to_ratpoly().and_then([](const RationalPoly& p) { return exact_expr(p.coefficient(0)); });
}

auto exp_of(const Expr& e) -> Expr { return Expr::apply("exp", {e}); }

auto elementary_form(const Expr& e) -> Result<Expr> {
    return simplify(e).and_then(rewritten).and_then([](const Expr& f) { return simplify(f); });
}

auto vanishes(const Expr& e) -> bool {
    // Twice, because expanding makes new products of exponentials and of powers.
    const auto x = elementary_form(e).and_then(expand).and_then(elementary_form);
    if (!x || get_ref<ConstantNode>(x->node().value)) {
        return x && *x == Expr::integer(0);
    }
    return prove_zero(*x) == Proof::yes;
}

auto constant_in(const Expr& e, std::string_view name) -> std::optional<Expr> {
    const Expr x = Expr::symbol(std::string{name});
    const auto simple = elementary_form(e).and_then(expand);
    if (!simple) {
        return std::nullopt;
    }
    if (free_of(*simple, x)) {
        return *simple;
    }
    if (const auto slope = differentiate(*simple, name); !slope || !vanishes(*slope)) {
        return std::nullopt;
    }
    for (const std::int64_t point : {1, 2, 3, 0}) {  // the first where the expression is defined
        const auto value = simplify(substitute(*simple, x, Expr::integer(point)));
        if (value && vanishes(*simple - *value)) {
            return *value;
        }
    }
    return std::nullopt;
}

auto polynomial_terms(const Expr& e, std::span<const std::string> variables) -> Result<PolynomialTerms> {
    return collect(e, variables).and_then([](const PolynomialTerms& terms) -> Result<PolynomialTerms> {
        PolynomialTerms out;
        return try_for_each(terms, [&](const auto& entry) -> Result<void> {
            const auto& [m, c] = entry;
            return simplify(c).and_then(expand).transform([&](const auto& simple) {
                if (!vanishes(simple)) {
                    out.emplace(m, simple);
                }
            });
        }).and_then([&]() -> Result<PolynomialTerms> { return std::move(out); });
    });
}

auto exponential_terms(const Expr& e, std::string_view name) -> Result<std::vector<PolynomialExponential>> {
    return elementary_form(e)
        .and_then([&](const Expr& f) { return collect_exponentials(f, Expr::symbol(std::string{name})); })
        .and_then([](const std::vector<PolynomialExponential>& terms) -> Result<std::vector<PolynomialExponential>> {
            std::vector<PolynomialExponential> out;
            return try_for_each(terms, [&](const auto& entry) -> Result<void> {
                const auto& [c, n, k] = entry;
                return elementary_form(c).transform([&](const auto& simple) {
                    if (!vanishes(simple)) {
                        out.push_back({.coefficient = simple, .power = n, .rate = k});
                    }
                });
            }).and_then([&]() -> Result<std::vector<PolynomialExponential>> { return std::move(out); });
        });
}

auto gaussian_mean(const Expr& e, std::string_view name, const Expr& mean, const Expr& variance) -> Result<Expr> {
    // 0^0 is undefined for an expression, and the mean or the variance may be 0.
    const auto power_of = [](const Expr& base, std::int64_t n) { return n == 0 ? Expr::integer(1) : Expr::power(base, Expr::integer(n)); };
    return exponential_terms(e, name).and_then([&](const std::vector<PolynomialExponential>& terms) {
        Expr sum = Expr::integer(0);
        for (const auto& [coefficient, power, rate] : terms) {
            // E x^n exp(k x) is exp(k m + k^2 v / 2) times the n-th moment of the normal law of mean m + k v:
            // the sum over j of n! / (2^j j! (n - 2 j)!) v^j (m + k v)^(n - 2 j).
            const Expr shifted = mean + rate * variance;
            BigRational ways = BigRational::from_int(1);
            Expr moment = Expr::integer(0);
            for (std::size_t j = 0; 2 * j <= power; ++j) {
                const auto left = static_cast<std::int64_t>(power - 2 * j);
                const auto factor = exact_expr(ways);
                if (!factor) {
                    return make_error<Expr>(factor.error());
                }
                moment = moment + *factor * power_of(variance, static_cast<std::int64_t>(j)) * power_of(shifted, left);
                ways = ways.multiply(BigRational::from_int(left * (left - 1)))
                           .divide(BigRational::from_int(2 * (static_cast<std::int64_t>(j) + 1)))
                           .value_or(BigRational{});  // the divisor is positive
            }
            sum = sum + coefficient * exp_of(rate * mean + rate * rate * variance / Expr::integer(2)) * moment;
        }
        return elementary_form(sum);
    });
}

}  // namespace nimblecas
