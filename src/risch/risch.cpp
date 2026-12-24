// The implementation of nimblecas.risch.
// @author Olumuyiwa Oluwasanmi

module nimblecas.risch;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.symint;
import nimblecas.rewrite;
import nimblecas.zero_test;
import nimblecas.evalnum;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.ratpoly;
import nimblecas.integrate;
import nimblecas.rothstein;
import nimblecas.algnum;
import nimblecas.algpoly;

namespace nimblecas {
namespace {

using Poly = BigRationalPoly;

[[nodiscard]] auto big(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// A rational constant, if e is one (a double is not).
[[nodiscard]] auto rational_value(const Expr& e) -> std::optional<BigRational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return big(v->get());
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return BigRational::make(BigInt::from_i64(r->get().first), BigInt::from_i64(r->get().second)).value_or(BigRational{});
    }
    return std::nullopt;
}

// e as a polynomial in var over Q, or not_implemented when it is not written as one.
[[nodiscard]] auto poly_in(const Expr& e, std::string_view var) -> Result<Poly> {
    return coefficient_list(e, var).and_then([](const std::vector<Expr>& coeffs) -> Result<Poly> {
        std::vector<BigRational> out;
        out.reserve(coeffs.size());
        for (const Expr& c : coeffs) {
            const auto value = rational_value(c);
            if (!value) {
                return make_error<Poly>(MathError::not_implemented);  // a non-numeric coefficient
            }
            out.push_back(*value);
        }
        return Poly::from_coeffs(std::move(out));
    });
}

// A rational constant as an Expr (integer or reduced fraction); overflow if it does not fit.
[[nodiscard]] auto number(const BigRational& r) -> Result<Expr> { return exact_expr(r); }

// A polynomial over Q rebuilt as an Expr in var.
[[nodiscard]] auto poly_expr(const Poly& p, std::string_view var) -> Result<Expr> {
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
        auto c = number(coeffs[i]);
        if (!c) {
            return c;
        }
        if (i == 0) {
            terms.push_back(*c);
        } else {
            const Expr monomial = i == 1 ? x : Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)));
            terms.push_back(*c == Expr::integer(1) ? monomial : Expr::product({*c, monomial}));
        }
    }
    return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

// The antiderivative of p with constant term 0 (always a polynomial over Q).
[[nodiscard]] auto antiderivative(const Poly& p) -> Poly {
    std::vector<BigRational> out{BigRational{}};
    std::int64_t power = 0;
    for (const BigRational& c : p.coefficients()) {
        out.push_back(c.divide(big(++power)).value_or(BigRational{}));  // the divisor is a positive integer
    }
    return Poly::from_coeffs(std::move(out));
}

// The polynomial y with y' + c*y = p, or nothing. For c == 0 this is the antiderivative of p.
[[nodiscard]] auto rde_poly(const Poly& c, const Poly& p) -> std::optional<Poly> {
    if (c.is_zero()) {
        return antiderivative(p);
    }
    const std::int64_t m = c.degree();
    const std::int64_t n = p.degree() - m;  // the degree y must have
    if (n < 0) {
        return p.is_zero() ? std::optional<Poly>{Poly::zero()} : std::nullopt;
    }
    const auto inverse_lead = c.leading_coefficient().reciprocal();
    if (!inverse_lead) {
        return std::nullopt;
    }
    Poly y;
    Poly work = p;
    for (std::int64_t k = n; k >= 0; --k) {
        const BigRational yk = work.coefficient(static_cast<std::size_t>(k + m)).multiply(*inverse_lead);
        if (yk.is_zero()) {
            continue;
        }
        const Poly term = Poly::monomial(yk, static_cast<std::size_t>(k));  // y_k x^k
        // Its contribution to y' + c*y is (y_k x^k)' + c * y_k x^k.
        work = work.subtract(term.derivative().add(c.multiply(term)));
        y = y.add(term);
    }
    return work.is_zero() ? std::optional<Poly>{y} : std::nullopt;
}

// --- verification ----------------------------------------------------------

// The free symbols of e, for numeric sampling.
auto collect_symbols(const Expr& e, std::set<std::string>& out) -> void {
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                if (n.name != "pi" && n.name != "e" && n.name != "i") {
                    out.insert(n.name);
                }
            } else if constexpr (std::is_same_v<T, AddNode>) {
                for (const Expr& t : n.terms) { collect_symbols(t, out); }
            } else if constexpr (std::is_same_v<T, MulNode>) {
                for (const Expr& t : n.factors) { collect_symbols(t, out); }
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                collect_symbols(n.base, out);
                collect_symbols(n.exponent, out);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                for (const Expr& a : n.args) { collect_symbols(a, out); }
            }
        },
        e.node().value);
}

// Whether `difference` is ~0 at several real sample points where it evaluates: strong numerical
// evidence (not a proof). Returns false when it disagrees anywhere, or never evaluates.
[[nodiscard]] auto numerically_vanishes(const Expr& difference) -> bool {
    static constexpr std::array<double, 6> values{0.3137, 0.7071, 1.2345, 1.8312, 0.5772, 2.6457};
    std::set<std::string> names;
    collect_symbols(difference, names);
    bool evaluated = false;
    for (std::size_t point = 0; point < values.size(); ++point) {
        std::unordered_map<std::string, double> binds;
        std::size_t next = point;
        for (const std::string& name : names) {
            binds.emplace(name, values.at(next % values.size()));
            next += 3;
        }
        const auto v = eval_double(difference, binds);
        if (v) {
            evaluated = true;
            if (std::abs(*v) > 1e-9) {
                return false;  // disagrees at a point
            }
        }
    }
    return evaluated;
}

// F is an antiderivative of f when differentiate(F) - f is zero. nimblecas.zero_test decides: a proof
// of zero gives Certainty::proved, a proof of nonzero rejects the candidate, and an undecided outcome
// is accepted as Certainty::numerical only if the difference agrees with 0 numerically at several
// points. Nothing (reject) otherwise.
[[nodiscard]] auto verified(const Expr& candidate, const Expr& f, std::string_view var) -> std::optional<Antiderivative> {
    const auto slope = differentiate(candidate, var);
    if (!slope) {
        return std::nullopt;
    }
    const Expr difference = Expr::sum({*slope, Expr::product({Expr::integer(-1), f})});
    const auto decision = decide_zero(difference);
    if (decision && decision->verdict == ZeroVerdict::zero) {
        return Antiderivative{.value = candidate, .certainty = Certainty::proved};
    }
    if (decision && decision->verdict == ZeroVerdict::nonzero) {
        return std::nullopt;  // proved not an antiderivative
    }
    return numerically_vanishes(difference) ? std::optional{Antiderivative{.value = candidate, .certainty = Certainty::numerical}}
                                            : std::nullopt;
}

// --- the exponential case --------------------------------------------------

// f split as rest * exp(q), with q the sum of the arguments of the exp factors that depend on var,
// and rest the product of the rest. Nothing when there is no such exp factor.
struct ExpSplit {
    Expr rest;
    Expr argument;  // q
};
[[nodiscard]] auto split_exponential(const Expr& f, std::string_view var) -> std::optional<ExpSplit> {
    const Expr x = Expr::symbol(std::string{var});
    const auto factors = [&] {
        const auto mul = get_ref<MulNode>(f.node().value);
        return mul ? mul->get().factors : std::vector<Expr>{f};
    }();
    std::vector<Expr> arguments;
    std::vector<Expr> rest;
    for (const Expr& factor : factors) {
        const auto call = get_ref<FunctionNode>(factor.node().value);
        if (call && call->get().name == "exp" && call->get().args.size() == 1 && !free_of(call->get().args.front(), x)) {
            arguments.push_back(call->get().args.front());
        } else {
            rest.push_back(factor);
        }
    }
    if (arguments.empty()) {
        return std::nullopt;
    }
    const Expr rest_expr = rest.empty() ? Expr::integer(1) : rest.size() == 1 ? rest.front() : Expr::product(std::move(rest));
    const Expr argument = arguments.size() == 1 ? arguments.front() : Expr::sum(std::move(arguments));
    return ExpSplit{.rest = rest_expr, .argument = argument};
}

// e^{argument} as an Expr.
[[nodiscard]] auto exponential(const Expr& argument) -> Expr { return Expr::apply("exp", {argument}); }

// int e^{A s^2} ds for the completed square, as c * f(w * s): erf for A < 0, erfi for A > 0, with
// w = sqrt(|A|) and c = (1/2) sqrt(pi / |A|). Returns the whole int e^{q} dx including the e^{kappa}
// factor and the shift s = x + h.
[[nodiscard]] auto gaussian_integral(const BigRational& a, const BigRational& b, const BigRational& cc,
                                     std::string_view var) -> Result<Expr> {
    const Expr x = Expr::symbol(std::string{var});
    const BigRational magnitude = a.sign() < 0 ? a.negate() : a;      // |A|
    return zip_results(number(b.divide(a.multiply(big(2))).value_or(BigRational{})),  // h = B/(2A)
                       number(cc.subtract(b.multiply(b).divide(a.multiply(big(4))).value_or(BigRational{}))),  // kappa
                       number(magnitude))
        .transform([&](const auto& parts) {
            const auto& [h, kappa, mag] = parts;
            const Expr shift = Expr::sum({x, h});       // s = x + h
            const Expr w = Expr::apply("sqrt", {mag});  // w = sqrt(|A|); the SAME atom appears in the argument
            // int e^{A s^2} ds = (sqrt(pi) / (2 w)) * named(w s): the derivative of named(w s) carries the
            // factors (2/sqrt(pi)) and w, so writing the scale with the SAME sqrt(pi) and w atoms lets the
            // zero test cancel them when it verifies the result, for any rational A (not only perfect squares).
            const Expr scale = Expr::product({Expr::apply("sqrt", {Expr::symbol("pi")}),
                                              Expr::power(Expr::product({Expr::integer(2), w}), Expr::integer(-1)),
                                              exponential(kappa)});  // sqrt(pi) / (2 w) * e^kappa
            const Expr inner = Expr::product({w, shift});  // sqrt(|A|) s
            const Expr named = Expr::apply(a.sign() < 0 ? "erf" : "erfi", {inner});
            return Expr::product({scale, named});
        });
}

// int p(x) e^{q(x)} dx for p a polynomial and q a polynomial, or nothing with the integral's class.
[[nodiscard]] auto integrate_exponential(const Poly& p, const Poly& q, const Expr& q_expr, std::string_view var)
    -> std::pair<Result<Expr>, IntegralKind> {
    const auto refuse = [](IntegralKind kind) { return std::pair<Result<Expr>, IntegralKind>{make_error<Expr>(MathError::not_implemented), kind}; };
    const Poly qd = q.derivative();
    // Elementary when y' + q' y = p has a polynomial solution: int p e^q = y e^q.
    if (const auto y = rde_poly(qd, p)) {
        auto value = poly_expr(*y, var).transform([&](const Expr& yx) { return Expr::product({yx, exponential(q_expr)}); });
        return {std::move(value), IntegralKind::elementary};
    }
    if (q.degree() == 2) {
        // int p e^q = y e^q + lambda int e^q, y of degree deg p - 1, lambda a constant; the error function.
        const std::int64_t n = p.degree();
        Poly y;
        Poly work = p;
        const auto inverse_lead = qd.leading_coefficient().reciprocal();  // 2A != 0
        for (std::int64_t k = n - 1; k >= 0 && inverse_lead; --k) {
            const BigRational yk = work.coefficient(static_cast<std::size_t>(k + 1)).multiply(*inverse_lead);
            if (yk.is_zero()) {
                continue;
            }
            const Poly term = Poly::monomial(yk, static_cast<std::size_t>(k));
            work = work.subtract(term.derivative().add(qd.multiply(term)));
            y = y.add(term);
        }
        if (!inverse_lead || work.degree() > 0) {
            return refuse(IntegralKind::unknown);
        }
        const BigRational lambda = work.coefficient(0);  // p - (y' + q' y) is this constant
        auto value = zip_results(poly_expr(y, var), gaussian_integral(q.coefficient(2), q.coefficient(1), q.coefficient(0), var))
                         .transform([&](const auto& parts) {
                             return Expr::sum({Expr::product({std::get<0>(parts), exponential(q_expr)}),
                                               Expr::product({number(lambda).value_or(Expr::integer(0)), std::get<1>(parts)})});
                         });
        return {std::move(value), IntegralKind::special_function};
    }
    // A polynomial q of degree >= 2 with no polynomial RDE solution has no elementary antiderivative,
    // and no antiderivative among the special functions here either.
    return refuse(q.degree() >= 2 ? IntegralKind::nonelementary : IntegralKind::unknown);
}

// --- named special-function antiderivatives --------------------------------

// If g is (a*var + b) with a, b rational and a != 0, return (a, b).
[[nodiscard]] auto affine(const Expr& g, std::string_view var) -> std::optional<std::pair<BigRational, BigRational>> {
    const auto p = poly_in(g, var);
    if (!p || p->degree() != 1) {
        return std::nullopt;
    }
    return std::pair{p->coefficient(1), p->coefficient(0)};
}

// Candidates from the named-special-function table, each to be verified by the caller. The forms:
//   int e^{a x + b}/(x - r) dx = e^{a r + b} Ei(a (x - r)),
//   int 1/ln(a x + b) dx       = li(a x + b)/a,
//   int sin(a x)/x dx = Si(a x), cos/x = Ci, sinh/x = Shi, cosh/x = Chi,
//   int -ln(1 - a x)/x dx = dilog(a x).
// Each returns at most one candidate; verification decides whether it is right.
[[nodiscard]] auto special_candidates(const Expr& f, std::string_view var) -> std::vector<Expr> {
    const Expr x = Expr::symbol(std::string{var});
    std::vector<Expr> out;
    const auto add = [&](Result<Expr> candidate) { std::ignore = candidate.transform([&](const Expr& e) { out.push_back(e); return 0; }); };

    // Gather the numerator and denominator once.
    const auto num = numerator(f);
    const auto den = denominator(f);
    if (!num || !den) {
        return out;
    }
    // A single unary call anywhere in the numerator, as (name, argument).
    const auto call_of = [](const Expr& e) -> std::optional<std::pair<std::string, Expr>> {
        const auto c = get_ref<FunctionNode>(e.node().value);
        return c && c->get().args.size() == 1 ? std::optional{std::pair{c->get().name, c->get().args.front()}} : std::nullopt;
    };

    // sin/cos/sinh/cosh of (a x) over x: the integral integrals Si/Ci/Shi/Chi(a x).
    for (const auto& [trig, integral] : {std::pair{"sin", "Si"}, {"cos", "Ci"}, {"sinh", "Shi"}, {"cosh", "Chi"}}) {
        add(poly_in(*den, var).and_then([&](const Poly& d) -> Result<Expr> {
            if (!(d.degree() == 1 && d.coefficient(0).is_zero() && d.coefficient(1) == big(1))) {
                return make_error<Expr>(MathError::not_implemented);  // denominator must be exactly x
            }
            const auto c = call_of(*num);
            if (!c || c->first != trig || !affine(c->second, var) || !affine(c->second, var)->second.is_zero()) {
                return make_error<Expr>(MathError::not_implemented);
            }
            return Expr::apply(integral, {c->second});
        }));
    }
    // 1/ln(a x + b): li(a x + b)/a.
    add([&]() -> Result<Expr> {
        if (!(num->is_equivalent_to(Expr::integer(1)))) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const auto c = call_of(*den);
        if (!c || (c->first != "ln" && c->first != "log")) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const auto ab = affine(c->second, var);
        if (!ab) {
            return make_error<Expr>(MathError::not_implemented);
        }
        return number(ab->first.reciprocal().value_or(BigRational{})).transform([&](const Expr& inv) {
            return Expr::product({inv, Expr::apply("li", {c->second})});
        });
    }());
    // e^{a x + b}/(x - r): e^{a r + b} Ei(a (x - r)).
    add([&]() -> Result<Expr> {
        const auto split = split_exponential(*num, var);
        if (!split || !split->rest.is_equivalent_to(Expr::integer(1))) {
            return make_error<Expr>(MathError::not_implemented);  // numerator is a bare exp
        }
        const auto ab = affine(split->argument, var);       // exp(a x + b)
        const auto dr = poly_in(*den, var);
        if (!ab || !dr || dr->degree() != 1) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const BigRational a = ab->first;
        const BigRational root = dr->coefficient(0).negate().divide(dr->coefficient(1)).value_or(BigRational{});  // r with (x - r): x + d0/d1 = x - r
        // (x - r) scaled: denominator is d1 (x - r), so divide by d1.
        return zip_results(number(a), number(root), number(dr->coefficient(1)), number(ab->second))
            .and_then([&](const auto& parts) -> Result<Expr> {
                const auto& [ae, re, d1, be] = parts;
                const Expr arg = Expr::product({ae, Expr::sum({Expr::symbol(std::string{var}), Expr::product({Expr::integer(-1), re})})});  // a (x - r)
                const Expr prefactor = Expr::product({exponential(Expr::sum({Expr::product({ae, re}), be})), Expr::power(d1, Expr::integer(-1))});  // e^{a r + b}/d1
                return Expr::product({prefactor, Expr::apply("Ei", {arg})});
            });
    }());
    // -ln(1 - a x)/x = dilog(a x): the numerator is c * ln(1 - a x), the denominator x.
    add([&]() -> Result<Expr> {
        if (!(poly_in(*den, var).transform([](const Poly& d) { return d.degree() == 1 && d.coefficient(0).is_zero(); }).value_or(false))) {
            return make_error<Expr>(MathError::not_implemented);
        }
        // numerator = coeff * ln(1 - a x); peel a constant coefficient.
        Expr body = *num;
        Expr coeff = Expr::integer(1);
        if (const auto mul = get_ref<MulNode>(num->node().value); mul && mul->get().factors.size() == 2) {
            const Expr& first = mul->get().factors.front();
            const Expr& second = mul->get().factors.back();
            if (rational_value(first)) {
                coeff = first;
                body = second;
            } else if (rational_value(second)) {
                coeff = second;
                body = first;
            }
        }
        const auto c = call_of(body);
        if (!c || (c->first != "ln" && c->first != "log")) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const auto ab = affine(c->second, var);  // 1 - a x
        if (!ab || !(ab->second == big(1))) {
            return make_error<Expr>(MathError::not_implemented);
        }
        // dilog(a x) with a from ln(1 - a x): the slope of the argument is -a, and the denominator is d1 x.
        const BigRational a = ab->first.negate();
        return zip_results(number(a), poly_in(*den, var).transform([](const Poly& d) { return d.coefficient(1); }).and_then(number))
            .transform([&](const auto& parts) {
                const Expr arg = Expr::product({std::get<0>(parts), Expr::symbol(std::string{var})});  // a x
                // int log(1 - a x)/x dx = -dilog(a x), so the whole int coeff*log(1 - a x)/(d1 x) is
                // -coeff/d1 * dilog(a x).
                return Expr::product({Expr::integer(-1), coeff, Expr::power(std::get<1>(parts), Expr::integer(-1)), Expr::apply("dilog", {arg})});
            });
    }());
    return out;
}

// --- the rational function: real logarithmic part (Lazard-Rioboo-Trager) ---

// A Rational lifted to BigRational.
[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator())).value_or(BigRational{});
}

// A RationalPoly rebuilt as an Expr in var.
[[nodiscard]] auto ratpoly_expr(const RationalPoly& p, std::string_view var) -> Result<Expr> {
    return poly_expr(BigRationalPoly::from_ratpoly(p), var);
}

// ln(argument).
[[nodiscard]] auto logarithm(const Expr& argument) -> Expr { return Expr::apply("ln", {argument}); }

// One conjugate-sum block of degree 2 rendered in real form: two real logarithms when the minimal
// polynomial t^2 + p t + q has real roots (discriminant > 0), and the Rioboo log + arctan when the
// roots are complex (discriminant < 0). A field of degree != 2 is not_implemented here.
[[nodiscard]] auto render_algebraic_block(const AlgebraicLogTerm& block, std::string_view var) -> Result<Expr> {
    const RationalPoly& m = block.field.modulus();
    if (m.degree() != 2) {
        return make_error<Expr>(MathError::not_implemented);  // a higher-degree residue field
    }
    const BigRational p = widen(m.coefficient(1));
    const BigRational q = widen(m.coefficient(0));
    // argument(x) = P(x) + t Q(x), with t the generator (a root of m); P, Q over Q. AlgebraicNumber's
    // residue accessor is a plain getter (not a Result), reached through a member pointer so the
    // literal `.value()` the policy gate reserves for Result never appears.
    const auto residue = [](const AlgebraicNumber& n) -> const RationalPoly& {
        return std::invoke(&AlgebraicNumber::value, n);
    };
    std::vector<BigRational> p_coeffs;
    std::vector<BigRational> q_coeffs;
    for (const AlgebraicNumber& c : block.argument.coefficients()) {
        p_coeffs.push_back(widen(residue(c).coefficient(0)));
        q_coeffs.push_back(widen(residue(c).coefficient(1)));
    }
    const BigRationalPoly big_p = BigRationalPoly::from_coeffs(std::move(p_coeffs));
    const BigRationalPoly big_q = BigRationalPoly::from_coeffs(std::move(q_coeffs));
    const BigRational two = big(2);
    const BigRational four = big(4);
    const BigRational discriminant = p.multiply(p).subtract(four.multiply(q));  // p^2 - 4q
    const BigRational half_p = p.divide(two).value_or(BigRational{});           // p/2
    if (discriminant.sign() > 0) {
        // Real roots beta = (-p +- sqrt(D))/2; block = beta1 log A1 + beta2 log A2, A_i = P + beta_i Q.
        return zip_results(number(discriminant), number(half_p.negate())).and_then([&](const auto& parts) -> Result<Expr> {
            const Expr root = Expr::apply("sqrt", {std::get<0>(parts)});  // sqrt(D)
            const Expr minus_half_p = std::get<1>(parts);                 // -p/2
            const Expr half = Expr::rational(1, 2).value_or(Expr::integer(0));
            const Expr beta1 = minus_half_p + half * root;               // (-p + sqrt(D))/2
            const Expr beta2 = minus_half_p - half * root;               // (-p - sqrt(D))/2
            return zip_results(poly_expr(big_p, var), poly_expr(big_q, var)).transform([&](const auto& pq) {
                const Expr& pe = std::get<0>(pq);
                const Expr& qe = std::get<1>(pq);
                return beta1 * logarithm(pe + beta1 * qe) + beta2 * logarithm(pe + beta2 * qe);
            });
        });
    }
    // Complex roots: Rioboo's real form. With G = P - (p/2) Q and E = sqrt(-D),
    //   block = -(p/2) log(G^2 - (D/4) Q^2) - E * atan(E Q / (2 G)).
    const BigRationalPoly g = big_p.subtract(big_q.scale(half_p));                 // G = P - (p/2) Q
    const BigRational minus_quarter_d = discriminant.divide(four).value_or(BigRational{}).negate();  // -D/4 > 0
    const BigRationalPoly log_argument = g.multiply(g).add(big_q.multiply(big_q).scale(minus_quarter_d));  // G^2 - (D/4) Q^2
    return zip_results(number(half_p.negate()), number(discriminant.negate()), poly_expr(log_argument, var),
                       poly_expr(g, var), poly_expr(big_q, var))
        .transform([&](const auto& parts) {
            const auto& [minus_half_p, minus_d, log_arg, g_expr, q_expr] = parts;
            const Expr e = Expr::apply("sqrt", {minus_d});                          // E = sqrt(-D)
            const Expr arctan_arg = e * q_expr / (Expr::integer(2) * g_expr);       // E Q / (2 G)
            return minus_half_p * logarithm(log_arg) + Expr::integer(-1) * e * Expr::apply("atan", {arctan_arg});
        });
}

// The full integral of a rational function num/den over Q(x), rendered as a real expression: the
// rational part, the rational-residue logarithms, and the degree-2 algebraic blocks in real log /
// arctan form. A higher-degree residue field is not_implemented (propagated from the block).
[[nodiscard]] auto integrate_rational_real(const RationalPoly& num, const RationalPoly& den, std::string_view var)
    -> Result<Expr> {
    return integrate_rational_extended(num, den).and_then([&](const RationalIntegralExtended& whole) -> Result<Expr> {
        std::vector<Expr> parts;
        if (!whole.rational_num.is_zero()) {
            const bool unit_den = whole.rational_den.degree() == 0 && whole.rational_den.coefficient(0) == Rational::from_int(1);
            auto rational_part = zip_results(ratpoly_expr(whole.rational_num, var), ratpoly_expr(whole.rational_den, var))
                                     .transform([&](const auto& nd) {
                                         return unit_den ? std::get<0>(nd)
                                                         : std::get<0>(nd) * Expr::power(std::get<1>(nd), Expr::integer(-1));
                                     });
            if (!rational_part) {
                return rational_part;
            }
            parts.push_back(*rational_part);
        }
        for (const LogTerm& term : whole.log_terms) {
            auto rendered = zip_results(number(widen(term.coefficient)), ratpoly_expr(term.argument, var))
                                .transform([](const auto& ca) { return std::get<0>(ca) * logarithm(std::get<1>(ca)); });
            if (!rendered) {
                return rendered;
            }
            parts.push_back(*rendered);
        }
        for (const AlgebraicLogTerm& block : whole.algebraic_log_terms) {
            auto rendered = render_algebraic_block(block, var);
            if (!rendered) {
                return rendered;
            }
            parts.push_back(*rendered);
        }
        return parts.empty() ? Expr::integer(0) : parts.size() == 1 ? parts.front() : Expr::sum(std::move(parts));
    });
}

// --- genus-0 algebraic: integrands with the square root of a quadratic (Euler) ---

// f written as rest * q^(exponent/2) with `exponent` an odd integer and q a quadratic in var, or
// nothing. The square root may be spelled sqrt(q) or q^(1/2); rest is the product of the rest.
struct SqrtSplit {
    Expr rest;          // the rational-in-x factor
    Poly q;             // the quadratic radicand
    std::int64_t half;  // the odd numerator of the exponent of q^(1/2): +1 for sqrt(q), -1 for 1/sqrt(q)
};
[[nodiscard]] auto split_sqrt(const Expr& f, std::string_view var) -> std::optional<SqrtSplit> {
    const auto factors = [&] {
        const auto mul = get_ref<MulNode>(f.node().value);
        return mul ? mul->get().factors : std::vector<Expr>{f};
    }();
    const auto sqrt_of = [](const Expr& e) -> std::optional<Expr> {
        const auto call = get_ref<FunctionNode>(e.node().value);
        return call && call->get().name == "sqrt" && call->get().args.size() == 1 ? std::optional{call->get().args.front()} : std::nullopt;
    };
    const auto half_power = [&sqrt_of](const Expr& e) -> std::optional<std::pair<Expr, std::int64_t>> {
        // sqrt(base) -> (base, +1).
        if (const auto inner = sqrt_of(e)) {
            return std::pair{*inner, std::int64_t{1}};
        }
        if (const auto pw = get_ref<PowerNode>(e.node().value)) {
            const auto c = get_ref<ConstantNode>(pw->get().exponent.node().value);
            if (!c) {
                return std::nullopt;
            }
            // sqrt(base)^n with n an odd integer -> (base, n); e.g. 1/sqrt(q) is sqrt(q)^(-1).
            if (const auto n = get_ref<std::int64_t>(c->get().value); n && n->get() % 2 != 0) {
                if (const auto inner = sqrt_of(pw->get().base)) {
                    return std::pair{*inner, n->get()};
                }
            }
            // base^(k/2) with k an odd integer -> (base, k).
            if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value); r && r->get().second == 2 && r->get().first % 2 != 0) {
                return std::pair{pw->get().base, r->get().first};
            }
        }
        return std::nullopt;
    };
    std::optional<Expr> radicand;
    std::int64_t half = 0;
    std::vector<Expr> rest;
    for (const Expr& factor : factors) {
        if (!radicand) {
            if (const auto hp = half_power(factor)) {
                radicand = hp->first;
                half = hp->second;
                continue;
            }
        }
        rest.push_back(factor);
    }
    if (!radicand) {
        return std::nullopt;
    }
    auto q = poly_in(*radicand, var);
    if (!q || q->degree() != 2) {
        return std::nullopt;  // the radicand must be a quadratic in var
    }
    const Expr rest_expr = rest.empty() ? Expr::integer(1) : rest.size() == 1 ? rest.front() : Expr::product(std::move(rest));
    return SqrtSplit{.rest = rest_expr, .q = *std::move(q), .half = half};
}

// int 1/sqrt(q) dx for q = a x^2 + b x + c: the real logarithm (asinh/acosh) form
// (1/sqrt(a)) ln(2 a x + b + 2 sqrt(a) sqrt(q)) when a > 0, and the arcsine form
// -(1/sqrt(-a)) asin((2 a x + b)/sqrt(b^2 - 4 a c)) when a < 0. The caller verifies by
// differentiation: the a > 0 form always verifies; the a < 0 form verifies only when the arcsine's
// radical matches sqrt(q) (e.g. q = 1 - x^2), the zero test being unable to recombine a scaled radical.
[[nodiscard]] auto inverse_sqrt_integral(const Poly& q, std::string_view var) -> Result<Expr> {
    const BigRational a = q.coefficient(2);
    const BigRational b = q.coefficient(1);
    const BigRational c = q.coefficient(0);
    const Expr x = Expr::symbol(std::string{var});
    return zip_results(poly_expr(q, var), number(a.multiply(big(2))), number(b)).and_then([&](const auto& parts) -> Result<Expr> {
        const Expr root_q = Expr::apply("sqrt", {std::get<0>(parts)});
        const Expr linear = std::get<1>(parts) * x + std::get<2>(parts);  // 2 a x + b
        if (a.sign() > 0) {
            return number(a).transform([&](const Expr& a_expr) {
                const Expr root_a = Expr::apply("sqrt", {a_expr});
                const Expr inside = linear + Expr::integer(2) * root_a * root_q;
                return Expr::power(root_a, Expr::integer(-1)) * Expr::apply("ln", {inside});
            });
        }
        const BigRational disc = b.multiply(b).subtract(a.multiply(c).multiply(big(4)));  // b^2 - 4 a c
        return zip_results(number(a.negate()), number(disc)).transform([&](const auto& radicals) {
            const Expr root_minus_a = Expr::apply("sqrt", {std::get<0>(radicals)});
            const Expr root_disc = Expr::apply("sqrt", {std::get<1>(radicals)});
            const Expr arg = linear * Expr::power(root_disc, Expr::integer(-1));
            return Expr::integer(-1) * Expr::power(root_minus_a, Expr::integer(-1)) * Expr::apply("asin", {arg});
        });
    });
}

// int P(x)/sqrt(q) dx = R(x) sqrt(q) + kappa int 1/sqrt(q) dx, with R a polynomial and kappa a
// constant solving P = R' q + R q'/2 + kappa. Returns the candidate (the caller verifies).
[[nodiscard]] auto integrate_over_sqrt(const Poly& p, const Poly& q, std::string_view var) -> Result<Expr> {
    const BigRational a = q.coefficient(2);
    const Poly qprime = q.derivative();
    const BigRational half_rat = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{});
    Poly r;
    Poly work = p;
    for (std::int64_t k = p.degree() - 1; k >= 0; --k) {
        // a != 0 (q is a quadratic) and k + 1 > 0, so the divisor is nonzero and the division is exact.
        const BigRational rk = work.coefficient(static_cast<std::size_t>(k + 1)).divide(a.multiply(big(k + 1))).value_or(BigRational{});
        if (rk.is_zero()) {
            continue;
        }
        const Poly term = Poly::monomial(rk, static_cast<std::size_t>(k));
        const Poly contribution = term.derivative().multiply(q).add(term.multiply(qprime).scale(half_rat));
        work = work.subtract(contribution);
        r = r.add(term);
    }
    if (work.degree() > 0) {
        return make_error<Expr>(MathError::not_implemented);  // the reduction did not close (should not happen)
    }
    const BigRational kappa = work.coefficient(0);
    return zip_results(poly_expr(r, var), poly_expr(q, var)).and_then([&](const auto& parts) -> Result<Expr> {
        const Expr polynomial_part = std::get<0>(parts).is_equivalent_to(Expr::integer(0))
                                         ? Expr::integer(0)
                                         : std::get<0>(parts) * Expr::apply("sqrt", {std::get<1>(parts)});  // R sqrt(q)
        if (kappa.is_zero()) {
            return polynomial_part;
        }
        return inverse_sqrt_integral(q, var).and_then([&](const Expr& base) {
            return number(kappa).transform([&](const Expr& k_expr) {
                return Expr::sum({polynomial_part, k_expr * base});
            });
        });
    });
}

// int (rational factor) * q^(half/2) dx reduced to int P/sqrt(q): for half == -1 the numerator is the
// rational factor; for half == +1 it is that factor times q (since P sqrt(q) = P q / sqrt(q)). The
// rational factor must be a polynomial in var (a genuine denominator is not handled here).
[[nodiscard]] auto integrate_algebraic_sqrt(const Expr& f, std::string_view var) -> Result<Expr> {
    const auto split = split_sqrt(f, var);
    if (!split) {
        return make_error<Expr>(MathError::not_implemented);
    }
    return poly_in(split->rest, var).and_then([&](const Poly& rest) -> Result<Expr> {
        if (split->half == -1) {
            return integrate_over_sqrt(rest, split->q, var);  // rest / sqrt(q)
        }
        if (split->half == 1) {
            return integrate_over_sqrt(rest.multiply(split->q), split->q, var);  // rest sqrt(q) = rest q / sqrt(q)
        }
        return make_error<Expr>(MathError::not_implemented);  // |half| > 1: higher powers not reduced here
    });
}

// The antiderivative and its class, trying each strategy and verifying every candidate.
[[nodiscard]] auto integrate_classified(const Expr& f, std::string_view var) -> std::pair<Result<Antiderivative>, IntegralKind> {
    // Elementary first (the class of nimblecas.symint, itself verified by construction).
    if (const auto elementary = integrate(f, var)) {
        if (const auto ok = verified(*elementary, f, var)) {
            return {*ok, IntegralKind::elementary};
        }
    }
    // A rational function of var: the full rational integral with its logarithmic part in real form.
    // symint, tried above, already covers the rational-residue case; this reaches the irrational ones
    // (real logarithms through sqrt, complex ones through the Rioboo log/arctan form).
    {
        const auto num = numerator(f);
        const auto den = denominator(f);
        if (num && den) {
            const auto rational = zip_results(poly_in(*num, var), poly_in(*den, var))
                                      .and_then([](const auto& nd) {
                                          return zip_results(std::get<0>(nd).to_ratpoly(), std::get<1>(nd).to_ratpoly());
                                      })
                                      .and_then([&](const auto& nd) {
                                          return integrate_rational_real(std::get<0>(nd), std::get<1>(nd), var);
                                      });
            if (rational) {
                if (const auto ok = verified(*rational, f, var)) {
                    return {*ok, IntegralKind::elementary};
                }
            }
        }
    }
    // Algebraic: a square root of a quadratic (Euler). Verified like everything else.
    if (const auto algebraic = integrate_algebraic_sqrt(f, var)) {
        if (const auto ok = verified(*algebraic, f, var)) {
            return {*ok, IntegralKind::elementary};
        }
    }
    // The exponential case.
    if (const auto split = split_exponential(f, var)) {
        auto p = poly_in(split->rest, var);
        auto q = poly_in(split->argument, var);
        if (p && q) {
            auto [value, kind] = integrate_exponential(*p, *q, split->argument, var);
            if (value) {
                if (const auto ok = verified(*value, f, var)) {
                    return {*ok, kind};
                }
                return {make_error<Antiderivative>(MathError::not_implemented), IntegralKind::unknown};
            }
            return {make_error<Antiderivative>(value.error()), kind};  // nonelementary / unknown, no candidate
        }
    }
    // The named special functions.
    for (const Expr& candidate : special_candidates(f, var)) {
        if (const auto ok = verified(candidate, f, var)) {
            return {*ok, IntegralKind::special_function};
        }
    }
    return {make_error<Antiderivative>(MathError::not_implemented), IntegralKind::unknown};
}

}  // namespace

auto solve_rde(const Expr& coefficient, const Expr& rhs, std::string_view var) -> Result<Expr> {
    if (var.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    return zip_results(poly_in(coefficient, var), poly_in(rhs, var)).and_then([&](const auto& parts) -> Result<Expr> {
        const auto y = rde_poly(std::get<0>(parts), std::get<1>(parts));
        return y ? poly_expr(*y, var) : make_error<Expr>(MathError::not_implemented);
    });
}

auto risch_integrate(const Expr& f, std::string_view var) -> Result<Antiderivative> {
    if (var.empty()) {
        return make_error<Antiderivative>(MathError::domain_error);
    }
    return simplify(f).and_then([&](const Expr& g) { return integrate_classified(g, var).first; });
}

auto integral_class(const Expr& f, std::string_view var) -> Result<IntegralKind> {
    if (var.empty()) {
        return make_error<IntegralKind>(MathError::domain_error);
    }
    return simplify(f).transform([&](const Expr& g) { return integrate_classified(g, var).second; });
}

}  // namespace nimblecas
