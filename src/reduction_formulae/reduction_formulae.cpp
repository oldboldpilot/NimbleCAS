// The implementation of nimblecas.reduction_formulae.
// @author Olumuyiwa Oluwasanmi

module nimblecas.reduction_formulae;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.symint;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using Q = BigRational;

constexpr std::int64_t kMostTrig = 128;
constexpr std::int64_t kMostOrder = 64;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto call(std::string name, const Expr& u) -> Expr { return Expr::apply(std::move(name), {u}); }
auto fraction(std::int64_t p, std::int64_t q) -> Q { return Q::make(BigInt::from_i64(p), BigInt::from_i64(q)).value_or(Q{}); }
auto is_zero(const Expr& e) -> bool { return simplify(e).transform([](const Expr& s) { return s == num(0); }).value_or(false); }
auto inverse(const Expr& e) -> Expr { return Expr::power(e, num(-1)); }

auto whole_number(const Expr& e) -> std::optional<std::int64_t> {
    const auto s = simplify(e);
    const auto c = s ? get_ref<ConstantNode>(s->node().value) : std::nullopt;
    const auto n = c ? get_ref<std::int64_t>(c->get().value) : std::nullopt;
    return n ? std::optional{n->get()} : std::nullopt;
}

struct Linear {
    Expr slope;
    Expr offset;
};
auto linear_in(const Expr& u, std::string_view x) -> Result<Linear> {
    const std::array<std::string, 1> names{std::string{x}};
    return polynomial_terms(u, names).and_then([](const PolynomialTerms& terms) -> Result<Linear> {
        Linear out{num(0), num(0)};
        for (const auto& [powers, c] : terms) {
            if (powers.front() > 1) {
                return make_error<Linear>(MathError::domain_error);
            }
            (powers.front() == 1 ? out.slope : out.offset) = c;
        }
        return is_zero(out.slope) ? make_error<Linear>(MathError::domain_error) : Result<Linear>{out};
    });
}

// --- Sines and cosines -----------------------------------------------------------------------

// The integral of s^m c^n in u, s = sin u and c = cos u, one exponent at a time towards -1, 0 or 1.
auto sine_cosine(std::int64_t m, std::int64_t n, const Expr& u) -> Result<Expr> {
    const Expr s = call("sin", u);
    const Expr c = call("cos", u);
    std::vector<Expr> terms;
    Q factor = Q::from_int(1);
    const auto add = [&](const Q& q, const Expr& value) {
        return exact_expr(factor.multiply(q)).transform([&](const Expr& k) { terms.push_back(k * value); });
    };
    const auto monomial = [&](std::int64_t i, std::int64_t j) { return Expr::power(s, num(i)) * Expr::power(c, num(j)); };
    const auto log_square = [](const Expr& e) { return call("ln", Expr::power(e, num(2))); };
    const auto finish = [&](const Q& q, const Expr& value) { return add(q, value).and_then([&] { return simplify(Expr::sum(terms)); }); };
    const Q half = fraction(1, 2);
    std::optional<Result<Expr>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        if (m == 0 && n == 0) {
            decided = finish(Q::from_int(1), u);
            return {};
        }
        if (n == 1) {
            decided = m == -1 ? finish(half, log_square(s)) : finish(fraction(1, m + 1), Expr::power(s, num(m + 1)));
            return {};
        }
        if (m == 1) {
            decided = n == -1 ? finish(half.negate(), log_square(c)) : finish(fraction(-1, n + 1), Expr::power(c, num(n + 1)));
            return {};
        }
        if (m == 0 && n == -1) {
            decided = finish(half, call("ln", (num(1) + s) / (num(1) - s)));
            return {};
        }
        if (n == 0 && m == -1) {
            decided = finish(half, call("ln", (num(1) - c) / (num(1) + c)));
            return {};
        }
        if (m == -1 && n == -1) {
            decided = finish(half, log_square(s / c));
            return {};
        }
        Result<void> done;
        Q next;
        if (m + n == 0) {  // powers of the tangent or the cotangent
            const std::int64_t k = std::abs(m);
            done = add(fraction(m > 0 ? 1 : -1, k - 1), m > 0 ? monomial(k - 1, 1 - k) : monomial(1 - k, k - 1));
            next = Q::from_int(-1);
            m += m > 0 ? -2 : 2;
            n += n < 0 ? 2 : -2;
        } else if (n >= 2) {
            done = add(fraction(1, m + n), monomial(m + 1, n - 1));
            next = fraction(n - 1, m + n);
            n -= 2;
        } else if (m >= 2) {
            done = add(fraction(-1, m + n), monomial(m - 1, n + 1));
            next = fraction(m - 1, m + n);
            m -= 2;
        } else if (n <= -2) {
            done = add(fraction(-1, n + 1), monomial(m + 1, n + 1));
            next = fraction(m + n + 2, n + 1);
            n += 2;
        } else {
            done = add(fraction(1, m + 1), monomial(m + 1, n + 1));
            next = fraction(m + n + 2, m + 1);
            m += 2;
        }
        return done.and_then([&]() -> Result<void> {
            factor = factor.multiply(next);
            if (factor.is_zero()) {
                decided = simplify(Expr::sum(terms));
                return {};
            }
            return {};
        });
    }).and_then([&]() -> Result<Expr> { return *std::move(decided); });
}

// --- Products with powers of x -----------------------------------------------------------------

// The integral of x^n exp(v) times 1, sin(u) or cos(u): with E the antiderivative of the function that x^n
// multiplies, x^n E - n times the integral of x^(n-1) E, and E is made of the same functions.
struct Wave {
    std::optional<Expr> exponent;  // v
    std::optional<Expr> angle;     // u
    bool sine = false;
};
auto power_wave(std::int64_t n, const Wave& wave, std::string_view name) -> Result<Expr> {
    const Expr x = Expr::symbol(std::string{name});
    const Expr zero = num(0);
    const auto slope = [&](const std::optional<Expr>& e) { return e ? linear_in(*e, name).transform([](const Linear& l) { return l.slope; }) : Result<Expr>{zero}; };
    return zip_results(slope(wave.exponent), slope(wave.angle)).and_then([&](const auto& slopes) -> Result<Expr> {
        const auto& [a, b] = slopes;
        const Expr down = inverse(a * a + b * b);
        const Expr growth = wave.exponent ? call("exp", *wave.exponent) : num(1);
        const Expr s = wave.angle ? call("sin", *wave.angle) : zero;
        const Expr c = wave.angle ? call("cos", *wave.angle) : num(1);
        // p sin + q cos multiplies x^k and still has to be integrated.
        Expr p = wave.sine ? num(1) : zero;
        Expr q = wave.sine ? zero : num(1);
        std::vector<Expr> terms;
        std::int64_t k = n;
        return try_repeat([&] { return k >= 0; }, [&]() -> Result<void> {
            // The antiderivative of exp(v) (p sin u + q cos u) is exp(v) (P sin u + R cos u).
            return zip_results(simplify((a * p + b * q) * down), simplify((a * q - b * p) * down)).transform([&](const auto& next) {
                const auto& [up, right] = next;
                terms.push_back((k == 0 ? num(1) : Expr::power(x, num(k))) * growth * (up * s + right * c));
                p = num(-k) * up;
                q = num(-k) * right;
                --k;
            });
        }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(terms)); });
    });
}

auto power_logarithm(const Expr& m, std::int64_t n, std::string_view name) -> Result<Expr> {
    const Expr x = Expr::symbol(std::string{name});
    const Expr log = call("ln", x);
    const Expr up = m + num(1);
    if (is_zero(up)) {
        return exact_expr(fraction(1, n + 1)).and_then([&](const Expr& k) { return simplify(k * Expr::power(log, num(n + 1))); });
    }
    std::vector<Expr> terms;
    Expr factor = inverse(up);
    for (std::int64_t k = n; k >= 0; --k) {
        terms.push_back(factor * (k == 0 ? num(1) : Expr::power(log, num(k))));
        factor = simplify(num(-k) * factor * inverse(up)).value_or(num(0));
        if (k > 0 && factor == num(0)) {
            return make_error<Expr>(MathError::overflow);
        }
    }
    return simplify(up).and_then([&](const Expr& exponent) { return simplify(Expr::power(x, exponent) * Expr::sum(terms)); });
}

// (x^2 + c)^(-n) for a number c > 0.
auto quadratic(const Expr& c, std::int64_t n, std::string_view name) -> Result<Expr> {
    const auto size = enclose(c, {});
    if (!size || size->value <= size->radius) {
        return make_error<Expr>(MathError::not_implemented);
    }
    const Expr x = Expr::symbol(std::string{name});
    const Expr base = x * x + c;
    std::vector<Expr> terms;
    Expr factor = num(1);
    for (std::int64_t k = n; k > 1; --k) {
        const Expr down = inverse(num(2 * k - 2) * c);
        terms.push_back(factor * x * down * Expr::power(base, num(1 - k)));
        const auto next = simplify(factor * num(2 * k - 3) * down);
        if (!next) {
            return next;
        }
        factor = *next;
    }
    return real_form(Expr::apply("sqrt", {c})).and_then([&](const auto& exact_root) -> Result<Expr> {
        const Expr& root = exact_root;
        terms.push_back(factor * call("atan", x / root) / root);
        return elementary_form(Expr::sum(terms));
    });
}

// --- Steps that repeat ---------------------------------------------------------------------------

auto hyperbolic(ReductionFamily family, std::int64_t n, const Expr& u, std::string_view x) -> Result<Expr> {
    ReducibleIntegral now{.family = family, .order = num(n), .argument = u};
    std::vector<Expr> terms;
    Expr factor = num(1);
    for (; n > 1; n -= 2) {
        const auto step = reduction_step(now, x);
        const auto next = step.and_then([&](const ReductionStep& s) { return simplify(factor * s.factor); });
        if (!step || !next) {
            return next;
        }
        terms.push_back(factor * step->boundary);
        factor = *next;
        now = step->rest;
    }
    return linear_in(u, x).and_then([&](const Linear& l) {
        const Expr last = n == 0                                          ? u
                          : family == ReductionFamily::hyperbolic_sine    ? call("cosh", u)
                          : family == ReductionFamily::hyperbolic_cosine  ? call("sinh", u)
                          : family == ReductionFamily::hyperbolic_tangent ? call("ln", call("cosh", u))
                                                                          : call("atan", call("sinh", u));
        terms.push_back(factor * last / l.slope);
        return simplify(Expr::sum(terms));
    });
}

// --- Reading a term ------------------------------------------------------------------------------

struct Term {
    std::vector<Expr> constants;
    Expr power = num(0);                         // of x
    std::int64_t log_power = 0;                  // of ln(x)
    std::vector<Expr> exponents;                 // of e
    std::optional<Expr> angle;                   // of the circular functions
    std::int64_t sines = 0;
    std::int64_t cosines = 0;
    std::optional<std::pair<ReductionFamily, Expr>> hyperbolic;
    std::int64_t hyperbolic_order = 0;
    std::optional<Linear> quadratic;             // slope x^2 + offset
    std::int64_t quadratic_order = 0;
};

class Reader {
public:
    explicit Reader(std::string_view x) : name_(x), x_(Expr::symbol(std::string{x})) {}

    // Whether the term is made of known factors.
    [[nodiscard]] auto read(const Expr& e) -> bool {
        const auto product = get_ref<MulNode>(e.node().value);
        return product ? std::ranges::all_of(product->get().factors, [&](const Expr& f) { return read(f); }) : factor(e, num(1));
    }
    [[nodiscard]] auto term() const -> const Term& { return term_; }

private:
    auto factor(const Expr& e, const Expr& exponent) -> bool {
        if (free_of(e, x_)) {
            if (free_of(exponent, x_)) {
                term_.constants.push_back(Expr::power(e, exponent));
                return true;
            }
            term_.exponents.push_back(e == Expr::symbol("e") ? exponent : exponent * call("ln", e));
            return e == Expr::symbol("e") || get_ref<ConstantNode>(e.node().value) || get_ref<SymbolNode>(e.node().value);
        }
        if (!free_of(exponent, x_)) {
            return false;
        }
        if (e == x_) {
            term_.power = term_.power + exponent;
            return true;
        }
        if (const auto p = get_ref<PowerNode>(e.node().value)) {
            const bool whole = whole_number(exponent).has_value();
            return whole && factor(p->get().base, p->get().exponent * exponent);
        }
        if (const auto m = get_ref<MulNode>(e.node().value)) {
            return whole_number(exponent).has_value() && std::ranges::all_of(m->get().factors, [&](const Expr& part) { return factor(part, exponent); });
        }
        if (const auto f = get_ref<FunctionNode>(e.node().value); f && f->get().args.size() == 1) {
            return function(f->get().name, f->get().args.front(), exponent);
        }
        return squares(e, exponent);
    }
    auto function(const std::string& name, const Expr& u, const Expr& exponent) -> bool {
        if (name == "exp") {
            term_.exponents.push_back(u * exponent);
            return true;
        }
        const auto n = whole_number(exponent);
        if (!n || std::abs(*n) > kMostTrig) {
            return false;
        }
        if ((name == "ln" || name == "log") && u == x_) {
            term_.log_power += *n;
            return true;
        }
        static const std::map<std::string, std::pair<int, int>, std::less<>> circular{{"sin", {1, 0}}, {"cos", {0, 1}}, {"tan", {1, -1}}, {"cot", {-1, 1}}, {"sec", {0, -1}}, {"csc", {-1, 0}}};
        if (const auto found = circular.find(name); found != circular.end()) {
            if (term_.angle && !(*term_.angle == u)) {
                return false;
            }
            term_.angle = u;
            term_.sines += *n * found->second.first;
            term_.cosines += *n * found->second.second;
            return true;
        }
        static const std::map<std::string, ReductionFamily, std::less<>> families{{"sinh", ReductionFamily::hyperbolic_sine}, {"cosh", ReductionFamily::hyperbolic_cosine},
                                                                                {"tanh", ReductionFamily::hyperbolic_tangent}, {"sech", ReductionFamily::hyperbolic_secant}};
        const auto found = families.find(name);
        if (found == families.end() || term_.hyperbolic) {
            return false;
        }
        const bool turned = found->second == ReductionFamily::hyperbolic_cosine && *n < 0;
        term_.hyperbolic = std::pair{turned ? ReductionFamily::hyperbolic_secant : found->second, u};
        term_.hyperbolic_order = turned ? -*n : *n;
        return term_.hyperbolic_order > 0;
    }
    auto squares(const Expr& e, const Expr& exponent) -> bool {
        const auto n = whole_number(exponent);
        const std::array<std::string, 1> names{name_};
        const auto terms = polynomial_terms(e, names);
        if (!n || *n >= 0 || *n < -kMostOrder || !terms || term_.quadratic || terms->size() != 2 || terms->begin()->first.front() != 0 || terms->rbegin()->first.front() != 2) {
            return false;
        }
        term_.quadratic = Linear{terms->rbegin()->second, terms->begin()->second};
        term_.quadratic_order = -*n;
        return true;
    }

    std::string name_;
    Expr x_;
    Term term_;
};

// Nothing when no rule of this module fits.
auto by_rule(const Term& t, std::string_view x) -> std::optional<Result<Expr>> {
    const bool waves = t.angle.has_value();
    const bool exponential = !t.exponents.empty();
    const int kinds = (t.log_power != 0 ? 1 : 0) + (t.hyperbolic ? 1 : 0) + (t.quadratic ? 1 : 0) + (waves || exponential ? 1 : 0);
    if (kinds != 1) {
        return std::nullopt;
    }
    const auto n = whole_number(t.power);
    if (t.log_power != 0) {
        return t.log_power > 0 && t.log_power <= kMostOrder ? std::optional{power_logarithm(t.power, t.log_power, x)} : std::nullopt;
    }
    if (n && *n == 0 && t.hyperbolic) {
        return t.hyperbolic_order <= kMostOrder ? std::optional{hyperbolic(t.hyperbolic->first, t.hyperbolic_order, t.hyperbolic->second, x)} : std::nullopt;
    }
    if (n && *n == 0 && t.quadratic) {
        const Linear& q = *t.quadratic;
        return simplify(q.offset / q.slope).and_then([&](const Expr& c) { return quadratic(c, t.quadratic_order, x); }).and_then([&](const Expr& e) {
            return simplify(e * Expr::power(q.slope, num(-t.quadratic_order)));
        });
    }
    if (t.hyperbolic || t.quadratic || !n || *n < 0 || *n > kMostOrder) {
        return std::nullopt;
    }
    if (waves && !exponential && *n == 0) {
        if (std::abs(t.sines) + std::abs(t.cosines) > kMostTrig) {
            return std::nullopt;
        }
        return linear_in(*t.angle, x).and_then([&](const Linear& l) {
            return sine_cosine(t.sines, t.cosines, *t.angle).and_then([&](const Expr& e) { return simplify(e / l.slope); });
        });
    }
    if (waves && (t.sines < 0 || t.cosines < 0 || t.sines + t.cosines != 1)) {
        return std::nullopt;
    }
    const auto exponent = exponential ? simplify(Expr::sum(t.exponents)).transform([](const Expr& e) { return std::optional{e}; }) : Result<std::optional<Expr>>{std::nullopt};
    return exponent.and_then([&](const std::optional<Expr>& v) { return power_wave(*n, {.exponent = v, .angle = t.angle, .sine = t.sines == 1}, x); });
}

auto integrate_term(const Expr& e, std::string_view x) -> Result<Expr> {
    Reader reader(x);
    if (reader.read(e)) {
        if (const auto found = by_rule(reader.term(), x)) {
            return found->or_else([](MathError why) { return make_error<Expr>(why == MathError::domain_error ? MathError::not_implemented : why); }).and_then([&](const Expr& value) {
                return simplify(Expr::product(reader.term().constants) * value);
            });
        }
    }
    const Expr v = Expr::symbol(std::string{x});
    const auto product = get_ref<MulNode>(e.node().value);
    if (!product) {
        return integrate(e, x);
    }
    std::vector<Expr> outside;
    std::vector<Expr> inside;
    for (const Expr& f : product->get().factors) {
        (free_of(f, v) ? outside : inside).push_back(f);
    }
    return simplify(Expr::product(inside)).and_then([&](const Expr& rest) { return integrate(rest, x); }).and_then([&](const Expr& value) {
        outside.push_back(value);
        return simplify(Expr::product(outside));
    });
}

}  // namespace

auto reducible_integrand(const ReducibleIntegral& integral, std::string_view x) -> Expr {
    const auto& [family, n, u, power] = integral;
    const auto raised = [&](std::string name) { return Expr::power(call(std::move(name), u), n); };
    const Expr v = Expr::symbol(std::string{x});
    switch (family) {
        case ReductionFamily::sine: return raised("sin");
        case ReductionFamily::cosine: return raised("cos");
        case ReductionFamily::tangent: return raised("tan");
        case ReductionFamily::cotangent: return raised("cot");
        case ReductionFamily::secant: return raised("sec");
        case ReductionFamily::cosecant: return raised("csc");
        case ReductionFamily::hyperbolic_sine: return raised("sinh");
        case ReductionFamily::hyperbolic_cosine: return raised("cosh");
        case ReductionFamily::hyperbolic_tangent: return raised("tanh");
        case ReductionFamily::hyperbolic_secant: return raised("sech");
        case ReductionFamily::power_exponential: return Expr::power(v, n) * call("exp", u);
        case ReductionFamily::power_sine: return Expr::power(v, n) * call("sin", u);
        case ReductionFamily::power_cosine: return Expr::power(v, n) * call("cos", u);
        case ReductionFamily::power_logarithm: return Expr::power(u, power) * raised("ln");
        case ReductionFamily::reciprocal_quadratic: break;
    }
    return Expr::power(v * v + u, -n);
}

auto reduction_step(const ReducibleIntegral& integral, std::string_view x) -> Result<ReductionStep> {
    using enum ReductionFamily;
    const auto& [family, n, u, power] = integral;
    const bool quadratic_form = family == reciprocal_quadratic;
    const Expr v = Expr::symbol(std::string{x});
    if (x.empty() || !free_of(n, v) || !free_of(power, v) || (quadratic_form && !free_of(u, v))) {
        return make_error<ReductionStep>(MathError::domain_error);
    }
    const auto slope = quadratic_form ? Result<Expr>{num(1)} : linear_in(u, x).transform([](const Linear& l) { return l.slope; });
    return slope.or_else([](MathError) { return make_error<Expr>(MathError::domain_error); }).and_then([&](const Expr& a) -> Result<ReductionStep> {
        const Expr below = n - num(1);
        const auto f = [&](std::string name, const Expr& exponent) { return Expr::power(call(std::move(name), u), exponent); };
        // boundary and factor over `divisor`; the next order and family.
        const auto step = [&](const Expr& boundary, const Expr& factor, const Expr& divisor, std::int64_t fall, ReductionFamily next) -> Result<ReductionStep> {
            if (is_zero(divisor)) {
                return make_error<ReductionStep>(MathError::division_by_zero);
            }
            return zip_results(simplify(boundary / divisor), simplify(factor / divisor), simplify(n - num(fall))).transform([&](const auto& parts) {
                const auto& [first, second, order] = parts;
                return ReductionStep{first, second, {.family = next, .order = order, .argument = u, .power = power}};
            });
        };
        const Expr less_two = n - num(2);
        switch (family) {
            case sine: return step(-(f("sin", below) * call("cos", u)) / a, below, n, 2, family);
            case cosine: return step(f("cos", below) * call("sin", u) / a, below, n, 2, family);
            case tangent: return step(f("tan", below) / a, -below, below, 2, family);
            case cotangent: return step(-f("cot", below) / a, -below, below, 2, family);
            case secant: return step(f("sec", less_two) * call("tan", u) / a, less_two, below, 2, family);
            case cosecant: return step(-(f("csc", less_two) * call("cot", u)) / a, less_two, below, 2, family);
            case hyperbolic_sine: return step(f("sinh", below) * call("cosh", u) / a, -below, n, 2, family);
            case hyperbolic_cosine: return step(f("cosh", below) * call("sinh", u) / a, below, n, 2, family);
            case hyperbolic_tangent: return step(-f("tanh", below) / a, below, below, 2, family);
            case hyperbolic_secant: return step(f("sech", less_two) * call("tanh", u) / a, less_two, below, 2, family);
            case power_exponential: return step(Expr::power(v, n) * call("exp", u), -n, a, 1, family);
            case power_sine: return step(-(Expr::power(v, n) * call("cos", u)), n, a, 1, power_cosine);
            case power_cosine: return step(Expr::power(v, n) * call("sin", u), -n, a, 1, power_sine);
            case power_logarithm: return step(Expr::power(u, power + num(1)) * f("ln", n) / a, -n, power + num(1), 1, family);
            case reciprocal_quadratic: break;
        }
        return step(v * Expr::power(v * v + u, -below), num(2) * n - num(3), num(2) * u * below, 1, family);
    });
}

auto integrate_by_reduction(const Expr& f, std::string_view x) -> Result<Expr> {
    if (x.empty() || x == "e" || x == "pi") {
        return make_error<Expr>(MathError::domain_error);
    }
    return simplify(f).and_then([&](const Expr& e) -> Result<Expr> {
        const auto terms = get_ref<AddNode>(e.node().value);
        if (!terms) {
            return integrate_term(e, x);
        }
        // A sum may be something that symint knows as a whole only.
        return try_transform(terms->get().terms, [&](const Expr& t) { return integrate_term(t, x); })
            .and_then([](const std::vector<Expr>& parts) { return simplify(Expr::sum(parts)); })
            .or_else([&](MathError why) { return integrate(e, x).or_else([&](MathError) { return make_error<Expr>(why); }); });
    });
}

auto wallis_integral(std::size_t m, std::size_t n) -> Result<Expr> {
    if (m > 1000 || n > 1000 || m + n > 1000) {
        return make_error<Expr>(MathError::not_implemented);
    }
    // (m-1)!! (n-1)!! / (m+n)!!, times pi/2 when both are even.
    Q value = Q::from_int(1);
    std::size_t a = m;
    std::size_t b = n;
    for (std::size_t whole = m + n; whole >= 2; whole -= 2) {
        std::size_t& part = a >= 2 ? a : b;
        // With a = b = 1 one factor 1/2 is left, the integral of sin cos.
        value = value.multiply(fraction(part >= 2 ? static_cast<std::int64_t>(part) - 1 : 1, static_cast<std::int64_t>(whole)));
        part = part >= 2 ? part - 2 : part;
    }
    return exact_expr(value).and_then([&](const Expr& q) { return m % 2 == 0 && n % 2 == 0 ? simplify(q * Expr::symbol("pi") / num(2)) : Result<Expr>{q}; });
}

}  // namespace nimblecas
