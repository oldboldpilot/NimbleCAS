// The implementation of nimblecas.parameter_integrals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.parameter_integrals;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.quadrature;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;
import nimblecas.reduction_formulae;

namespace nimblecas {
namespace {

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto pi() -> Expr { return Expr::symbol("pi"); }
auto call(std::string name, const Expr& u) -> Expr { return Expr::apply(std::move(name), {u}); }
auto infinity(int sign) -> Expr { return Expr::apply(sign > 0 ? "inf" : "neg_inf", {}); }
// 1, -1 or 0 for a finite limit.
auto infinite(const Expr& e) -> int { return e == infinity(1) ? 1 : e == infinity(-1) ? -1 : 0; }

auto number(const Expr& e) -> std::optional<Rational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(c->get().value)) {
        return Rational::from_int(n->get());
    }
    if (const auto f = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        const auto r = Rational::make(f->get().first, f->get().second);
        return r ? std::optional{*r} : std::nullopt;
    }
    return std::nullopt;
}
auto whole_number(const Expr& e) -> std::optional<std::int64_t> {
    const auto q = number(e);
    return q && q->is_integer() ? std::optional{q->numerator()} : std::nullopt;
}
auto terms_of(const Expr& e) -> std::vector<Expr> {
    const auto sum = get_ref<AddNode>(e.node().value);
    return sum ? sum->get().terms : std::vector{e};
}
auto factors_of(const Expr& e) -> std::vector<Expr> {
    const auto product = get_ref<MulNode>(e.node().value);
    return product ? product->get().factors : std::vector{e};
}
struct Power {
    Expr base;
    Expr exponent;
};
auto as_power(const Expr& e) -> Power {
    const auto p = get_ref<PowerNode>(e.node().value);
    return p ? Power{p->get().base, p->get().exponent} : Power{e, num(1)};
}
auto argument_of(const Expr& e, std::string_view name) -> std::optional<Expr> {
    const auto f = get_ref<FunctionNode>(e.node().value);
    return f && f->get().name == name && f->get().args.size() == 1 ? std::optional{f->get().args.front()} : std::nullopt;
}
// u with e = exp(u).
auto exponent_of(const Expr& e) -> std::optional<Expr> {
    if (const auto u = argument_of(e, "exp")) {
        return u;
    }
    const auto p = get_ref<PowerNode>(e.node().value);
    return p && p->get().base == Expr::symbol("e") ? std::optional{p->get().exponent} : std::nullopt;
}

// Simplified, with ln(1) = 0 and atan(0) = 0, which simplify leaves.
auto settled(const Expr& e) -> Result<Expr> {
    return elementary_form(e).and_then([](const Expr& s) { return simplify(substitute(substitute(s, call("ln", num(1)), num(0)), call("atan", num(0)), num(0))); });
}

auto coefficients(const Expr& e, const Expr& x) -> std::optional<std::map<std::size_t, Expr>> {
    const auto s = get_ref<SymbolNode>(x.node().value);
    if (!s) {
        return std::nullopt;
    }
    const std::array<std::string, 1> names{s->get().name};
    const auto terms = polynomial_terms(e, names);
    if (!terms) {
        return std::nullopt;
    }
    std::map<std::size_t, Expr> out;
    for (const auto& [powers, c] : *terms) {
        out.emplace(powers.front(), c);
    }
    return out;
}

// --- Signs on an open box -----------------------------------------------------------------------

// The open interval of each symbol; no end means infinity.
struct Interval {
    std::optional<double> lower;
    std::optional<double> upper;
};
using Box = std::map<std::string, Interval>;

// 1 or -1 when e has this sign everywhere in the box, 0 when e is 0; nothing when that is not decided.
auto sign_on(const Expr& e, const Box& box) -> std::optional<int> {
    if (const auto q = number(e)) {
        return q->numerator() > 0 ? 1 : q->numerator() < 0 ? -1 : 0;
    }
    if (const auto s = get_ref<SymbolNode>(e.node().value)) {
        const auto range = box.find(s->get().name);
        if (range == box.end()) {
            return s->get().name == "pi" || s->get().name == "e" ? std::optional{1} : std::nullopt;
        }
        const auto& [lower, upper] = range->second;
        return lower && *lower >= 0.0 ? std::optional{1} : upper && *upper <= 0.0 ? std::optional{-1} : std::nullopt;
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        int sign = 1;
        for (const Expr& f : product->get().factors) {
            const auto s = sign_on(f, box);
            if (!s) {
                return std::nullopt;
            }
            sign *= *s;
        }
        return sign;
    }
    if (const auto p = get_ref<PowerNode>(e.node().value)) {
        const auto base = sign_on(p->get().base, box);
        const auto n = whole_number(p->get().exponent);
        if (!base || *base == 0) {
            return std::nullopt;
        }
        return *base > 0 ? std::optional{1} : n ? std::optional{*n % 2 == 0 ? 1 : -1} : std::nullopt;
    }
    if (exponent_of(e) || argument_of(e, "cosh")) {
        return 1;
    }
    if (const auto u = argument_of(e, "sqrt")) {
        const auto s = sign_on(*u, box);
        return s && *s >= 0 ? s : std::nullopt;
    }
    for (const std::string_view odd : {"sinh", "tanh", "atan"}) {
        if (const auto u = argument_of(e, odd)) {
            return sign_on(*u, box);
        }
    }
    const auto sum = get_ref<AddNode>(e.node().value);
    if (!sum) {
        return std::nullopt;
    }
    // a s + b with numbers a and b: its signs at the two ends.
    for (const auto& [name, range] : box) {
        const auto line = coefficients(e, Expr::symbol(name));
        if (!line || line->rbegin()->first != 1) {
            continue;
        }
        const auto a = number(line->rbegin()->second);
        const auto b = line->contains(0) ? number(line->at(0)) : std::optional{Rational::from_int(0)};
        if (!a || !b) {
            continue;
        }
        const double slope = static_cast<double>(a->numerator()) / static_cast<double>(a->denominator());
        const double offset = static_cast<double>(b->numerator()) / static_cast<double>(b->denominator());
        const auto end = [&](const std::optional<double>& at, double beyond) { return at ? slope * *at + offset : beyond * slope; };
        const double low = end(range.lower, -1.0);
        const double high = end(range.upper, 1.0);
        // Rounding must not decide the sign of a small number.
        const double slack = 1e-14 * (std::abs(offset) + std::abs(slope) * (std::abs(range.lower.value_or(0.0)) + std::abs(range.upper.value_or(0.0))));
        const bool exact = slope == std::floor(slope) && offset == std::floor(offset);
        const double least = std::min(low, high);
        const double most = std::max(low, high);
        if (exact ? least >= 0.0 : least > slack) {
            return 1;
        }
        return (exact ? most <= 0.0 : most < -slack) ? std::optional{-1} : std::nullopt;
    }
    // Terms that never have the other sign, one of them never 0.
    bool strict = false;
    std::optional<int> all;
    for (const Expr& t : sum->get().terms) {
        int sign = 1;
        for (const Expr& f : factors_of(t)) {
            const auto s = sign_on(f, box);
            if (!s && whole_number(as_power(f).exponent).value_or(1) % 2 != 0) {
                return std::nullopt;
            }
            sign *= s.value_or(1);
        }
        if (sign == 0 || all.value_or(sign) != sign) {
            return std::nullopt;
        }
        all = sign;
        strict = strict || sign_on(t, box).has_value();
    }
    return strict ? all : std::nullopt;
}

// Whether e is continuous everywhere in the box.
auto continuous_on(const Expr& e, const Box& box) -> bool {
    return std::visit(
        [&]<class T>(const T& node) -> bool {
            const auto each = [&](const std::vector<Expr>& parts) { return std::ranges::all_of(parts, [&](const Expr& p) { return continuous_on(p, box); }); };
            if constexpr (std::same_as<T, ConstantNode> || std::same_as<T, SymbolNode>) {
                return true;
            } else if constexpr (std::same_as<T, AddNode>) {
                return each(node.terms);
            } else if constexpr (std::same_as<T, MulNode>) {
                return each(node.factors);
            } else if constexpr (std::same_as<T, PowerNode>) {
                const auto n = whole_number(node.exponent);
                const auto s = sign_on(node.base, box);
                return continuous_on(node.base, box) && continuous_on(node.exponent, box) && ((n && *n >= 0) || (s && (*s > 0 || (n && *s < 0))));
            } else {
                static const std::set<std::string, std::less<>> entire{"exp", "sin", "cos", "sinh", "cosh", "tanh", "sech", "atan"};
                if (node.args.size() != 1 || !continuous_on(node.args.front(), box)) {
                    return false;
                }
                return entire.contains(node.name) || (node.name == "ln" && sign_on(node.args.front(), box) == 1);
            }
        },
        e.node().value);
}

// The square root of a positive expression, squares of expressions of known sign taken out.
auto root_of(const Expr& e, const Box& box) -> Result<Expr> {
    return simplify(e).and_then([&](const Expr& s) {
        return try_transform(factors_of(s), [&](const Expr& f) -> Result<Expr> {
            const auto [base, exponent] = as_power(f);
            const auto n = whole_number(exponent);
            const auto sign = sign_on(base, box);
            if (number(f)) {
                return sign == 1 ? real_form(Expr::apply("sqrt", {f})) : make_error<Expr>(MathError::not_implemented);
            }
            if (n && *n % 2 == 0 && sign && *sign != 0) {
                return Expr::power(*sign > 0 ? base : -base, num(*n / 2));
            }
            for (const auto& [name, range] : box) {  // c (s + h)^2
                const Expr symbol = Expr::symbol(name);
                const auto c = coefficients(f, symbol);
                if (n != 1 || !c || c->size() != 3 || c->rbegin()->first != 2) {
                    continue;
                }
                const Expr h = c->at(1) / (num(2) * c->at(2));
                const Expr shifted = simplify(symbol + h).value_or(symbol + h);
                const auto side = sign_on(shifted, box);
                if (vanishes(h * h - c->at(0) / c->at(2)) && side && *side != 0) {
                    return root_of(c->at(2), box).transform([&](const Expr& r) { return r * (*side > 0 ? shifted : -shifted); });
                }
            }
            if (sign == 1 && number(exponent)) {
                return simplify(exponent / num(2)).transform([&](const Expr& half) { return Expr::power(base, half); });
            }
            return make_error<Expr>(MathError::not_implemented);
        }).and_then([](const std::vector<Expr>& parts) { return elementary_form(Expr::product(parts)); });
    });
}

// --- Limits at the ends -------------------------------------------------------------------------

// The limit of a term for x to `point`, from inside. How fast a factor grows or falls: 3 like exp(x), 2 like a power, 1 like ln.
class EndPoint {
public:
    EndPoint(Expr x, Expr point, Box box) : x_(std::move(x)), point_(std::move(point)), side_(infinite(point_)), box_(std::move(box)) {}

    [[nodiscard]] auto of(const Expr& e) const -> Result<Expr> {
        return expand(e).and_then([&](const Expr& open) { return try_transform(terms_of(open), [&](const Expr& t) { return term(t); }); }).and_then([](const std::vector<Expr>& parts) { return simplify(Expr::sum(parts)); });
    }

private:
    struct Behaviour {
        int growth = 0;  // positive: to infinity, negative: to 0
        std::optional<Expr> value = std::nullopt;  // the limit when growth is 0; nothing: bounded without a limit
    };

    [[nodiscard]] auto term(const Expr& t) const -> Result<Expr> {
        return try_transform(factors_of(t), [&](const Expr& f) { return factor(f); }).and_then([](const std::vector<Behaviour>& all) -> Result<Expr> {
            const int up = std::ranges::max(all, {}, &Behaviour::growth).growth;
            const int down = -std::ranges::min(all, {}, &Behaviour::growth).growth;
            if (down > std::max(up, 0)) {
                return num(0);
            }
            if (up > 0 || std::ranges::any_of(all, [](const Behaviour& b) { return !b.value; })) {
                return make_error<Expr>(MathError::not_implemented);
            }
            return Expr::product(all | std::views::transform([](const Behaviour& b) { return *b.value; }) | std::ranges::to<std::vector<Expr>>());
        });
    }
    [[nodiscard]] auto factor(const Expr& f) const -> Result<Behaviour> {
        if (free_of(f, x_)) {
            return Behaviour{0, f};
        }
        const auto refused = make_error<Behaviour>(MathError::not_implemented);
        const auto [base, exponent] = as_power(f);
        const bool at_zero = point_ == num(0);
        if (at_zero || side_ != 0) {
            const auto log = argument_of(base, "ln");
            if (log && *log == x_ && (at_zero || side_ > 0)) {
                const auto n = whole_number(exponent);
                return n ? Result<Behaviour>{Behaviour{*n > 0 ? 1 : -1}} : refused;
            }
            if (base == x_ && free_of(exponent, x_)) {
                const auto s = sign_on(exponent, box_);
                return s ? Result<Behaviour>{Behaviour{*s * (at_zero ? -2 : 2)}} : refused;
            }
        }
        if (side_ == 0) {
            return at_finite(f);
        }
        if (const auto u = exponent_of(f)) {
            const auto s = leading_sign(*u);
            return s ? Result<Behaviour>{Behaviour{3 * *s}} : refused;
        }
        if (const auto u = argument_of(f, "atan")) {
            const auto s = leading_sign(*u);
            return s ? Result<Behaviour>{Behaviour{0, num(*s) * pi() / num(2)}} : refused;
        }
        for (const std::string_view bounded : {"sin", "cos"}) {
            if (argument_of(base, bounded) && whole_number(exponent).value_or(-1) > 0) {
                return Behaviour{0, std::nullopt};
            }
        }
        const auto n = whole_number(exponent);
        return n && *n != 0 && leading_sign(base) ? Result<Behaviour>{Behaviour{*n > 0 ? 2 : -2}} : refused;
    }
    // The sign at the infinite end of a polynomial that is not constant.
    [[nodiscard]] auto leading_sign(const Expr& u) const -> std::optional<int> {
        const auto c = coefficients(u, x_);
        if (!c || c->empty() || c->rbegin()->first == 0) {
            return std::nullopt;
        }
        const auto s = sign_on(c->rbegin()->second, box_);
        return s && *s != 0 ? std::optional{side_ < 0 && c->rbegin()->first % 2 == 1 ? -*s : *s} : std::nullopt;
    }
    [[nodiscard]] auto at_finite(const Expr& f) const -> Result<Behaviour> {
        return simplify(substitute(f, x_, point_)).and_then([&](const Expr& there) {
            return continuous_on(there, box_) ? settled(there).transform([](const Expr& v) { return Behaviour{0, v}; }) : make_error<Behaviour>(MathError::not_implemented);
        });
    }

    Expr x_;
    Expr point_;
    int side_;
    Box box_;
};

// --- The table ----------------------------------------------------------------------------------

// The integral over (0, infinity) of one term, and whether the term is even in x.
struct HalfLine {
    Expr value;
    bool even;
};
class HalfLineTable {
public:
    HalfLineTable(Expr x, Box box) : x_(std::move(x)), box_(std::move(box)) {}

    [[nodiscard]] auto of(const Expr& t) const -> std::optional<HalfLine> {
        std::vector<Expr> constants;
        std::vector<std::pair<Expr, Expr>> squares;  // k x^2 + c
        std::int64_t repeats = 0;
        std::int64_t power = 0;
        std::optional<Expr> decay;
        std::optional<std::pair<bool, Expr>> wave;  // is it a sine, and q
        for (const Expr& f : factors_of(t)) {
            const auto [base, exponent] = as_power(f);
            const auto n = whole_number(exponent);
            const auto u = exponent_of(f);
            const auto of_u = u ? coefficients(*u, x_) : std::nullopt;
            const auto q = coefficients(base, x_);
            const auto sine = argument_of(f, "sin");
            const auto cosine = argument_of(f, "cos");
            const auto of_wave = sine || cosine ? coefficients(sine ? *sine : *cosine, x_) : std::nullopt;
            if (free_of(f, x_)) {
                constants.push_back(f);
            } else if (of_u && of_u->rbegin()->first == 2 && !of_u->contains(1) && !decay) {
                decay = -of_u->at(2);
                if (of_u->contains(0)) {
                    constants.push_back(call("exp", of_u->at(0)));
                }
            } else if (base == x_ && n && *n > 0 && *n <= 64) {
                power += *n;
            } else if (of_wave && of_wave->size() == 1 && of_wave->begin()->first == 1 && !wave) {
                wave = std::pair{sine.has_value(), of_wave->at(1)};
            } else if (q && q->size() == 2 && q->contains(0) && q->contains(2) && n && *n < 0 && *n >= -64) {
                squares.emplace_back(q->at(2), q->at(0));
                repeats = -*n;
            } else {
                return std::nullopt;
            }
        }
        const auto value = decay && squares.empty() ? gaussian(*decay, power, wave) : !decay && !wave && power == 0 ? rational(squares, repeats) : std::nullopt;
        if (!value) {
            return std::nullopt;
        }
        const bool even = (power + (wave && wave->first ? 1 : 0)) % 2 == 0;
        return HalfLine{Expr::product(constants) * *value, even};
    }

private:
    [[nodiscard]] auto positive(const Expr& e) const -> bool { return sign_on(simplify(e).value_or(e), box_) == 1; }
    [[nodiscard]] auto root(const Expr& e) const -> std::optional<Expr> {
        const auto r = root_of(e, box_);
        return r ? std::optional{*r} : std::nullopt;
    }
    [[nodiscard]] auto gaussian(const Expr& p, std::int64_t k, const std::optional<std::pair<bool, Expr>>& wave) const -> std::optional<Expr> {
        const auto width = positive(p) ? root(pi() / p) : std::nullopt;
        if (!width) {
            return std::nullopt;
        }
        if (wave) {
            const auto& [sine, q] = *wave;
            const Expr bell = *width * call("exp", -(q * q) / (num(4) * p));
            return !sine && k == 0 ? std::optional{bell / num(2)} : sine && k == 1 ? std::optional{q * bell / (num(4) * p)} : std::nullopt;
        }
        // The value for k from that for k - 2 by parts: (k - 1) / (2 p) times.
        Expr value = k % 2 == 0 ? *width / num(2) : num(1) / (num(2) * p);
        for (std::int64_t j = k; j >= 2; j -= 2) {
            value = value * num(j - 1) / (num(2) * p);
        }
        return value;
    }
    [[nodiscard]] auto rational(const std::vector<std::pair<Expr, Expr>>& squares, std::int64_t n) const -> std::optional<Expr> {
        if (squares.empty() || squares.size() > 2 || (squares.size() == 2 && n != 1) || !std::ranges::all_of(squares, [&](const auto& s) { return positive(s.first) && positive(s.second); })) {
            return std::nullopt;
        }
        const auto& [k, c] = squares.front();
        const auto a = root(c);
        const auto a_slope = root(k);
        if (!a || !a_slope) {
            return std::nullopt;
        }
        if (squares.size() == 1) {  // x = (a / a_slope) tan(u)
            const auto w = wallis_integral(0, static_cast<std::size_t>(2 * n - 2));
            return w ? std::optional{*w * *a * Expr::power(c, num(-n)) / *a_slope} : std::nullopt;
        }
        const auto& [m, d] = squares.back();
        const auto b = root(d);
        const auto b_slope = root(m);
        return b && b_slope ? std::optional{pi() / (num(2) * *a * *b * (*a * *b_slope + *b * *a_slope))} : std::nullopt;
    }

    Expr x_;
    Box box_;
};

// (p + q cos x) / (a + b cos x) from 0 to pi: q pi / b + (p - q a / b) pi / sqrt(a^2 - b^2), for |b| < a.
auto cosine_quotient(const Expr& f, const Expr& x, const Box& box) -> std::optional<Result<Expr>> {
    const Expr c = Expr::symbol("#c");
    const Expr g = substitute(f, call("cos", x), c);
    if (!free_of(g, x) || free_of(g, c)) {
        return std::nullopt;
    }
    Expr above = num(1);
    std::optional<Expr> below;
    for (const Expr& part : factors_of(g)) {
        const auto [base, exponent] = as_power(part);
        if (exponent == num(-1) && !free_of(base, c) && !below) {
            below = base;
        } else {
            above = above * part;
        }
    }
    const auto up = coefficients(above, c);
    const auto down = below ? coefficients(*below, c) : std::nullopt;
    if (!up || !down || up->empty() || up->rbegin()->first > 1 || down->rbegin()->first != 1 || !down->contains(0)) {
        return std::nullopt;
    }
    const auto at = [](const std::map<std::size_t, Expr>& m, std::size_t k) { return m.contains(k) ? m.at(k) : num(0); };
    const Expr a = down->at(0);
    const Expr b = down->at(1);
    const bool flat = simplify(at(*up, 1)) == num(0);
    const Expr q = flat ? num(0) : at(*up, 1) / b;
    return zip_results(simplify(a - b), simplify(a + b)).and_then([&](const auto& ends) -> Result<Expr> {
        // Both positive means that the denominator is positive between them.
        const auto first = root_of(std::get<0>(ends), box);
        const auto second = root_of(std::get<1>(ends), box);
        const bool inside = flat || sign_on(b, box).value_or(0) != 0;
        return inside ? zip_results(first, second).and_then([&](const auto& roots) {
            return tidy(q * pi() + (at(*up, 0) - q * a) * pi() / (std::get<0>(roots) * std::get<1>(roots)));
        }) : make_error<Expr>(MathError::not_implemented);
    });
}

auto end_value(const Expr& e) -> std::optional<double> {
    const auto v = infinite(e) == 0 ? eval_double(e, {}) : make_error<double>(MathError::domain_error);
    return v ? std::optional{*v} : std::nullopt;
}
auto as_double(const Rational& q) -> double { return static_cast<double>(q.numerator()) / static_cast<double>(q.denominator()); }

auto range_of(const ParameterRange& r) -> Interval { return {as_double(r.lower), r.upper ? std::optional{as_double(*r.upper)} : std::nullopt}; }

auto proper(const ParameterIntegral& i) -> bool {
    const auto named = [](const std::string& s) { return !s.empty() && s != "pi" && s != "e" && s != "i"; };
    const Expr x = Expr::symbol(i.variable);
    return named(i.variable) && named(i.parameter) && i.variable != i.parameter && free_of(i.lower, x) && free_of(i.upper, x);
}
auto proper(const ParameterRange& r) -> bool { return !r.upper || as_double(r.lower) < as_double(*r.upper); }

auto numerical(const Expr& f, const ParameterIntegral& i, double t) -> Result<QuadratureResult> {
    const auto limit = [&](const Expr& e) {
        const int side = infinite(e);
        return side != 0 ? Result<double>{side * std::numeric_limits<double>::infinity()} : eval_double(e, i.parameter, t);
    };
    return zip_results(limit(i.lower), limit(i.upper)).and_then([&](const auto& ends) {
        const Integrand g = [&](double x) { return eval_double(f, {{i.variable, x}, {i.parameter, t}}).value_or(std::nan("")); };
        return integrate_adaptive(g, std::get<0>(ends), std::get<1>(ends), {.absolute = 1e-10, .relative = 1e-9});
    });
}

}  // namespace

auto leibniz_derivative(const ParameterIntegral& integral) -> Result<LeibnizDerivative> {
    if (!proper(integral)) {
        return make_error<LeibnizDerivative>(MathError::domain_error);
    }
    const auto& [f, variable, parameter, lower, upper] = integral;
    const auto boundary = [&](const Expr& end) -> Result<Expr> {
        if (infinite(end) != 0) {
            return num(0);
        }
        return differentiate(end, parameter).and_then([](const Expr& d) { return simplify(d); }).and_then([&](const Expr& d) {
            return d == num(0) ? Result<Expr>{d} : simplify(substitute(f, Expr::symbol(variable), end) * d);
        });
    };
    return zip_results(boundary(upper), boundary(lower), differentiate(f, parameter).and_then([](const Expr& d) { return elementary_form(d); })).and_then([&](const auto& parts) {
        const auto& [above, below, slope] = parts;
        return simplify(above - below).transform([&](const Expr& b) { return LeibnizDerivative{b, {slope, variable, parameter, lower, upper}}; });
    });
}

auto parameter_integral_at(const ParameterIntegral& integral, double t) -> Result<QuadratureResult> {
    return proper(integral) && std::isfinite(t) ? numerical(integral.integrand, integral, t) : make_error<QuadratureResult>(MathError::domain_error);
}

auto leibniz_derivative_at(const ParameterIntegral& integral, double t) -> Result<QuadratureResult> {
    return leibniz_derivative(integral).and_then([&](const LeibnizDerivative& d) {
        return zip_results(eval_double(d.boundary, integral.parameter, t), parameter_integral_at(d.integral, t)).transform([](const auto& parts) {
            QuadratureResult out = std::get<1>(parts);
            out.value += std::get<0>(parts);
            return out;
        });
    });
}

auto parameter_integral_form(const ParameterIntegral& integral, const ParameterRange& range) -> Result<Expr> {
    if (!proper(integral) || !proper(range)) {
        return make_error<Expr>(MathError::domain_error);
    }
    const Expr x = Expr::symbol(integral.variable);
    const Box parameters{{integral.parameter, range_of(range)}};
    return elementary_form(integral.integrand).and_then([&](const Expr& f) -> Result<Expr> {
        if (f == num(0)) {
            return f;
        }
        const int from = infinite(integral.lower);
        const int to = infinite(integral.upper);
        if (from == 1 || to == -1) {
            return make_error<Expr>(MathError::domain_error);
        }
        if (integral.lower == num(0) && integral.upper == pi()) {
            if (const auto found = cosine_quotient(f, x, parameters)) {
                return *found;
            }
        }
        const auto open = expand(f).value_or(f);
        if (to == 1 && (from == -1 || integral.lower == num(0))) {
            const HalfLineTable table(x, parameters);
            std::vector<Expr> parts;
            for (const Expr& t : terms_of(open)) {
                const auto found = table.of(t);
                if (!found) {
                    break;
                }
                parts.push_back(from == 0 ? found->value : found->even ? num(2) * found->value : num(0));
            }
            if (parts.size() == terms_of(open).size()) {
                return elementary_form(Expr::sum(parts));
            }
        }
        // Where the integrand is continuous inside and its antiderivative has limits at both ends, the
        // integral converges to their difference.
        Box inside = parameters;
        inside.emplace(integral.variable, Interval{end_value(integral.lower), end_value(integral.upper)});
        const bool known = (from != 0 || end_value(integral.lower)) && (to != 0 || end_value(integral.upper));
        if (!continuous_on(f, known ? inside : parameters)) {
            return make_error<Expr>(MathError::not_implemented);
        }
        return integrate_by_reduction(open, integral.variable).and_then([&](const Expr& whole) {
            return continuous_on(whole, known ? inside : parameters)
                       ? zip_results(EndPoint(x, integral.upper, parameters).of(whole), EndPoint(x, integral.lower, parameters).of(whole))
                       : make_error<std::tuple<Expr, Expr>>(MathError::not_implemented);
        }).and_then([](const auto& ends) { return tidy(std::get<0>(ends) - std::get<1>(ends)); });
    });
}

auto feynman_integral(const ParameterIntegral& integral, const ParameterRange& range, const std::optional<IntegralAnchor>& anchor) -> Result<FeynmanIntegral> {
    if (!proper(integral) || !proper(range)) {
        return make_error<FeynmanIntegral>(MathError::domain_error);
    }
    const Expr t = Expr::symbol(integral.parameter);
    const Box parameters{{integral.parameter, range_of(range)}};
    const auto [low, high] = range_of(range);
    // A value of the parameter where the integrand is 0, or infinity where it decays.
    const auto find_anchor = [&]() -> Result<IntegralAnchor> {
        std::vector<Expr> places{num(0), num(1)};
        for (const auto& end : {std::optional{range.lower}, range.upper}) {
            if (const auto e = end ? exact_expr(*end) : make_error<Expr>(MathError::domain_error)) {
                places.push_back(*e);
            }
        }
        for (const Expr& place : places) {
            const double at = eval_double(place, {}).value_or(std::nan(""));
            const Expr there = substitute(integral.integrand, t, place);
            if (at >= *low && (!high || at <= *high) && (settled(there) == num(0) || vanishes(there))) {
                return IntegralAnchor{place, num(0)};
            }
        }
        // exp(-t x) with x > 0 in every term, and limits that are free of t.
        const auto start = end_value(integral.lower);
        const Box positive{{integral.variable, Interval{start, std::nullopt}}};
        const auto decays = [&](const Expr& term) {
            return std::ranges::any_of(factors_of(term), [&](const Expr& f) {
                const auto u = exponent_of(f);
                const auto c = u ? coefficients(*u, t) : std::nullopt;
                return c && c->contains(1) && c->rbegin()->first == 1 && sign_on(c->at(1), positive) == -1;
            });
        };
        const auto open = expand(integral.integrand);
        const bool fixed = free_of(integral.lower, t) && free_of(integral.upper, t);
        return fixed && !high && start && open && std::ranges::all_of(terms_of(*open), decays) ? Result<IntegralAnchor>{{infinity(1), num(0)}} : make_error<IntegralAnchor>(MathError::not_implemented);
    };
    const auto slope = leibniz_derivative(integral).and_then([&](const LeibnizDerivative& d) {
        return parameter_integral_form(d.integral, range).and_then([&](const Expr& inner) { return tidy(d.boundary + inner); });
    });
    return zip_results(slope, anchor ? Result<IntegralAnchor>{*anchor} : find_anchor()).and_then([&](const auto& parts) {
        const auto& [derivative, known] = parts;
        return integrate_by_reduction(derivative, integral.parameter).and_then([&](const Expr& whole) {
            return EndPoint(t, known.parameter, parameters).of(whole).and_then([&](const Expr& there) { return elementary_form(whole - there + known.value); });
        }).and_then([&](const Expr& value) -> Result<FeynmanIntegral> {
            double worst = 0.0;
            for (const double share : {0.3, 0.55, 0.8}) {
                const double at = high ? *low + share * (*high - *low) : *low + 2.0 * share;
                const auto exact = eval_double(value, integral.parameter, at);
                const auto direct = numerical(integral.integrand, integral, at);
                if (!exact || !direct || std::abs(*exact - direct->value) > 1e-6 * (1.0 + std::abs(*exact))) {
                    return make_error<FeynmanIntegral>(MathError::not_converged);
                }
                worst = std::max(worst, std::abs(*exact - direct->value));
            }
            return FeynmanIntegral{derivative, value, worst};
        });
    });
}

auto differentiate_identity(const IntegralIdentity& known, std::size_t n) -> Result<IntegralIdentity> {
    const Expr t = Expr::symbol(known.integral.parameter);
    if (!proper(known.integral) || !free_of(known.integral.lower, t) || !free_of(known.integral.upper, t)) {
        return make_error<IntegralIdentity>(MathError::domain_error);
    }
    if (n > 20) {
        return make_error<IntegralIdentity>(MathError::not_implemented);
    }
    return try_fold(std::views::iota(0UZ, n), known, [&](const IntegralIdentity& now, std::size_t) {
        const auto slope = [&](const Expr& e) { return differentiate(e, known.integral.parameter).and_then([](const Expr& d) { return elementary_form(d); }); };
        return zip_results(slope(now.integral.integrand), slope(now.value)).transform([&](const auto& parts) {
            IntegralIdentity next = now;
            next.integral.integrand = std::get<0>(parts);
            next.value = std::get<1>(parts);
            return next;
        });
    });
}

}  // namespace nimblecas
