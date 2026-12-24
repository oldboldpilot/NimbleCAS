// The implementation of nimblecas.complex_expressions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.complex_expressions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.symint;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.special;
import nimblecas.square_roots;
import nimblecas.tensor_algebra;

namespace nimblecas {
namespace {

using Value = std::complex<double>;
using Parts = ComplexParts;

constexpr std::size_t kMaxNodes = 2500;
constexpr std::size_t kMaxExpanded = 200;
constexpr std::size_t kMaxProved = 400;   // asked for once
constexpr std::size_t kMaxDecided = 120;  // asked for at every step

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto half() -> Expr { return Expr::power(num(2), num(-1)); }
auto call(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto square(const Expr& a) -> Expr { return Expr::power(a, num(2)); }
auto root(const Expr& a) -> Expr { return Expr::power(a, half()); }

// --- Values -----------------------------------------------------------------------

auto finite(Value v) -> Result<Value> {
    return std::isfinite(v.real()) && std::isfinite(v.imag()) ? Result<Value>{v} : make_error<Value>(MathError::domain_error);
}

auto whole_power(Value base, double k) -> Value {
    Value out{1.0, 0.0};
    Value square_of = base;
    for (auto n = static_cast<std::uint64_t>(std::abs(k)); n > 0; n >>= 1U) {
        out = (n & 1U) != 0 ? out * square_of : out;
        square_of = n > 1 ? square_of * square_of : square_of;
    }
    return k < 0 ? 1.0 / out : out;
}

// A cut on the real axis is approached from above: the sign of a zero is not information here.
auto on_principal_side(Value a) -> Value { return a.imag() == 0.0 ? Value{a.real(), 0.0} : a; }

// The inverse functions by the formulas of Kahan (Branch cuts for complex elementary functions, 1987).
// Those of libc++ take ln(a + sqrt(a^2 + 1)) as it stands: asinh(-1e8) is then -inf.
auto asin_of(Value a) -> Value {
    const Value less = std::sqrt(Value{1.0 - a.real(), -a.imag()});
    const Value more = std::sqrt(Value{1.0 + a.real(), a.imag()});
    return {std::atan2(a.real(), (less * more).real()), std::asinh((std::conj(less) * more).imag())};
}
auto acos_of(Value a) -> Value {
    const Value less = std::sqrt(Value{1.0 - a.real(), -a.imag()});
    const Value more = std::sqrt(Value{1.0 + a.real(), a.imag()});
    return {2.0 * std::atan2(less.real(), more.real()), std::asinh((std::conj(more) * less).imag())};
}
auto acosh_of(Value a) -> Value {
    const Value less = std::sqrt(Value{a.real() - 1.0, a.imag()});
    const Value more = std::sqrt(Value{a.real() + 1.0, a.imag()});
    return {std::asinh((std::conj(less) * more).real()), 2.0 * std::atan2(less.imag(), more.real())};
}
auto atanh_of(Value a) -> Value {
    const double x = std::abs(a.real());
    const double y = a.imag();
    const double h = std::hypot(1.0 - x, y);
    const double re = h < 1e-100 ? 0.5 * std::log(2.0 / h) : 0.25 * std::log1p(4.0 * x / h / h);
    return {std::copysign(re, a.real()), 0.5 * std::atan2(y, 0.5 * ((1.0 - x) * (1.0 + x) - y * y))};
}
// The hyperbolic tangent, also near its poles, where cosh(2x) + cos(2y) has lost its digits.
auto tanh_of(Value a) -> Value {
    if (std::abs(a.real()) > 300.0) {
        return {std::copysign(1.0, a.real()), 0.0};
    }
    const double t = std::tan(a.imag());
    const double s = std::sinh(a.real());
    const double d = 1.0 + (1.0 + t * t) * s * s;
    return {(1.0 + t * t) * std::cosh(a.real()) * s / d, t / d};
}
// f(i a) / i. The cuts on the imaginary axis are those of f, and approached from the right.
auto turned(const std::invocable<Value> auto& f, Value a) -> Value {
    const Value w = f(on_principal_side({-a.imag(), a.real()}));
    return {w.imag(), -w.real()};
}

using Function = std::function<Value(Value)>;
auto functions() -> const std::map<std::string, Function, std::less<>>& {
    static const std::map<std::string, Function, std::less<>> table{
        {"sin", [](Value a) { return std::sin(a); }},
        {"cos", [](Value a) { return std::cos(a); }},
        {"tan", [](Value a) { return turned(tanh_of, a); }},
        {"cot", [](Value a) { return 1.0 / turned(tanh_of, a); }},
        {"sec", [](Value a) { return 1.0 / std::cos(a); }},
        {"csc", [](Value a) { return 1.0 / std::sin(a); }},
        {"sinh", [](Value a) { return std::sinh(a); }},
        {"cosh", [](Value a) { return std::cosh(a); }},
        {"tanh", tanh_of},
        {"coth", [](Value a) { return 1.0 / tanh_of(a); }},
        {"sech", [](Value a) { return 1.0 / std::cosh(a); }},
        {"csch", [](Value a) { return 1.0 / std::sinh(a); }},
        {"asin", asin_of},
        {"acos", acos_of},
        {"atan", [](Value a) { return turned(atanh_of, a); }},
        {"asinh", [](Value a) { return turned(asin_of, a); }},
        {"acosh", acosh_of},
        {"atanh", atanh_of},
        {"exp", [](Value a) { return std::exp(a); }},
        {"ln", [](Value a) { return std::log(a); }},
        {"log", [](Value a) { return std::log(a); }},
        {"sqrt", [](Value a) { return std::sqrt(a); }},
        {"abs", [](Value a) { return Value{std::abs(a), 0.0}; }},
        {"conj", [](Value a) { return std::conj(a); }},
        {"re", [](Value a) { return Value{a.real(), 0.0}; }},
        {"im", [](Value a) { return Value{a.imag(), 0.0}; }},
        {"arg", [](Value a) { return Value{std::arg(a), 0.0}; }},
    };
    return table;
}

auto value_of(const Expr& e, const ComplexBindings& bindings) -> Result<Value> {
    const auto folded = [&](const std::vector<Expr>& parts, Value start, auto step) -> Result<Value> {
        return try_fold(parts, start, [&](Value sum, const Expr& part) {
            return value_of(part, bindings).transform([&](Value v) { return step(sum, v); });
        });
    };
    return std::visit(
               [&]<class T>(const T& node) -> Result<Value> {
                   if constexpr (std::same_as<T, SymbolNode>) {
                       if (const auto found = bindings.find(node.name); found != bindings.end()) {
                           return found->second;
                       }
                       if (node.name == "i") {
                           return Value{0.0, 1.0};
                       }
                       return node.name == "pi"  ? Result<Value>{std::numbers::pi}
                              : node.name == "e" ? Result<Value>{std::numbers::e}
                                                 : make_error<Value>(MathError::domain_error);
                   } else if constexpr (std::same_as<T, ConstantNode>) {
                       return eval_double(e, std::unordered_map<std::string, double>{}).transform([](double v) { return Value{v, 0.0}; });
                   } else if constexpr (std::same_as<T, AddNode>) {
                       return folded(node.terms, 0.0, std::plus{});
                   } else if constexpr (std::same_as<T, MulNode>) {
                       return folded(node.factors, 1.0, std::multiplies{});
                   } else if constexpr (std::same_as<T, PowerNode>) {
                       return value_of(node.base, bindings).and_then([&](Value b) {
                           return value_of(node.exponent, bindings).and_then([&](Value c) -> Result<Value> {
                               if (b == 0.0) {
                                   return c.imag() == 0.0 && c.real() > 0.0 ? Result<Value>{0.0} : make_error<Value>(MathError::domain_error);
                               }
                               const double k = c.real();
                               return c.imag() == 0.0 && k == std::floor(k) && std::abs(k) <= 1024.0
                                          ? whole_power(b, k)
                                          : std::exp(c * std::log(on_principal_side(b)));
                           });
                       });
                   } else {
                       if (node.args.size() != 1) {
                           return make_error<Value>(MathError::domain_error);
                       }
                       return value_of(node.args.front(), bindings).and_then([&](Value a) -> Result<Value> {
                           if (node.name == "gamma") {
                               return complex_gamma(a);
                           }
                           const auto f = functions().find(node.name);
                           return f == functions().end() ? make_error<Value>(MathError::domain_error)
                                                         : Result<Value>{f->second(on_principal_side(a))};
                       });
                   }
               },
               e.node().value)
        .and_then(finite);
}

// --- Decisions about real quantities ----------------------------------------------

auto is_number(const Expr& e) -> bool {
    return std::visit(
        []<class T>(const T& node) {
            if constexpr (std::same_as<T, SymbolNode>) {
                return node.name == "pi" || node.name == "e";
            } else if constexpr (std::same_as<T, ConstantNode>) {
                return true;
            } else if constexpr (std::same_as<T, AddNode>) {
                return std::ranges::all_of(node.terms, is_number);
            } else if constexpr (std::same_as<T, MulNode>) {
                return std::ranges::all_of(node.factors, is_number);
            } else if constexpr (std::same_as<T, PowerNode>) {
                return is_number(node.base) && is_number(node.exponent);
            } else {
                return std::ranges::all_of(node.args, is_number);
            }
        },
        e.node().value);
}

// Shown to be nonzero by its value at one point. Only a reason not to look for a proof of 0.
auto plainly_nonzero(const Expr& e) -> bool {
    std::unordered_map<std::string, double> at;
    double x = 0.437;
    const auto visit = [&](this const auto& self, const Expr& u) -> void {
        std::visit(
            [&]<class T>(const T& node) {
                if constexpr (std::same_as<T, SymbolNode>) {
                    if (node.name != "pi" && node.name != "e" && at.try_emplace(node.name, 0.3 + x).second) {
                        x = std::fmod(x + std::numbers::phi, 1.0);
                    }
                } else if constexpr (std::same_as<T, AddNode>) {
                    std::ranges::for_each(node.terms, self);
                } else if constexpr (std::same_as<T, MulNode>) {
                    std::ranges::for_each(node.factors, self);
                } else if constexpr (std::same_as<T, PowerNode>) {
                    self(node.base);
                    self(node.exponent);
                } else if constexpr (std::same_as<T, FunctionNode>) {
                    std::ranges::for_each(node.args, self);
                }
            },
            u.node().value);
    };
    visit(e);
    const auto v = eval_double(e, at);
    return v && std::abs(*v) > 1e-6;
}

auto is_zero(const Expr& e) -> bool { return e == num(0) || (e.size() <= kMaxDecided && !plainly_nonzero(e) && prove_zero(e).value_or(Proof::undecided) == Proof::yes); }

auto whole_number(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    return c && std::holds_alternative<std::int64_t>(c->get().value) ? std::optional{std::get<std::int64_t>(c->get().value)}
                                                                     : std::nullopt;
}

// The sign of a real expression where it is the same for all values of the symbols.
auto sign_of(const Expr& e) -> std::optional<int> {
    if (is_number(e)) {
        if (const auto box = enclose(e, {})) {
            if (std::abs(box->value) > box->radius) {
                return box->value > 0 ? 1 : -1;
            }
        } else if (const auto v = eval_double(e, std::unordered_map<std::string, double>{}); v && std::abs(*v) > 1e-9) {
            return *v > 0 ? 1 : -1;
        }
        return is_zero(e) ? std::optional{0} : std::nullopt;
    }
    if (const auto f = get_ref<FunctionNode>(e.node().value)) {
        return f->get().name == "exp" || f->get().name == "cosh" ? std::optional{1} : std::nullopt;
    }
    if (const auto p = get_ref<PowerNode>(e.node().value)) {
        return sign_of(p->get().base) == 1 ? std::optional{1} : std::nullopt;
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return std::ranges::fold_left(m->get().factors, std::optional{1}, [](std::optional<int> s, const Expr& f) {
            const auto t = s ? sign_of(f) : std::nullopt;
            return t ? std::optional{*s * *t} : std::nullopt;
        });
    }
    if (const auto a = get_ref<AddNode>(e.node().value)) {
        // Positive when each term is a positive one or an even power, and one is positive.
        const auto even = [](const Expr& t) {
            const auto p = get_ref<PowerNode>(t.node().value);
            const auto n = p ? whole_number(p->get().exponent) : std::nullopt;
            return n && *n > 0 && *n % 2 == 0;
        };
        const auto positive = [](const Expr& t) { return sign_of(t) == 1; };
        const auto& terms = a->get().terms;
        if (std::ranges::any_of(terms, positive) &&
            std::ranges::all_of(terms, [&](const Expr& t) { return even(t) || positive(t); })) {
            return 1;
        }
    }
    return std::nullopt;
}

// --- Real functions with exact values -----------------------------------------------

// a / pi as an exact fraction p / q with a small q.
auto turns(const Expr& a) -> std::optional<Rational> {
    const auto ratio = simplify(a / Expr::symbol("pi"));
    const auto c = ratio ? get_ref<ConstantNode>(ratio->node().value) : std::nullopt;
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

// cos(pi t) for t with a denominator of 1, 2, 3, 4 or 6.
auto exact_cosine(const Rational& t) -> std::optional<Expr> {
    if (12 % t.denominator() != 0 || t.denominator() == 12) {
        return std::nullopt;
    }
    std::int64_t k = t.numerator() % (2 * t.denominator()) * (12 / t.denominator());  // twelfths of pi
    k = ((k % 24) + 24) % 24;
    k = k > 12 ? 24 - k : k;
    const bool negative = k > 6;
    k = negative ? 12 - k : k;
    const Expr value = k == 0   ? num(1)
                       : k == 2 ? half() * root(num(3))
                       : k == 3 ? half() * root(num(2))
                       : k == 4 ? half()
                                : num(0);
    return negative ? -value : value;
}

// A sum with a term c ln(u): its exponential is a power of u.
auto has_logarithm(const Expr& a) -> bool {
    if (const auto f = get_ref<FunctionNode>(a.node().value)) {
        return f->get().name == "ln" || f->get().name == "log";
    }
    if (const auto m = get_ref<MulNode>(a.node().value)) {
        return std::ranges::any_of(m->get().factors, has_logarithm);
    }
    const auto s = get_ref<AddNode>(a.node().value);
    return s && std::ranges::any_of(s->get().terms, has_logarithm);
}

auto real_function(const std::string& name, const Expr& a) -> Expr {
    if ((name == "sinh" || name == "cosh") && has_logarithm(a)) {
        return half() * (exp_of(a) + (name == "cosh" ? exp_of(-a) : -exp_of(-a)));
    }
    static const std::set<std::string, std::less<>> odd{"sin", "tan", "sinh", "tanh", "atan", "asinh", "asin", "atanh", "erf"};
    static const std::set<std::string, std::less<>> one_at_zero{"cos", "cosh", "exp", "sec", "sech"};
    if (a == num(0)) {
        if (odd.contains(name)) {
            return num(0);
        }
        if (one_at_zero.contains(name)) {
            return num(1);
        }
    }
    if ((name == "ln" || name == "log") && a == num(1)) {
        return num(0);
    }
    if (name == "sin" || name == "cos") {
        const auto inner = get_ref<FunctionNode>(a.node().value);
        if (inner && inner->get().name == "atan" && inner->get().args.size() == 1) {
            const Expr x = inner->get().args.front();
            const Expr down = Expr::power(num(1) + square(x), -half());
            return name == "cos" ? down : x * down;
        }
        if (const auto t = turns(a)) {
            const auto shifted = name == "cos" ? Result<Rational>{*t} : Rational::make(1, 2).and_then([&](const Rational& h) { return h.subtract(*t); });
            if (const auto exact = shifted ? exact_cosine(*shifted) : std::nullopt) {
                return *exact;
            }
        }
    }
    return call(name, a);
}

// --- Radicals of rational numbers -------------------------------------------------------

auto rational_of(const Expr& e) -> std::optional<Rational> {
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

// q^r for q > 0 as a rational number times whole numbers without a repeated factor to powers in
// (0, 1), which makes equal radicals look the same. Nothing when q has a prime factor above 1000
// next to others.
auto radical(const Rational& q, const Rational& r) -> std::optional<Expr> {
    std::vector<Expr> factors;
    std::map<std::pair<std::int64_t, std::int64_t>, std::int64_t> under;  // the power to its base
    const auto take = [&](std::int64_t prime, std::int64_t count) {
        const std::int64_t top = count * r.numerator();
        const std::int64_t whole = top >= 0 ? top / r.denominator() : -((-top + r.denominator() - 1) / r.denominator());
        const std::int64_t rest = top - whole * r.denominator();
        factors.push_back(Expr::power(num(prime), num(whole)));
        if (rest != 0) {
            const std::int64_t g = std::gcd(rest, r.denominator());
            auto [place, fresh] = under.try_emplace({rest / g, r.denominator() / g}, 1);
            place->second *= prime;
        }
    };
    for (const auto& [start, sign] : {std::pair{q.numerator(), std::int64_t{1}}, std::pair{q.denominator(), std::int64_t{-1}}}) {
        std::int64_t n = start;
        for (std::int64_t p = 2; p < 1000 && p * p <= n; ++p) {
            std::int64_t count = 0;
            for (; n % p == 0; n /= p) {
                ++count;
            }
            if (count > 0) {
                take(p, sign * count);
            }
        }
        if (n > 1'000'000) {
            return std::nullopt;
        }
        if (n > 1) {
            take(n, sign);
        }
    }
    for (const auto& [power, base] : under) {
        factors.push_back(Expr::power(num(base), Expr::rational(power.first, power.second).value_or(num(1))));
    }
    return Expr::product(std::move(factors));
}

auto normal_radicals(const Expr& e) -> Expr {
    const auto each = [](const std::vector<Expr>& items) {
        return items | std::views::transform(normal_radicals) | std::ranges::to<std::vector<Expr>>();
    };
    return std::visit(
        [&]<class T>(const T& node) -> Expr {
            if constexpr (std::same_as<T, AddNode>) {
                return Expr::sum(each(node.terms));
            } else if constexpr (std::same_as<T, MulNode>) {
                return Expr::product(each(node.factors));
            } else if constexpr (std::same_as<T, PowerNode>) {
                const auto q = rational_of(node.base);
                const auto r = rational_of(node.exponent);
                const bool small = q && r && q->numerator() > 0 && r->denominator() > 2 && r->denominator() <= 64 &&
                                   std::abs(r->numerator()) <= 1024;
                const auto exact = small ? radical(*q, *r) : std::nullopt;
                return exact ? *exact : Expr::power(normal_radicals(node.base), node.exponent);
            } else if constexpr (std::same_as<T, FunctionNode>) {
                return Expr::apply(node.name, each(node.args));
            } else {
                return e;
            }
        },
        e.node().value);
}

// --- Parts ---------------------------------------------------------------------------

auto tidy_part(const Expr& e) -> Result<Expr> {
    if (e.size() > kMaxNodes) {
        return make_error<Expr>(MathError::not_implemented);
    }
    const auto simple = e.size() <= 2 * kMaxExpanded ? elementary_form(e) : simplify(e);
    return (simple && is_number(*simple) && simple->size() <= kMaxExpanded ? elementary_form(normal_radicals(*simple)) : simple).and_then([](const Expr& f) -> Result<Expr> {
        if (get_ref<ConstantNode>(f.node().value)) {
            return f;
        }
        // Expanding a tower of radicals can take very long.
        const auto open = f.size() <= kMaxExpanded ? expand(f) : Result<Expr>{f};
        const bool rooted = open && is_number(f) && (open->size() <= kMaxExpanded || is_square_root_number(*open));
        const auto flat = rooted ? square_root_form(*open).or_else([&](MathError) { return open; }) : open;
        const Expr& best = flat && (is_number(f) || flat->size() < f.size()) ? *flat : f;
        return is_zero(best) ? num(0) : Result<Expr>{best};
    });
}
auto parts(const Expr& re, const Expr& im) -> Result<Parts> {
    return tidy_part(re).and_then([&](const Expr& u) { return tidy_part(im).transform([&](const Expr& v) { return Parts{u, v}; }); });
}

auto times(const Parts& a, const Parts& b) -> Result<Parts> {
    return parts(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
auto plus(const Parts& a, const Parts& b) -> Result<Parts> { return parts(a.re + b.re, a.im + b.im); }
auto minus(const Parts& a) -> Result<Parts> { return parts(-a.re, -a.im); }

auto reciprocal(const Parts& a) -> Result<Parts> {
    if (a.im == num(0)) {
        return a.re == num(0) ? make_error<Parts>(MathError::division_by_zero) : parts(Expr::power(a.re, num(-1)), num(0));
    }
    return tidy_part(square(a.re) + square(a.im)).and_then([&](const Expr& n) { return parts(a.re / n, -a.im / n); });
}

auto modulus(const Parts& a) -> Result<Expr> {
    if (a.im == num(0) || a.re == num(0)) {
        const Expr& only = a.im == num(0) ? a.re : a.im;
        const auto s = sign_of(only);
        return tidy_part(s == 1 || s == 0 ? only : s == -1 ? -only : call("abs", only));
    }
    return tidy_part(square(a.re) + square(a.im)).transform([](const Expr& n) { return root(n); });
}

// The principal argument.
auto argument(const Parts& a) -> Result<Expr> {
    const Expr pi = Expr::symbol("pi");
    if (a.im == num(0)) {
        const auto s = sign_of(a.re);
        return s == 1    ? Result<Expr>{num(0)}
               : s == -1 ? Result<Expr>{pi}
                         : make_error<Expr>(s ? MathError::domain_error : MathError::not_implemented);
    }
    if (a.re == num(0)) {
        if (const auto s = sign_of(a.im)) {
            return num(*s) * pi * half();
        }
    }
    // tan of an eighth, a sixth or a twelfth of a turn.
    if (const auto up = sign_of(a.im), right = sign_of(a.re); up && right && *right != 0) {
        const auto squared = tidy_part(square(a.im / a.re));
        for (const auto& [value, twelfths] : std::vector<std::pair<Expr, std::int64_t>>{
                 {num(1), 3}, {num(3), 4}, {Expr::power(num(3), num(-1)), 2}}) {
            if (squared && is_zero(*squared - value)) {
                return simplify(num(*up * (*right > 0 ? twelfths : 12 - twelfths)) * pi / num(12));
            }
        }
        if (*right > 0) {
            return tidy_part(call("atan", a.im / a.re));
        }
    }
    return modulus(a).and_then([&](const Expr& r) { return tidy_part(num(2) * call("atan", a.im / (r + a.re))); });
}

auto logarithm(const Parts& a) -> Result<Parts> {
    return argument(a).and_then([&](const Expr& angle) -> Result<Parts> {
        if (a.im == num(0) || a.re == num(0)) {
            return modulus(a).and_then([&](const Expr& r) { return parts(real_function("ln", r), angle); });
        }
        return tidy_part(square(a.re) + square(a.im)).and_then([&](const Expr& n) {
            return parts(half() * real_function("ln", n), angle);
        });
    });
}

auto exponential(const Parts& a) -> Result<Parts> {
    if (a.im == num(0)) {
        return parts(real_function("exp", a.re), num(0));
    }
    const Expr r = real_function("exp", a.re);
    return parts(r * real_function("cos", a.im), r * real_function("sin", a.im));
}

auto square_root(const Parts& a) -> Result<Parts> {
    if (a.im == num(0)) {
        const auto s = sign_of(a.re);
        return s == 1    ? parts(root(a.re), num(0))
               : s == 0  ? parts(num(0), num(0))
               : s == -1 ? tidy_part(-a.re).and_then([](const Expr& u) { return parts(num(0), root(u)); })
                         : make_error<Parts>(MathError::not_implemented);
    }
    // With s = sqrt((r + u)/2) the root is s + i v/(2 s), for v != 0.
    return modulus(a)
        .and_then([&](const Expr& r) { return tidy_part((r + a.re) * half()); })
        .and_then([&](const Expr& s2) { return parts(root(s2), a.im * half() * Expr::power(s2, -half())); });
}

auto whole(const Parts& a, std::int64_t n) -> Result<Parts> {
    if (std::abs(n) > 64) {
        return make_error<Parts>(MathError::not_implemented);
    }
    if (n < 0) {
        return whole(a, -n).and_then(reciprocal);
    }
    if (a.im == num(0)) {
        return n == 0 ? Result<Parts>{{num(1), num(0)}} : parts(Expr::power(a.re, num(n)), num(0));
    }
    Result<Parts> out{Parts{num(1), num(0)}};
    for (std::int64_t k = 0; k < n; ++k) {
        out = out.and_then([&](const Parts& so_far) { return times(so_far, a); });
    }
    return out;
}

// The numerator of an exponent n/2 with odd n.
auto halves(const Expr& c) -> std::optional<std::int64_t> {
    const auto twice = simplify(num(2) * c);
    return twice ? whole_number(*twice) : std::nullopt;
}

auto power_parts(const Parts& a, const Parts& c) -> Result<Parts> {
    if (c.im == num(0)) {
        if (const auto n = whole_number(c.re)) {
            return a.re == num(0) && a.im == num(0) && *n <= 0
                       ? make_error<Parts>(*n == 0 ? MathError::undefined_value : MathError::division_by_zero)
                       : whole(a, *n);
        }
        if (a.im == num(0) && sign_of(a.re) == 1) {
            return parts(Expr::power(a.re, c.re), num(0));
        }
        if (const auto n = halves(c.re)) {
            return square_root(a).and_then([&](const Parts& s) { return whole(s, *n); });
        }
    }
    return logarithm(a).and_then([&](const Parts& l) { return times(c, l); }).and_then(exponential);
}

// (ln(1 + s w) for s = 1, -1), from which the inverse functions are made.
// On the real axis beyond 1 the logarithm of 1 - w is the one of the lower side, since w is
// approached from above.
auto logarithms(const Parts& w) -> Result<std::pair<Parts, Parts>> {
    const Parts one{num(1), num(0)};
    const bool below = w.im == num(0) && sign_of(w.re - num(1)) == 1;
    return plus(one, w).and_then(logarithm).and_then([&](const Parts& up) {
        return minus(w).and_then([&](const Parts& m) { return plus(one, m); }).and_then(logarithm).transform([&](const Parts& down) {
            return std::pair{up, below ? Parts{down.re, -down.im} : down};
        });
    });
}
const auto times_i = [](const Parts& a) { return parts(-a.im, a.re); };
const auto times_minus_i = [](const Parts& a) { return parts(a.im, -a.re); };

auto function_parts(const std::string& name, const Parts& a) -> Result<Parts>;

auto over_function(const std::string& name, const Parts& a) -> Result<Parts> {
    return function_parts(name, a).and_then(reciprocal);
}

auto arcsine(const Parts& a) -> Result<Parts> {
    // -i ln(i w + sqrt(1 - w^2)). For a real w beyond 1, approached from above, the root is the one of
    // the lower side.
    const bool below = a.im == num(0) && sign_of(a.re - num(1)) == 1;
    return times(a, a)
        .and_then([](const Parts& w2) { return parts(num(1) - w2.re, -w2.im); })
        .and_then(square_root)
        .and_then([&](const Parts& s) { return below ? minus(s) : Result<Parts>{s}; })
        .and_then([&](const Parts& s) { return times_i(a).and_then([&](const Parts& iw) { return plus(iw, s); }); })
        .and_then(logarithm)
        .and_then(times_minus_i);
}

// Whether a real function has a pole at a, as far as the exact values show it.
auto pole_at(const std::string& name, const Expr& a) -> bool {
    static const std::map<std::string, std::string, std::less<>> divided_by{
        {"tan", "cos"}, {"sec", "cos"}, {"cot", "sin"}, {"csc", "sin"}, {"coth", "sinh"}, {"csch", "sinh"}};
    if (name == "gamma" || name == "digamma") {
        return whole_number(a).value_or(1) <= 0;
    }
    const auto below = divided_by.find(name);
    return below != divided_by.end() && real_function(below->second, a) == num(0);
}

auto function_parts(const std::string& name, const Parts& a) -> Result<Parts> {
    static const std::set<std::string, std::less<>> real_on_reals{
        "sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch",
        "atan", "asinh", "gamma", "erf", "erfc", "digamma"};
    const bool real = a.im == num(0);
    if (real && real_on_reals.contains(name)) {
        return pole_at(name, a.re) ? make_error<Parts>(MathError::division_by_zero) : parts(real_function(name, a.re), num(0));
    }
    if (name == "conj") {
        return parts(a.re, -a.im);
    }
    if (name == "re" || name == "im") {
        return Parts{name == "re" ? a.re : a.im, num(0)};
    }
    if (name == "abs") {
        return modulus(a).transform([](const Expr& r) { return Parts{r, num(0)}; });
    }
    if (name == "arg") {
        return argument(a).transform([](const Expr& r) { return Parts{r, num(0)}; });
    }
    if (name == "exp") {
        return exponential(a);
    }
    if (name == "ln" || name == "log") {
        return logarithm(a);
    }
    if (name == "sqrt") {
        return square_root(a);
    }
    const auto f = [](const std::string& n, const Expr& u) { return real_function(n, u); };
    if (name == "sin") {
        return parts(f("sin", a.re) * f("cosh", a.im), f("cos", a.re) * f("sinh", a.im));
    }
    if (name == "cos") {
        return parts(f("cos", a.re) * f("cosh", a.im), -f("sin", a.re) * f("sinh", a.im));
    }
    if (name == "sinh") {
        return parts(f("sinh", a.re) * f("cos", a.im), f("cosh", a.re) * f("sin", a.im));
    }
    if (name == "cosh") {
        return parts(f("cosh", a.re) * f("cos", a.im), f("sinh", a.re) * f("sin", a.im));
    }
    if (name == "tan") {
        const auto n = tidy_part(f("cos", num(2) * a.re) + f("cosh", num(2) * a.im));
        return n.and_then([&](const Expr& d) { return parts(f("sin", num(2) * a.re) / d, f("sinh", num(2) * a.im) / d); });
    }
    if (name == "tanh") {
        const auto n = tidy_part(f("cosh", num(2) * a.re) + f("cos", num(2) * a.im));
        return n.and_then([&](const Expr& d) { return parts(f("sinh", num(2) * a.re) / d, f("sin", num(2) * a.im) / d); });
    }
    if (name == "cot") {
        return over_function("tan", a);
    }
    if (name == "sec") {
        return over_function("cos", a);
    }
    if (name == "csc") {
        return over_function("sin", a);
    }
    if (name == "coth") {
        return over_function("tanh", a);
    }
    if (name == "sech") {
        return over_function("cosh", a);
    }
    if (name == "csch") {
        return over_function("sinh", a);
    }
    if (name == "atanh") {
        return logarithms(a).and_then([](const auto& l) {
            return parts(half() * (l.first.re - l.second.re), half() * (l.first.im - l.second.im));
        });
    }
    if (name == "atan") {  // -i atanh(i w)
        return times_i(a).and_then([](const Parts& w) { return function_parts("atanh", w); }).and_then(times_minus_i);
    }
    if (name == "asin") {
        return arcsine(a);
    }
    if (name == "acos") {
        return arcsine(a).and_then([](const Parts& s) { return parts(Expr::symbol("pi") * half() - s.re, -s.im); });
    }
    if (name == "asinh") {  // -i asin(i w)
        return times_i(a).and_then(arcsine).and_then(times_minus_i);
    }
    if (name == "acosh") {  // ln(w + sqrt(w + 1) sqrt(w - 1))
        return parts(a.re + num(1), a.im).and_then(square_root).and_then([&](const Parts& p) {
            return parts(a.re - num(1), a.im)
                .and_then(square_root)
                .and_then([&](const Parts& m) { return times(p, m); })
                .and_then([&](const Parts& s) { return plus(a, s); })
                .and_then(logarithm);
        });
    }
    return make_error<Parts>(MathError::not_implemented);
}

struct Split {
    std::string z;
    Parts of_z;
};

auto parts_of(const Expr& e, const Split& split) -> Result<Parts> {
    const auto folded = [&](const std::vector<Expr>& items, const Parts& start, auto step) {
        return try_fold(items, start, [&](const Parts& sum, const Expr& item) {
            return parts_of(item, split).and_then([&](const Parts& p) { return step(sum, p); });
        });
    };
    return std::visit(
        [&]<class T>(const T& node) -> Result<Parts> {
            if constexpr (std::same_as<T, SymbolNode>) {
                return node.name == split.z ? split.of_z : node.name == "i" ? Parts{num(0), num(1)} : Parts{e, num(0)};
            } else if constexpr (std::same_as<T, ConstantNode>) {
                return Parts{e, num(0)};
            } else if constexpr (std::same_as<T, AddNode>) {
                return folded(node.terms, {num(0), num(0)}, plus);
            } else if constexpr (std::same_as<T, MulNode>) {
                return folded(node.factors, {num(1), num(0)}, times);
            } else if constexpr (std::same_as<T, PowerNode>) {
                return parts_of(node.base, split).and_then([&](const Parts& b) {
                    return parts_of(node.exponent, split).and_then([&](const Parts& c) { return power_parts(b, c); });
                });
            } else {
                if (node.args.size() != 1) {
                    return make_error<Parts>(MathError::not_implemented);
                }
                return parts_of(node.args.front(), split).and_then([&](const Parts& a) { return function_parts(node.name, a); });
            }
        },
        e.node().value);
}

auto both(Proof a, Proof b) -> Proof {
    return a == Proof::no || b == Proof::no ? Proof::no : a == Proof::yes && b == Proof::yes ? Proof::yes : Proof::undecided;
}

auto second_derivative(const Expr& u, std::string_view x) -> Result<Expr> {
    return differentiate(u, x).and_then([&](const Expr& d) { return differentiate(d, x); });
}

auto require_harmonic(const Expr& u, std::string_view x, std::string_view y) -> Result<bool> {
    return is_harmonic(u, x, y).and_then([](Proof p) {
        return p == Proof::yes ? Result<bool>{true}
                               : make_error<bool>(p == Proof::no ? MathError::domain_error : MathError::not_implemented);
    });
}

auto proper_names(std::string_view x, std::string_view y) -> bool {
    return !x.empty() && !y.empty() && x != y && x != "i" && y != "i";
}

}  // namespace

auto eval_complex(const Expr& e, const ComplexBindings& bindings) -> Result<std::complex<double>> { return value_of(e, bindings); }

auto complex_parts(const Expr& e, std::string_view z, std::string_view x, std::string_view y) -> Result<ComplexParts> {
    if (z.empty() || z == "i" || z == x || z == y || !proper_names(x, y)) {
        return make_error<ComplexParts>(MathError::domain_error);
    }
    if (e.size() > kMaxNodes) {
        return make_error<ComplexParts>(MathError::not_implemented);
    }
    return parts_of(e, {std::string{z}, {Expr::symbol(std::string{x}), Expr::symbol(std::string{y})}});
}
auto complex_parts(const Expr& e) -> Result<ComplexParts> {
    return e.size() > kMaxNodes ? make_error<ComplexParts>(MathError::not_implemented) : parts_of(e, {"", {num(0), num(0)}});
}

auto real_form(const Expr& e) -> Result<Expr> { return tidy_part(e); }

auto cartesian_form(const Expr& e) -> Result<Expr> {
    return complex_parts(e).and_then([](const Parts& p) { return simplify(p.re + Expr::symbol("i") * p.im); });
}

auto prove_complex_zero(const Expr& e) -> Result<Proof> {
    return complex_parts(e).and_then([](const Parts& p) -> Result<Proof> {
        if (p.re.size() + p.im.size() > kMaxProved) {
            return Proof::undecided;
        }
        return prove_zero(p.re).and_then([&](Proof a) { return prove_zero(p.im).transform([&](Proof b) { return both(a, b); }); });
    });
}

auto cauchy_riemann(const Expr& u, const Expr& v, std::string_view x, std::string_view y) -> Result<CauchyRiemann> {
    if (!proper_names(x, y)) {
        return make_error<CauchyRiemann>(MathError::domain_error);
    }
    const auto combined = [&](std::string_view of_u, std::string_view of_v, std::int64_t sign) {
        return differentiate(u, of_u).and_then([&](const Expr& a) {
            return differentiate(v, of_v).and_then([&](const Expr& b) { return simplify(a + num(sign) * b); });
        });
    };
    return combined(x, y, -1).and_then([&](const Expr& first) {
        return combined(y, x, 1).and_then([&](const Expr& second) {
            return prove_zero(first).and_then([&](Proof a) {
                return prove_zero(second).transform([&](Proof b) { return CauchyRiemann{both(a, b), first, second}; });
            });
        });
    });
}

auto is_holomorphic(const Expr& f, std::string_view z) -> Result<Proof> {
    // Names that no expression from text can have.
    return complex_parts(f, z, "#x", "#y").and_then([](const Parts& p) {
        return cauchy_riemann(p.re, p.im, "#x", "#y").transform([](const CauchyRiemann& c) { return c.holds; });
    });
}

auto is_harmonic(const Expr& u, std::string_view x, std::string_view y) -> Result<Proof> {
    if (!proper_names(x, y)) {
        return make_error<Proof>(MathError::domain_error);
    }
    return second_derivative(u, x).and_then([&](const Expr& a) {
        return second_derivative(u, y).and_then([&](const Expr& b) { return prove_zero(a + b); });
    });
}

auto harmonic_conjugate(const Expr& u, std::string_view x, std::string_view y) -> Result<Expr> {
    return require_harmonic(u, x, y)
        .and_then([&](bool) { return differentiate(u, x); })
        .and_then(expand)
        .and_then([&](const Expr& ux) { return integrate(ux, y); })
        .and_then([&](const Expr& part) {
            // v = part + g(x) with g' = -u_y - part_x, which has to be free of y.
            return differentiate(u, y).and_then([&](const Expr& uy) {
                return differentiate(part, x).and_then([&](const Expr& px) -> Result<Expr> {
                    const auto slope = constant_in(-uy - px, y);
                    return slope ? integrate(*slope, x).and_then([&](const Expr& g) { return simplify(part + g); })
                                 : make_error<Expr>(MathError::not_implemented);
                });
            });
        })
        .and_then([&](const Expr& v) {
            return cauchy_riemann(u, v, x, y).and_then([&](const CauchyRiemann& c) {
                return c.holds == Proof::yes ? Result<Expr>{v} : make_error<Expr>(MathError::not_implemented);
            });
        });
}

auto holomorphic_completion(const Expr& u, std::string_view x, std::string_view y, std::string_view z) -> Result<Expr> {
    if (z.empty() || z == "i" || z == x || z == y) {
        return make_error<Expr>(MathError::domain_error);
    }
    const Expr zs = Expr::symbol(std::string{z});
    if (!free_of(u, zs)) {
        return make_error<Expr>(MathError::domain_error);
    }
    // f'(z) = u_x(z, 0) - i u_y(z, 0).
    const auto on_axis = [&](std::string_view by) {
        return differentiate(u, by).and_then([&](const Expr& d) {
            return elementary_form(substitute(substitute(d, Expr::symbol(std::string{y}), num(0)), Expr::symbol(std::string{x}), zs));
        });
    };
    const auto antiderivative = [&](const Expr& g) { return expand(g).and_then([&](const Expr& f) { return integrate(f, z); }); };
    return require_harmonic(u, x, y)
        .and_then([&](bool) { return on_axis(x); })
        .and_then([&](const Expr& ux) { return elementary_form(ux); })
        .and_then([&](const Expr& ux) {
            // The two values may need what sin 0 = 0 and cos 0 = 1 give.
            return complex_parts(ux).and_then([&](const Parts& p) { return antiderivative(p.re); });
        })
        .and_then([&](const Expr& a) {
            return on_axis(y)
                .and_then([&](const Expr& uy) { return complex_parts(uy); })
                .and_then([&](const Parts& p) { return antiderivative(p.re); })
                .transform([&](const Expr& b) { return a - Expr::symbol("i") * b; });
        })
        .and_then([&](const Expr& f) {
            return complex_parts(f, z, x, y).and_then([&](const Parts& p) -> Result<Expr> {
                // The real parts differ by a constant.
                const auto off_x = constant_in(u - p.re, x);
                const auto off = off_x ? constant_in(*off_x, y) : std::nullopt;
                return off ? simplify(f + *off) : make_error<Expr>(MathError::not_implemented);
            });
        });
}

}  // namespace nimblecas
