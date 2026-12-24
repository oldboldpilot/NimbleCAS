// @author Olumuyiwa Oluwasanmi

module nimblecas.operator_method;

import std;
import nimblecas.core;
import nimblecas.expr_operators.exact;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.rsolve;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

constexpr std::size_t max_terms = 64;
constexpr std::int64_t max_degree = 64;
constexpr std::int64_t max_order = 32;
// Limits on the size of the exact numbers, so that no accepted call runs for long.
constexpr std::size_t max_growth = 200;
constexpr std::size_t max_digits = 60;

// In the Euler reading the variable t is log x: x is e^t and log(x) is t.
enum class Reading : std::uint8_t { plain, euler };

[[nodiscard]] auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

using Key = std::pair<BigRational, BigRational>;  // (a, b)
using Parts = std::pair<BigRationalPoly, BigRationalPoly>;
using Terms = std::map<Key, Parts>;

// Adds e^(ax)(c cos bx + s sin bx) for a b of either sign.
auto add_term(Terms& terms, const BigRational& a, BigRational b, const BigRationalPoly& c,
              BigRationalPoly s) -> void {
    if (b.sign() < 0) {
        b = b.negate();
        s = s.negate();
    }
    if (b.is_zero()) {
        s = BigRationalPoly::zero();
    }
    auto& entry = terms[Key{a, b}];
    entry.first = entry.first.add(c);
    entry.second = entry.second.add(s);
    if (entry.first.is_zero() && entry.second.is_zero()) {
        terms.erase(Key{a, b});
    }
}

[[nodiscard]] auto within_bounds(const Terms& terms) -> bool {
    return terms.size() <= max_terms && std::ranges::all_of(terms, [](const auto& entry) {
               return entry.second.first.degree() <= max_degree &&
                      entry.second.second.degree() <= max_degree;
           });
}

[[nodiscard]] auto constant_terms(const BigRational& c) -> Terms {
    Terms out;
    add_term(out, q(0), q(0), BigRationalPoly::constant(c), BigRationalPoly::zero());
    return out;
}

[[nodiscard]] auto product(const Terms& x, const Terms& y) -> Result<Terms> {
    Terms out;
    const auto half = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(q(0));
    for (const auto& [kx, vx] : x) {
        for (const auto& [ky, vy] : y) {
            const auto a = kx.first.add(ky.first);
            const auto sum = kx.second.add(ky.second);
            const auto difference = kx.second.subtract(ky.second);
            const auto cc = vx.first.multiply(vy.first).scale(half);
            const auto ss = vx.second.multiply(vy.second).scale(half);
            const auto sc = vx.second.multiply(vy.first).scale(half);
            const auto cs = vx.first.multiply(vy.second).scale(half);
            add_term(out, a, difference, cc.add(ss), sc.subtract(cs));
            add_term(out, a, sum, cc.subtract(ss), sc.add(cs));
            if (!within_bounds(out)) {
                return make_error<Terms>(MathError::not_implemented);
            }
        }
    }
    return out;
}

// The polynomial when the terms are one, without exponential or trigonometric factor.
[[nodiscard]] auto as_polynomial(const Terms& terms) -> std::optional<BigRationalPoly> {
    if (terms.empty()) {
        return BigRationalPoly::zero();
    }
    const auto& [key, parts] = *terms.begin();
    if (terms.size() != 1 || !key.first.is_zero() || !key.second.is_zero()) {
        return std::nullopt;
    }
    return parts.first;
}

// k when the terms are k*x.
[[nodiscard]] auto as_slope(const Terms& terms) -> std::optional<BigRational> {
    const auto p = as_polynomial(terms);
    if (!p || p->degree() > 1 || !p->coefficient(0).is_zero()) {
        return std::nullopt;
    }
    return p->coefficient(1);
}

[[nodiscard]] auto constant_of(const ConstantNode& c) -> Result<BigRational> {
    if (std::holds_alternative<std::int64_t>(c.value)) {
        return q(std::get<std::int64_t>(c.value));
    }
    if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(c.value)) {
        const auto [num, den] = std::get<std::pair<std::int64_t, std::int64_t>>(c.value);
        return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den));
    }
    return make_error<BigRational>(MathError::not_implemented);
}

[[nodiscard]] auto is_symbol(const Expr& e, std::string_view name) -> bool {
    return std::holds_alternative<SymbolNode>(e.node().value) &&
           std::get<SymbolNode>(e.node().value).name == name;
}

struct Reader {
    std::string_view variable;
    Reading reading;

    [[nodiscard]] auto refuse() const -> Result<Terms> {
        return make_error<Terms>(MathError::not_implemented);
    }

    [[nodiscard]] auto read(const Expr& e) const -> Result<Terms> {
        return std::visit([this](const auto& node) { return this->node(node); }, e.node().value);
    }

    [[nodiscard]] auto node(const ConstantNode& c) const -> Result<Terms> {
        return constant_of(c).and_then([&](const auto& v) -> Result<Terms> { return constant_terms(v); });
    }

    [[nodiscard]] auto node(const SymbolNode& s) const -> Result<Terms> {
        if (s.name != variable) {
            return refuse();
        }
        Terms out;
        if (reading == Reading::plain) {
            add_term(out, q(0), q(0), BigRationalPoly::monomial(q(1), 1), BigRationalPoly::zero());
        } else {
            add_term(out, q(1), q(0), BigRationalPoly::constant(q(1)), BigRationalPoly::zero());
        }
        return out;
    }

    [[nodiscard]] auto node(const AddNode& sum) const -> Result<Terms> {
        Terms out;
        return try_find_first(sum.terms, [&](const auto& term) -> Result<std::optional<Terms>> {
            return read(term).and_then([&](const auto& part) -> Result<std::optional<Terms>> {
                for (const auto& [key, parts] : part) {
                    add_term(out, key.first, key.second, parts.first, parts.second);
                }
                if (!within_bounds(out)) {
                    return refuse();
                }
                return {};
            });
        }).and_then([&](auto decided) -> Result<Terms> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(out);
        });
    }

    [[nodiscard]] auto node(const MulNode& mul) const -> Result<Terms> {
        auto out = constant_terms(q(1));
        return try_for_each(mul.factors, [&](const auto& factor) -> Result<void> {
            return read(factor).and_then([&](const auto& part) { return product(out, part); }).transform(assign_to(out));
        }).and_then([&]() -> Result<Terms> { return std::move(out); });
    }

    [[nodiscard]] auto node(const PowerNode& power) const -> Result<Terms> {
        if (is_symbol(power.base, "e") && variable != "e") {
            return exponential(power.exponent);
        }
        if (!std::holds_alternative<ConstantNode>(power.exponent.node().value)) {
            return refuse();
        }
        const auto& constant = std::get<ConstantNode>(power.exponent.node().value);
        return zip_results(constant_of(constant), read(power.base)).and_then(unpacked([&](const auto& n, const auto& base) -> Result<Terms> {
            const auto whole = std::holds_alternative<std::int64_t>(constant.value)
                                   ? std::optional{std::get<std::int64_t>(constant.value)}
                                   : std::nullopt;
            if (whole && *whole >= 0) {
                if (*whole > max_degree) {
                    return refuse();
                }
                auto out = constant_terms(q(1));
                return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, *whole)), [&](std::int64_t i) -> Result<void> {
                    return product(out, base).transform(assign_to(out));
                }).and_then([&]() -> Result<Terms> { return std::move(out); });
            }
            // Otherwise the base has to be a single c e^(ax).
            if (base.size() != 1) {
                return refuse();
            }
            const auto& [key, parts] = *base.begin();
            if (!key.second.is_zero() || parts.first.degree() != 0) {
                return refuse();
            }
            auto scale = parts.first.coefficient(0);
            if (scale != q(1)) {
                if (!whole || *whole < -max_degree) {
                    return refuse();
                }
                const auto value = scale.pow(*whole);
                if (!value) {
                    return make_error<Terms>(value.error());
                }
                scale = *value;
            }
            Terms out;
            add_term(out, key.first.multiply(n), q(0), BigRationalPoly::constant(scale),
                     BigRationalPoly::zero());
            return std::move(out);
        }));
    }

    [[nodiscard]] auto exponential(const Expr& argument) const -> Result<Terms> {
        return read(argument).and_then([&](const auto& inner) -> Result<Terms> {
            const auto k = as_slope(inner);
            if (!k) {
                return refuse();
            }
            Terms out;
            add_term(out, *k, q(0), BigRationalPoly::constant(q(1)), BigRationalPoly::zero());
            return std::move(out);
        });
    }

    [[nodiscard]] auto node(const FunctionNode& f) const -> Result<Terms> {
        if (f.args.size() != 1) {
            return refuse();
        }
        if ((f.name == "log" || f.name == "ln") && reading == Reading::euler) {
            if (!is_symbol(f.args.front(), variable)) {
                return refuse();
            }
            Terms out;
            add_term(out, q(0), q(0), BigRationalPoly::monomial(q(1), 1), BigRationalPoly::zero());
            return out;
        }
        if (f.name == "exp") {
            return exponential(f.args.front());
        }
        return read(f.args.front()).and_then([&](const auto& inner) -> Result<Terms> {
            const auto k = as_slope(inner);
            if (!k) {
                return refuse();
            }
            const auto one = BigRationalPoly::constant(q(1));
            const auto half = BigRationalPoly::constant(
                BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(q(0)));
            Terms out;
            if (f.name == "cos") {
                add_term(out, q(0), *k, one, BigRationalPoly::zero());
            } else if (f.name == "sin") {
                add_term(out, q(0), *k, BigRationalPoly::zero(), one);
            } else if (f.name == "cosh" || f.name == "sinh") {
                add_term(out, *k, q(0), half, BigRationalPoly::zero());
                add_term(out, k->negate(), q(0), f.name == "cosh" ? half : half.negate(),
                         BigRationalPoly::zero());
            } else {
                return refuse();
            }
            return std::move(out);
        });
    }
};

[[nodiscard]] auto to_list(const Terms& terms) -> ExpPolynomial {
    ExpPolynomial out;
    for (const auto& [key, parts] : terms) {
        out.push_back({key.first, key.second, parts.first, parts.second});
    }
    return out;
}

[[nodiscard]] auto to_terms(const ExpPolynomial& f) -> Terms {
    Terms out;
    for (const auto& term : f) {
        add_term(out, term.a, term.b, term.cos_part, term.sin_part);
    }
    return out;
}

[[nodiscard]] auto read_as(const Expr& f, std::string_view variable, Reading reading)
    -> Result<ExpPolynomial> {
    return Reader{variable, reading}.read(f).and_then([&](const auto& terms) -> Result<ExpPolynomial> { return to_list(terms); });
}

[[nodiscard]] auto sum_of(std::vector<Expr> terms) -> Expr {
    if (terms.empty()) {
        return Expr::integer(0);
    }
    return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

// The pieces of the output in either reading: x^j or log(x)^j, e^(rate x) or x^rate, and
// the angle rate*x or rate*log(x).
struct Writer {
    Expr x;
    Reading reading;

    [[nodiscard]] auto t() const -> Expr {
        return reading == Reading::plain ? x : Expr::apply("log", {x});
    }
    [[nodiscard]] auto monomial(std::size_t j) const -> Expr {
        return j == 1 ? t() : t().pow(Expr::integer(static_cast<std::int64_t>(j)));
    }
    [[nodiscard]] auto growth(const Expr& rate) const -> Expr {
        return reading == Reading::plain ? Expr::apply("exp", {rate.mul(x)}) : x.pow(rate);
    }
    [[nodiscard]] auto wave(std::string name, const Expr& rate) const -> Expr {
        return Expr::apply(std::move(name), {rate.mul(t())});
    }

    [[nodiscard]] auto write(const ExpPolynomial& f) const -> Result<Expr> {
        std::vector<Expr> out;
        return try_for_each(f, [&](const auto& term) -> Result<void> {
            const auto a = exact_expr(term.a);
            const auto b = exact_expr(term.b);
            if (!a || !b) {
                return make_error<void>(MathError::overflow);
            }
            return try_for_each(std::array{false, true}, [&](const bool sine) -> Result<void> {
                const auto& part = sine ? term.sin_part : term.cos_part;
                std::vector<Expr> powers;
                std::size_t j = 0;
                return try_for_each(part.coefficients(), [&](const auto& c) -> Result<void> {
                    return (!c.is_zero() ? exact_expr(c).transform([&](const auto& constant) { powers.push_back(j == 0 ? constant : constant.mul(monomial(j))); }) : Result<void>{}).transform([&] { ++j; });
                }).and_then([&]() -> Result<void> {
                    if (powers.empty()) {
                        return {};
                    }
                    std::vector<Expr> factors{sum_of(std::move(powers))};
                    if (!term.a.is_zero()) {
                        factors.push_back(growth(*a));
                    }
                    if (!term.b.is_zero()) {
                        factors.push_back(wave(sine ? "sin" : "cos", *b));
                    }
                    out.push_back(factors.size() == 1 ? factors.front()
                                                      : Expr::product(std::move(factors)));
                    return {};
                });
            });
        }).and_then([&]() -> Result<Expr> { return sum_of(std::move(out)); });
    }
};

[[nodiscard]] auto derivative(const Terms& y) -> Terms {
    Terms out;
    for (const auto& [key, parts] : y) {
        const auto& [a, b] = key;
        const auto& [c, s] = parts;
        add_term(out, a, b, c.derivative().add(c.scale(a)).add(s.scale(b)),
                 s.derivative().add(s.scale(a)).subtract(c.scale(b)));
    }
    return out;
}

// ---- Gaussian rationals ---------------------------------------------------------------------

struct Gauss {
    BigRational re;
    BigRational im;
    [[nodiscard]] auto is_zero() const -> bool { return re.is_zero() && im.is_zero(); }
};

[[nodiscard]] auto operator+(const Gauss& x, const Gauss& y) -> Gauss {
    return {x.re.add(y.re), x.im.add(y.im)};
}
[[nodiscard]] auto operator-(const Gauss& x, const Gauss& y) -> Gauss {
    return {x.re.subtract(y.re), x.im.subtract(y.im)};
}
[[nodiscard]] auto operator*(const Gauss& x, const Gauss& y) -> Gauss {
    return {x.re.multiply(y.re).subtract(x.im.multiply(y.im)),
            x.re.multiply(y.im).add(x.im.multiply(y.re))};
}
[[nodiscard]] auto operator/(const Gauss& x, const Gauss& y) -> Gauss {  // y != 0
    const auto norm = y.re.multiply(y.re).add(y.im.multiply(y.im));
    const auto z = x * Gauss{y.re, y.im.negate()};
    return {z.re.divide(norm).value_or(BigRational{}), z.im.divide(norm).value_or(BigRational{})};
}

[[nodiscard]] auto digits(const BigRational& v) -> std::size_t {
    return v.numerator().to_string().size() + v.denominator().to_string().size();
}

[[nodiscard]] auto longest(const BigRationalPoly& p) -> std::size_t {
    std::size_t out = 0;
    for (const auto& c : p.coefficients()) {
        out = std::max(out, digits(c));
    }
    return out;
}

// All coefficients together: a bound on the size of their common denominator.
[[nodiscard]] auto total_digits(const BigRationalPoly& p) -> std::size_t {
    std::size_t out = 0;
    for (const auto& c : p.coefficients()) {
        out += c.is_zero() ? 0 : digits(c);
    }
    return out;
}

// The numbers of the back substitution grow like (digits of lambda and P) * (order + degree).
[[nodiscard]] auto affordable(const BigRationalPoly& p, const Terms& f) -> bool {
    const auto height = total_digits(p);
    return std::ranges::all_of(f, [&](const auto& entry) {
        const auto& [key, parts] = entry;
        const auto degree = std::max({parts.first.degree(), parts.second.degree(),
                                      std::int64_t{0}});
        const auto lambda = digits(key.first) + digits(key.second);
        const auto size = static_cast<std::size_t>(std::max<std::int64_t>(p.degree() + degree, 1));
        return (height + lambda) * size <= max_growth &&
               std::max(longest(parts.first), longest(parts.second)) <= max_digits;
    });
}

// The coefficients t_k of P(lambda + D) = sum t_k D^k, by repeated synthetic division.
[[nodiscard]] auto taylor(const BigRationalPoly& p, const Gauss& lambda) -> std::vector<Gauss> {
    std::vector<Gauss> work;  // highest degree first
    for (const auto& c : p.coefficients() | std::views::reverse) {
        work.push_back({c, q(0)});
    }
    std::vector<Gauss> out;
    while (!work.empty()) {
        Gauss carry;
        for (auto& c : work) {
            carry = carry * lambda + c;
            c = carry;
        }
        out.push_back(work.back());
        work.pop_back();
    }
    return out;
}

// A polynomial z with P(D + lambda) z = forcing, both low order first.
[[nodiscard]] auto invert(const std::vector<Gauss>& t, const std::vector<Gauss>& forcing)
    -> std::vector<Gauss> {
    // P(D + lambda) = D^m T(D) with T(0) != 0. Solve T(D) w = forcing from the top degree down,
    // then integrate m times.
    const auto first = std::ranges::find_if(t, [](const Gauss& c) { return !c.is_zero(); });
    const auto m = static_cast<std::size_t>(first - t.begin());
    const std::vector<Gauss> tail(first, t.end());
    std::vector<Gauss> w(forcing.size());
    for (std::size_t i = forcing.size(); i-- > 0;) {
        Gauss rest = forcing[i];
        BigRational falling = q(1);  // (i+j)!/i!
        std::size_t j = i + 1;
        for (const auto& c : tail | std::views::drop(1)) {
            if (j >= w.size()) {
                break;
            }
            falling = falling.multiply(q(static_cast<std::int64_t>(j)));
            rest = rest - c * Gauss{falling, q(0)} * w[j];
            ++j;
        }
        w[i] = rest / tail.front();
    }
    std::vector<Gauss> z(m);
    std::int64_t i = 0;
    for (const auto& c : w) {
        auto rising = q(1);
        for (std::int64_t k = 1; k <= static_cast<std::int64_t>(m); ++k) {
            rising = rising.multiply(q(i + k));
        }
        z.push_back(c / Gauss{rising, q(0)});
        ++i;
    }
    return z;
}

[[nodiscard]] auto basis_of(const BigRationalPoly& p, const Writer& writer)
    -> Result<std::vector<Expr>> {
    using Out = std::vector<Expr>;
    if (p.is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    if (p.degree() > max_order) {
        return make_error<Out>(MathError::not_implemented);
    }
    return spectral_factors(p).and_then([&](const auto& factors) -> Result<Out> {
        Out out;
        std::int64_t covered = 0;
        for (const auto& f : factors) {
            // Exact substitution: every root of factor^m solves P(D) y = 0 with x^j, j < m,
            // exactly when factor^m divides P.
            const auto factor =
                f.radicand.is_zero()
                    ? BigRationalPoly::from_coeffs({f.u.negate(), q(1)})
                    : BigRationalPoly::from_coeffs(
                          {f.u.multiply(f.u).subtract(f.v.multiply(f.v).multiply(f.radicand)),
                           f.u.multiply(q(-2)), q(1)});
            auto power = BigRationalPoly::constant(q(1));
            for (std::size_t j = 0; j < f.multiplicity; ++j) {
                power = power.multiply(factor);
            }
            const auto division = p.divide(power);
            if (!division || !division->remainder.is_zero()) {
                return make_error<Out>(MathError::undefined_value);
            }
            covered += power.degree();

            const auto u = exact_expr(f.u);
            const auto v = exact_expr(f.v);
            const auto d = exact_expr(f.radicand.sign() < 0 ? f.radicand.negate() : f.radicand);
            const auto half = Expr::rational(1, 2);
            if (!u || !v || !d || !half) {
                return make_error<Out>(MathError::overflow);
            }
            for (std::size_t j = 0; j < f.multiplicity; ++j) {
                const auto with = [&](std::vector<Expr> parts) {
                    if (j != 0) {
                        parts.insert(parts.begin(), writer.monomial(j));
                    }
                    if (parts.empty()) {
                        return Expr::integer(1);
                    }
                    return parts.size() == 1 ? parts.front() : Expr::product(std::move(parts));
                };
                if (f.radicand.is_zero()) {
                    out.push_back(with(f.u.is_zero() ? Out{} : Out{writer.growth(*u)}));
                    continue;
                }
                const auto root = v->mul(d->pow(*half));
                if (f.radicand.sign() > 0) {
                    for (const std::int64_t sign : {1, -1}) {
                        out.push_back(
                            with({writer.growth(u->add(Expr::integer(sign).mul(root)))}));
                    }
                } else {
                    for (const bool sine : {false, true}) {
                        Out parts;
                        if (!f.u.is_zero()) {
                            parts.push_back(writer.growth(*u));
                        }
                        parts.push_back(writer.wave(sine ? "sin" : "cos", root));
                        out.push_back(with(std::move(parts)));
                    }
                }
            }
        }
        if (covered != p.degree()) {
            return make_error<Out>(MathError::undefined_value);
        }
        return std::move(out);
    });
}

[[nodiscard]] auto solve(const BigRationalPoly& p, const Expr& f, std::string_view variable,
                         Reading reading) -> Result<LinearOdeSolution> {
    return read_as(f, variable, reading).and_then([&](const auto& forcing) -> Result<LinearOdeSolution> {
        const Writer writer{Expr::symbol(std::string{variable}), reading};
        return basis_of(p, writer).and_then([&](const auto& basis) -> Result<LinearOdeSolution> {
            return particular_solution(p, forcing).and_then([&](const auto& particular) { return writer.write(particular); }).and_then([&](const auto& expression) -> Result<LinearOdeSolution> { return LinearOdeSolution{expression, basis}; });
        });
    });
}

}  // namespace

auto to_exp_polynomial(const Expr& f, std::string_view variable) -> Result<ExpPolynomial> {
    return read_as(f, variable, Reading::plain);
}

auto exp_polynomial_expr(const ExpPolynomial& f, std::string_view variable) -> Result<Expr> {
    return Writer{Expr::symbol(std::string{variable}), Reading::plain}.write(f);
}

auto apply_operator(const BigRationalPoly& p, const ExpPolynomial& y) -> Result<ExpPolynomial> {
    if (p.degree() > max_order) {
        return make_error<ExpPolynomial>(MathError::not_implemented);
    }
    Terms total;
    auto current = to_terms(y);
    for (const auto& coefficient : p.coefficients()) {
        for (const auto& [key, parts] : current) {
            add_term(total, key.first, key.second, parts.first.scale(coefficient),
                     parts.second.scale(coefficient));
        }
        current = derivative(current);
    }
    return to_list(total);
}

auto annihilator(const ExpPolynomial& f) -> Result<BigRationalPoly> {
    auto out = BigRationalPoly::constant(q(1));
    std::size_t size = 0;  // digits of the constant coefficient, roughly
    for (const auto& [key, parts] : to_terms(f)) {
        const auto& [a, b] = key;
        const auto factor =
            b.is_zero() ? BigRationalPoly::from_coeffs({a.negate(), q(1)})
                        : BigRationalPoly::from_coeffs({a.multiply(a).add(b.multiply(b)),
                                                        a.multiply(q(-2)), q(1)});
        const auto times = std::max(parts.first.degree(), parts.second.degree()) + 1;
        if (out.degree() + times * factor.degree() > 4 * max_order) {
            return make_error<BigRationalPoly>(MathError::not_implemented);
        }
        size += (digits(a) + digits(b)) * static_cast<std::size_t>(times * factor.degree());
        if (size > max_growth) {
            return make_error<BigRationalPoly>(MathError::not_implemented);
        }
        for (std::int64_t i = 0; i < times; ++i) {
            out = out.multiply(factor);
        }
    }
    return out;
}

auto particular_solution(const BigRationalPoly& p, const ExpPolynomial& f)
    -> Result<ExpPolynomial> {
    if (p.is_zero()) {
        return make_error<ExpPolynomial>(MathError::domain_error);
    }
    const auto input = to_terms(f);
    if (p.degree() > max_order || !within_bounds(input) || !affordable(p, input)) {
        return make_error<ExpPolynomial>(MathError::not_implemented);
    }
    Terms out;
    for (const auto& [key, parts] : input) {
        const auto& [a, b] = key;
        const auto& [c, s] = parts;
        // e^(ax)(c cos bx + s sin bx) = Re((c - i s) e^((a + ib) x)).
        std::vector<Gauss> forcing;
        const auto size = std::max(c.degree(), s.degree()) + 1;
        for (std::size_t i = 0; i < static_cast<std::size_t>(size); ++i) {
            forcing.push_back({c.coefficient(i), s.coefficient(i).negate()});
        }
        std::vector<BigRational> real;
        std::vector<BigRational> imaginary;
        for (const auto& z : invert(taylor(p, {a, b}), forcing)) {
            real.push_back(z.re);
            imaginary.push_back(z.im.negate());
        }
        add_term(out, a, b, BigRationalPoly::from_coeffs(std::move(real)),
                 BigRationalPoly::from_coeffs(std::move(imaginary)));
    }
    auto y = to_list(out);
    const auto check = apply_operator(p, y);
    if (!check || *check != to_list(input)) {
        return make_error<ExpPolynomial>(MathError::undefined_value);
    }
    return y;
}

auto complementary_basis(const BigRationalPoly& p, std::string_view variable)
    -> Result<std::vector<Expr>> {
    return basis_of(p, Writer{Expr::symbol(std::string{variable}), Reading::plain});
}

auto solve_linear_ode(const BigRationalPoly& p, const Expr& f, std::string_view variable)
    -> Result<LinearOdeSolution> {
    return solve(p, f, variable, Reading::plain);
}

auto solve_cauchy_euler(std::span<const BigRational> coefficients, const Expr& f,
                        std::string_view variable) -> Result<LinearOdeSolution> {
    if (coefficients.empty() || coefficients.back().is_zero()) {
        return make_error<LinearOdeSolution>(MathError::domain_error);
    }
    if (coefficients.size() > static_cast<std::size_t>(max_order) + 1) {
        return make_error<LinearOdeSolution>(MathError::not_implemented);
    }
    // x^k D^k = theta (theta - 1) ... (theta - k + 1) with theta = d/dt.
    BigRationalPoly p;
    auto falling = BigRationalPoly::constant(q(1));
    std::int64_t k = 0;
    for (const auto& c : coefficients) {
        p = p.add(falling.scale(c));
        falling = falling.multiply(BigRationalPoly::from_coeffs({q(-k), q(1)}));
        ++k;
    }
    return solve(p, f, variable, Reading::euler);
}

}  // namespace nimblecas
