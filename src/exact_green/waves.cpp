// NimbleCAS exact Green functions: expressions in normal form, determinants, and integrals of products of powers, exponentials and waves.
// @author Olumuyiwa Oluwasanmi

module nimblecas.exact_green;

import std;
import nimblecas.core;
import nimblecas.expr_operators;
import nimblecas.diff;
import nimblecas.expand;
import nimblecas.railway;
import nimblecas.simplify;
import nimblecas.symbolic;
import nimblecas.symint;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;

namespace nimblecas::green {
namespace {

auto whole(std::int64_t v) -> Expr { return Expr::integer(v); }
auto half() -> Expr { return whole(1) / whole(2); }
auto call(std::string name, Expr u) -> Expr { return Expr::apply(std::move(name), {std::move(u)}); }
auto bessel(const std::string& name, Expr order, Expr u) -> Expr { return Expr::apply(name, {std::move(order), std::move(u)}); }
auto squared(const Expr& e) -> Expr { return Expr::power(e, whole(2)); }

// The parts of a sum, or the expression alone.
auto parts_of_sum(const Expr& e) -> Exprs {
    return get_ref<AddNode>(e.node().value).transform([](const auto& n) { return n.get().terms; }).value_or(Exprs{e});
}

// The expression with f(name, arguments) for each function, from the inside out.
template <class F>
auto rebuilt(const Expr& e, const F& f) -> Result<Expr> {
    const auto each = [&](const Exprs& all) { return try_transform(all, [&](const Expr& x) { return rebuilt(x, f); }); };
    return std::visit(
        [&]<class N>(const N& n) -> Result<Expr> {
            if constexpr (std::is_same_v<N, AddNode>) {
                return each(n.terms).transform([](Exprs t) { return Expr::sum(std::move(t)); });
            } else if constexpr (std::is_same_v<N, MulNode>) {
                return each(n.factors).transform([](Exprs t) { return Expr::product(std::move(t)); });
            } else if constexpr (std::is_same_v<N, PowerNode>) {
                return zip_results(rebuilt(n.base, f), rebuilt(n.exponent, f)).transform(unpacked([](const Expr& b, const Expr& p) { return Expr::power(b, p); }));
            } else if constexpr (std::is_same_v<N, FunctionNode>) {
                return each(n.args).and_then([&](const Exprs& args) { return f(n.name, args); });
            } else {
                return e;
            }
        },
        e.node().value);
}


auto numeric_value(const Expr& e) -> double {
    return get_ref<ConstantNode>(e.node().value).transform([](const auto& c) {
        return std::visit([]<class V>(const V& v) {
            if constexpr (requires { v.first; }) {
                return static_cast<double>(v.first) / static_cast<double>(v.second);
            } else {
                return static_cast<double>(v);
            }
        }, c.get().value);
    }).value_or(0.0);
}

using SineCosine = std::pair<Expr, Expr>;
auto of_sum(const SineCosine& a, const SineCosine& b) -> SineCosine { return {a.first * b.second + a.second * b.first, a.second * b.second - a.first * b.first}; }

// The number of whole steps in an angle: p for (p / q) u, 0 for other numbers.
auto whole_steps(const Expr& angle) -> std::int64_t {
    const auto numerator = [](const Expr& e) -> std::int64_t {
        const auto c = get_ref<ConstantNode>(e.node().value);
        return !c ? 1 : std::visit([]<class V>(const V& v) -> std::int64_t {
            if constexpr (requires { v.first; }) {
                return v.first;
            } else {
                return std::is_same_v<V, double> ? 0 : static_cast<std::int64_t>(v);
            }
        }, c->get().value);
    };
    const auto factors = get_ref<MulNode>(angle.node().value).transform([](const auto& n) { return n.get().factors; }).value_or(Exprs{angle});
    return std::ranges::max(factors | std::views::transform([&](const Expr& f) { return std::clamp<std::int64_t>(numerator(f), -1000, 1000); }), {}, [](std::int64_t v) { return v < 0 ? -v : v; });
}

// The sine and cosine of an angle that is no sum, with their values at whole multiples of a right angle, and by those of u for n u.
auto wave_of(const Expr& angle) -> SineCosine {
    const auto constant = [](const Expr& q) { return get_ref<ConstantNode>(q.node().value).has_value(); };
    const double turns = simplify(whole(2) * angle / Expr::symbol("pi")).transform([&](const Expr& q) { return constant(q) ? numeric_value(q) : 0.5; }).value_or(0.5);
    if (turns == std::floor(turns) && std::abs(turns) < 1e15) {
        const std::int64_t quarter = (static_cast<std::int64_t>(turns) % 4 + 4) % 4;
        return {whole(quarter == 1 ? 1 : quarter == 3 ? -1 : 0), whole(quarter == 0 ? 1 : quarter == 2 ? -1 : 0)};
    }
    if (const std::int64_t steps = whole_steps(angle); std::abs(steps) >= 2 && std::abs(steps) <= 20) {
        const SineCosine one = simplify(angle / whole(steps)).transform([](const Expr& u) { return SineCosine{call("sin", u), call("cos", u)}; }).value_or(SineCosine{whole(0), whole(1)});
        const SineCosine all = std::ranges::fold_left(std::views::iota(std::int64_t{1}, std::abs(steps)), one, [&](const SineCosine& so_far, std::int64_t) { return of_sum(so_far, one); });
        return {steps < 0 ? -all.first : all.first, all.second};
    }
    return {call("sin", angle), call("cos", angle)};
}
auto wave_of_sum(const Exprs& angles) -> SineCosine {
    return std::ranges::fold_left(angles | std::views::transform(wave_of), SineCosine{whole(0), whole(1)}, of_sum);
}

// The functions of Bessel by those of the orders b and b + 1, where b has a number from 0 up to 1 in it; Y and K of the order b + 1 by the
// relations of Wronski (DLMF 10.5.2, 10.28.2).
auto lower_bessel(const std::string& name, const Expr& order, const Expr& u) -> Result<Expr> {
    return simplify(order).and_then([&](const Expr& nu) -> Result<Expr> {
        const double number = std::ranges::fold_left(parts_of_sum(nu) | std::views::transform(numeric_value), 0.0, std::plus{});
        return require(std::abs(number) < 50.0, MathError::not_implemented).and_then([&] {
            const auto steps = static_cast<std::int64_t>(std::floor(number));
            return simplify(nu - whole(steps)).and_then([&](const Expr& b) {
                const auto next = [&] {
                    if (name == "besselY") {
                        return (bessel("besselJ", b + whole(1), u) * bessel(name, b, u) - whole(2) / (Expr::symbol("pi") * u)) / bessel("besselJ", b, u);
                    }
                    if (name == "besselK") {
                        return (whole(1) / u - bessel("besselI", b + whole(1), u) * bessel(name, b, u)) / bessel("besselI", b, u);
                    }
                    return bessel(name, b + whole(1), u);
                };
                // C(m + 1) = a (2 m / u) C(m) + c C(m - 1), and backward.
                const std::int64_t a = name == "besselI" ? -1 : 1;
                const std::int64_t c = name == "besselJ" || name == "besselY" ? -1 : 1;
                const auto factor = [&](std::int64_t m) { return whole(2 * a) * (b + whole(m)) / u; };
                std::pair at{bessel(name, b, u), next()};  // the orders m and m + 1
                for (std::int64_t m = 0; m < steps; ++m) {
                    at = {at.second, factor(m + 1) * at.second + whole(c) * at.first};
                }
                for (std::int64_t m = 0; m > steps; --m) {
                    at = {whole(c) * (at.second - factor(m) * at.first), at.first};
                }
                return simplify(at.first);
            });
        });
    });
}

auto reduced_function(const std::string& name, const Exprs& args) -> Result<Expr> {
    const Expr& u = args.back();
    if (args.size() == 2 && (name == "besselJ" || name == "besselY" || name == "besselI" || name == "besselK")) {
        return lower_bessel(name, args.front(), u);
    }
    if (args.size() != 1) {
        return Expr::apply(name, args);
    }
    const Expr up = exp_of(u);
    const Expr down = exp_of(-u);
    if (name == "sinh") {
        return half() * (up - down);
    }
    if (name == "cosh") {
        return half() * (up + down);
    }
    if (name == "tanh") {
        return (up - down) / (up + down);
    }
    if (name == "sin" || name == "cos") {
        return expand(u).transform([&](const Expr& sum) {
            const auto [s, c] = wave_of_sum(parts_of_sum(sum));
            return name == "sin" ? s : c;
        });
    }
    if (name == "airyBiPrime") {  // DLMF 9.2.7
        return (whole(1) / Expr::symbol("pi") + call("airyAiPrime", u) * call("airyBi", u)) / call("airyAi", u);
    }
    return Expr::apply(name, args);
}

// ---- Waves: coefficient t^power exp(rate t) cos(frequency t), or sin ------------------------------------------------------------

struct Wave {
    Expr coefficient = Expr::integer(1);
    std::size_t power = 0;
    Expr rate = Expr::integer(0);
    Expr frequency = Expr::integer(0);
    bool sine = false;
};
using Waves = std::vector<Wave>;

// Appends the product of two waves.
auto append_product(const Wave& x, const Wave& y, Waves& out) -> void {
    Wave w{.coefficient = x.coefficient * y.coefficient, .power = x.power + y.power, .rate = x.rate + y.rate};
    const bool first = vanishes(x.frequency);
    if (first || vanishes(y.frequency)) {
        // sin 0 = 0 and cos 0 = 1.
        if (first ? !x.sine : !y.sine) {
            w.frequency = first ? y.frequency : x.frequency;
            w.sine = first ? y.sine : x.sine;
            out.push_back(std::move(w));
        }
        return;
    }
    // 2 cos a cos b = cos(a-b) + cos(a+b), 2 sin a sin b = cos(a-b) - cos(a+b), 2 sin a cos b = sin(a-b) + sin(a+b).
    w.sine = x.sine != y.sine;
    w.coefficient = half() * w.coefficient;
    Wave other = w;
    w.frequency = x.frequency - y.frequency;
    w.coefficient = whole(x.sine || !y.sine ? 1 : -1) * w.coefficient;
    other.frequency = x.frequency + y.frequency;
    other.coefficient = whole(x.sine && y.sine ? -1 : 1) * other.coefficient;
    out.push_back(std::move(w));
    out.push_back(std::move(other));
}
auto product_of_waves(const Waves& a, const Waves& b) -> Result<Waves> {
    return require(a.size() * b.size() <= 2000, MathError::not_implemented).transform([&] {
        Waves out;
        for (const Wave& x : a) {
            for (const Wave& y : b) {
                append_product(x, y, out);
            }
        }
        return out;
    });
}

// Reads an expression in x, with t = x, or t = ln x if `logarithmic`.
class WaveReader {
public:
    WaveReader(std::string variable, bool logarithmic) : x_{std::move(variable)}, logarithmic_{logarithmic} {}
    [[nodiscard]] auto read(const Expr& e) const -> Result<Waves> {
        if (free_of(e, Expr::symbol(x_))) {
            return Waves{{.coefficient = e}};
        }
        return std::visit([&](const auto& node) { return look(node); }, e.node().value);
    }

private:
    static auto refused() -> Result<Waves> { return std::unexpected(MathError::not_implemented); }
    [[nodiscard]] auto constant(const Expr& e) const -> bool { return free_of(e, Expr::symbol(x_)); }
    auto look(const ConstantNode&) const -> Result<Waves> { return refused(); }
    auto look(const SymbolNode&) const -> Result<Waves> { return logarithmic_ ? Waves{{.rate = whole(1)}} : Waves{{.power = 1}}; }
    auto look(const AddNode& n) const -> Result<Waves> {
        return try_fold(n.terms, Waves{}, [&](Waves all, const Expr& e) {
            return read(e).transform([&](const Waves& w) {
                all.append_range(w);
                return all;
            });
        });
    }
    auto look(const MulNode& n) const -> Result<Waves> {
        return try_fold(n.factors, Waves{Wave{}}, [&](const Waves& all, const Expr& e) { return read(e).and_then([&](const Waves& w) { return product_of_waves(all, w); }); });
    }
    auto look(const PowerNode& n) const -> Result<Waves> {
        const double exponent = get_ref<ConstantNode>(n.exponent.node().value).has_value() ? numeric_value(n.exponent) : -1.0;
        if (exponent >= 0.0 && exponent <= 40.0 && exponent == std::floor(exponent)) {
            return read(n.base).and_then([&](const Waves& w) {
                return try_fold(std::views::iota(0, static_cast<int>(exponent)), Waves{Wave{}}, [&](const Waves& all, int) { return product_of_waves(all, w); });
            });
        }
        if (!constant(n.exponent)) {
            return refused();
        }
        if (logarithmic_ && n.base.is_equivalent_to(Expr::symbol(x_))) {
            return Waves{{.rate = n.exponent}};
        }
        // A power of one exponential.
        return read(n.base).and_then([&](const Waves& w) -> Result<Waves> {
            if (w.size() != 1 || w.front().power != 0 || w.front().sine || !vanishes(w.front().frequency)) {
                return refused();
            }
            return Waves{{.coefficient = Expr::power(w.front().coefficient, n.exponent), .rate = w.front().rate * n.exponent}};
        });
    }
    // The arguments are linear in t.
    auto look(const FunctionNode& n) const -> Result<Waves> {
        const Expr& u = n.args.front();
        const Expr x = Expr::symbol(x_);
        const bool log = n.name == "log" || n.name == "ln";
        if (log && logarithmic_ && u.is_equivalent_to(x)) {
            return Waves{{.power = 1}};
        }
        if (n.name != "exp" && n.name != "sin" && n.name != "cos") {
            return refused();
        }
        const std::string name = "t_of_waves";
        const Expr t = Expr::symbol(name);
        const Expr inside = logarithmic_ ? substitute(substitute(u, call("log", x), t), call("ln", x), t) : substitute(u, x, t);
        return require(constant(inside), MathError::not_implemented).and_then([&] { return differentiate(inside, name); }).and_then([&](const Expr& slope) {
            return require(free_of(slope, t), MathError::not_implemented).and_then([&] { return simplify(substitute(inside, t, whole(0))); }).transform([&](const Expr& start) {
                if (n.name == "exp") {
                    return Waves{{.coefficient = exp_of(start), .rate = slope}};
                }
                const bool sine = n.name == "sin";
                if (vanishes(start)) {
                    return Waves{{.frequency = slope, .sine = sine}};
                }
                return Waves{{.coefficient = call(sine ? "sin" : "cos", start), .frequency = slope}, {.coefficient = sine ? call("cos", start) : -call("sin", start), .frequency = slope, .sine = true}};
            });
        });
    }

    std::string x_;
    bool logarithmic_;
};

// By parts, with a^2 + b^2 for the rate a and the frequency b.
auto integral_of(const Wave& w, const Expr& t) -> Expr {
    const bool flat = vanishes(w.frequency);
    if (flat && w.sine) {
        return whole(0);
    }
    const Expr power = Expr::power(t, whole(static_cast<std::int64_t>(w.power)));
    if (flat && vanishes(w.rate)) {
        return w.coefficient * power * t / whole(static_cast<std::int64_t>(w.power) + 1);
    }
    if (flat) {
        const Expr first = w.coefficient * power * exp_of(w.rate * t) / w.rate;
        if (w.power == 0) {
            return first;
        }
        return first + integral_of({.coefficient = -(whole(static_cast<std::int64_t>(w.power)) * w.coefficient / w.rate), .power = w.power - 1, .rate = w.rate}, t);
    }
    const Expr size = squared(w.rate) + squared(w.frequency);
    const Expr c = call("cos", w.frequency * t);
    const Expr s = call("sin", w.frequency * t);
    const Expr first = w.coefficient * power * exp_of(w.rate * t) * (w.sine ? w.rate * s - w.frequency * c : w.rate * c + w.frequency * s) / size;
    if (w.power == 0) {
        return first;
    }
    const Expr factor = whole(static_cast<std::int64_t>(w.power)) * w.coefficient / size;
    const Wave same{.coefficient = -(factor * w.rate), .power = w.power - 1, .rate = w.rate, .frequency = w.frequency, .sine = w.sine};
    const Wave other{.coefficient = w.sine ? factor * w.frequency : -(factor * w.frequency), .power = w.power - 1, .rate = w.rate, .frequency = w.frequency, .sine = !w.sine};
    return first + integral_of(same, t) + integral_of(other, t);
}

}  // namespace

auto require(bool condition, MathError error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto at_point(const Expr& e, const std::string& name, const Expr& point) -> Expr { return substitute(e, Expr::symbol(name), point); }

auto reduced(const Expr& e) -> Result<Expr> {
    return simplify(e).and_then([](const Expr& u) { return rebuilt(u, reduced_function); }).and_then(simplify);
}
auto neat(const Expr& e) -> Result<Expr> { return reduced(e).and_then(tidy); }
auto presented(const Expr& e) -> Result<Expr> {
    return neat(e).transform([&](const Expr& normal) {
        const Expr plain = simplify(e).and_then(tidy).value_or(normal);
        return plain.to_string().size() < normal.to_string().size() ? plain : normal;
    });
}
auto proved_zero(const Exprs& all) -> Result<Proof> {
    return try_transform(all, reduced).and_then([](const Exprs& r) { return prove_all_zero(r); });
}

auto derivatives(const Expr& u, const std::string& variable, std::size_t count) -> Result<Exprs> {
    return try_fold(std::views::iota(std::size_t{1}, std::max<std::size_t>(count, 1)), Exprs{u}, [&](Exprs all, std::size_t) {
        return differentiate(all.back(), variable).transform([&](Expr d) {
            all.push_back(std::move(d));
            return all;
        });
    });
}

auto determinant_of(const ExprMatrix& m) -> Expr {
    if (m.empty()) {
        return whole(1);
    }
    // Along the first row.
    Exprs terms{whole(0)};
    std::int64_t sign = 1;
    for (const auto& [j, entry] : std::views::enumerate(m.front())) {
        if (!entry.is_equivalent_to(whole(0))) {
            ExprMatrix rest(std::from_range, m | std::views::drop(1));
            for (Exprs& row : rest) {
                row.erase(std::next(row.begin(), j));
            }
            terms.push_back(whole(sign) * entry * determinant_of(rest));
        }
        sign = -sign;
    }
    return Expr::sum(std::move(terms));
}

auto cramer(const ExprMatrix& m, const Expr& determinant, const Exprs& b) -> Result<Exprs> {
    return try_transform(std::views::iota(std::size_t{0}, m.size()), [&](std::size_t column) {
        ExprMatrix changed = m;
        for (const auto& [row, value] : std::views::zip(changed, b)) {
            row[column] = value;
        }
        return presented(determinant_of(changed) / determinant);
    });
}

auto antiderivative(const Expr& e, const std::string& variable) -> Result<Expr> {
    const Expr x = Expr::symbol(variable);
    const auto by_waves = [&](const Expr& u, bool logarithmic) {
        return WaveReader(variable, logarithmic).read(u).and_then([&](const Waves& all) {
            const Expr t = logarithmic ? call("log", x) : x;
            Exprs parts{whole(0)};
            for (Wave w : all) {
                if (logarithmic) {  // dx = x dt
                    w.rate = w.rate + whole(1);
                }
                parts.push_back(integral_of(w, t));
            }
            return elementary_form(Expr::sum(std::move(parts)));
        });
    };
    return reduced(e).and_then([&](const Expr& u) {
        return by_waves(u, false).or_else([&](MathError) { return by_waves(u, true); }).or_else([&](MathError) { return integrate(u, variable); });
    });
}

}  // namespace nimblecas::green
