// The implementation of nimblecas.sde_reduction.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sde_reduction;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.symint;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.expr_operators;
import nimblecas.stochastic_calculus;

namespace nimblecas {

namespace {

auto number(std::int64_t n) -> Expr { return Expr::integer(n); }
auto half() -> Expr { return Expr::power(number(2), number(-1)); }

struct Scalar {
    std::string x;
    std::string t;
    Expr a;  // of Ito
    Expr b;
};

auto scalar(const Sde& sde, bool autonomous) -> Result<Scalar> {
    return convert_integral(sde, Rational{}).and_then([&](const Sde& ito) -> Result<Scalar> {
        if (ito.variables.size() != 1 || ito.noise.front().size() != 1 || !ito.jumps.empty() ||
            vanishes(ito.noise.front().front())) {
            return make_error<Scalar>(MathError::domain_error);
        }
        Scalar out{.x = ito.variables.front(), .t = ito.time, .a = ito.drift.front(), .b = ito.noise.front().front()};
        if (autonomous && !(free_of(out.a, Expr::symbol(out.t)) && free_of(out.b, Expr::symbol(out.t)))) {
            return make_error<Scalar>(MathError::domain_error);
        }
        return out;
    });
}

// The normal form, which keeps the derivatives of derivatives small.
auto neat(const Expr& e) -> Result<Expr> { return elementary_form(e).and_then(tidy).and_then(elementary_form); }

auto derivative(const Result<Expr>& e, std::string_view name) -> Result<Expr> {
    return e.and_then([&](const Expr& f) { return differentiate(f, name); }).and_then(neat);
}

// The function applications and powers in e that contain x.
auto inner_functions(const Expr& e, const Expr& x, std::vector<Expr>& out) -> void {
    if (free_of(e, x)) {
        return;
    }
    const auto each = [&](const std::vector<Expr>& parts) {
        std::ranges::for_each(parts, [&](const Expr& p) { inner_functions(p, x, out); });
    };
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        each(sum->get().terms);
    } else if (const auto product = get_ref<MulNode>(e.node().value)) {
        each(product->get().factors);
    } else if (const auto power = get_ref<PowerNode>(e.node().value)) {
        out.push_back(e);
        inner_functions(power->get().base, x, out);
    } else if (const auto call = get_ref<FunctionNode>(e.node().value)) {
        out.push_back(e);
        each(call->get().args);
    }
}
// The integral, also by a substitution u = g(x) for a function g that occurs in the integrand.
auto antiderivative(const Expr& e, const std::string& name) -> Result<Expr> {
    if (const auto direct = integrate(e, name)) {
        return direct;
    }
    const Expr x = Expr::symbol(name);
    const Expr u = Expr::symbol(name + "\x01");
    std::vector<Expr> candidates;
    inner_functions(e, x, candidates);
    for (const Expr& g : candidates) {
        const auto h = differentiate(g, name).and_then([&](const Expr& slope) { return neat(e / slope); });
        const auto outer = h ? substitute(*h, g, u) : e;
        if (free_of(outer, x)) {
            if (const auto found = integrate(outer, name + "\x01")) {
                return simplify(substitute(*found, u, g));
            }
        }
    }
    return make_error<Expr>(MathError::not_implemented);
}

// Whether e is 0, from a proof one way or the other.
auto verdict(const Result<Expr>& e) -> Result<Reducibility> {
    return e.and_then([](const Expr& f) -> Result<Reducibility> {
        if (vanishes(f)) {
            return Reducibility::reducible;
        }
        // An expression that is not defined anywhere it was tried proves nothing.
        return prove_zero(f).value_or(Proof::undecided) == Proof::no ? Reducibility::irreducible : Reducibility::undecided;
    });
}
auto refusal(Reducibility r) -> MathError {
    return r == Reducibility::irreducible ? MathError::undefined_value : MathError::not_implemented;
}

// a / b - b' / 2, the drift for unit noise.
auto unit_drift(const Scalar& s) -> Result<Expr> {
    return differentiate(s.b, s.x).and_then([&](const Expr& slope) { return neat(s.a / s.b - half() * slope); });
}
// -(b A')' / A', which is the noise slope when it is constant.
auto noise_slope(const Scalar& s, const Expr& da) -> Result<Expr> {
    return derivative(s.b * da, s.x).and_then([&](const Expr& e) { return neat(-(e / da)); });
}
// b (b_t / b^2 - (a / b)_x + b_xx / 2).
auto growth_of_noise(const Scalar& s) -> Result<Expr> {
    const auto bt = differentiate(s.b, s.t);
    const auto slope = differentiate(s.a / s.b, s.x);
    const auto bend = derivative(differentiate(s.b, s.x), s.x);
    if (!bt || !slope || !bend) {
        return !bt ? bt : !slope ? slope : bend;
    }
    return neat(*bt / s.b - s.b * *slope + half() * s.b * *bend);
}

// The number of times that x occurs.
auto count(const Expr& e, const Expr& x) -> std::size_t {
    if (e == x) {
        return 1;
    }
    const auto in = [&](const std::vector<Expr>& parts) {
        return std::ranges::fold_left(parts, std::size_t{0}, [&](std::size_t n, const Expr& p) { return n + count(p, x); });
    };
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        return in(sum->get().terms);
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        return in(product->get().factors);
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        return count(power->get().base, x) + count(power->get().exponent, x);
    }
    if (const auto call = get_ref<FunctionNode>(e.node().value)) {
        return in(call->get().args);
    }
    return 0;
}

auto inverse_function(std::string_view name) -> std::optional<std::string> {
    static const std::map<std::string, std::string, std::less<>> pairs{
        {"exp", "ln"},     {"ln", "exp"},     {"log", "exp"},    {"sin", "asin"},   {"asin", "sin"},
        {"cos", "acos"},   {"acos", "cos"},   {"tan", "atan"},   {"atan", "tan"},   {"sinh", "asinh"},
        {"asinh", "sinh"}, {"cosh", "acosh"}, {"acosh", "cosh"}, {"tanh", "atanh"}, {"atanh", "tanh"}};
    const auto found = pairs.find(name);
    return found == pairs.end() ? std::nullopt : std::optional{found->second};
}

// x occurs exactly once in f.
auto peel(const Expr& f, const Expr& x, const Expr& value) -> Result<Expr> {
    if (f == x) {
        return simplify(value);
    }
    if (const auto sum = get_ref<AddNode>(f.node().value)) {
        const auto& terms = sum->get().terms;
        const auto inner = std::ranges::find_if(terms, [&](const Expr& e) { return !free_of(e, x); });
        Expr rest = value;
        for (const Expr& e : terms) {
            rest = free_of(e, x) ? rest - e : rest;
        }
        return inner == terms.end() ? make_error<Expr>(MathError::not_implemented) : peel(*inner, x, rest);
    }
    if (const auto product = get_ref<MulNode>(f.node().value)) {
        const auto& factors = product->get().factors;
        const auto inner = std::ranges::find_if(factors, [&](const Expr& e) { return !free_of(e, x); });
        Expr rest = value;
        for (const Expr& e : factors) {
            rest = free_of(e, x) ? rest / e : rest;
        }
        return inner == factors.end() ? make_error<Expr>(MathError::not_implemented) : peel(*inner, x, rest);
    }
    if (const auto power = get_ref<PowerNode>(f.node().value)) {
        const auto& [base, exponent] = power->get();
        return free_of(exponent, x) ? peel(base, x, Expr::power(value, number(1) / exponent))
                                    : peel(exponent, x, Expr::apply("ln", {value}) / Expr::apply("ln", {base}));
    }
    if (const auto call = get_ref<FunctionNode>(f.node().value); call && call->get().args.size() == 1) {
        if (call->get().name == "sqrt") {
            return peel(call->get().args.front(), x, Expr::power(value, number(2)));
        }
        if (const auto back = inverse_function(call->get().name)) {
            return peel(call->get().args.front(), x, Expr::apply(*back, {value}));
        }
    }
    return make_error<Expr>(MathError::not_implemented);
}

}  // namespace

auto autonomous_reducibility(const Sde& sde) -> Result<Reducibility> {
    return scalar(sde, true).and_then([](const Scalar& s) {
        const auto da = derivative(unit_drift(s), s.x);
        const auto flat = verdict(da);
        if (!flat || *flat == Reducibility::reducible) {
            return flat;
        }
        return verdict(derivative(da.and_then([&](const Expr& e) { return noise_slope(s, e); }), s.x));
    });
}

auto additive_reducibility(const Sde& sde) -> Result<Reducibility> {
    return scalar(sde, false).and_then([](const Scalar& s) { return verdict(derivative(growth_of_noise(s), s.x)); });
}

auto reduce_autonomous(const Sde& sde) -> Result<SdeReduction> {
    const auto kind = autonomous_reducibility(sde);
    if (!kind || *kind != Reducibility::reducible) {
        return make_error<SdeReduction>(kind ? refusal(*kind) : kind.error());
    }
    const auto known = [](const std::optional<Expr>& e) { return e ? Result<Expr>{*e} : make_error<Expr>(MathError::not_implemented); };
    return scalar(sde, true).and_then([&](const Scalar& s) {
        const auto level = [&](const Expr& e) { return known(constant_in(e, s.x)); };
        // The time of the unit noise, B = integral of 1 / b.
        const auto unit = elementary_form(number(1) / s.b).and_then([&](const Expr& e) { return antiderivative(e, s.x); });
        return unit.and_then([&](const Expr& big_b) {
            return unit_drift(s).and_then([&](const Expr& drift) -> Result<SdeReduction> {
                if (const auto constant = constant_in(drift, s.x)) {
                    return SdeReduction{.transform = big_b, .linear = {number(0), *constant, number(0), number(1)}};
                }
                return derivative(drift, s.x).and_then([&](const Expr& da) {
                    return noise_slope(s, da).and_then(level).and_then([&](const Expr& slope) -> Result<SdeReduction> {
                        if (vanishes(slope)) {  // Y = B, whose drift is linear in B
                            return level(s.b * da).and_then([&](const Expr& rate) {
                                return level(drift - rate * big_b).transform([&](const Expr& rest) {
                                    return SdeReduction{.transform = big_b, .linear = {rate, rest, number(0), number(1)}};
                                });
                            });
                        }
                        return elementary_form(exp_of(slope * big_b)).and_then([&](const Expr& u) {
                            return level(-(s.b * da * u)).and_then([&](const Expr& c) {
                                return level(slope * drift + half() * slope * slope + s.b * da).transform([&](const Expr& rate) {
                                    return SdeReduction{.transform = u, .linear = {rate, c, slope, number(0)}};
                                });
                            });
                        });
                    });
                });
            });
        });
    });
}

auto reduce_to_additive(const Sde& sde) -> Result<SdeReduction> {
    const auto kind = additive_reducibility(sde);
    if (!kind || *kind != Reducibility::reducible) {
        return make_error<SdeReduction>(kind ? refusal(*kind) : kind.error());
    }
    return scalar(sde, false).and_then([&](const Scalar& s) -> Result<SdeReduction> {
        const auto growth = growth_of_noise(s).and_then([&](const Expr& e) {
            const auto g = constant_in(e, s.x);
            return g ? Result<Expr>{*g} : make_error<Expr>(MathError::not_implemented);
        });
        const auto beta = growth.and_then([&](const Expr& g) { return antiderivative(g, s.t); }).and_then([](const Expr& g) {
            return elementary_form(exp_of(g));
        });
        const auto unit = elementary_form(number(1) / s.b).and_then([&](const Expr& e) { return antiderivative(e, s.x); });
        if (!beta || !unit) {
            return make_error<SdeReduction>(beta ? unit.error() : beta.error());
        }
        return neat(*beta * *unit).and_then([&](const Expr& u) {
            // The drift from the formula of Ito; it is free of x by the condition.
            const Sde ito{.variables = {s.x}, .drift = {s.a}, .noise = {{s.b}}, .time = s.t};
            return ito_formula(ito, u).and_then([&](const Differential& d) -> Result<SdeReduction> {
                const auto alpha = constant_in(d.drift, s.x);
                if (!alpha || !vanishes(d.noise.front() - *beta)) {
                    return make_error<SdeReduction>(MathError::not_implemented);
                }
                return SdeReduction{.transform = u, .linear = {number(0), *alpha, number(0), *beta}};
            });
        });
    });
}

auto invert_expression(const Expr& f, std::string_view variable, const Expr& value) -> Result<Expr> {
    const Expr x = Expr::symbol(std::string{variable});
    return simplify(f).and_then([&](const Expr& g) {
        const std::size_t times = count(g, x);
        return times == 1 ? peel(g, x, value)
                          : make_error<Expr>(times == 0 ? MathError::domain_error : MathError::not_implemented);
    });
}

auto closed_form_solution(const Sde& sde, const Expr& x0, std::string_view brownian) -> Result<Expr> {
    const Expr w = Expr::symbol(std::string{brownian});
    const Expr t = Expr::symbol(sde.time);
    if (brownian.empty() || brownian == sde.time || !free_of(x0, w) || !free_of(x0, t) ||
        std::ranges::contains(sde.variables, brownian)) {
        return make_error<Expr>(MathError::domain_error);
    }
    return reduce_autonomous(sde).and_then([&](const SdeReduction& r) -> Result<Expr> {
        const auto& [a, c, b, d] = r.linear;
        const Expr x = Expr::symbol(sde.variables.front());
        const Expr start = substitute(r.transform, x, x0);
        // Where the noise slope is not 0, the drift level is not 0 either, and Y depends on the path.
        if (!vanishes(a) || !vanishes(b)) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const Expr y = start + c * t + d * w;
        return invert_expression(r.transform, sde.variables.front(), y).and_then([&](const Expr& solution) {
            const Expr at_start = substitute(substitute(solution, t, number(0)), w, number(0));
            return vanishes(at_start - x0) ? elementary_form(solution) : make_error<Expr>(MathError::not_implemented);
        });
    });
}

}  // namespace nimblecas
