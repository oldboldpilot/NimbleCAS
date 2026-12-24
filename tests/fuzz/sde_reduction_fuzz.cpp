// Fuzz tests for nimblecas.sde_reduction (Code Policy Rule 76). Nonlinear equations are made from linear
// ones by a change of the variable, and what the module returns is checked with the formula of Ito.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.stochastic_calculus;
import nimblecas.sde_reduction;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;
using testing::same_values;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

auto holds(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto call(std::string_view name, const Expr& e) -> Expr { return Expr::apply(std::string{name}, {e}); }

auto transform(std::int64_t which) -> Expr {
    const Expr x = s("x");
    const auto power = [&](std::int64_t p, std::int64_t q) { return Expr::power(x, expr_ratio(p, q)); };
    return std::vector<Expr>{x, power(1, 2), power(1, 3), Expr::power(x, n(-1)), Expr::power(x, n(2)), call("ln", x),
                             call("exp", x), call("atan", x)}
        .at(static_cast<std::size_t>(which));
}
// The equation of x for which U(t, x) has this drift and noise.
auto pulled_back(const Expr& u, const Expr& drift, const Expr& noise) -> Sde {
    const Expr slope = differentiate(u, "x").value_or(Expr::symbol("missing"));
    const Expr b = elementary_form(noise / slope).value_or(Expr::symbol("missing"));
    const Expr bend = differentiate(slope, "x").value_or(Expr::symbol("missing"));
    const Expr a = (drift - differentiate(u, "t").value_or(Expr::symbol("missing")) - b * b * bend / n(2)) / slope;
    return {.variables = {"x"}, .drift = {elementary_form(a).value_or(Expr::symbol("missing"))}, .noise = {{b}}};
}
// Whether the transform has the equation that is claimed.
auto confirmed(const Sde& sde, const SdeReduction& r) -> bool {
    const auto d = ito_formula(sde, r.transform);
    const auto& [a, c, b, e] = r.linear;
    const auto constant = [](const Expr& q) { return free_of(q, s("x")); };
    // Simplified first, because a logarithm of a negative number has no value, but its derivatives do.
    const auto right = elementary_form(a * r.transform + c);
    const auto noise = elementary_form(b * r.transform + e);
    return d && constant(a) && constant(b) && constant(c) && constant(e) && right && noise && same_values(d->drift, *right) &&
           same_values(d->noise.front(), *noise);
}

auto autonomous(std::int64_t which, std::int64_t a, std::int64_t c, std::int64_t b, std::int64_t d) -> fuzz::Verdict {
    if (b == 0 && d == 0) {
        return fuzz::Verdict{std::string{fuzz::Suite::kSkipped}};
    }
    const Expr u = transform(which);
    const Sde sde = pulled_back(u, n(a) * u + n(c), n(b) * u + n(d));
    const auto kind = autonomous_reducibility(sde);
    if (kind != Reducibility::reducible) {
        return "not seen as reducible: " + sde.drift.front().to_string() + ", " + sde.noise.front().front().to_string();
    }
    const auto r = reduce_autonomous(sde);
    if (!r) {
        // Among these, the integral of 1 / b is not known only where the noise is a sum.
        return holds(r == std::unexpected(MathError::not_implemented) && b != 0 && d != 0, "no reduction");
    }
    const auto x = closed_form_solution(sde, s("y"));
    if (x) {
        const Sde brownian{.variables = {"W"}, .drift = {n(0)}, .noise = {{n(1)}}};
        const auto dx = ito_formula(brownian, substitute(*x, s("y"), n(1)));
        const auto along = [&](const Expr& e) { return substitute(substitute(e, s("x"), *x), s("y"), n(1)); };
        // Near the start: further on the process may have reached a singular point.
        const auto near = [](const Expr& e) {
            return substitute(substitute(e, s("t"), s("t") / n(50)), s("W"), s("W") / n(50));
        };
        if (!dx || !same_values(near(dx->drift), near(along(sde.drift.front()))) ||
            !same_values(near(dx->noise.front()), near(along(sde.noise.front().front())))) {
            return "not a solution: " + x->to_string();
        }
    }
    return holds(confirmed(sde, *r), "the equation of " + r->transform.to_string());
}
auto additive(std::int64_t which, std::int64_t p, std::int64_t c, std::int64_t d) -> fuzz::Verdict {
    if (d == 0) {
        return fuzz::Verdict{std::string{fuzz::Suite::kSkipped}};
    }
    const Expr clock = Expr::power(n(1) + s("t"), n(p));
    const Expr u = clock * transform(which);
    const Sde sde = pulled_back(u, n(c) * s("t"), n(d) * clock);
    const auto r = reduce_to_additive(sde);
    return holds(additive_reducibility(sde) == Reducibility::reducible && r && confirmed(sde, *r), "reduction of " + u.to_string());
}
// The verdict on a polynomial drift with unit noise: reducible exactly for degree at most 1.
auto degree(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr x = s("x");
    const Sde sde{.variables = {"x"}, .drift = {n(a) * x * x + n(b) * x + n(c)}, .noise = {{n(1)}}};
    const auto want = a == 0 ? Reducibility::reducible : Reducibility::irreducible;
    return holds(autonomous_reducibility(sde) == want && additive_reducibility(sde) == want, "the verdict");
}
auto inverse(std::int64_t which, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const Expr f = n(a == 0 ? 1 : a) * transform(which) + n(b);
    const auto x = invert_expression(f, "x", s("v"));
    return holds(x && same_values(substitute(*x, s("v"), f), s("x")), "the inverse of " + f.to_string());
}
// The contract for a function of an equation: the bad ones are refused with domain_error.
template <class F>
auto refuses(F f) {
    return [f](std::int64_t which) -> fuzz::Verdict {
        const Expr x = s("x");
        const std::vector<Sde> bad{
            {}, {.variables = {"x"}, .drift = {x}, .noise = {{n(0)}}}, {.variables = {"x"}, .drift = {x}, .noise = {{x, x}}},
            {.variables = {"x"}, .drift = {x}, .noise = {{x}}, .jumps = {{.size = {x}, .intensity = n(1)}}},
            {.variables = {"x", "y"}, .drift = {x, x}, .noise = {{x}, {x}}}};
        const auto r = f(bad.at(static_cast<std::size_t>(which)));
        return holds(!r && r == std::unexpected(MathError::domain_error), "accepted");
    };
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    const auto kinds = fuzz::integers(0, 7);
    const auto bad = fuzz::integers(0, 4);
    return fuzz::Suite("fuzz: nimblecas.sde_reduction", 60)
        .function("autonomous_reducibility", refuses([](const Sde& e) { return autonomous_reducibility(e); }), bad)
        .function("additive_reducibility", refuses([](const Sde& e) { return additive_reducibility(e); }), bad)
        .function("reduce_autonomous", refuses([](const Sde& e) { return reduce_autonomous(e); }), bad)
        .function("reduce_to_additive", refuses([](const Sde& e) { return reduce_to_additive(e); }), bad)
        .function("closed_form_solution", refuses([](const Sde& e) { return closed_form_solution(e, n(1)); }), bad)
        .law("reduce_autonomous, closed_form_solution", autonomous, kinds, small, small, small, small)
        .law("reduce_to_additive", additive, kinds, fuzz::integers(-1, 2), small, small)
        .law("autonomous_reducibility, additive_reducibility: the degree", degree, small, small, small)
        .function("invert_expression", inverse, kinds, small, small)
        .run();
}
