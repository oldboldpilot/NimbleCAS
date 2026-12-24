// Fuzz tests for nimblecas.stochastic_calculus (Code Policy Rule 76).
// Laws are compared as numbers at several points; polynomials of low degree keep them well conditioned.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.stochastic_calculus;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto neg(const Expr& a) -> Expr { return Expr::product({n(-1), a}); }
auto add(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, b}); }
auto mul(const Expr& a, const Expr& b) -> Expr { return Expr::product({a, b}); }
auto third(std::int64_t p) -> Rational { return Rational::make(p, 3).value_or(Rational::from_int(-987654321)); }

auto polynomial(fuzz::Source& source, bool with_time) -> Expr {
    std::vector<Expr> terms{n(fuzz::integers(-3, 3).draw(source))};
    const auto count = fuzz::integers(0, 2).draw(source);
    for (std::int64_t i = 0; i < count; ++i) {
        const auto power = [&](std::string_view name) {
            return Expr::power(s(name), n(fuzz::integers(0, 2).draw(source)));
        };
        terms.push_back(Expr::product({n(fuzz::integers(-3, 3).draw(source)), power("x"), power("y"),
                                       with_time ? power("t") : n(1)}));
    }
    return Expr::sum(std::move(terms));
}
// Two variables, two correlated Brownian motions, perhaps a jump.
auto equation(fuzz::Source& source, bool jumps) -> Sde {
    const auto p = [&] { return polynomial(source, true); };
    const Expr rho = Expr::rational(fuzz::integers(-4, 4).draw(source), 5).value_or(Expr::symbol("missing"));
    Sde out{.variables = {"x", "y"}, .drift = {p(), p()}, .noise = {{p(), p()}, {p(), p()}},
            .correlation = {{n(1), rho}, {rho, n(1)}}, .alpha = third(fuzz::integers(0, 3).draw(source))};
    if (jumps && source.chance(0.5)) {
        out.jumps.push_back({.size = {p(), p()}, .intensity = p()});
    }
    return out;
}

// Equal values at rational points. The tolerance is relative to the size that `scale` gives.
auto equal(const Result<Expr>& a, const Result<Expr>& b) -> bool {
    if (!a || !b) {
        return false;
    }
    for (const double shift : {0.4, -0.7, 1.1}) {
        const std::unordered_map<std::string, double> at{{"x", shift}, {"y", 0.9 - shift}, {"t", 0.3 + shift * shift}};
        const auto u = eval_double(*a, at);
        const auto v = eval_double(*b, at);
        if (!u || !v || !(std::abs(*u - *v) <= 1e-7 * (1 + std::abs(*u) + std::abs(*v)))) {
            return false;
        }
    }
    return true;
}

// The rule of integration is a way of writing: nothing about the process may depend on it.
auto rule_does_not_matter(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const Sde sde = equation(source, true);
    const Expr f = polynomial(source, true);
    const auto other = convert_integral(sde, third(fuzz::integers(0, 3).draw(source)));
    if (!check_sde(sde) || !other) {
        return "not converted";
    }
    const auto back = convert_integral(*other, sde.alpha);
    if (!back || !equal(back->drift.front(), sde.drift.front()) || !equal(back->drift.back(), sde.drift.back())) {
        return "the conversion does not go back";
    }
    if (!equal(generator(sde, f), generator(*other, f)) || !equal(covariation(sde, f, f), covariation(*other, f, f))) {
        return "the generator depends on the rule";
    }
    return holds(!sde.jumps.empty() || equal(fokker_planck(sde, f), fokker_planck(*other, f)), "the adjoint depends on the rule");
}
// f(X) has the drift df/dt + L f for Ito, and the carre du champ is L(fg) - f Lg - g Lf.
auto generator_laws(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    Sde sde = equation(source, false);
    const Expr f = polynomial(source, true);
    const Expr g = polynomial(source, true);
    const auto lf = generator(sde, f);
    const auto lg = generator(sde, g);
    const auto lfg = generator(sde, mul(f, g));
    if (!lf || !lg || !lfg ||
        !equal(covariation(sde, f, g), Expr::sum({*lfg, neg(mul(f, *lg)), neg(mul(g, *lf))}))) {
        return "the product rule";
    }
    const auto ito = convert_integral(sde, Rational{});
    const auto df = ito.and_then([&](const Sde& q) { return ito_formula(q, f); });
    const auto residual = feynman_kac_residual(sde, f, g, neg(g));
    if (!df || !residual) {
        return "the formula of Ito and the generator differ";
    }
    const auto differentiate_result = differentiate(f, "t");
    if (!differentiate_result) { return "differentiate gives an error"; }
    if (!equal(df->drift, add(*lf, *differentiate_result)) ||
        !equal(residual, Expr::sum({df->drift, neg(mul(g, f)), neg(g)}))) {
        return "the formula of Ito and the generator differ";
    }
    // Stratonovich: the ordinary product rule for the drifts.
    const auto strat = convert_integral(sde, ratio(1, 2));
    const auto a = strat.and_then([&](const Sde& q) { return ito_formula(q, f); });
    const auto b = strat.and_then([&](const Sde& q) { return ito_formula(q, g); });
    const auto c = strat.and_then([&](const Sde& q) { return ito_formula(q, mul(f, g)); });
    return holds(a && b && c && equal(c->drift, add(mul(f, b->drift), mul(g, a->drift))), "the ordinary product rule");
}
// p L f - f L* p is a divergence: with f = 1, L* p integrates to 0, and L* has the zeroth-order term L* 1.
// Tested as the duality of the coefficients: L*(p) for constant noise and drift is L with the drift reversed.
auto adjoint(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    Sde sde = equation(source, false);
    const Expr p = polynomial(source, false);
    const Expr q = polynomial(source, false);
    // L*(p q) - q L*(p) - p L*(q) + p q L*(1) is the covariation, since L* has the same second-order part.
    const auto one = fokker_planck(sde, n(1));
    const auto lp = fokker_planck(sde, p);
    const auto lq = fokker_planck(sde, q);
    const auto lpq = fokker_planck(sde, mul(p, q));
    if (!one || !lp || !lq || !lpq ||
        !equal(covariation(sde, p, q),
               Expr::sum({*lpq, neg(mul(q, *lp)), neg(mul(p, *lq)), Expr::product({p, q, *one})}))) {
        return "the second-order part of the adjoint";
    }
    const auto c = [&] { return n(fuzz::integers(-3, 3).draw(source)); };
    sde.drift = {c(), c()};
    sde.noise = {{c(), c()}, {c(), c()}};
    Sde reversed = sde;
    reversed.drift = {neg(sde.drift.front()), neg(sde.drift.back())};
    return holds(equal(fokker_planck(sde, p), generator(reversed, p)), "constant coefficients");
}
// Under Q the density process times f has the drift of f under Q; and it is a martingale itself.
auto change_of_measure(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto sde = convert_integral(equation(source, false), Rational{});
    if (!sde) { return "convert_integral gives an error"; }
    const ExprRow theta{polynomial(source, false), polynomial(source, false)};
    const auto changed = girsanov(*sde, theta);
    if (!changed) {
        return "refused";
    }
    // Z = log dQ/dP as a third variable: exp(Z) f must have the drift exp(Z) (L^Q f).
    Sde joint = *sde;
    joint.variables.push_back("z");
    joint.drift.push_back(changed->log_density.drift);
    joint.noise.push_back(changed->log_density.noise);
    const Expr f = polynomial(source, false);
    const auto weighted = generator(joint, mul(Expr::apply("exp", {s("z")}), f));
    const auto under_q = generator(changed->sde, f);
    if (!weighted || !under_q) {
        return "no generator";
    }
    const auto martingale = martingale_test(joint, Expr::apply("exp", {s("z")}));
    return holds(equal(substitute(*weighted, s("z"), n(0)), under_q) && martingale && *martingale != Martingale::no,
                 "the generator under the new measure");
}
// The formulas of the moments solve their equations, for any constants, also the special ones.
auto moments(std::int64_t a, std::int64_t c, std::int64_t b, std::int64_t d, std::int64_t x0) -> fuzz::Verdict {
    const Expr half_a = expr_ratio(a, 2);
    const auto m = linear_sde_moments(half_a, n(c), n(b), n(d), n(x0));
    if (!m) {
        return "refused";
    }
    const auto dm = differentiate(m->mean, "t");
    const auto dv = differentiate(m->variance, "t");
    const Expr noise = add(mul(n(b), m->mean), n(d));
    const Expr zero = n(0);
    return holds(dm && dv && equal(dm, add(mul(half_a, m->mean), n(c))) &&
                     equal(dv, add(mul(n(a + b * b), m->variance), mul(noise, noise))) &&
                     equal(substitute(m->mean, s("t"), zero), n(x0)) && equal(substitute(m->variance, s("t"), zero), zero),
                 "mean " + m->mean.to_string() + ", variance " + m->variance.to_string());
}
// dX = a X dt + b X dW is solved by the closed form, and I_n by dI_n = I_(n-1) dW.
auto solutions(std::int64_t a, std::int64_t b, std::int64_t order) -> fuzz::Verdict {
    const Sde w{.variables = {"x"}, .drift = {n(0)}, .noise = {{n(1)}}};
    const auto x = geometric_brownian_motion(n(a), n(b), n(2), "t", "x");
    const auto dx = x.and_then([&](const Expr& f) { return ito_formula(w, f); });
    if (!dx || !equal(dx->drift, mul(n(a), *x)) || !equal(dx->noise.front(), mul(n(b), *x))) {
        return "the geometric motion";
    }
    const auto k = static_cast<std::size_t>(order);
    const auto integral = iterated_ito_integral(k, "t", "x");
    const auto before = iterated_ito_integral(k - 1, "t", "x");
    const auto di = integral.and_then([&](const Expr& f) { return ito_formula(w, f); });
    return holds(di && before && equal(di->noise.front(), *before) && martingale_test(w, *integral) == Martingale::local,
                 "the iterated integral");
}
// The density has no current and the transform unit noise, for drifts x (a + b x^2) and noise c x^k.
auto one_dimension(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t k) -> fuzz::Verdict {
    const Expr x = s("x");
    const Expr drift = mul(x, add(n(a), mul(n(b), Expr::power(x, n(2)))));
    const Sde sde{.variables = {"x"}, .drift = {drift}, .noise = {{mul(n(c), Expr::power(x, n(k)))}}};
    const auto density = stationary_density(sde);
    const auto lamperti = lamperti_transform(sde);
    if (!density || !lamperti) {
        const auto error = density ? lamperti.error() : density.error();
        return holds(error == MathError::not_implemented, "a wrong error");
    }
    const Expr point = expr_ratio(4, 5);
    const auto here = [&](const Result<Expr>& e) { return e ? Result<Expr>{substitute(*e, x, point)} : e; };
    const auto df = ito_formula(sde, lamperti->transform);
    return holds(equal(here(fokker_planck(sde, *density)), n(0)) && df && equal(here(df->noise.front()), n(1)) &&
                     equal(here(df->drift), here(lamperti->drift)),
                 "density " + density->to_string());
}

// One defect that check_sde must see.
auto damaged(Sde sde, fuzz::Source& source) -> Sde {
    switch (fuzz::integers(0, 9).draw(source)) {
        case 0: sde.variables.back() = "x"; break;
        case 1: sde.variables.back() = "t"; break;
        case 2: sde.variables.back() = ""; break;
        case 3: sde.drift.pop_back(); break;
        case 4: sde.noise.pop_back(); break;
        case 5: sde.noise.back().pop_back(); break;
        case 6: sde.correlation.pop_back(); break;
        case 7: sde.correlation.front().back() = n(2); break;
        case 8: sde.correlation.front().front() = n(2); break;
        default: sde.alpha = third(source.chance(0.5) ? -1 : 4); break;
    }
    return sde;
}
// f answers for an equation, and with domain_error for a damaged one.
template <class F>
auto contract(F f, bool jumps = true) {
    return [f, jumps](std::uint64_t seed) -> fuzz::Verdict {
        fuzz::Source source(seed);
        const Sde sde = equation(source, jumps);
        const Expr u = polynomial(source, true);
        const auto good = f(sde, u);
        const auto bad = f(damaged(sde, source), u);
        return holds(good && !bad && bad == std::unexpected(MathError::domain_error),
                     good ? "a damaged equation is accepted" : "a valid equation is refused");
    };
}
// The same in one dimension, where the integral may be unknown.
template <class F>
auto scalar_contract(F f) {
    return [f](std::uint64_t seed) -> fuzz::Verdict {
        fuzz::Source source(seed);
        Sde sde{.variables = {"x"}, .drift = {substitute(polynomial(source, false), s("y"), n(1))},
                .noise = {{n(fuzz::integers(1, 5).draw(source))}}, .alpha = third(fuzz::integers(0, 3).draw(source))};
        const auto good = f(sde);
        sde.drift.front() = add(sde.drift.front(), s("t"));
        const auto timed = f(sde);
        const auto plane = f(equation(source, true));
        return holds(good && !timed && timed == std::unexpected(MathError::domain_error) && !plane &&
                         plane == std::unexpected(MathError::domain_error),
                     "constant noise, an equation with time, or one in two variables");
    };
}
auto constants(std::int64_t a, std::int64_t b, std::int64_t x0) -> fuzz::Verdict {
    const auto t = s("t");
    return holds(geometric_brownian_motion(n(a), n(b), n(x0)) && !geometric_brownian_motion(add(n(a), t), n(b), n(x0)) &&
                     !geometric_brownian_motion(n(a), s("W"), n(x0)) && !linear_sde_moments(n(a), n(b), t, n(1), n(x0)),
                 "constants only");
}
auto orders(std::int64_t order) -> fuzz::Verdict {
    const auto integral = iterated_ito_integral(static_cast<std::size_t>(order));
    // At t = 0 it is W^n / n!.
    return holds(integral.has_value() == (order <= 20) &&
                     (!integral || equal(substitute(substitute(*integral, s("t"), n(0)), s("W"), n(1)),
                                         Expr::real(1.0 / std::tgamma(static_cast<double>(order) + 1)))),
                 "order " + std::to_string(order));
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto seeds = Arbitrary<std::uint64_t>::make();
    const auto small = fuzz::integers(-3, 3);
    return fuzz::Suite("fuzz: nimblecas.stochastic_calculus", 40)
        .function("check_sde", contract([](const Sde& e, const Expr&) { return check_sde(e); }), seeds)
        .function("convert_integral", contract([](const Sde& e, const Expr&) { return convert_integral(e, third(1)); }), seeds)
        .function("ito_formula", contract([](const Sde& e, const Expr& f) { return ito_formula(e, f); }), seeds)
        .function("covariation", contract([](const Sde& e, const Expr& f) { return covariation(e, f, s("x")); }), seeds)
        .function("generator", contract([](const Sde& e, const Expr& f) { return generator(e, f); }), seeds)
        .function("fokker_planck", contract([](const Sde& e, const Expr& f) { return fokker_planck(e, f); }, false), seeds)
        .function("feynman_kac_residual",
                  contract([](const Sde& e, const Expr& f) { return feynman_kac_residual(e, f, n(1), n(2)); }), seeds)
        .function("girsanov", contract([](const Sde& e, const Expr& f) { return girsanov(e, {f, n(1)}); }), seeds)
        .function("martingale_test", contract([](const Sde& e, const Expr& f) { return martingale_test(e, f); }), seeds)
        .function("lamperti_transform", scalar_contract([](const Sde& e) { return lamperti_transform(e); }), seeds)
        .function("stationary_density", scalar_contract([](const Sde& e) { return stationary_density(e); }), seeds)
        .function("geometric_brownian_motion", constants, small, small, small)
        .function("iterated_ito_integral", orders, fuzz::integers(0, 25))
        .law("check_sde, convert_integral: the rule of integration does not matter", rule_does_not_matter, seeds)
        .law("generator, covariation, ito_formula, feynman_kac_residual", generator_laws, seeds)
        .law("fokker_planck", adjoint, seeds)
        .law("girsanov, martingale_test", change_of_measure, seeds)
        .function("linear_sde_moments", moments, small, small, small, small, small)
        .law("geometric_brownian_motion, iterated_ito_integral", solutions, small, small, fuzz::integers(1, 20))
        .law("lamperti_transform, stationary_density", one_dimension, small, small, fuzz::integers(1, 3), fuzz::integers(0, 2))
        .run();
}
