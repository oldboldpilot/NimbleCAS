// Fuzz tests for nimblecas.jump_calculus (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.jump_calculus;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;
using testing::same_values;

namespace {

auto holds(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto r(std::int64_t p, std::int64_t q) -> Expr { return Expr::rational(p, q).value_or(Expr::symbol("missing")); }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto is_domain(const auto& result) -> bool { return result == std::unexpected(MathError::domain_error); }

// A model whose strip contains [-1, 1] at least.
auto model(fuzz::Source& source) -> Result<LevyModel> {
    const auto small = [&](std::int64_t lo, std::int64_t hi) { return fuzz::integers(lo, hi).draw(source); };
    const auto a = small(1, 4);
    const auto b = small(1, 4);
    const auto c = small(-2, 2);
    switch (small(0, 7)) {
        case 0: return levy_jumps({{r(a, 2), n(b)}, {r(-b, 3), n(a)}});
        case 1: return levy_normal_jumps(n(a), r(c, 2), r(b, 3));
        case 2: return levy_double_exponential_jumps(n(a), r(b, 5), n(3 + a), n(3 + b));
        case 3: return levy_gamma(n(a), n(3 + b));
        case 4: return levy_inverse_gaussian(n(a), n(2 + b));
        case 5: return levy_variance_gamma(r(c, 4), r(a, 4), r(b, 8));
        case 6: return levy_normal_inverse_gaussian(n(6), r(c, 1), n(a));
        default: return levy_tempered_stable(n(a), source.chance(0.5) ? r(1, 2) : r(3, 2), n(3 + b));
    }
}
auto with_diffusion(const LevyModel& a, fuzz::Source& source) -> Result<LevyModel> {
    const auto drift = fuzz::integers(-2, 2).draw(source);
    const auto variance = fuzz::integers(0, 3).draw(source);
    return levy_brownian(n(drift), n(variance)).and_then([&](const auto& value) { return levy_sum(a, value); });
}
auto polynomial(fuzz::Source& source) -> Expr {
    Expr p = n(0);
    for (int i = 0; i < 3; ++i) {
        p = p * s("x") + n(fuzz::integers(-3, 3).draw(source));
    }
    return p;
}
auto equation(fuzz::Source& source) -> Result<LevySde> {
    const Expr z = s("z");
    const std::vector<Expr> jumps{z, s("x") * (exp_of(z) - n(1)), s("x") * z, z * z + s("x") * z};
    const auto which = fuzz::integers(0, 3).draw(source);
    const Expr drift = polynomial(source);
    const Expr noise = polynomial(source);
    return model(source).transform([&](const LevyModel& driver) {
        return LevySde{.variable = "x", .drift = drift, .noise = noise, .jump = jumps.at(static_cast<std::size_t>(which)), .driver = driver};
    });
}

// When all jumps are atoms: kappa(s) = drift s + variance s^2 / 2 + the sum of rate (exp(size s) - 1).
auto atoms_agree(const LevyModel& a) -> bool {
    if (a.atoms.empty() || !a.density_known || a.positive || a.negative) {
        return true;
    }
    const Expr v = s("s");
    Expr kappa = *a.drift * v + a.gaussian * v * v / n(2);
    Expr rate = n(0);
    for (const JumpAtom& atom : a.atoms) {
        kappa = kappa + atom.rate * (exp_of(atom.size * v) - n(1));
        rate = rate + atom.rate;
    }
    return same_values(kappa, a.exponent) && same_values(rate, *a.intensity);
}
// Moments of the measure from three sides: cumulants, the Esscher transform, and the compensator.
auto measures(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto a = model(source).and_then([&](const auto& value) { return with_diffusion(value, source); });
    if (!a) { return "model gives an error"; }
    const Expr k = r(fuzz::integers(-3, 3).draw(source), 4);
    const Expr z = s("z");
    const auto tilted = esscher_transform(*a, k);
    if (!tilted) {
        return "no Esscher transform";
    }
    if (!atoms_agree(*a) || !tilted.transform(atoms_agree).value_or(false) || !tilted.and_then(levy_reflected).transform(atoms_agree).value_or(false) ||
        !tilted.and_then([&](const LevyModel& m) { return levy_sum(*a, m); }).transform(atoms_agree).value_or(false)) {
        return "the atoms are not those of the exponent";
    }
    for (std::size_t order = 2; order <= 4; ++order) {
        // The integral of z^n exp(k z) nu(dz) is the cumulant of the transformed process.
        const auto direct = jump_compensator(*a, Expr::power(z, n(static_cast<std::int64_t>(order))) * exp_of(k * z));
        const auto moved = levy_cumulant(*tilted, order);
        if (!direct || !moved || !same_values(*direct, order == 2 ? *moved - a->gaussian : *moved)) {
            return std::format("order {}", order);
        }
    }
    // The representation of Levy and Khinchine: kappa(k) from the mean, the variance and the measure.
    const auto rest = jump_compensator(*a, exp_of(k * z) - n(1) - k * z);
    const auto mean = levy_cumulant(*a, 1);
    if (!rest || !mean || !same_values(substitute(a->exponent, s("s"), k), k * *mean + a->gaussian * k * k / n(2) + *rest)) {
        return "the formula of Levy and Khinchine";
    }
    // Two transforms are one with the sum of the parameters.
    const auto back = esscher_transform(*tilted, -k);
    return holds(back && same_values(back->exponent, a->exponent, 0.2) && (!a->drift || same_values(*back->drift, *a->drift)) &&
                     (!a->intensity || same_values(*back->intensity, *a->intensity)),
                 "the transform does not go back");
}
// X + Y, -X and X at an independent time, by their cumulants: for the last, kappa'' = m_T'' m^2 + m_T' v.
auto algebra(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto a = model(source).and_then([&](const auto& value) { return with_diffusion(value, source); });
    const auto b = model(source);
    if (!a || !b) { return "model gives an error"; }
    const auto k = [](const Result<LevyModel>& m, std::size_t order) { return m.and_then([&](const LevyModel& v) { return levy_cumulant(v, order); }).value_or(s("none")); };
    const auto sum = levy_sum(*a, *b);
    const auto minus = levy_reflected(*a);
    for (std::size_t order = 1; order <= 3; ++order) {
        if (!same_values(k(sum, order), k(*a, order) + k(*b, order)) || !same_values(k(minus, order), order % 2 == 0 ? k(*a, order) : -k(*a, order))) {
            return "a sum or a reflection";
        }
    }
    const Expr z = s("z");
    const auto g = z * z * z;
    const auto side = jump_compensator(*minus, g);
    if (!side) {
        return "the reflected measure";
    }
    const auto jump_compensator_result = jump_compensator(*a, g);
    if (!jump_compensator_result) { return "jump_compensator gives an error"; }
    if (!same_values(*side, -*jump_compensator_result)) {
        return "the reflected measure";
    }
    const auto clock = levy_gamma(n(2), n(3));
    const auto moved = levy_subordinate(*a, *clock);
    return holds(same_values(k(moved, 1), k(clock, 1) * k(*a, 1)) &&
                     same_values(k(moved, 2), k(clock, 2) * k(*a, 1) * k(*a, 1) + k(clock, 1) * k(*a, 2)),
                 "a random time");
}
auto parameter(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto a = model(source).and_then([&](const auto& value) { return with_diffusion(value, source); });
    if (!a) { return "model gives an error"; }
    const double rate = fuzz::reals(-3, 3).draw(source);
    const auto theta = esscher_martingale_parameter(*a, rate);
    if (!theta) {
        return theta == std::unexpected(MathError::undefined_value) ? fuzz::Verdict{std::string{fuzz::Suite::kSkipped}} : fuzz::Verdict{"a wrong error"};
    }
    // Under the transform the exponent at 1 is r.
    const auto up = eval_double(a->exponent, "s", *theta + 1.0);
    const auto here = eval_double(a->exponent, "s", *theta);
    return holds(up && here && std::abs(*up - *here - rate) <= 1e-7 * (1.0 + std::abs(*up) + std::abs(*here)), std::format("theta {}", *theta));
}

// L(f g) - f L g - g L f = noise^2 f' g' + integral of the product of the jumps; and L 1 = 0.
auto product_rule(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto sde = equation(source);
    if (!sde) { return "equation gives an error"; }
    const Expr f = polynomial(source);
    const Expr g = s("x") + n(2);
    const auto df = ito_levy_formula(*sde, f);
    const auto dg = ito_levy_formula(*sde, g);
    const auto dfg = levy_generator(*sde, f * g);
    if (!df || !dg || !dfg) {
        return "refused";
    }
    const auto jumps = jump_compensator(sde->driver, df->jump * dg->jump);
    if (!jumps || !same_values(*dfg - f * dg->drift - g * df->drift, df->noise * dg->noise + *jumps)) {
        return "the product rule";
    }
    const auto parts = integro_differential_operator(*sde, f);
    const auto whole = parts.and_then([&](const IntegroDifferential& p) { return jump_compensator(sde->driver, p.integrand); });
    const auto residual = levy_feynman_kac_residual(*sde, f * s("t"), n(2), n(1));
    return holds(whole && same_values(parts->local + *whole, df->drift) && residual &&
                     same_values(*residual, f + s("t") * df->drift - n(2) * f * s("t") + n(1)),
                 "the parts of the operator");
}
// The density Z has dZ = Z (beta dW + integral of (exp(c z) - 1) dN~), so that L^Q f = L f + noise beta f' +
// the integral of (exp(c z) - 1) (f(x + jump) - f(x)).
auto change_of_measure(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto sde = equation(source);
    if (!sde) { return "equation gives an error"; }
    const Expr f = polynomial(source);
    const Expr beta = polynomial(source);
    const Expr c = r(fuzz::integers(-2, 2).draw(source), 4);
    const auto q = levy_girsanov(*sde, beta, c);
    const auto under_q = q.and_then([&](const LevySde& e) { return levy_generator(e, f); });
    const auto df = ito_levy_formula(*sde, f);
    const auto bracket = df.and_then([&](const LevyDifferential& d) { return jump_compensator(sde->driver, (exp_of(c * s("z")) - n(1)) * d.jump); });
    return holds(under_q && bracket && same_values(*under_q, df->drift + df->noise * beta + *bracket), "the generator under the new measure");
}
// The formula of Yor, E(X) E(Y) = E(X + Y + [X, Y]), for paths with continuous parts u W and v W.
auto yor(const std::vector<std::int64_t>& x, const std::vector<std::int64_t>& y, std::int64_t u, std::int64_t v) -> fuzz::Verdict {
    const Expr w = s("w");
    const Expr t = s("t");
    std::vector<Expr> jx;
    std::vector<Expr> jy;
    std::vector<Expr> both;
    for (const auto& [a, b] : std::views::zip(x, y)) {
        jx.push_back(r(a, 5));
        jy.push_back(r(b, 7));
        both.push_back(jx.back() + jy.back() + jx.back() * jy.back());
    }
    const auto ex = stochastic_exponential(n(u) * w, n(u * u) * t, jx);
    const auto ey = stochastic_exponential(n(v) * w, n(v * v) * t, jy);
    const auto exy = stochastic_exponential(n(u + v) * w + n(u * v) * t, n((u + v) * (u + v)) * t, both);
    return holds(ex && ey && same_values(exy, *ex * *ey), "the product of two exponentials");
}
auto logarithms(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto a = fuzz::integers(1, 5).draw(source);
    const auto b = fuzz::integers(1, 5).draw(source);
    const auto x = levy_jumps({{r(a, 2), n(b)}, {r(-1, 1 + b), n(a)}}).and_then([&](const auto& value) { return with_diffusion(value, source); });
    if (!x) { return "levy_jumps gives an error"; }
    const auto l = log_of_stochastic_exponential(*x);
    const auto back = l.and_then(stochastic_logarithm);
    if (!back || !same_values(back->exponent, x->exponent)) {
        return "the two are not inverse";
    }
    for (std::int64_t order = 0; order <= 3; ++order) {
        if (!same_values(stochastic_exponential_growth(*x, static_cast<std::size_t>(order)), substitute(l->exponent, s("s"), n(order)))) {
            return "the moments of the exponential";
        }
    }
    const auto levy_gamma_result = levy_gamma(n(a), n(b));
    if (!levy_gamma_result) { return "levy_gamma gives an error"; }
    const auto refused = log_of_stochastic_exponential(*levy_gamma_result);
    return holds(!stochastic_exponential_growth(*x, 13) && refused == std::unexpected(MathError::not_implemented), "limits");
}
auto draws(double alpha, double beta, double time, std::uint64_t seed) -> fuzz::Verdict {
    auto rng = Rng::seeded(seed);
    const auto x = draw_stable(alpha, beta, rng);
    const bool good = alpha > 0.0 && alpha <= 2.0 && std::abs(beta) <= 1.0;
    if (good ? !x && x != std::unexpected(MathError::overflow) : !is_domain(x)) {
        return "a stable draw";
    }
    const auto y = draw_tempered_stable({.c = 1.0, .alpha = alpha, .decay = 1.0}, time, rng);
    const bool inside = alpha > 0.0 && alpha < 1.0 && time >= 0.0 && std::isfinite(time);
    return holds(inside ? (y ? *y >= 0.0 : !is_domain(y)) : is_domain(y), "a tempered draw");
}
template <class F>
auto two(F make) {
    return [make](std::int64_t a, std::int64_t b) -> fuzz::Verdict {
        const auto m = make(n(a), n(b));
        const auto with_symbol = make(s("q"), n(3));
        return holds((a <= 0 || b <= 0 ? is_domain(m) : m && same_values(substitute(m->exponent, s("s"), n(0)), n(0))) && with_symbol &&
                         is_domain(make(s("z"), n(1))),
                     "signs, or a symbol");
    };
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto small = fuzz::integers(-3, 3);
    return fuzz::Suite("fuzz: nimblecas.jump_calculus", 40)
        .function("levy_brownian", [](const Expr& a, std::int64_t v) { return holds(levy_brownian(s("q"), n(v)).has_value() == (v >= 0) && !levy_brownian(a * s("z"), n(1)), "variance"); },
                  fuzz::Arbitrary<Expr>::make(), small)
        .function("levy_jumps", two([](const Expr& a, const Expr& b) { return levy_jumps({{-a * a, b}, {a, a}}); }), small, small)
        .function("levy_normal_jumps", two([](const Expr& a, const Expr& b) { return levy_normal_jumps(a, a - b, b); }), small, small)
        .function("levy_double_exponential_jumps", two([](const Expr& a, const Expr& b) { return levy_double_exponential_jumps(a, r(1, 3), b, a); }), small, small)
        .function("levy_gamma", two([](const Expr& a, const Expr& b) { return levy_gamma(a, b); }), small, small)
        .function("levy_inverse_gaussian", two([](const Expr& a, const Expr& b) { return levy_inverse_gaussian(a, b); }), small, small)
        .function("levy_variance_gamma", two([](const Expr& a, const Expr& b) { return levy_variance_gamma(a, a, b); }), small, small)
        .function("levy_normal_inverse_gaussian", two([](const Expr& a, const Expr& b) { return levy_normal_inverse_gaussian(a, n(0), b); }), small, small)
        .function("levy_tempered_stable", two([](const Expr& a, const Expr& b) { return levy_tempered_stable(a, r(1, 3), b - n(0)).and_then([&](const LevyModel& m) { return vanishes(b) ? make_error<LevyModel>(MathError::domain_error) : Result<LevyModel>{m}; }); }), small, small)
        .function("levy_sum", [](std::uint64_t seed) { return algebra(seed); }, seeds)
        .function("levy_reflected", [](std::uint64_t seed) { fuzz::Source source(seed); const auto a = model(source); if (!a) { return fuzz::Verdict{"model gives an error"}; } return levy_reflected(*a).and_then([&](const auto& value) { return levy_reflected(value); }).transform([&](const auto& got) -> fuzz::Verdict { return holds(same_values(got.exponent, a->exponent, 0.2), "twice"); }).value_or(fuzz::Verdict{"levy_reflected gives an error"}); }, seeds)
        .function("levy_subordinate", [](std::uint64_t seed) { fuzz::Source source(seed); const auto a = model(source); if (!a) { return fuzz::Verdict{"model gives an error"}; } return levy_brownian(n(1), n(1)).transform([&](const auto& value) -> fuzz::Verdict { return holds(is_domain(levy_subordinate(*a, value)), "a clock that goes back"); }).value_or(fuzz::Verdict{"levy_brownian gives an error"}); }, seeds)
        .function("levy_cumulant", [](std::int64_t k) { return levy_gamma(n(1), n(1)).transform([&](const auto& value) -> fuzz::Verdict { return holds(levy_cumulant(value, static_cast<std::size_t>(k)).has_value() == (k >= 1 && k <= 12), "orders"); }).value_or(fuzz::Verdict{"levy_gamma gives an error"}); }, fuzz::integers(0, 14))
        .function("esscher_transform", [](std::int64_t k) { return levy_gamma(n(1), n(2)).transform([&](const auto& value) -> fuzz::Verdict { return holds(esscher_transform(value, n(k)).has_value() == (k < 2), "the strip"); }).value_or(fuzz::Verdict{"levy_gamma gives an error"}); }, small)
        .function("esscher_martingale_parameter", parameter, seeds)
        .function("jump_compensator", [](const Expr& g) { return levy_gamma(n(1), n(2)).and_then([&](const auto& gamma) { return jump_compensator(gamma, substitute(g, s("x"), s("z"))); }); }, fuzz::expressions(2))
        .function("stochastic_exponential", yor, fuzz::vectors_of(small, 0, 4), fuzz::vectors_of(small, 0, 4), small, small)
        .function("log_of_stochastic_exponential", logarithms, seeds)
        .function("stochastic_logarithm", [](std::uint64_t seed) { fuzz::Source source(seed); return levy_gamma(n(1), n(2)).transform([&](const auto& value) -> fuzz::Verdict { return holds(!stochastic_logarithm(value), "a density"); }).value_or(fuzz::Verdict{"levy_gamma gives an error"}); }, seeds)
        .function("stochastic_exponential_growth", [](std::int64_t k) { return levy_gamma(n(1), n(2)).and_then([&](const auto& gamma) { return stochastic_exponential_growth(gamma, static_cast<std::size_t>(k)); }); }, fuzz::integers(0, 14))
        .function("ito_levy_formula", product_rule, seeds)
        .function("levy_generator", [](std::uint64_t seed) { fuzz::Source source(seed); return equation(source).transform([&](const auto& value) -> fuzz::Verdict { return holds(same_values(levy_generator(value, n(7)), n(0)), "a constant"); }).value_or(fuzz::Verdict{"equation gives an error"}); }, seeds)
        .function("integro_differential_operator", [](const Expr& f) { return levy_gamma(n(1), n(2)).and_then([&](const auto& gamma) { return integro_differential_operator({.variable = "x", .drift = s("x"), .noise = n(1), .jump = s("z"), .driver = gamma}, f); }).transform([](const IntegroDifferential& p) { return p.local; }); }, fuzz::expressions(2))
        .function("levy_feynman_kac_residual", [](std::int64_t a) { return levy_gamma(n(1), n(2)).transform([&](const auto& gamma) -> fuzz::Verdict { return holds(levy_feynman_kac_residual({.variable = a > 0 ? "x" : "", .drift = n(1), .noise = n(1), .jump = s("z"), .driver = gamma}, s("x"), n(1), n(1)).has_value() == (a > 0), "names"); }).value_or(fuzz::Verdict{"levy_gamma gives an error"}); }, small)
        .function("levy_girsanov", change_of_measure, seeds)
        .law("levy_cumulant, jump_compensator, esscher_transform", measures, seeds)
        .function("draw_stable", draws, fuzz::reals(-0.5, 2.5), fuzz::reals(-1.2, 1.2), fuzz::reals(-1, 5), seeds)
        .function("draw_tempered_stable", [](double c, double alpha, double decay, double t) { auto rng = Rng::seeded(1); return draw_tempered_stable({.c = c, .alpha = alpha, .decay = decay}, t, rng); },
                  fuzz::reals(-1, 3), fuzz::reals(0, 1), fuzz::reals(-1, 5), fuzz::reals(0, 3))
        .run();
}
