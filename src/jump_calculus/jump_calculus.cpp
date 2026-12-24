// The implementation of nimblecas.jump_calculus: models, integrals against the measure, and equations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.jump_calculus;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expr_operators;

namespace nimblecas {

namespace {

auto number(std::int64_t n) -> Expr { return Expr::integer(n); }
auto half() -> Expr { return Expr::power(number(2), number(-1)); }
auto root(const Expr& e) -> Expr { return Expr::power(e, half()); }
auto s() -> Expr { return Expr::symbol("s"); }
auto z() -> Expr { return Expr::symbol("z"); }
auto square(const Expr& e) -> Expr { return Expr::power(e, number(2)); }

auto value_of(const Expr& e) -> std::optional<double> {
    const auto v = eval_double(e, std::unordered_map<std::string, double>{});
    return v ? std::optional{*v} : std::nullopt;
}
// Whether e may satisfy the condition: a symbol may, a number is asked.
template <class F>
auto may(const Expr& e, F condition) -> bool {
    const auto v = value_of(e);
    return !v || condition(*v);
}
auto may_be_positive(const Expr& e) -> bool {
    return may(e, [](double v) { return v > 0.0; });
}
auto clean(const Expr& e) -> bool {
    return free_of(e, s()) && free_of(e, z());
}
auto clean(std::initializer_list<Expr> parameters) -> bool {
    return std::ranges::all_of(parameters, [](const Expr& e) { return clean(e); });
}
auto refused() -> Result<LevyModel> { return make_error<LevyModel>(MathError::domain_error); }

auto simplified(const std::optional<Expr>& e) -> Result<std::optional<Expr>> {
    return e ? elementary_form(*e).transform([](const Expr& f) { return std::optional{f}; }) : Result<std::optional<Expr>>{std::nullopt};
}
// The model with its expressions simplified.
auto finished(LevyModel m) -> Result<LevyModel> {
    return zip_results(elementary_form(m.exponent), elementary_form(m.gaussian)).and_then(unpacked([&](const auto& exponent, const auto& gaussian) -> Result<LevyModel> {
        m.exponent = exponent;
        m.gaussian = gaussian;
        return try_for_each(m.atoms, [&](JumpAtom& atom) -> Result<void> {
            return zip_results(elementary_form(atom.size), elementary_form(atom.rate)).and_then(unpacked([&](const auto& size, const auto& rate) -> Result<void> {
                atom = {.size = size, .rate = rate};
                return {};
            }));
        }).and_then([&]() -> Result<LevyModel> {
            return try_for_each(std::array{std::ref(m.positive), std::ref(m.negative), std::ref(m.drift), std::ref(m.intensity),
                                    std::ref(m.lower), std::ref(m.upper)}, [&](const auto part) -> Result<void> {
                return simplified(part.get()).transform([&](const auto& simple) { part.get() = simple; });
            }).and_then([&]() -> Result<LevyModel> { return m; });
        });
    }));
}
auto pure_jump(Expr exponent) -> LevyModel {
    return {.exponent = std::move(exponent), .gaussian = number(0), .atoms = {}, .positive = {}, .negative = {}, .drift = number(0),
            .intensity = {}, .lower = {}, .upper = {}};
}

auto optional_sum(const std::optional<Expr>& a, const std::optional<Expr>& b) -> std::optional<Expr> {
    return a && b ? std::optional{*a + *b} : std::nullopt;
}
auto present_sum(const std::optional<Expr>& a, const std::optional<Expr>& b) -> std::optional<Expr> {
    return a && b ? std::optional{*a + *b} : a ? a : b;
}
// The larger (sign 1) or smaller (-1) of two bounds; an absent one does not bind.
auto tighter(const std::optional<Expr>& a, const std::optional<Expr>& b, std::int64_t sign) -> std::optional<Expr> {
    if (!a || !b) {
        return a ? a : b;
    }
    return half() * (*a + *b + number(sign) * Expr::apply("abs", {*a - *b}));
}
auto replaced(const std::optional<Expr>& e, const Expr& from, const Expr& to) -> std::optional<Expr> {
    return e ? std::optional{substitute(*e, from, to)} : e;
}
auto shifted(const std::optional<Expr>& e, const Expr& by) -> std::optional<Expr> {
    return e ? std::optional{*e - by} : e;
}
// Whether k may lie strictly inside the strip.
auto inside(const LevyModel& a, const Expr& k) -> bool {
    return (!a.lower || may_be_positive(k - *a.lower)) && (!a.upper || may_be_positive(*a.upper - k));
}

// The n-th derivative of the exponent at k, which is the integral of z^n exp(k z) nu(dz) for n >= 2
// up to the Gaussian part.
auto exponent_derivative(const LevyModel& a, std::size_t n, const Expr& k) -> Result<Expr> {
    if (n == 0 && vanishes(k)) {
        return number(0);
    }
    if (!inside(a, k)) {
        return make_error<Expr>(MathError::undefined_value);
    }
    Result<Expr> e{a.exponent};
    for (std::size_t i = 0; i < n; ++i) {
        e = e.and_then([](const Expr& f) { return differentiate(f, "s"); });
    }
    // A power of 0 that is not defined is an infinite derivative at the end of the strip.
    return e.and_then([&](const Expr& f) { return elementary_form(substitute(f, s(), k)); }).transform_error([](MathError error) {
        return error == MathError::division_by_zero ? MathError::undefined_value : error;
    });
}

}  // namespace

// --- Standard processes ----------------------------------------------------------------------

auto levy_brownian(const Expr& drift, const Expr& variance) -> Result<LevyModel> {
    if (!clean({drift, variance}) || !may(variance, [](double v) { return v >= 0.0; })) {
        return refused();
    }
    LevyModel out = pure_jump(drift * s() + half() * variance * square(s()));
    out.gaussian = variance;
    out.drift = drift;
    out.intensity = number(0);
    return finished(std::move(out));
}

auto levy_jumps(std::vector<JumpAtom> atoms) -> Result<LevyModel> {
    Expr exponent = number(0);
    Expr total = number(0);
    for (const auto& [size, rate] : atoms) {
        if (!clean({size, rate}) || vanishes(size) || !may(size, [](double v) { return v != 0.0; }) || !may_be_positive(rate)) {
            return refused();
        }
        exponent = exponent + rate * (exp_of(size * s()) - number(1));
        total = total + rate;
    }
    LevyModel out = pure_jump(exponent);
    out.atoms = std::move(atoms);
    out.intensity = total;
    return finished(std::move(out));
}

auto levy_normal_jumps(const Expr& rate, const Expr& mean, const Expr& variance) -> Result<LevyModel> {
    if (!clean({rate, mean, variance}) || !may_be_positive(rate) || !may_be_positive(variance)) {
        return refused();
    }
    LevyModel out = pure_jump(rate * (exp_of(mean * s() + half() * variance * square(s())) - number(1)));
    out.positive = rate / root(number(2) * Expr::symbol("pi") * variance) * exp_of(-(square(z() - mean) / (number(2) * variance)));
    out.negative = out.positive;
    out.intensity = rate;
    return finished(std::move(out));
}

auto levy_double_exponential_jumps(const Expr& rate, const Expr& p, const Expr& up, const Expr& down) -> Result<LevyModel> {
    if (!clean({rate, p, up, down}) || !may_be_positive(rate) || !may_be_positive(up) || !may_be_positive(down) ||
        !may(p, [](double v) { return v >= 0.0 && v <= 1.0; })) {
        return refused();
    }
    const Expr q = number(1) - p;
    LevyModel out = pure_jump(rate * (p * up / (up - s()) + q * down / (down + s()) - number(1)));
    out.positive = rate * p * up * exp_of(-(up * z()));
    out.negative = rate * q * down * exp_of(down * z());
    out.intensity = rate;
    out.lower = -down;
    out.upper = up;
    return finished(std::move(out));
}

auto levy_gamma(const Expr& a, const Expr& b) -> Result<LevyModel> {
    if (!clean({a, b}) || !may_be_positive(a) || !may_be_positive(b)) {
        return refused();
    }
    LevyModel out = pure_jump(-(a * Expr::apply("ln", {number(1) - s() / b})));
    out.positive = a * exp_of(-(b * z())) / z();
    out.upper = b;
    return finished(std::move(out));
}

auto levy_inverse_gaussian(const Expr& d, const Expr& c) -> Result<LevyModel> {
    if (!clean({d, c}) || !may_be_positive(d) || !may_be_positive(c)) {
        return refused();
    }
    LevyModel out = pure_jump(d * (c - root(square(c) - number(2) * s())));
    out.positive = d / root(number(2) * Expr::symbol("pi")) * Expr::power(z(), number(-3) * half()) *
                   exp_of(-(half() * square(c) * z()));
    out.upper = half() * square(c);
    return finished(std::move(out));
}

auto levy_variance_gamma(const Expr& drift, const Expr& variance, const Expr& rate) -> Result<LevyModel> {
    if (!clean({drift, variance, rate}) || !may_be_positive(variance) || !may_be_positive(rate)) {
        return refused();
    }
    LevyModel out = pure_jump(-(Expr::apply("ln", {number(1) - rate * (drift * s() + half() * variance * square(s()))}) / rate));
    // nu(dz) = exp(lean z - fall |z|) / (rate |z|) dz.
    const Expr lean = drift / variance;
    const Expr fall = root(square(drift) + number(2) * variance / rate) / variance;
    out.positive = exp_of((lean - fall) * z()) / (rate * z());
    out.negative = -(exp_of((lean + fall) * z()) / (rate * z()));
    out.lower = -lean - fall;
    out.upper = fall - lean;
    return finished(std::move(out));
}

auto levy_normal_inverse_gaussian(const Expr& a, const Expr& b, const Expr& d) -> Result<LevyModel> {
    if (!clean({a, b, d}) || !may_be_positive(a - b) || !may_be_positive(a + b) || !may_be_positive(d)) {
        return refused();
    }
    LevyModel out = pure_jump(d * (root(square(a) - square(b)) - root(square(a) - square(b + s()))));
    out.density_known = false;
    out.drift = std::nullopt;
    out.lower = -a - b;
    out.upper = a - b;
    return finished(std::move(out));
}

auto levy_tempered_stable(const Expr& c, const Expr& alpha, const Expr& decay) -> Result<LevyModel> {
    const auto index = value_of(alpha);
    const bool stable = vanishes(decay);
    const bool steep = index && *index > 1.0;
    if (!clean({c, alpha, decay}) || !may_be_positive(c) || !may(decay, [](double v) { return v >= 0.0; }) ||
        (index && !(*index > 0.0 && *index < 2.0 && *index != 1.0)) || (stable && steep)) {
        return refused();
    }
    const Expr scale = c * Expr::apply("gamma", {-alpha});
    const Expr rising = Expr::power(decay - s(), alpha);
    LevyModel out = pure_jump(stable ? scale * Expr::power(-s(), alpha) : scale * (rising - Expr::power(decay, alpha)));
    if (steep) {  // compensated, so that the mean is 0
        out.exponent = out.exponent + scale * alpha * Expr::power(decay, alpha - number(1)) * s();
        out.drift = std::nullopt;
    }
    out.positive = c * Expr::power(z(), number(-1) - alpha) * exp_of(-(decay * z()));
    out.upper = decay;
    return finished(std::move(out));
}

// --- Operations ------------------------------------------------------------------------------

auto levy_sum(const LevyModel& a, const LevyModel& b) -> Result<LevyModel> {
    LevyModel out{.exponent = a.exponent + b.exponent, .gaussian = a.gaussian + b.gaussian, .atoms = a.atoms,
                  .positive = present_sum(a.positive, b.positive), .negative = present_sum(a.negative, b.negative),
                  .density_known = a.density_known && b.density_known, .drift = optional_sum(a.drift, b.drift),
                  .intensity = optional_sum(a.intensity, b.intensity), .lower = tighter(a.lower, b.lower, 1),
                  .upper = tighter(a.upper, b.upper, -1)};
    for (const JumpAtom& atom : b.atoms) {
        const auto same = std::ranges::find_if(out.atoms, [&](const JumpAtom& other) { return vanishes(other.size - atom.size); });
        if (same == out.atoms.end()) {
            out.atoms.push_back(atom);
        } else {
            same->rate = same->rate + atom.rate;
        }
    }
    return finished(std::move(out));
}

auto levy_reflected(const LevyModel& a) -> Result<LevyModel> {
    const auto opposite = [](const std::optional<Expr>& e) { return e ? std::optional{-*e} : e; };
    LevyModel out = a;
    out.exponent = substitute(a.exponent, s(), -s());
    std::ranges::for_each(out.atoms, [](JumpAtom& atom) { atom.size = -atom.size; });
    out.positive = replaced(a.negative, z(), -z());
    out.negative = replaced(a.positive, z(), -z());
    out.drift = opposite(a.drift);
    out.lower = opposite(a.upper);
    out.upper = opposite(a.lower);
    return finished(std::move(out));
}

auto levy_subordinate(const LevyModel& x, const LevyModel& clock) -> Result<LevyModel> {
    if (!vanishes(clock.gaussian)) {
        return refused();
    }
    if (!clock.drift) {
        return make_error<LevyModel>(MathError::not_implemented);
    }
    LevyModel out = pure_jump(substitute(clock.exponent, s(), x.exponent));
    out.gaussian = *clock.drift * x.gaussian;
    out.density_known = false;
    out.drift = std::nullopt;
    return finished(std::move(out));
}

auto levy_cumulant(const LevyModel& a, std::size_t n) -> Result<Expr> {
    return n >= 1 && n <= 12 ? exponent_derivative(a, n, number(0)) : make_error<Expr>(MathError::domain_error);
}

auto esscher_transform(const LevyModel& a, const Expr& theta) -> Result<LevyModel> {
    if (vanishes(theta)) {
        return a;
    }
    if (!clean(theta) || !inside(a, theta)) {
        return refused();
    }
    const Expr tilt = exp_of(theta * z());
    const Expr norm = substitute(a.exponent, s(), theta);
    LevyModel out = a;
    out.exponent = substitute(a.exponent, s(), s() + theta) - norm;
    std::ranges::for_each(out.atoms, [&](JumpAtom& atom) { atom.rate = atom.rate * exp_of(theta * atom.size); });
    out.positive = a.positive ? std::optional{*a.positive * tilt} : std::nullopt;
    out.negative = a.negative ? std::optional{*a.negative * tilt} : std::nullopt;
    out.drift = a.drift ? std::optional{*a.drift + a.gaussian * theta} : std::nullopt;
    // The integral of exp(theta z), from the exponent.
    out.intensity = a.intensity && a.drift
                        ? std::optional{*a.intensity + norm - theta * *a.drift - half() * a.gaussian * square(theta)}
                        : std::nullopt;
    out.lower = shifted(a.lower, theta);
    out.upper = shifted(a.upper, theta);
    return finished(std::move(out));
}

auto esscher_martingale_parameter(const LevyModel& a, double r) -> Result<double> {
    constexpr double kFar = 1e6;
    const auto end = [](const std::optional<Expr>& e, double unlimited) { return e ? value_of(*e) : std::optional{unlimited}; };
    const auto low = end(a.lower, -kFar);
    const auto high = end(a.upper, kFar);
    if (!std::isfinite(r) || !low || !high) {
        return make_error<double>(MathError::domain_error);
    }
    const auto excess = [&](double theta) -> std::optional<double> {
        const auto up = eval_double(a.exponent, "s", theta + 1.0);
        const auto here = eval_double(a.exponent, "s", theta);
        return up && here ? std::optional{*up - *here - r} : std::nullopt;
    };
    if (!eval_double(a.exponent, "s", std::clamp(0.0, *low, *high))) {
        return make_error<double>(MathError::domain_error);
    }
    if (!(*low < *high - 1.0)) {
        return make_error<double>(MathError::undefined_value);
    }
    double left = 0.0;
    double right = 0.0;
    // An inner point near 0, and from there steps towards the end where the root must be.
    const double width = *high - 1.0 - *low;
    const double inner = std::clamp(0.0, *low + 0.25 * std::min(width, 1.0), *high - 1.0 - 0.25 * std::min(width, 1.0));
    const auto start = excess(inner);
    if (!start) {
        return make_error<double>(MathError::undefined_value);
    }
    const bool upward = *start < 0.0;
    const double limit = upward ? *high - 1.0 : *low;
    double previous = inner;
    bool found = *start == 0.0;
    left = right = inner;
    // Doubling steps from `inner`, then halving the distance to a finite end.
    for (int i = 0; i < 80 && !found; ++i) {
        const double step = std::ldexp(1.0, i - 4);
        const double middle = 0.5 * (previous + limit);
        const double next = upward ? std::min(inner + step, middle) : std::max(inner - step, middle);
        const auto here = excess(next);
        if (!here) {
            break;  // overflow, or the end of the domain
        }
        if (next == previous) {
            break;
        }
        found = upward ? *here >= 0.0 : *here <= 0.0;
        left = std::min(previous, next);
        right = std::max(previous, next);
        previous = next;
    }
    if (!found) {
        return make_error<double>(MathError::undefined_value);
    }
    for (double middle = std::midpoint(left, right); left < middle && middle < right; middle = std::midpoint(left, right)) {
        const auto here = excess(middle);
        if (!here) {
            return make_error<double>(MathError::undefined_value);
        }
        (*here < 0.0 ? left : right) = middle;
    }
    return right;
}

auto jump_compensator(const LevyModel& a, const Expr& g) -> Result<Expr> {
    return exponential_terms(g, "z").and_then([&](const std::vector<PolynomialExponential>& terms) -> Result<Expr> {
        // The value at 0 and the slope there. What does not vanish at 0 needs nu(R) finite, and a slope the
        // integral of z.
        Expr at_zero = number(0);
        Expr slope = number(0);
        for (const auto& [c, n, k] : terms) {
            at_zero = n == 0 ? at_zero + c : at_zero;
            slope = n == 0 ? slope + c * k : n == 1 ? slope + c : slope;
        }
        std::vector<Expr> parts;
        if (!vanishes(at_zero)) {
            if (!a.intensity) {
                return make_error<Expr>(MathError::undefined_value);
            }
            parts.push_back(at_zero * *a.intensity);
        }
        const bool compensated = !a.drift;
        if (compensated && !vanishes(slope)) {
            return make_error<Expr>(MathError::undefined_value);
        }
        // With the slope 0, any constant may stand for the linear part of the exponent: the mean is at hand.
        const bool linear = std::ranges::any_of(terms, [](const PolynomialExponential& t) { return t.power < 2; });
        return (!linear ? Result<Expr>{number(0)} : compensated ? exponent_derivative(a, 1, number(0)) : Result<Expr>{*a.drift}).and_then([&](const auto& base) -> Result<Expr> {
            return try_for_each(terms, [&](const auto& entry) -> Result<void> {
                const auto& [c, n, k] = entry;
                return exponent_derivative(a, n, k).transform([&](const auto& d) {
                    const Expr continuous = n == 0   ? k * base + half() * a.gaussian * square(k)
                                            : n == 1 ? base + a.gaussian * k
                                            : n == 2 ? a.gaussian
                                                     : number(0);
                    parts.push_back(c * (d - continuous));
                });
            }).and_then([&]() -> Result<Expr> { return elementary_form(Expr::sum(std::move(parts))); });
        });
    });
}

// --- Stochastic exponentials -----------------------------------------------------------------

auto stochastic_exponential(const Expr& continuous, const Expr& bracket, std::span<const Expr> jumps) -> Result<Expr> {
    std::vector<Expr> factors{exp_of(continuous - half() * bracket)};
    for (const Expr& jump : jumps) {
        factors.push_back(number(1) + jump);
    }
    return elementary_form(Expr::product(std::move(factors)));
}

namespace {

// The process with the same continuous martingale, jumps of the sizes f(z), and the given drift.
template <class F>
auto with_jumps(const LevyModel& a, const Expr& change_of_drift, F f) -> Result<LevyModel> {
    if (!a.density_known || a.positive || a.negative || !a.drift) {
        return make_error<LevyModel>(MathError::not_implemented);
    }
    std::vector<JumpAtom> atoms = a.atoms;
    std::ranges::for_each(atoms, [&](JumpAtom& atom) { atom.size = f(atom.size); });
    return levy_jumps(std::move(atoms)).and_then([&](const LevyModel& jumps) {
        return levy_brownian(*a.drift + change_of_drift, a.gaussian).and_then([&](const LevyModel& smooth) {
            return levy_sum(smooth, jumps);
        });
    });
}

}  // namespace

auto log_of_stochastic_exponential(const LevyModel& x) -> Result<LevyModel> {
    if (std::ranges::any_of(x.atoms, [](const JumpAtom& atom) { return !may_be_positive(number(1) + atom.size); })) {
        return refused();
    }
    return with_jumps(x, -(half() * x.gaussian), [](const Expr& size) { return Expr::apply("ln", {number(1) + size}); });
}
auto stochastic_logarithm(const LevyModel& l) -> Result<LevyModel> {
    return with_jumps(l, half() * l.gaussian, [](const Expr& size) { return exp_of(size) - number(1); });
}

auto stochastic_exponential_growth(const LevyModel& x, std::size_t n) -> Result<Expr> {
    if (n > 12) {
        return make_error<Expr>(MathError::domain_error);
    }
    if (n == 0) {
        return number(0);
    }
    const Expr power = number(static_cast<std::int64_t>(n));
    return levy_cumulant(x, 1).and_then([&](const Expr& mean) {
        return jump_compensator(x, Expr::power(number(1) + z(), power) - number(1) - power * z()).and_then([&](const Expr& jumps) {
            return elementary_form(power * mean + half() * x.gaussian * power * (power - number(1)) + jumps);
        });
    });
}

// --- Equations -------------------------------------------------------------------------------

namespace {

auto check(const LevySde& sde) -> Result<void> {
    const bool good = !sde.variable.empty() && !sde.time.empty() && sde.variable != sde.time && sde.variable != "z" && sde.time != "z" &&
                      free_of(sde.drift, z()) && free_of(sde.noise, z());
    return good ? Result<void>{} : make_error<void>(MathError::domain_error);
}

}  // namespace

auto integro_differential_operator(const LevySde& sde, const Expr& f) -> Result<IntegroDifferential> {
    return check(sde).and_then([&] { return free_of(f, z()) ? differentiate(f, sde.variable) : make_error<Expr>(MathError::domain_error); })
        .and_then([&](const Expr& slope) {
            return differentiate(slope, sde.variable).and_then([&](const Expr& bend) {
                const Expr x = Expr::symbol(sde.variable);
                return elementary_form(sde.drift * slope + half() * square(sde.noise) * bend).and_then([&](const Expr& local) {
                    return simplify(substitute(f, x, x + sde.jump) - f - sde.jump * slope).transform([&](const Expr& integrand) {
                        return IntegroDifferential{.local = local, .integrand = integrand};
                    });
                });
            });
        });
}

auto levy_generator(const LevySde& sde, const Expr& f) -> Result<Expr> {
    return integro_differential_operator(sde, f).and_then([&](const IntegroDifferential& parts) {
        return jump_compensator(sde.driver, parts.integrand).and_then([&](const Expr& jumps) { return elementary_form(parts.local + jumps); });
    });
}

auto ito_levy_formula(const LevySde& sde, const Expr& f) -> Result<LevyDifferential> {
    return levy_generator(sde, f).and_then([&](const Expr& lf) {
        return differentiate(f, sde.time).and_then([&](const Expr& ft) {
            return differentiate(f, sde.variable).and_then([&](const Expr& slope) -> Result<LevyDifferential> {
                const Expr x = Expr::symbol(sde.variable);
                return zip_results(elementary_form(ft + lf), elementary_form(sde.noise * slope), elementary_form(substitute(f, x, x + sde.jump) - f)).and_then(unpacked([&](const auto& drift, const auto& noise, const auto& jump) -> Result<LevyDifferential> { return LevyDifferential{.drift = drift, .noise = noise, .jump = jump}; }));
            });
        });
    });
}

auto levy_feynman_kac_residual(const LevySde& sde, const Expr& u, const Expr& rate, const Expr& income) -> Result<Expr> {
    return levy_generator(sde, u).and_then([&](const Expr& lu) {
        return differentiate(u, sde.time).and_then([&](const Expr& ut) { return elementary_form(ut + lu - rate * u + income); });
    });
}

auto levy_girsanov(const LevySde& sde, const Expr& brownian, const Expr& tilt) -> Result<LevySde> {
    const Expr x = Expr::symbol(sde.variable);
    if (!check(sde) || !free_of(brownian, z()) || !clean(tilt) || !free_of(tilt, x) || !free_of(tilt, Expr::symbol(sde.time))) {
        return make_error<LevySde>(MathError::domain_error);
    }
    return esscher_transform(sde.driver, tilt).and_then([&](const LevyModel& driver) {
        return jump_compensator(sde.driver, sde.jump * (exp_of(tilt * z()) - number(1))).and_then([&](const Expr& moved) {
            return elementary_form(sde.drift + sde.noise * brownian + moved).transform([&](const Expr& drift) {
                LevySde out = sde;
                out.drift = drift;
                out.driver = driver;
                return out;
            });
        });
    });
}

}  // namespace nimblecas
