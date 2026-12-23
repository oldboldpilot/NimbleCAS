// Perturbed propagation, element rates, averaged elements and lifetime.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orbit_perturbations;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;
import nimblecas.odesolve;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite3(const Vec3& v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }
auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }
auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

using Values = std::span<const double>;

auto state_of(Values y) -> State { return {{y[0], y[1], y[2]}, {y[3], y[4], y[5]}}; }
auto flat(const State& s) -> std::array<double, 7> { return {s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2], 0.0}; }

auto valid(const State& s, double t0, double t1, double mu, const Acceleration& a, const Integration& how)
    -> bool {
    return finite3(s.r) && finite3(s.v) && finite(t0) && finite(t1) && positive(mu) && static_cast<bool>(a) &&
           how.tolerance >= 1e-14 && how.tolerance <= 1e-2 && positive(length(s.r));
}

auto options(const Integration& how, std::vector<double> scales) -> OdeOptions {
    for (double& s : scales) {
        s *= how.tolerance;
    }
    OdeOptions o;
    o.method = OdeMethod::dop853;
    o.relative = how.tolerance;
    o.absolute_by_component = std::move(scales);
    o.max_steps = how.max_steps;
    return o;
}

// The scales of the errors of a position and a velocity.
auto state_scales(const State& s, double mu) -> std::vector<double> {
    const double r = length(s.r);
    const double v = std::max(length(s.v), std::sqrt(mu / r));
    return {r, r, r, v, v, v, v * v};
}

// Kinetic and potential energy.
auto energies(const State& s, double mu) -> std::array<double, 2> { return {0.5 * dot(s.v, s.v), mu / length(s.r)}; }

// The end of a run, unless a passage close to the centre lost the energy and with it the orbit.
auto kept(const State& start, const Result<State>& end, double work, const OdeSolution& run, double mu,
          const Integration& how) -> Result<State> {
    return end.and_then([&](const State& s) -> Result<State> {
        const auto [kinetic, potential] = energies(start, mu);
        const auto [kinetic_after, potential_after] = energies(s, mu);
        const double lost = (kinetic_after - potential_after) - (kinetic - potential) - work;
        // An end near the centre has large energies that would hide the loss.
        const auto [smaller, larger] = std::minmax({kinetic + potential, kinetic_after + potential_after});
        const double allowed = std::max(1e-8, 100.0 * how.tolerance * static_cast<double>(run.statistics().steps));
        if (!(std::abs(lost) <= allowed * smaller + how.tolerance * larger)) {
            return make_error<State>(MathError::inexact);
        }
        return s;
    });
}

// y = r, v and the work of the disturbing acceleration.
auto cowell_rhs(double mu, const Acceleration& disturbing) -> OdeRhs {
    return [mu, &disturbing](double t, Values y, std::span<double> out) -> Result<void> {
        const State s = state_of(y);
        const double r = length(s.r);
        const auto extra = disturbing(t, s);
        if (!extra) {
            return std::unexpected(extra.error());
        }
        const double k = -mu / r / r / r;
        out[0] = s.v[0];
        out[1] = s.v[1];
        out[2] = s.v[2];
        out[3] = k * s.r[0] + (*extra)[0];
        out[4] = k * s.r[1] + (*extra)[1];
        out[5] = k * s.r[2] + (*extra)[2];
        out[6] = dot(s.v, *extra);
        return {};
    };
}

auto wrapped(const State& s) -> Result<State> {
    if (!finite3(s.r) || !finite3(s.v)) {
        return make_error<State>(MathError::overflow);
    }
    return s;
}

auto equinoctial_of(Values y) -> EquinoctialElements { return {y[0], y[1], y[2], y[3], y[4], y[5]}; }

}  // namespace

auto cowell(const State& state, double t0, double t1, double mu, const Acceleration& disturbing,
            const Integration& how) -> Result<State> {
    if (!valid(state, t0, t1, mu, disturbing, how)) {
        return make_error<State>(MathError::domain_error);
    }
    if (t0 == t1) {
        return state;
    }
    const auto y0 = flat(state);
    const auto run = solve_ivp(cowell_rhs(mu, disturbing), t0, y0, t1, options(how, state_scales(state, mu)));
    if (!run) {
        return make_error<State>(run.error());
    }
    const auto y = run->final_state();
    return kept(state, wrapped(state_of(y)), y[6], *run, mu, how);
}

auto encke(const State& state, double t0, double t1, double mu, const Acceleration& disturbing,
           const Integration& how) -> Result<State> {
    if (!valid(state, t0, t1, mu, disturbing, how)) {
        return make_error<State>(MathError::domain_error);
    }
    State now = state;
    double t = t0;
    std::size_t spent = 0;  // max_steps bounds the whole run, not each reference orbit
    while (t != t1) {
        const State base = now;
        const double epoch = t;
        const OdeRhs rhs = [&](double time, Values y, std::span<double> out) -> Result<void> {
            const auto reference = propagate(base, time - epoch, mu);
            if (!reference) {
                return std::unexpected(reference.error());
            }
            const Vec3 d{y[0], y[1], y[2]};
            const State truth{{reference->r[0] + d[0], reference->r[1] + d[1], reference->r[2] + d[2]},
                              {reference->v[0] + y[3], reference->v[1] + y[4], reference->v[2] + y[5]}};
            const auto extra = disturbing(time, truth);
            if (!extra) {
                return std::unexpected(extra.error());
            }
            // Battin's f(q) = (r / rho)^-3 - 1 form, rho the reference radius.
            const double r2 = dot(truth.r, truth.r);
            const Vec3 half{d[0] - 2.0 * truth.r[0], d[1] - 2.0 * truth.r[1], d[2] - 2.0 * truth.r[2]};
            const double q = dot(d, half) / r2;
            const double f = q * (3.0 + q * (3.0 + q)) / (1.0 + std::pow(1.0 + q, 1.5));
            const double rho = length(reference->r);
            const double k = -mu / rho / rho / rho;
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t rate = 3 + i;
                out[i] = y[rate];
                out[rate] = k * (d.at(i) + f * truth.r.at(i)) + (*extra).at(i);
            }
            return {};
        };
        auto scales = state_scales(base, mu);
        scales.pop_back();
        OdeOptions o = options(how, scales);
        o.max_steps = how.max_steps - spent;
        o.events.push_back({.g = [&](double time, Values y) -> Result<double> {
                                const auto reference = propagate(base, time - epoch, mu);
                                if (!reference) {
                                    return make_error<double>(reference.error());
                                }
                                return std::hypot(y[0], y[1], y[2]) - 0.01 * length(reference->r);
                            },
                            .direction = 1,
                            .terminal = true});
        const std::array<double, 6> zero{};
        const auto run = solve_ivp(rhs, epoch, zero, t1, o);
        if (!run) {
            return make_error<State>(run.error());
        }
        t = run->final_time();
        const auto reference = propagate(base, t - epoch, mu);
        if (!reference) {
            return reference;
        }
        const auto d = run->final_state();
        for (std::size_t i = 0; i < 3; ++i) {
            now.r.at(i) = reference->r.at(i) + d.at(i);
            const std::size_t rate = 3 + i;
            now.v.at(i) = reference->v.at(i) + d.at(rate);
        }
        if (run->stop_reason() == OdeStop::end_reached) {
            break;
        }
        spent += run->statistics().steps + run->statistics().rejected;
        if (spent >= how.max_steps) {
            return make_error<State>(MathError::not_converged);
        }
    }
    return wrapped(now);
}

// Walker, Ireland and Owens (1985).
auto gauss_rates(const EquinoctialElements& el, const Vec3& local, double mu)
    -> Result<EquinoctialElements> {
    const double cl = std::cos(el.l);
    const double sl = std::sin(el.l);
    const double w = 1.0 + el.f * cl + el.g * sl;
    if (!positive(mu) || !positive(el.p) || !finite(el.f) || !finite(el.g) || !finite(el.h) ||
        !finite(el.k) || !finite(el.l) || !finite3(local) || !(w > 0.0)) {
        return make_error<EquinoctialElements>(MathError::domain_error);
    }
    const double root = std::sqrt(el.p / mu);
    const double s2 = 1.0 + el.h * el.h + el.k * el.k;
    const double twist = el.h * sl - el.k * cl;
    const double radial = local[0];
    const double transverse = local[1];
    const double normal = local[2];
    EquinoctialElements d;
    d.p = 2.0 * el.p / w * root * transverse;
    d.f = root * (radial * sl + ((w + 1.0) * cl + el.f) * transverse / w - twist * el.g * normal / w);
    d.g = root * (-radial * cl + ((w + 1.0) * sl + el.g) * transverse / w + twist * el.f * normal / w);
    d.h = root * s2 * normal / (2.0 * w) * cl;
    d.k = root * s2 * normal / (2.0 * w) * sl;
    d.l = std::sqrt(mu * el.p) * (w / el.p) * (w / el.p) + root * twist * normal / w;
    if (!finite(d.p) || !finite(d.f) || !finite(d.g) || !finite(d.h) || !finite(d.k) || !finite(d.l)) {
        return make_error<EquinoctialElements>(MathError::overflow);
    }
    return d;
}

auto gauss_variation(const State& state, double t0, double t1, double mu, const Acceleration& disturbing,
                     const Integration& how) -> Result<State> {
    if (!valid(state, t0, t1, mu, disturbing, how)) {
        return make_error<State>(MathError::domain_error);
    }
    const auto start = equinoctial_from_state(state, mu);
    if (!start) {
        return make_error<State>(start.error());
    }
    if (t0 == t1) {
        return state;
    }
    const OdeRhs rhs = [mu, &disturbing](double t, Values y, std::span<double> out) -> Result<void> {
        const EquinoctialElements el = equinoctial_of(y);
        const auto s = state_from_equinoctial(el, mu);
        if (!s) {
            return std::unexpected(s.error());
        }
        const auto extra = disturbing(t, *s);
        if (!extra) {
            return std::unexpected(extra.error());
        }
        const auto local = local_components(*s, *extra);
        if (!local) {
            return std::unexpected(local.error());
        }
        const auto d = gauss_rates(el, *local, mu);
        if (!d) {
            return std::unexpected(d.error());
        }
        std::ranges::copy(std::array{d->p, d->f, d->g, d->h, d->k, d->l, dot(s->v, *extra)}, out.begin());
        return {};
    };
    const std::array<double, 7> y0{start->p, start->f, start->g, start->h, start->k, start->l, 0.0};
    // l grows with the revolutions; an absolute tolerance holds its error.
    OdeOptions o = options(how, {start->p, 1.0, 1.0, 1.0, 1.0, 1.0, mu / start->p});
    o.relative = 1e-15;
    const auto run = solve_ivp(rhs, t0, y0, t1, o);
    if (!run) {
        return make_error<State>(run.error());
    }
    const auto y = run->final_state();
    return kept(state, state_from_equinoctial(equinoctial_of(y), mu), y[6], *run, mu, how);
}

auto lagrange_rates(const KeplerElements& el, const KeplerElements& gradient, double mu)
    -> Result<KeplerElements> {
    const std::array values{gradient.a, gradient.e, gradient.i, gradient.raan, gradient.argp,
                            gradient.mean_anomaly};
    const double si = std::sin(el.i);
    if (!positive(mu) || !positive(el.a) || !(el.e > 0.0) || !(el.e < 1.0) || !finite(el.i) ||
        std::abs(si) < 1e-12 || !std::ranges::all_of(values, [](double x) { return std::isfinite(x); })) {
        return make_error<KeplerElements>(MathError::domain_error);
    }
    const double n = std::sqrt(mu / el.a) / el.a;
    const double b2 = (1.0 - el.e) * (1.0 + el.e);
    const double b = std::sqrt(b2);
    const double na = n * el.a;
    const double na2 = na * el.a;
    const double ci = std::cos(el.i);
    KeplerElements d;
    d.a = 2.0 / na * gradient.mean_anomaly;
    d.e = (b2 * gradient.mean_anomaly - b * gradient.argp) / (na2 * el.e);
    d.i = (ci * gradient.argp - gradient.raan) / (na2 * b * si);
    d.raan = gradient.i / (na2 * b * si);
    d.argp = b * gradient.e / (na2 * el.e) - ci * gradient.i / (na2 * b * si);
    d.mean_anomaly = n - b2 * gradient.e / (na2 * el.e) - 2.0 * gradient.a / na;
    if (!finite(d.a) || !finite(d.e) || !finite(d.i) || !finite(d.raan) || !finite(d.argp) ||
        !finite(d.mean_anomaly)) {
        return make_error<KeplerElements>(MathError::overflow);
    }
    return d;
}

auto averaged_elements(const State& state, double mu, const Acceleration& disturbing, int samples,
                       const Integration& how) -> Result<EquinoctialElements> {
    using Out = EquinoctialElements;
    if (!valid(state, 0.0, 0.0, mu, disturbing, how) || samples < 8 || samples > 4096) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto at_epoch = equinoctial_from_state(state, mu);
    if (!at_epoch) {
        return at_epoch;
    }
    const double a = at_epoch->p / (1.0 - at_epoch->f * at_epoch->f - at_epoch->g * at_epoch->g);
    if (!positive(a)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double n = std::sqrt(mu / a) / a;
    const double half = kPi / n;
    if (!positive(half)) {
        return make_error<Out>(MathError::overflow);
    }
    // The longitude of the mean anomaly, l - nu + M.
    const auto mean_longitude = [](const Out& el) -> Result<double> {
        const double e = std::hypot(el.f, el.g);
        const double perigee = std::atan2(el.g, el.f);
        return mean_from_true(std::remainder(el.l - perigee, kTwoPi), e).transform(
            [perigee](double m) { return perigee + m; });
    };
    const auto first = mean_longitude(*at_epoch);
    if (!first) {
        return make_error<Out>(first.error());
    }
    const auto rhs = cowell_rhs(mu, disturbing);
    const auto y0 = flat(state);
    const auto back = solve_ivp(rhs, 0.0, y0, -half, options(how, state_scales(state, mu)));
    const auto ahead = solve_ivp(rhs, 0.0, y0, half, options(how, state_scales(state, mu)));
    if (!back || !ahead) {
        return make_error<Out>(back ? ahead.error() : back.error());
    }
    Out sum{};
    double longitude = 0.0;
    for (int i = 0; i < samples; ++i) {
        const double t = half * ((2.0 * i + 1.0) / samples - 1.0);
        const auto y = (t < 0.0 ? *back : *ahead).at(t);
        if (!y) {
            return make_error<Out>(y.error());
        }
        const auto el = equinoctial_from_state(state_of(*y), mu);
        if (!el) {
            return el;
        }
        const auto m = mean_longitude(*el);
        if (!m) {
            return make_error<Out>(m.error());
        }
        sum.p += el->p;
        sum.f += el->f;
        sum.g += el->g;
        sum.h += el->h;
        sum.k += el->k;
        longitude += std::remainder(*m - n * t - *first, kTwoPi);
    }
    const double count = samples;
    return Out{sum.p / count, sum.f / count, sum.g / count, sum.h / count, sum.k / count,
               std::remainder(*first + longitude / count, kTwoPi)};
}

auto decay_rates(double a, double e, double mu, double ballistic, const Atmosphere& air)
    -> Result<DecayRates> {
    if (!positive(a) || !(e >= 0.0) || !(e < 1.0) || !positive(mu) || !finite(ballistic) || ballistic < 0.0 ||
        !positive(air.body_radius) || !positive(air.scale_height) || !(a * e <= 1000.0 * air.scale_height)) {
        return make_error<DecayRates>(MathError::domain_error);
    }
    // The trapezoidal rule converges geometrically on a period; the integrand has the width
    // sqrt(H / (a e)) in E.
    constexpr int kNodes = 512;
    DecayRates sum{};
    for (int k = 0; k < kNodes; ++k) {
        const double anomaly = kTwoPi * k / kNodes;
        const double c = std::cos(anomaly);
        const double weight = 1.0 - e * c;  // dM / dE
        const double r = a * weight;
        const auto density = air_density(air, r - air.body_radius);
        if (!density) {
            return make_error<DecayRates>(density.error());
        }
        const double v = std::sqrt(mu / a * (1.0 + e * c) / weight);
        const double cos_nu = (c - e) / weight;
        sum.a += *density * v * v * v * weight;
        sum.e += *density * v * (e + cos_nu) * weight;
    }
    // A circle stays one: the sum of e + cos nu vanishes only to rounding.
    const DecayRates out{-ballistic * a * a / mu * sum.a / kNodes, e == 0.0 ? 0.0 : -ballistic * sum.e / kNodes};
    if (!finite(out.a) || !finite(out.e)) {
        return make_error<DecayRates>(MathError::overflow);
    }
    return out;
}

auto orbital_lifetime(double a, double e, double mu, double ballistic, const Atmosphere& air,
                      double reentry_altitude, double max_time) -> Result<double> {
    if (!finite(reentry_altitude) || !positive(max_time) || !positive(a) || !(e >= 0.0) || !(e < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto first = decay_rates(a, e, mu, ballistic, air);
    if (!first) {
        return make_error<double>(first.error());
    }
    const double floor = air.body_radius + reentry_altitude;
    if (a * (1.0 - e) <= floor) {
        return 0.0;
    }
    const OdeRhs rhs = [&](double, Values y, std::span<double> out) -> Result<void> {
        const auto d = decay_rates(y[0], std::clamp(y[1], 0.0, 0.999999), mu, ballistic, air);
        if (!d) {
            return std::unexpected(d.error());
        }
        out[0] = d->a;
        out[1] = y[1] <= 0.0 ? 0.0 : d->e;
        return {};
    };
    OdeOptions o;
    o.method = OdeMethod::dop853;
    o.relative = 1e-9;
    o.max_steps = 20'000;
    o.absolute_by_component = {a * 1e-12, 1e-12};
    o.events.push_back({.g = [floor](double, Values y) -> Result<double> {
                            return y[0] * (1.0 - std::max(y[1], 0.0)) - floor;
                        },
                        .direction = -1,
                        .terminal = true});
    const std::array<double, 2> y0{a, e};
    const auto run = solve_ivp(rhs, 0.0, y0, max_time, o);
    if (!run) {
        return make_error<double>(run.error());
    }
    if (run->stop_reason() != OdeStop::terminal_event) {
        return make_error<double>(MathError::not_converged);
    }
    return run->final_time();
}

}  // namespace nimblecas::astro
