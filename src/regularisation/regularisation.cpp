// Implementation of nimblecas.regularisation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.regularisation;

import std;
import nimblecas.core;
import nimblecas.odesolve;

namespace nimblecas::astro {

namespace {

using Four = std::array<double, 4>;

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto usable(const State& s) -> bool { return all_finite(s.r) && all_finite(s.v); }
auto square(const Four& u) -> double { return u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3]; }

// L(u) v and its transpose, the KS matrix.
auto times(const Four& u, const Four& v) -> Four {
    return {u[0] * v[0] - u[1] * v[1] - u[2] * v[2] + u[3] * v[3],
            u[1] * v[0] + u[0] * v[1] - u[3] * v[2] - u[2] * v[3],
            u[2] * v[0] + u[3] * v[1] + u[0] * v[2] + u[1] * v[3],
            u[3] * v[0] - u[2] * v[1] + u[1] * v[2] - u[0] * v[3]};
}
auto transposed_times(const Four& u, const Four& v) -> Four {
    return {u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3],
            -u[1] * v[0] + u[0] * v[1] + u[3] * v[2] - u[2] * v[3],
            -u[2] * v[0] - u[3] * v[1] + u[0] * v[2] + u[1] * v[3],
            u[3] * v[0] - u[2] * v[1] + u[1] * v[2] - u[0] * v[3]};
}

auto state_of(const Four& u, const Four& w) -> State {
    const double r = square(u);
    const Four x = times(u, u);
    const Four v = times(u, w);
    return {{x[0], x[1], x[2]}, {2.0 * v[0] / r, 2.0 * v[1] / r, 2.0 * v[2] / r}};
}

// Integrates in s until y[clock], which increases with s, reaches the time t.
auto until_time(const OdeRhs& f, std::span<const double> y0, std::size_t clock, double t,
                std::size_t max_steps) -> Result<OdeSolution> {
    OdeOptions o;
    o.method = OdeMethod::dop853;
    o.relative = 1e-13;
    o.absolute = 1e-13;
    o.max_steps = max_steps;
    o.events = {{.g = [clock, t](double, std::span<const double> y) -> Result<double> { return y[clock] - t; },
                 .terminal = true}};
    // Far beyond any s the step budget can reach.
    return solve_ivp(f, 0.0, y0, std::copysign(1e100, t), o)
        .and_then([](const OdeSolution& run) -> Result<OdeSolution> {
            if (run.stop_reason() != OdeStop::terminal_event) {
                return make_error<OdeSolution>(MathError::not_converged);
            }
            return run;
        });
}

auto finished(const OdeSolution& run, const State& state) -> Result<RegularisedResult> {
    if (!usable(state)) {
        return make_error<RegularisedResult>(MathError::overflow);
    }
    return RegularisedResult{state, run.final_time(), run.statistics().steps};
}

// Units of length and time, powers of two, in which the start is at a distance near 1 and mu near 1, so
// that the integrator's absolute tolerance fits.
struct Units {
    double length = 1.0;
    double time = 1.0;
};
auto units_of(const State& state, double mu) -> Units {
    const double r = std::hypot(state.r[0], state.r[1], state.r[2]);
    const double length = std::exp2(std::round(std::log2(r)));
    return {length, std::exp2(std::round(1.5 * std::log2(length) - 0.5 * std::log2(mu)))};
}
auto scaled(const State& state, double length, double speed) -> State {
    return {{state.r[0] * length, state.r[1] * length, state.r[2] * length},
            {state.v[0] * speed, state.v[1] * speed, state.v[2] * speed}};
}

// `solve(state, t, mu, disturbing)` in those units; there dt = r^alpha ds.
template <typename Solve>
auto in_units(const State& state, double t, double mu, double alpha, const Acceleration& disturbing, Solve solve)
    -> Result<RegularisedResult> {
    using Out = RegularisedResult;
    const auto [length, time] = units_of(state, mu);
    const double speed = length / time;
    const double strength = mu / length * (time / length) * (time / length);
    const State start = scaled(state, 1.0 / length, 1.0 / speed);
    if (!usable(start) || !std::isnormal(length) || !std::isnormal(time) || !std::isnormal(speed) ||
        !std::isnormal(strength) || !std::isfinite(t / time)) {
        return make_error<Out>(MathError::overflow);
    }
    Acceleration push;
    if (disturbing) {
        push = [&disturbing, length, time, speed](double at, const State& s) -> Result<Vec3> {
            return disturbing(at * time, scaled(s, length, speed)).transform([&](const Vec3& a) {
                const double unit = time / speed;
                return Vec3{a[0] * unit, a[1] * unit, a[2] * unit};
            });
        };
    }
    const auto run = [&]() -> Result<Out> {
        // Below the resolution of the end of the integration a Taylor step is exact to rounding.
        const double end = t / time;
        const double fast = std::hypot(start.v[0], start.v[1], start.v[2]);
        if (!(std::abs(end) * std::max(1.0, fast) < 1e-8)) {
            return solve(start, end, strength, push);
        }
        const double r = std::hypot(start.r[0], start.r[1], start.r[2]);
        return (push ? push(0.0, start) : Result<Vec3>{Vec3{}}).transform([&](const Vec3& extra) {
            Out out{start, end / std::pow(r, alpha), 1};
            for (std::size_t i = 0; i < 3; ++i) {
                const double a = extra.at(i) - strength * start.r.at(i) / (r * r * r);
                out.state.r.at(i) += end * (start.v.at(i) + 0.5 * end * a);
                out.state.v.at(i) += end * a;
            }
            return out;
        });
    };
    return run().and_then([&](Out out) -> Result<Out> {
        out.state = scaled(out.state, length, speed);
        out.fictitious_time *= time / std::pow(length, alpha);
        if (!usable(out.state) || !std::isfinite(out.fictitious_time)) {
            return make_error<Out>(MathError::overflow);
        }
        return out;
    });
}

auto solve_ks(const State& state, double t, double mu, const Acceleration& disturbing, std::size_t max_steps)
    -> Result<RegularisedResult> {
    using Out = RegularisedResult;
    return ks_from_state(state).and_then([&](const KsState& start) -> Result<Out> {
        const double r = square(start.u);
        const double energy =
            0.5 * (state.v[0] * state.v[0] + state.v[1] * state.v[1] + state.v[2] * state.v[2]) - mu / r;
        // y = u, w, energy, time. u'' = (h/2) u + (r/2) L^T F, h' = 2 w . L^T F, t' = r.
        const std::array<double, 10> y0{start.u[0], start.u[1], start.u[2], start.u[3], start.w[0],
                                        start.w[1], start.w[2], start.w[3], energy,     0.0};
        const OdeRhs f = [&disturbing](double, std::span<const double> y,
                                       std::span<double> d) -> Result<void> {
            const Four u{y[0], y[1], y[2], y[3]};
            const Four w{y[4], y[5], y[6], y[7]};
            const double h = y[8];
            const double distance = square(u);
            const auto push = disturbing && distance > 0.0 ? disturbing(y[9], state_of(u, w)) : Result<Vec3>{Vec3{}};
            return push.transform([&](const Vec3& a) {
                const Four g = transposed_times(u, {a[0], a[1], a[2], 0.0});
                double power = 0.0;
                for (std::size_t i = 0; i < 4; ++i) {
                    const std::size_t rate = 4 + i;
                    d[i] = w.at(i);
                    d[rate] = 0.5 * h * u.at(i) + 0.5 * distance * g.at(i);
                    power += w.at(i) * g.at(i);
                }
                d[8] = 2.0 * power;
                d[9] = distance;
            });
        };
        return until_time(f, y0, 9, t, max_steps).and_then([](const OdeSolution& run) -> Result<Out> {
            const auto y = run.final_state();
            const Four u{y[0], y[1], y[2], y[3]};
            const Four w{y[4], y[5], y[6], y[7]};
            if (!(square(u) > 0.0)) {
                return make_error<Out>(MathError::domain_error);
            }
            return finished(run, state_of(u, w));
        });
    });
}

auto solve_sundman(const State& state, double t, double mu, double alpha, const Acceleration& disturbing,
                   std::size_t max_steps) -> Result<RegularisedResult> {
    using Out = RegularisedResult;
    // y = r, v, time, work of the disturbing acceleration.
    const std::array<double, 8> y0{state.r[0], state.r[1], state.r[2], state.v[0], state.v[1], state.v[2], 0.0, 0.0};
    const OdeRhs f = [&](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        const State at{{y[0], y[1], y[2]}, {y[3], y[4], y[5]}};
        const double distance = std::hypot(y[0], y[1], y[2]);
        if (!(distance > 0.0)) {
            return make_error<void>(MathError::domain_error);
        }
        const auto push = disturbing ? disturbing(y[6], at) : Result<Vec3>{Vec3{}};
        return push.transform([&](const Vec3& a) {
            const double scale = std::pow(distance, alpha);
            const double k = mu / (distance * distance * distance);
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t rate = 3 + i;
                d[i] = scale * at.v.at(i);
                d[rate] = scale * (a.at(i) - k * at.r.at(i));
            }
            d[6] = scale;
            d[7] = scale * (at.v[0] * a[0] + at.v[1] * a[1] + at.v[2] * a[2]);
        });
    };
    return until_time(f, y0, 6, t, max_steps).and_then([&](const OdeSolution& run) -> Result<Out> {
        const auto y = run.final_state();
        const State end{{y[0], y[1], y[2]}, {y[3], y[4], y[5]}};
        const auto energies = [mu](const State& s) {
            return std::array{0.5 * (s.v[0] * s.v[0] + s.v[1] * s.v[1] + s.v[2] * s.v[2]),
                              mu / std::hypot(s.r[0], s.r[1], s.r[2])};
        };
        const auto before = energies(state);
        const auto after = energies(end);
        // Steps close to the centre lose the energy, and with it the orbit.
        const double lost = (after[0] - after[1]) - (before[0] - before[1]) - y[7];
        // An end near the centre has large energies that would hide the loss.
        const auto [smaller, larger] = std::minmax({before[0] + before[1], after[0] + after[1]});
        if (!(std::abs(lost) <= 1e-8 * smaller + 1e-13 * larger)) {
            return make_error<Out>(MathError::inexact);
        }
        return finished(run, end);
    });
}

}  // namespace

auto ks_from_state(const State& state) -> Result<KsState> {
    const Vec3& x = state.r;
    const double r = std::hypot(x[0], x[1], x[2]);
    if (!usable(state) || !(r > 0.0)) {
        return make_error<KsState>(MathError::domain_error);
    }
    KsState out;
    if (x[0] >= 0.0) {
        out.u[0] = std::sqrt(0.5 * r + 0.5 * x[0]);
        out.u[1] = 0.5 * x[1] / out.u[0];
        out.u[2] = 0.5 * x[2] / out.u[0];
    } else {
        out.u[1] = std::sqrt(0.5 * r - 0.5 * x[0]);
        out.u[0] = 0.5 * x[1] / out.u[1];
        out.u[3] = 0.5 * x[2] / out.u[1];
    }
    const Four lifted = transposed_times(out.u, {state.v[0], state.v[1], state.v[2], 0.0});
    for (std::size_t i = 0; i < 4; ++i) {
        out.w.at(i) = 0.5 * lifted.at(i);
    }
    if (!all_finite(out.u) || !all_finite(out.w)) {
        return make_error<KsState>(MathError::overflow);
    }
    return out;
}

auto ks_to_state(const KsState& ks) -> Result<State> {
    if (!all_finite(ks.u) || !all_finite(ks.w) || !(square(ks.u) > 0.0)) {
        return make_error<State>(MathError::domain_error);
    }
    const State out = state_of(ks.u, ks.w);
    if (!usable(out)) {
        return make_error<State>(MathError::overflow);
    }
    return out;
}

auto levi_civita_from_state(const State& state) -> Result<LeviCivitaState> {
    if (state.r[2] != 0.0 || state.v[2] != 0.0) {
        return make_error<LeviCivitaState>(MathError::domain_error);
    }
    return ks_from_state(state).transform(
        [](const KsState& k) { return LeviCivitaState{{k.u[0], k.u[1]}, {k.w[0], k.w[1]}}; });
}

auto levi_civita_to_state(const LeviCivitaState& lc) -> Result<State> {
    return ks_to_state({{lc.u[0], lc.u[1], 0.0, 0.0}, {lc.w[0], lc.w[1], 0.0, 0.0}});
}

auto propagate_ks(const State& state, double t, double mu, const Acceleration& disturbing, std::size_t max_steps)
    -> Result<RegularisedResult> {
    using Out = RegularisedResult;
    if (!(mu > 0.0) || !std::isfinite(mu) || !std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (!usable(state) || state.r == Vec3{}) {
        return make_error<Out>(MathError::domain_error);
    }
    if (t == 0.0) {
        return Out{state, 0.0, 0};
    }
    return in_units(state, t, mu, 1.0, disturbing,
                    [max_steps](const State& s, double end, double strength, const Acceleration& push) {
                        return solve_ks(s, end, strength, push, max_steps);
                    });
}

auto propagate_sundman(const State& state, double t, double mu, double alpha, const Acceleration& disturbing,
                       std::size_t max_steps) -> Result<RegularisedResult> {
    using Out = RegularisedResult;
    const double r = std::hypot(state.r[0], state.r[1], state.r[2]);
    if (!usable(state) || !(r > 0.0) || !(mu > 0.0) || !std::isfinite(mu) || !std::isfinite(t) ||
        !(alpha >= 0.0 && alpha <= 2.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (t == 0.0) {
        return Out{state, 0.0, 0};
    }
    return in_units(state, t, mu, alpha, disturbing,
                    [alpha, max_steps](const State& s, double end, double strength, const Acceleration& push) {
                        return solve_sundman(s, end, strength, alpha, push, max_steps);
                    });
}

}  // namespace nimblecas::astro
