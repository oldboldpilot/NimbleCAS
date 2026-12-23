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
    return ks_from_state(state).and_then([&](const KsState& start) -> Result<Out> {
        if (t == 0.0) {
            return Out{state, 0.0, 0};
        }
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
    const std::array<double, 7> y0{state.r[0], state.r[1], state.r[2], state.v[0], state.v[1], state.v[2], 0.0};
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
        });
    };
    return until_time(f, y0, 6, t, max_steps).and_then([](const OdeSolution& run) {
        const auto y = run.final_state();
        return finished(run, {{y[0], y[1], y[2]}, {y[3], y[4], y[5]}});
    });
}

}  // namespace nimblecas::astro
