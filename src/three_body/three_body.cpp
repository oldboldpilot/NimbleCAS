// The restricted three-body problem, N bodies and Hill's problem.
// @author Olumuyiwa Oluwasanmi

module nimblecas.three_body;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;
import nimblecas.odesolve;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite3(const Vec3& v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }
auto finite_state(const State& s) -> bool { return finite3(s.r) && finite3(s.v); }
auto valid_mu(double mu) -> bool { return mu > 0.0 && mu <= 0.5; }

using Values = std::span<const double>;

struct Distances {
    double x1, x2, r1, r2;
};
auto distances(const Vec3& r, double mu) -> Distances {
    const double x1 = r[0] + mu;
    const double x2 = r[0] - 1.0 + mu;
    return {x1, x2, std::hypot(x1, r[1], r[2]), std::hypot(x2, r[1], r[2])};
}

auto twice_omega(const Vec3& r, double mu) -> double {
    const Distances d = distances(r, mu);
    return r[0] * r[0] + r[1] * r[1] + 2.0 * (1.0 - mu) / d.r1 + 2.0 * mu / d.r2 + mu * (1.0 - mu);
}

// y holds position and velocity, then optionally the 6 by 6 transition matrix by rows.
auto rhs(double mu) -> OdeRhs {
    return [mu](double, Values y, std::span<double> out) -> Result<void> {
        const Vec3 r{y[0], y[1], y[2]};
        const Distances d = distances(r, mu);
        if (!(d.r1 > 1e-9) || !(d.r2 > 1e-9)) {
            return make_error<void>(MathError::domain_error);
        }
        const double k1 = (1.0 - mu) / (d.r1 * d.r1 * d.r1);
        const double k2 = mu / (d.r2 * d.r2 * d.r2);
        out[0] = y[3];
        out[1] = y[4];
        out[2] = y[5];
        out[3] = 2.0 * y[4] + r[0] - k1 * d.x1 - k2 * d.x2;
        out[4] = -2.0 * y[3] + r[1] - (k1 + k2) * r[1];
        out[5] = -(k1 + k2) * r[2];
        if (y.size() == 6) {
            return {};
        }
        // The second derivatives of Omega.
        const double q1 = 3.0 * k1 / (d.r1 * d.r1);
        const double q2 = 3.0 * k2 / (d.r2 * d.r2);
        Matrix3 g{};
        const std::array<double, 3> a1{d.x1, r[1], r[2]};
        const std::array<double, 3> a2{d.x2, r[1], r[2]};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                g.at(i).at(j) = q1 * a1.at(i) * a1.at(j) + q2 * a2.at(i) * a2.at(j);
            }
            g.at(i).at(i) -= k1 + k2;
        }
        g[0][0] += 1.0;
        g[1][1] += 1.0;
        const auto phi = y.subspan(6);
        const auto dphi = out.subspan(6);
        for (std::size_t j = 0; j < 6; ++j) {
            const auto entry = [&](std::size_t i) {
                const std::size_t at = 6 * i + j;
                return phi[at];
            };
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t top = 6 * i + j;
                const std::size_t bottom = 18 + top;
                dphi[top] = entry(3 + i);
                double sum = g.at(i)[0] * entry(0) + g.at(i)[1] * entry(1) + g.at(i)[2] * entry(2);
                if (i == 0) {
                    sum += 2.0 * entry(4);
                } else if (i == 1) {
                    sum -= 2.0 * entry(3);
                }
                dphi[bottom] = sum;
            }
        }
        return {};
    };
}

auto options(std::size_t max_steps = 20'000) -> OdeOptions {
    OdeOptions o;
    o.method = OdeMethod::dop853;
    o.relative = 1e-13;
    o.absolute = 1e-13;
    o.max_steps = max_steps;
    o.continuous = false;  // only ends of flights are read
    return o;
}

auto state_of(Values y) -> State { return {{y[0], y[1], y[2]}, {y[3], y[4], y[5]}}; }

auto augmented(const State& s) -> std::vector<double> {
    std::vector<double> y{s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2]};
    y.resize(42, 0.0);
    for (std::size_t i = 0; i < 6; ++i) {
        const std::size_t diagonal = 6 + 7 * i;
        y.at(diagonal) = 1.0;
    }
    return y;
}

auto matrix_of(Values y) -> Matrix6 {
    Matrix6 m{};
    std::size_t at = 6;
    for (auto& row : m) {
        for (double& entry : row) {
            entry = y[at++];
        }
    }
    return m;
}

auto derivative(const State& s, double mu) -> Result<std::array<double, 6>> {
    std::array<double, 6> out{};
    const std::array<double, 6> y{s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2]};
    return rhs(mu)(0.0, y, out).transform([&] { return out; });
}

// The state at time t of a six-component system.
auto advance(const OdeRhs& f, const State& state, double t, std::size_t max_steps = 20'000) -> Result<State> {
    const std::array<double, 6> y{state.r[0], state.r[1], state.r[2], state.v[0], state.v[1], state.v[2]};
    return solve_ivp(f, 0.0, y, t, options(max_steps)).and_then([](const OdeSolution& run) -> Result<State> {
        const State out = state_of(run.final_state());
        if (!finite_state(out)) {
            return make_error<State>(MathError::overflow);
        }
        return out;
    });
}

// The first return to the plane y = 0, with the transition matrix.
struct Crossing {
    double time;
    State state;
    Matrix6 transition;
};

auto half_orbit(const State& start, double mu) -> Result<Crossing> {
    OdeOptions o = options();
    o.max_steps = 4000;  // a half orbit that needs more is grazing a primary
    const int direction = start.v[1] > 0.0 ? -1 : 1;
    o.events.push_back({.g = [](double, Values y) -> Result<double> { return y[1]; },
                        .direction = direction,
                        .terminal = true,
                        .samples = 2,
                        .dips = false});  // a step is a small part of a half orbit
    return solve_ivp(rhs(mu), 0.0, augmented(start), 20.0, o).and_then([](const OdeSolution& run) -> Result<Crossing> {
        if (run.stop_reason() != OdeStop::terminal_event || !(run.final_time() > 1e-3)) {
            return make_error<Crossing>(MathError::not_converged);
        }
        const auto y = run.final_state();
        return Crossing{run.final_time(), state_of(y), matrix_of(y)};
    });
}

auto stability_of(PeriodicOrbit& o) -> void {
    double first = 0.0;
    double second = 0.0;
    for (std::size_t i = 0; i < 6; ++i) {
        first += o.monodromy.at(i).at(i);
        for (std::size_t k = 0; k < 6; ++k) {
            second += o.monodromy.at(i).at(k) * o.monodromy.at(k).at(i);
        }
    }
    // x = lambda + 1/lambda of the two nontrivial pairs: x1 + x2 = tr M - 2, x1^2 + x2^2 = tr M^2 + 2.
    const double sum = first - 2.0;
    const double product = 0.5 * (sum * sum - (second + 2.0));
    const double disc = sum * sum - 4.0 * product;
    if (disc >= 0.0) {
        const double large = 0.5 * (sum + std::copysign(std::sqrt(disc), sum));
        const double small = large != 0.0 ? product / large : 0.0;
        o.stability = {0.5 * large, 0.5 * small};
        o.stability_imaginary = 0.0;
    } else {
        o.stability = {0.25 * sum, 0.25 * sum};
        o.stability_imaginary = 0.25 * std::sqrt(-disc);
    }
}

struct Linear {
    double x;      // of the point
    double c2;     // the potential coefficient
    double omega;  // in-plane frequency
    double kappa;  // ratio of the y to the x amplitude
    double nu;     // out-of-plane frequency
};

auto collinear(double mu, int point) -> std::optional<double> {
    if (!valid_mu(mu) || point < 1 || point > 3) {
        return std::nullopt;
    }
    // d Omega / dx on the axis, increasing in each of the three intervals.
    const auto slope = [mu](double x) {
        const double a = x + mu;
        const double b = x - 1.0 + mu;
        return x - (1.0 - mu) * a / std::abs(a * a * a) - mu * b / std::abs(b * b * b);
    };
    double lo = -mu;
    double hi = 1.0 - mu;
    if (point == 2) {
        lo = 1.0 - mu;
        hi = 3.0;
    } else if (point == 3) {
        lo = -3.0;
        hi = -mu;
    }
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) {
            break;
        }
        (slope(mid) < 0.0 ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

auto linear_at(double mu, int point) -> std::optional<Linear> {
    const auto x = collinear(mu, point);
    if (!x) {
        return std::nullopt;
    }
    const double a = std::abs(*x + mu);
    const double b = std::abs(*x - 1.0 + mu);
    const double c2 = (1.0 - mu) / (a * a * a) + mu / (b * b * b);
    const double omega2 = 0.5 * (2.0 - c2 + std::sqrt(9.0 * c2 * c2 - 8.0 * c2));
    const double omega = std::sqrt(omega2);
    if (!finite(omega) || !(omega > 0.0)) {
        return std::nullopt;
    }
    return Linear{*x, c2, omega, (omega2 + 1.0 + 2.0 * c2) / (2.0 * omega), std::sqrt(c2)};
}

// Half the trace of the out-of-plane block of a planar orbit's monodromy matrix.
auto vertical_index(const PeriodicOrbit& o) -> double { return 0.5 * (o.monodromy[2][2] + o.monodromy[5][5]); }

}  // namespace

auto libration_points(double mu) -> Result<std::array<Vec3, 5>> {
    using Out = std::array<Vec3, 5>;
    if (!valid_mu(mu)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double half = std::sqrt(3.0) / 2.0;
    return Out{Vec3{*collinear(mu, 1), 0.0, 0.0}, Vec3{*collinear(mu, 2), 0.0, 0.0},
               Vec3{*collinear(mu, 3), 0.0, 0.0}, Vec3{0.5 - mu, half, 0.0}, Vec3{0.5 - mu, -half, 0.0}};
}

auto jacobi_constant(const State& state, double mu) -> Result<double> {
    const Distances d = distances(state.r, mu);
    if (!valid_mu(mu) || !finite_state(state) || !(d.r1 > 0.0) || !(d.r2 > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double out = twice_omega(state.r, mu) -
                       (state.v[0] * state.v[0] + state.v[1] * state.v[1] + state.v[2] * state.v[2]);
    if (!finite(out)) {
        return make_error<double>(MathError::overflow);
    }
    return out;
}

namespace {

// `end`, unless its integral differs from that of the start: a passage close to a primary lost the orbit.
// `size` gives the sum of the magnitudes of the terms; large ones at one end would hide the loss.
auto kept(const State& start, const State& end, auto&& integral, auto&& size) -> Result<State> {
    const auto before = integral(start);
    const auto after = integral(end);
    if (!before || !after) {
        return make_error<State>(!before ? before.error() : after.error());
    }
    const auto [smaller, larger] = std::minmax({size(start), size(end)});
    if (!(std::abs(*after - *before) <= 1e-9 * smaller + 1e-13 * larger)) {
        return make_error<State>(MathError::inexact);
    }
    return end;
}
auto kept_restricted(const State& start, const State& end, double mu) -> Result<State> {
    return kept(start, end, [mu](const State& s) { return jacobi_constant(s, mu); },
                [mu](const State& s) {
                    return twice_omega(s.r, mu) + s.v[0] * s.v[0] + s.v[1] * s.v[1] + s.v[2] * s.v[2];
                });
}

}  // namespace

auto cr3bp_propagate(const State& state, double t, double mu, std::size_t max_steps) -> Result<State> {
    if (!valid_mu(mu) || !finite_state(state) || !finite(t)) {
        return make_error<State>(MathError::domain_error);
    }
    if (t == 0.0) {
        return state;
    }
    return advance(rhs(mu), state, t, max_steps).and_then([&](const State& end) {
        return kept_restricted(state, end, mu);
    });
}

auto cr3bp_transition(const State& state, double t, double mu, std::size_t max_steps) -> Result<Propagation> {
    if (!valid_mu(mu) || !finite_state(state) || !finite(t)) {
        return make_error<Propagation>(MathError::domain_error);
    }
    const auto y0 = augmented(state);
    if (t == 0.0) {
        return Propagation{state, matrix_of(y0)};
    }
    return solve_ivp(rhs(mu), 0.0, y0, t, options(max_steps)).and_then([&](const OdeSolution& run) -> Result<Propagation> {
        const auto y = run.final_state();
        if (!std::ranges::all_of(y, [](double v) { return std::isfinite(v); })) {
            return make_error<Propagation>(MathError::overflow);
        }
        return kept_restricted(state, state_of(y), mu).transform([&](const State& end) {
            return Propagation{end, matrix_of(y)};
        });
    });
}

auto zero_velocity_curve(double mu, double jacobi, double extent, int cells) -> Result<std::vector<Segment>> {
    using Out = std::vector<Segment>;
    if (!valid_mu(mu) || !finite(jacobi) || !(extent > 0.0) || !(extent <= 1e6) || cells < 2 || cells > 2000) {
        return make_error<Out>(MathError::domain_error);
    }
    const double h = 2.0 * extent / cells;
    const auto value = [&](double x, double y) { return twice_omega({x, y, 0.0}, mu) - jacobi; };
    const auto row = [&](int j) {
        std::vector<double> out;
        out.reserve(static_cast<std::size_t>(cells) + 1);
        for (int i = 0; i <= cells; ++i) {
            out.push_back(value(-extent + i * h, -extent + j * h));
        }
        return out;
    };
    Out segments;
    std::vector<double> below = row(0);
    for (int j = 0; j < cells; ++j) {
        std::vector<double> above = row(j + 1);
        for (std::size_t i = 0; i < static_cast<std::size_t>(cells); ++i) {
            const std::size_t next = i + 1;
            const double x = -extent + static_cast<double>(i) * h;
            const double y = -extent + j * h;
            // Corners anticlockwise from the lower left, and the crossings of the sides.
            const std::array<double, 4> v{below.at(i), below.at(next), above.at(next), above.at(i)};
            const std::array<std::array<double, 2>, 4> p{{{x, y}, {x + h, y}, {x + h, y + h}, {x, y + h}}};
            std::vector<std::array<double, 2>> cut;
            for (std::size_t k = 0; k < 4; ++k) {
                const std::size_t after = (k + 1) % 4;
                const double a = v.at(k);
                const double b = v.at(after);
                if (std::signbit(a) != std::signbit(b)) {
                    // At a primary the value is infinite and the crossing is at the other end.
                    const double s = !finite(a) ? 1.0 : !finite(b) ? 0.0 : a / (a - b);
                    cut.push_back({p.at(k)[0] + s * (p.at(after)[0] - p.at(k)[0]),
                                   p.at(k)[1] + s * (p.at(after)[1] - p.at(k)[1])});
                }
            }
            for (std::size_t k = 1; k < cut.size(); k += 2) {
                const std::size_t previous = k - 1;
                segments.push_back({cut.at(previous), cut.at(k)});
            }
        }
        below = std::move(above);
    }
    return segments;
}

namespace {

// The orbit of a start that closes, with its monodromy matrix.
auto orbit_at(const State& s, double period, double mu) -> Result<PeriodicOrbit> {
    return cr3bp_transition(s, period, mu).and_then([&](const Propagation& whole) {
        return jacobi_constant(s, mu).transform([&](double jacobi) {
            PeriodicOrbit orbit{.state = s, .period = period, .jacobi = jacobi, .monodromy = whole.transition};
            stability_of(orbit);
            return orbit;
        });
    });
}

// One Newton step on (x0 or z0, vy0) from the velocities left at the crossing.
auto corrected(const State& s, const Crossing& half, double mu, Held held) -> Result<State> {
    const auto none = make_error<State>(MathError::not_converged);
    if (half.state.v[1] == 0.0) {
        return none;
    }
    return derivative(half.state, mu).and_then([&](const std::array<double, 6>& rate) -> Result<State> {
        // d(miss) / d(start), the change of the crossing time taken out.
        const Matrix6& phi = half.transition;
        const auto partial = [&](std::size_t of, std::size_t by) {
            return phi.at(of).at(by) - rate.at(of) / half.state.v[1] * phi.at(1).at(by);
        };
        const double miss_x = half.state.v[0];
        const double miss_z = half.state.v[2];
        const std::size_t free = held == Held::x ? 2 : 0;
        double step_position = 0.0;
        double step_speed = 0.0;
        if (s.r[2] == 0.0) {
            step_speed = -miss_x / partial(3, 4);
        } else {
            const double a = partial(3, free);
            const double b = partial(3, 4);
            const double c = partial(5, free);
            const double d = partial(5, 4);
            const double det = a * d - b * c;
            step_position = (-miss_x * d + miss_z * b) / det;
            step_speed = (-miss_z * a + miss_x * c) / det;
        }
        if (!finite(step_position) || !finite(step_speed)) {
            return none;
        }
        const double largest = std::max(std::abs(step_position), std::abs(step_speed));
        const double damping = largest > 0.05 ? 0.05 / largest : 1.0;
        State next = s;
        next.r.at(free) += damping * step_position;
        next.v[1] += damping * step_speed;
        return next;
    });
}

}  // namespace

auto cr3bp_rate(const State& state, double mu) -> Result<std::array<double, 6>> {
    if (!valid_mu(mu) || !finite_state(state)) {
        return make_error<std::array<double, 6>>(MathError::domain_error);
    }
    return derivative(state, mu).and_then([](const std::array<double, 6>& rate) -> Result<std::array<double, 6>> {
        if (!std::ranges::all_of(rate, [](double v) { return std::isfinite(v); })) {
            return make_error<std::array<double, 6>>(MathError::overflow);
        }
        return rate;
    });
}

auto periodic_orbit(const State& state, double period, double mu) -> Result<PeriodicOrbit> {
    if (!(period > 0.0)) {
        return make_error<PeriodicOrbit>(MathError::domain_error);
    }
    return orbit_at(state, period, mu).and_then([&](const PeriodicOrbit& orbit) {
        return cr3bp_propagate(state, period, mu).and_then([&](const State& back) -> Result<PeriodicOrbit> {
            const double gap = std::hypot(back.r[0] - state.r[0], back.r[1] - state.r[1], back.r[2] - state.r[2]) +
                               std::hypot(back.v[0] - state.v[0], back.v[1] - state.v[1], back.v[2] - state.v[2]);
            const double size =
                std::max({1.0, std::abs(orbit.stability[0]), std::abs(orbit.stability[1])});
            if (!(gap <= 1e-7 * size)) {
                return make_error<PeriodicOrbit>(MathError::domain_error);
            }
            return orbit;
        });
    });
}

auto correct_periodic_orbit(const State& guess, double mu, Held held) -> Result<PeriodicOrbit> {
    using Out = PeriodicOrbit;
    const bool planar = guess.r[2] == 0.0;
    if (!valid_mu(mu) || !finite_state(guess) || guess.r[1] != 0.0 || guess.v[0] != 0.0 || guess.v[2] != 0.0 ||
        guess.v[1] == 0.0 || (planar && held == Held::z)) {
        return make_error<Out>(MathError::domain_error);
    }
    std::optional<double> period;
    Result<State> s = guess;
    for (int iteration = 0; iteration < 30 && s && !period; ++iteration) {
        s = s.and_then([&](const State& at) {
            return half_orbit(at, mu).and_then([&](const Crossing& half) -> Result<State> {
                if (std::hypot(half.state.v[0], half.state.v[2]) <= 1e-11) {
                    period = 2.0 * half.time;
                    return at;
                }
                return corrected(at, half, mu, held);
            });
        });
    }
    return s.and_then([&](const State& at) -> Result<Out> {
        if (!period) {
            return make_error<Out>(MathError::not_converged);
        }
        return orbit_at(at, *period, mu);
    });
}

auto continue_family(const PeriodicOrbit& orbit, double mu, Held held, double step, int count)
    -> Result<std::vector<PeriodicOrbit>> {
    using Out = std::vector<PeriodicOrbit>;
    if (!finite(step) || step == 0.0 || count < 1 || count > 1000) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t axis = held == Held::x ? 0 : 2;
    // A short first step gives the direction of the family; a full one without it can land on
    // another family.
    State near = orbit.state;
    near.r.at(axis) += 0.02 * step;
    return correct_periodic_orbit(near, mu, held).and_then([&](const PeriodicOrbit& short_step) -> Result<Out> {
        Result<Out> family = Out{};
        State last = orbit.state;
        State before = short_step.state;
        for (int k = 0; k < count && family; ++k) {
            // Secant prediction; before the first member, from the short step, which lies ahead.
            const double ratio = k == 0 ? 50.0 : 1.0;
            const State& from = k == 0 ? last : before;
            const State& to = k == 0 ? before : last;
            State guess = last;
            guess.r[0] += ratio * (to.r[0] - from.r[0]);
            guess.r[2] += ratio * (to.r[2] - from.r[2]);
            guess.v[1] += ratio * (to.v[1] - from.v[1]);
            guess.r.at(axis) = last.r.at(axis) + step;
            family = std::move(family).and_then([&](Out out) {
                return correct_periodic_orbit(guess, mu, held).transform([&](const PeriodicOrbit& next) {
                    before = last;
                    last = next.state;
                    out.push_back(next);
                    return std::move(out);
                });
            });
        }
        return family;
    });
}

auto lyapunov_orbit(double mu, int point, double amplitude) -> Result<PeriodicOrbit> {
    const auto linear = linear_at(mu, point);
    if (!linear || !(amplitude > 0.0) || !finite(amplitude)) {
        return make_error<PeriodicOrbit>(MathError::domain_error);
    }
    // The distance to the nearer primary sets the scale of the first step.
    const double scale = std::min(std::abs(linear->x + mu), std::abs(linear->x - 1.0 + mu));
    if (!(amplitude <= 0.5 * scale)) {
        return make_error<PeriodicOrbit>(MathError::not_implemented);
    }
    const int steps = 1 + static_cast<int>(amplitude / (0.02 * scale));
    State previous{};
    State last{};
    Result<PeriodicOrbit> orbit = make_error<PeriodicOrbit>(MathError::not_converged);
    for (int k = 1; k <= steps; ++k) {
        const double a = amplitude * k / steps;
        State guess{{linear->x - a, 0.0, 0.0}, {0.0, linear->kappa * linear->omega * a, 0.0}};
        if (k == 2) {
            guess.v[1] = last.v[1] * 2.0;
        } else if (k > 2) {
            guess.v[1] = 2.0 * last.v[1] - previous.v[1];
        }
        orbit = correct_periodic_orbit(guess, mu, Held::x);
        if (!orbit) {
            return orbit;
        }
        previous = last;
        last = orbit->state;
    }
    return orbit;
}

auto halo_orbit(double mu, int point, double height) -> Result<PeriodicOrbit> {
    using Out = PeriodicOrbit;
    const auto linear = linear_at(mu, point);
    if (!linear || point > 2 || height == 0.0 || !(std::abs(height) < 1.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double scale = std::min(std::abs(linear->x + mu), std::abs(linear->x - 1.0 + mu));
    // Walk the Lyapunov family until the vertical index passes 1, then close in on it. Each guess
    // lies on the line through two members already found: a guess a few per cent off in vy can
    // converge to an orbit of another family.
    auto before = lyapunov_orbit(mu, point, 0.02 * scale);
    auto inside = lyapunov_orbit(mu, point, 0.04 * scale);
    if (const auto both = before.and_then([&](const PeriodicOrbit&) { return inside; }); !both) {
        return both;
    }
    const auto member = [&](const PeriodicOrbit& a, const PeriodicOrbit& b, double x) {
        const double t = (x - a.state.r[0]) / (b.state.r[0] - a.state.r[0]);
        const State guess{{x, 0.0, 0.0}, {0.0, a.state.v[1] + t * (b.state.v[1] - a.state.v[1]), 0.0}};
        return correct_periodic_orbit(guess, mu, Held::x);
    };
    const double side = vertical_index(*before) - 1.0;
    const double step_x = 0.02 * scale;
    Result<PeriodicOrbit> outside = make_error<Out>(MathError::not_converged);
    for (int k = 0; k < 60; ++k) {
        if ((vertical_index(*inside) - 1.0) * side <= 0.0) {
            outside = inside;
            inside = before;
            break;
        }
        const auto next = member(*before, *inside, inside->state.r[0] - step_x);
        if (!next) {
            return next;
        }
        before = inside;
        inside = next;
    }
    if (!outside) {
        return make_error<Out>(MathError::not_converged);
    }
    // The point of branching is only a starting guess: a thousandth of the scale is enough.
    for (int i = 0; i < 40 && std::abs(outside->state.r[0] - inside->state.r[0]) > 1e-3 * scale; ++i) {
        const auto next = member(*inside, *outside, 0.5 * (inside->state.r[0] + outside->state.r[0]));
        if (!next) {
            return next;
        }
        if ((vertical_index(*next) - 1.0) * side <= 0.0) {
            outside = next;
        } else {
            inside = next;
        }
    }
    // Out of the plane, in steps of the height.
    const double first = std::copysign(std::min(std::abs(height), 0.01 * scale), height);
    State guess = inside->state;
    guess.r[2] = first;
    auto orbit = correct_periodic_orbit(guess, mu, Held::z);
    if (!orbit) {
        return orbit;
    }
    State previous = inside->state;
    State last = orbit->state;
    double z = first;
    double step = 0.02 * scale;
    int failures = 0;
    while (z != height) {
        const double next_z = std::abs(height - z) <= step ? height : z + std::copysign(step, height);
        State predicted = last;
        const double ratio = previous.r[2] != 0.0 ? (next_z - z) / (z - previous.r[2]) : 0.0;
        predicted.r[0] += ratio * (last.r[0] - previous.r[0]);
        predicted.v[1] += ratio * (last.v[1] - previous.v[1]);
        predicted.r[2] = next_z;
        const auto next = correct_periodic_orbit(predicted, mu, Held::z);
        // A jump to another family shows as a large change of the starting point.
        if (!next || std::abs(next->state.r[0] - predicted.r[0]) > 0.05 * scale) {
            step *= 0.5;
            if (++failures > 8) {
                return make_error<Out>(MathError::not_converged);
            }
            continue;
        }
        orbit = next;
        previous = last;
        last = next->state;
        z = next_z;
    }
    return orbit;
}

auto linear_libration_state(double mu, int point, double ax, double az, double phase_xy, double phase_z)
    -> Result<State> {
    const auto linear = linear_at(mu, point);
    if (!linear || !finite(ax) || !finite(az) || !finite(phase_xy) || !finite(phase_z)) {
        return make_error<State>(MathError::domain_error);
    }
    const State out{{linear->x - ax * std::cos(phase_xy), linear->kappa * ax * std::sin(phase_xy),
                     az * std::sin(phase_z)},
                    {ax * linear->omega * std::sin(phase_xy), linear->kappa * ax * linear->omega * std::cos(phase_xy),
                     az * linear->nu * std::cos(phase_z)}};
    if (!finite_state(out)) {
        return make_error<State>(MathError::overflow);
    }
    return out;
}

auto manifold_states(const PeriodicOrbit& orbit, double mu, Manifold which, double offset, int count)
    -> Result<std::vector<State>> {
    using Out = std::vector<State>;
    if (!valid_mu(mu) || !finite_state(orbit.state) || !(orbit.period > 0.0) || !(orbit.period < 100.0) ||
        !finite(offset) || offset == 0.0 || count < 1 || count > 1000 || orbit.stability_imaginary != 0.0 ||
        !(std::abs(orbit.stability[0]) > 1.0005)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double nu = orbit.stability[0];
    const double lambda = nu + std::copysign(std::sqrt(nu * nu - 1.0), nu);
    // Inverse iteration for lambda (unstable) or 1 / lambda (stable).
    const double target = which == Manifold::unstable ? lambda : 1.0 / lambda;
    std::array<double, 6> vector{1.0, 0.7, 0.3, 0.9, 0.5, 0.2};
    for (int iteration = 0; iteration < 8; ++iteration) {
        Matrix6 a = orbit.monodromy;
        for (std::size_t i = 0; i < 6; ++i) {
            a.at(i).at(i) -= target * (1.0 + 1e-10);
        }
        std::array<double, 6> b = vector;
        for (std::size_t c = 0; c < 6; ++c) {
            std::size_t pivot = c;
            for (std::size_t i = c + 1; i < 6; ++i) {
                if (std::abs(a.at(i).at(c)) > std::abs(a.at(pivot).at(c))) {
                    pivot = i;
                }
            }
            std::swap(a.at(c), a.at(pivot));
            std::swap(b.at(c), b.at(pivot));
            if (a.at(c).at(c) == 0.0) {
                a.at(c).at(c) = 1e-300;
            }
            for (std::size_t i = c + 1; i < 6; ++i) {
                const double f = a.at(i).at(c) / a.at(c).at(c);
                for (std::size_t j = c; j < 6; ++j) {
                    a.at(i).at(j) -= f * a.at(c).at(j);
                }
                b.at(i) -= f * b.at(c);
            }
        }
        double size = 0.0;
        for (std::size_t i = 6; i-- > 0;) {
            double sum = b.at(i);
            for (std::size_t j = i + 1; j < 6; ++j) {
                sum -= a.at(i).at(j) * vector.at(j);
            }
            vector.at(i) = sum / a.at(i).at(i);
            size = std::max(size, std::abs(vector.at(i)));
        }
        if (!(size > 0.0) || !finite(size)) {
            return make_error<Out>(MathError::not_converged);
        }
        for (double& v : vector) {
            v /= size;
        }
    }
    const auto displaced = [offset](const State& there, const std::array<double, 6>& carried) -> Result<State> {
        const double length = std::hypot(carried[0], carried[1], carried[2]);
        if (!(length > 0.0) || !finite(length)) {
            return make_error<State>(MathError::not_converged);
        }
        State s = there;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t rate = 3 + i;
            s.r.at(i) += offset / length * carried.at(i);
            s.v.at(i) += offset / length * carried.at(rate);
        }
        if (!finite_state(s)) {
            return make_error<State>(MathError::overflow);
        }
        return s;
    };
    // From one phase to the next, so that the work grows with the count and not with its square.
    Result<Out> out = Out{};
    State there = orbit.state;
    for (int k = 0; k < count && out; ++k) {
        out = displaced(there, vector)
                  .and_then([&](const State& s) -> Result<Propagation> {
                      out->push_back(s);
                      return k + 1 < count ? cr3bp_transition(there, orbit.period / count, mu)
                                           : Result<Propagation>{Propagation{}};
                  })
                  .transform([&](const Propagation& leg) {
                      std::array<double, 6> carried{};
                      for (std::size_t i = 0; i < 6; ++i) {
                          for (std::size_t j = 0; j < 6; ++j) {
                              carried.at(i) += leg.transition.at(i).at(j) * vector.at(j);
                          }
                      }
                      vector = carried;
                      there = leg.state;
                      return *std::move(out);
                  });
    }
    return out;
}

namespace {

auto valid_bodies(std::span<const Body> bodies, double gravitation) -> bool {
    return bodies.size() >= 2 && bodies.size() <= 64 && gravitation > 0.0 && finite(gravitation) &&
           std::ranges::all_of(bodies, [](const Body& b) {
               return b.mass > 0.0 && std::isfinite(b.mass) && finite_state(b.state);
           });
}

auto separation(const Vec3& a, const Vec3& b) -> Vec3 { return {b[0] - a[0], b[1] - a[1], b[2] - a[2]}; }

}  // namespace

auto nbody_integrate(std::span<const Body> bodies, double gravitation, double t, std::size_t steps)
    -> Result<std::vector<Body>> {
    using Out = std::vector<Body>;
    if (!valid_bodies(bodies, gravitation) || !finite(t) || steps < 1 || steps > 2'000'000) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out(bodies.begin(), bodies.end());
    if (t == 0.0) {
        return out;
    }
    std::vector<double> q;
    std::vector<double> v;
    std::vector<double> mass;
    for (const Body& b : bodies) {
        mass.push_back(b.mass);
        q.insert(q.end(), b.state.r.begin(), b.state.r.end());
        v.insert(v.end(), b.state.v.begin(), b.state.v.end());
    }
    // Positions and velocities: q' = v, v' = a(q).
    const SeparableSystem system{
        .velocity = [](double, Values p, std::span<double> d) -> Result<void> {
            std::ranges::copy(p, d.begin());
            return {};
        },
        .force = [&](double, Values x, std::span<double> d) -> Result<void> {
            std::ranges::fill(d, 0.0);
            for (std::size_t i = 0; i < mass.size(); ++i) {
                for (std::size_t j = i + 1; j < mass.size(); ++j) {
                    const std::size_t a = 3 * i;
                    const std::size_t b = 3 * j;
                    const auto at_a = x.subspan(a, 3);
                    const auto at_b = x.subspan(b, 3);
                    const Vec3 r{at_b[0] - at_a[0], at_b[1] - at_a[1], at_b[2] - at_a[2]};
                    const double n = std::hypot(r[0], r[1], r[2]);
                    const double k = gravitation / (n * n * n);
                    if (!std::isfinite(k)) {
                        return make_error<void>(MathError::domain_error);
                    }
                    const auto on_a = d.subspan(a, 3);
                    const auto on_b = d.subspan(b, 3);
                    for (std::size_t c = 0; c < 3; ++c) {
                        on_a[c] += k * mass[j] * r.at(c);
                        on_b[c] -= k * mass[i] * r.at(c);
                    }
                }
            }
            return {};
        }};
    OdeOptions o;
    o.method = OdeMethod::yoshida6;
    o.initial_step = std::abs(t) / static_cast<double>(steps);
    o.max_steps = steps + 1;
    return solve_separable(system, 0.0, q, v, t, o).and_then([&](const OdeSolution& run) -> Result<Out> {
        const auto y = run.final_state();
        std::size_t at = 0;
        for (Body& b : out) {
            for (std::size_t c = 0; c < 3; ++c, ++at) {
                const std::size_t rate = q.size() + at;
                b.state.r.at(c) = y.at(at);
                b.state.v.at(c) = y.at(rate);
            }
            if (!finite_state(b.state)) {
                return make_error<Out>(MathError::overflow);
            }
        }
        return out;
    });
}

auto nbody_invariants(std::span<const Body> bodies, double gravitation) -> Result<Invariants> {
    if (!valid_bodies(bodies, gravitation)) {
        return make_error<Invariants>(MathError::domain_error);
    }
    Invariants out;
    double total = 0.0;
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        const Body& b = bodies[i];
        const Vec3& r = b.state.r;
        const Vec3& v = b.state.v;
        total += b.mass;
        out.energy += 0.5 * b.mass * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        const Vec3 spin{r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]};
        for (std::size_t c = 0; c < 3; ++c) {
            out.momentum.at(c) += b.mass * v.at(c);
            out.angular_momentum.at(c) += b.mass * spin.at(c);
            out.centre_of_mass.at(c) += b.mass * r.at(c);
        }
        for (const Body& other : bodies.subspan(i + 1)) {
            const Vec3 d = separation(r, other.state.r);
            const double n = std::hypot(d[0], d[1], d[2]);
            if (!(n > 0.0)) {
                return make_error<Invariants>(MathError::domain_error);
            }
            out.energy -= gravitation * b.mass * other.mass / n;
        }
    }
    for (double& c : out.centre_of_mass) {
        c /= total;
    }
    if (!finite(out.energy) || !finite3(out.momentum) || !finite3(out.angular_momentum) ||
        !finite3(out.centre_of_mass)) {
        return make_error<Invariants>(MathError::overflow);
    }
    return out;
}

auto hill_jacobi_constant(const State& state) -> Result<double> {
    const double r = std::hypot(state.r[0], state.r[1], state.r[2]);
    if (!finite_state(state) || !(r > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double out = 3.0 * state.r[0] * state.r[0] - state.r[2] * state.r[2] + 2.0 / r -
                       (state.v[0] * state.v[0] + state.v[1] * state.v[1] + state.v[2] * state.v[2]);
    if (!finite(out)) {
        return make_error<double>(MathError::overflow);
    }
    return out;
}

auto hill_propagate(const State& state, double t) -> Result<State> {
    if (!finite_state(state) || !finite(t)) {
        return make_error<State>(MathError::domain_error);
    }
    if (t == 0.0) {
        return state;
    }
    const OdeRhs f = [](double, Values y, std::span<double> out) -> Result<void> {
        const double r = std::hypot(y[0], y[1], y[2]);
        if (!(r > 1e-9)) {
            return make_error<void>(MathError::domain_error);
        }
        const double k = 1.0 / (r * r * r);
        out[0] = y[3];
        out[1] = y[4];
        out[2] = y[5];
        out[3] = 2.0 * y[4] + 3.0 * y[0] - k * y[0];
        out[4] = -2.0 * y[3] - k * y[1];
        out[5] = -y[2] - k * y[2];
        return {};
    };
    return advance(f, state, t).and_then([&](const State& end) {
        return kept(state, end, hill_jacobi_constant, [](const State& s) {
            return 3.0 * s.r[0] * s.r[0] + s.r[2] * s.r[2] + 2.0 / std::hypot(s.r[0], s.r[1], s.r[2]) +
                   s.v[0] * s.v[0] + s.v[1] * s.v[1] + s.v[2] * s.v[2];
        });
    });
}

auto edelbaum_delta_v(double v0, double v1, double inclination_change) -> Result<double> {
    if (!(v0 > 0.0) || !(v1 > 0.0) || !finite(v0) || !finite(v1) || !(std::abs(inclination_change) <= 2.0)) {
        return make_error<double>(MathError::domain_error);
    }
    // (v0 - v1)^2 + 4 v0 v1 sin^2(pi di / 4), without cancellation.
    const double out = std::hypot(v0 - v1, 2.0 * std::sqrt(v0) * std::sqrt(v1) *
                                               std::sin(kPi * std::abs(inclination_change) / 4.0));
    if (!finite(out)) {
        return make_error<double>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas::astro

namespace nimblecas::astro {

// Refined by least-squares shooting on a third of the period with scipy DOP853 from the symmetric
// start (bodies at p, -p and the origin, velocities v, v, -2v), x fixed at -0.97; residual 2e-14.
auto figure_eight() -> Choreography {
    constexpr double x = -0.97;
    constexpr double y = 0.24486174290903434;
    constexpr double u = 0.46684721056704476;
    constexpr double v = 0.43147016468814975;
    return {{Body{1.0, {{x, y, 0.0}, {u, v, 0.0}}}, Body{1.0, {{-x, -y, 0.0}, {u, v, 0.0}}},
             Body{1.0, {{0.0, 0.0, 0.0}, {-2.0 * u, -2.0 * v, 0.0}}}},
            6.329980824345755};
}

}  // namespace nimblecas::astro
