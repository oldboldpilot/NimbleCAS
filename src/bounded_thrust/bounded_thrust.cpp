// Single shooting for the costates, led along families of easier problems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bounded_thrust;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_solvers;
import nimblecas.odesolve;
import nimblecas.statbase;

namespace nimblecas::astro {
namespace {

using Vector = std::vector<double>;
constexpr double kPi = std::numbers::pi;
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kRough = 1e-10;  // the relative error of the integration on the way to the answer

[[nodiscard]] auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
[[nodiscard]] auto lost() -> std::unexpected<MathError> { return std::unexpected(MathError::not_converged); }
[[nodiscard]] auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto dot3(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
[[nodiscard]] auto cross3(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
[[nodiscard]] auto size3(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
[[nodiscard]] auto times3(double s, const Vec3& a) -> Vec3 { return {s * a[0], s * a[1], s * a[2]}; }
[[nodiscard]] auto part(std::span<const double> y, std::size_t from) -> Vec3 {
    Vec3 out{};
    std::ranges::copy(y.subspan(from).first(3), out.begin());
    return out;
}

// The places in the state of the integration: position, velocity, mass, their costates, the integral of the
// throttle, and whether the engine is on where it is only on or off.
constexpr std::size_t kVelocity = 3;
constexpr std::size_t kMass = 6;
constexpr std::size_t kPositionCostate = 7;
constexpr std::size_t kVelocityCostate = 10;
constexpr std::size_t kMassCostate = 13;
constexpr std::size_t kSpent = 14;
constexpr std::size_t kOn = 15;
constexpr std::size_t kSize = 16;

// The problem in units in which the mass at the start is 1, and with a centre its distance and mu are too. The z axis
// is that of the start orbit.
struct Scaled {
    State start;
    State target;
    double mu = 0.0;
    double thrust = 0.0;
    double flow = 0.0;  // 1 / exhaust speed
    double length = 1.0;
    double time = 1.0;
    Matrix3 axes{};  // the rows are the new axes in the old ones
};

// One of the easier problems. The cost is the integral of thrust (u - epsilon u (1 - u)) for the throttle u.
struct Family {
    double duration = 0.0;
    double bound = 1.0;     // of the throttle
    double leak = 1.0;      // the share of the mass flow that counts
    double epsilon = 1.0;   // 1: the least energy; 0: the least fuel
    bool always_on = false;  // for the least time
    double relative = 1e-12;  // of the integration
};

// Negative where the engine helps: 1 less what the thrust gains per unit.
[[nodiscard]] auto switching(const Scaled& p, const Family& f, std::span<const double> y) -> double {
    return 1.0 - size3(part(y, kVelocityCostate)) / y[kMass] - f.leak * p.flow * y[kMassCostate];
}
[[nodiscard]] auto throttle(const Scaled& p, const Family& f, std::span<const double> y) -> double {
    return f.always_on ? 1.0 : f.epsilon == 0.0 ? y[kOn] : std::clamp(0.5 - 0.5 * switching(p, f, y) / f.epsilon, 0.0, f.bound);
}

// The whole flight for the seven costates at the start.
[[nodiscard]] auto fly(const Scaled& p, const Family& f, std::span<const double> costates) -> Result<OdeSolution> {
    const OdeRhs rhs = [&](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        const Vec3 r = part(y, 0);
        const Vec3 pull = part(y, kPositionCostate);
        const Vec3 primer = part(y, kVelocityCostate);
        const double m = y[kMass];
        const double distance = size3(r);
        const double u = throttle(p, f, y);
        const double steer = size3(primer);
        if (!(m > 1e-3) || !(distance > 0.0 || p.mu == 0.0)) {
            return refused();
        }
        const double field = p.mu > 0.0 ? p.mu / (distance * distance * distance) : 0.0;
        const double tide = p.mu > 0.0 ? 3.0 * field * dot3(r, primer) / (distance * distance) : 0.0;
        const double push = steer > 0.0 ? u * p.thrust / (m * steer) : 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t v = i + kVelocity;
            const std::size_t lr = i + kPositionCostate;
            const std::size_t lv = i + kVelocityCostate;
            d[i] = y[v];
            d[v] = -field * r[i] - push * primer[i];
            d[lr] = field * primer[i] - tide * r[i];
            d[lv] = -pull[i];
        }
        d[kMass] = -f.leak * p.flow * u * p.thrust;
        d[kMassCostate] = -steer * u * p.thrust / (m * m);
        d[kSpent] = u;
        d[kOn] = 0.0;
        return {};
    };
    Vector y(kSize, 0.0);
    std::ranges::copy(p.start.r, y.begin());
    std::ranges::copy(p.start.v, std::span{y}.subspan(kVelocity).begin());
    y[kMass] = 1.0;
    std::ranges::copy(costates.first(7), std::span{y}.subspan(kPositionCostate).begin());
    y[kOn] = switching(p, f, y) < 0.0 ? 1.0 : 0.0;
    OdeOptions options{.method = OdeMethod::dop853, .relative = f.relative, .absolute = 0.1 * f.relative};
    options.initial_step = 1e-4 * f.duration;
    if (f.epsilon == 0.0 && !f.always_on) {
        const auto crossing = [&](std::span<const double> at) -> Result<double> { return switching(p, f, at); };
        const auto to = [](double on) { return [on](double, std::span<double> at) -> Result<void> { at[kOn] = on; return {}; }; };
        options.events = {{.g = [crossing](double, std::span<const double> at) { return crossing(at); }, .direction = 1, .reset = to(0.0)},
                          {.g = [crossing](double, std::span<const double> at) { return crossing(at); }, .direction = -1, .reset = to(1.0)}};
    }
    return solve_ivp(rhs, 0.0, y, f.duration, options);
}

using Equations = std::function<Result<Vector>(std::span<const double> x)>;
[[nodiscard]] auto largest(std::span<const double> v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
}

// Newton's method with steps halved until the equations are better satisfied.
[[nodiscard]] auto newton(const Equations& f, Vector x, double tolerance, int rounds) -> Result<Vector> {
    auto now = f(x);
    for (int round = 0; now && round < rounds; ++round) {
        const double off = largest(*now);
        if (off <= tolerance) {
            return x;
        }
        const std::size_t n = x.size();
        RealMatrix j(n, n);
        // Where the thrust turns round at once, the end depends on what the costate has across it, e, like e log e:
        // the differences have to shrink with what is still wrong.
        const double h = std::clamp(off, 1e-9, 1e-6) * (largest(x) + 1e-3);
        for (std::size_t k = 0; k < n; ++k) {
            Vector up = x;
            Vector down = x;
            up[k] += h;
            down[k] -= h;
            const auto sides = zip_results(f(up), f(down)).transform(unpacked([&](const Vector& a, const Vector& b) {
                for (std::size_t i = 0; i < n; ++i) {
                    j(i, k) = (a[i] - b[i]) / (2.0 * h);
                }
            }));
            if (!sides) {
                return lost();
            }
        }
        const auto step = RealLu::factorize(std::move(j)).and_then([&](const RealLu& lu) { return lu.solve(*now); });
        if (!step) {
            return lost();
        }
        double share = 1.0;
        bool better = false;
        for (int halving = 0; halving < 8 && !better; ++halving, share *= 0.5) {
            Vector next = x;
            std::ranges::transform(next, step->x, next.begin(), [share](double a, double b) { return a - share * b; });
            auto there = f(next);
            better = there.transform([&](const Vector& v) { return largest(v) < off; }).value_or(false);
            if (better) {
                x = std::move(next);
                now = std::move(there);
            }
        }
        if (!better) {
            return off <= 30.0 * tolerance ? Result<Vector>{x} : lost();
        }
    }
    return now && largest(*now) <= tolerance ? Result<Vector>{x} : lost();
}

// From a solution x at s = 0 to one at s = 1, with steps of s as long as Newton's method follows.
[[nodiscard]] auto follow(const std::function<Equations(double s)>& family, Vector x) -> Result<Vector> {
    Vector before = x;
    double s = 0.0;
    double last = 0.0;  // the step before
    double step = 0.1;
    for (int tries = 0; s < 1.0; ++tries) {
        if (tries > 100) {
            return lost();
        }
        const double next = std::min(1.0, s + step);
        Vector guess = x;
        if (last > 0.0) {
            const double ahead = (next - s) / last;
            std::ranges::transform(x, before, guess.begin(), [ahead](double a, double b) { return a + ahead * (a - b); });
        }
        const Equations f = family(next);
        auto found = newton(f, guess, 1e-7, 6).or_else([&](MathError) { return last > 0.0 ? newton(f, x, 1e-7, 6) : Result<Vector>{lost()}; });
        if (found) {
            before = std::exchange(x, std::move(*found));
            last = next - s;
            s = next;
            step *= 1.6;
        } else {
            step *= 0.4;
            if (step < 1e-5) {
                return lost();
            }
        }
    }
    return x;
}

// --- The problem ---------------------------------------------------------------------------------------

[[nodiscard]] auto turned(const Matrix3& axes, const Vec3& v) -> Vec3 { return {dot3(axes[0], v), dot3(axes[1], v), dot3(axes[2], v)}; }
[[nodiscard]] auto turned_back(const Matrix3& axes, const Vec3& v) -> Vec3 {
    Vec3 out{};
    for (std::size_t i = 0; i < 3; ++i) {
        out[i] = axes[0][i] * v[0] + axes[1][i] * v[1] + axes[2][i] * v[2];
    }
    return out;
}

[[nodiscard]] auto scaled(const ThrustProblem& p, double duration) -> Result<Scaled> {
    const bool numbers = all_finite(p.start.r) && all_finite(p.start.v) && all_finite(p.target.r) && all_finite(p.target.v);
    if (!numbers || !(p.mu >= 0.0) || !std::isfinite(p.mu) || !(p.mass > 0.0) || !std::isfinite(p.mass) || !(p.thrust > 0.0) || !std::isfinite(p.thrust) ||
        !(p.exhaust_speed > 0.0) || !(duration > 0.0) || !std::isfinite(duration)) {
        return refused();
    }
    Scaled out;
    out.axes = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    if (p.mu > 0.0) {
        const Vec3 h = cross3(p.start.r, p.start.v);
        const double r = size3(p.start.r);
        if (!(size3(h) > 1e-12 * r * size3(p.start.v))) {
            return refused();
        }
        const Vec3 x = times3(1.0 / r, p.start.r);
        const Vec3 z = times3(1.0 / size3(h), h);
        out.axes = {x, cross3(z, x), z};
        out.length = r;
        out.time = std::sqrt(r / p.mu) * r;
        out.mu = 1.0;
    } else {
        const Vec3 way{p.target.r[0] - p.start.r[0], p.target.r[1] - p.start.r[1], p.target.r[2] - p.start.r[2]};
        const Vec3 change{p.target.v[0] - p.start.v[0], p.target.v[1] - p.start.v[1], p.target.v[2] - p.start.v[2]};
        const double most = std::max(size3(way), size3(change) * duration);
        out.length = most > 0.0 ? most : 1.0;
        out.time = duration;
    }
    const double speed = out.length / out.time;
    out.thrust = p.thrust / p.mass * out.time / speed;
    out.flow = speed / p.exhaust_speed;
    const auto change = [&](const State& s) { return State{.r = turned(out.axes, times3(1.0 / out.length, s.r)), .v = turned(out.axes, times3(1.0 / speed, s.v))}; };
    out.start = change(p.start);
    out.target = change(p.target);
    if (p.mu == 0.0) {
        // Seen from a frame that moves with the start: the numbers are then of the size of the way.
        for (std::size_t i = 0; i < 3; ++i) {
            out.target.r[i] -= out.start.r[i];
            out.target.v[i] -= out.start.v[i];
        }
        out.start = {};
    }
    return std::isfinite(out.thrust) && std::isfinite(out.flow) && std::isfinite(out.time) ? Result<Scaled>{out} : std::unexpected(MathError::overflow);
}

[[nodiscard]] auto coasted(const Scaled& p, const State& s, double t) -> Result<State> {
    if (p.mu > 0.0) {
        return propagate(s, t, p.mu);
    }
    return State{.r = {s.r[0] + t * s.v[0], s.r[1] + t * s.v[1], s.r[2] + t * s.v[2]}, .v = s.v};
}
// The angle that a free motion sweeps in the time t, whole turns included.
[[nodiscard]] auto swept(const Scaled& p, const State& s, double t) -> Result<double> {
    const double energy = 0.5 * dot3(s.v, s.v) - p.mu / size3(s.r);
    const double period = energy < 0.0 ? 2.0 * kPi * p.mu / std::pow(-2.0 * energy, 1.5) : kInf;
    const double turns = std::floor(t / period);
    return zip_results(equinoctial_from_state(s, p.mu), coasted(p, s, t).and_then([&](const State& e) { return equinoctial_from_state(e, p.mu); })).transform(unpacked([&](const EquinoctialElements& a, const EquinoctialElements& b) {
        const double rest = b.l - a.l;
        return 2.0 * kPi * (turns + rest / (2.0 * kPi) - std::floor(rest / (2.0 * kPi)));
    }));
}

// From where the start orbit ends without thrust (s = 0) to the target (s = 1), through orbits between them.
[[nodiscard]] auto path_of(const Scaled& p, double duration, std::optional<int> revolutions) -> Result<std::function<Result<State>(double)>> {
    using Path = std::function<Result<State>(double)>;
    return zip_results(coasted(p, p.start, duration), coasted(p, p.target, duration)).and_then(unpacked([&](const State& from, const State& to) -> Result<Path> {
        if (p.mu == 0.0) {
            return Path{[from, to](double s) -> Result<State> {
                State out;
                for (std::size_t i = 0; i < 3; ++i) {
                    out.r[i] = std::lerp(from.r[i], to.r[i], s);
                    out.v[i] = std::lerp(from.v[i], to.v[i], s);
                }
                return out;
            }};
        }
        return zip_results(zip_results(equinoctial_from_state(p.start, p.mu), equinoctial_from_state(from, p.mu), equinoctial_from_state(to, p.mu)), swept(p, p.start, duration), swept(p, p.target, duration))
            .transform(unpacked([&](const auto& elements, double own, double other) {
                const auto& [start, a, b] = elements;
                const double turn = 2.0 * kPi;
                const double least = b.l - start.l - turn * std::floor((b.l - start.l) / turn);  // the way to the target, in [0, 2 pi)
                const double nearest = std::max(0.0, std::round((0.5 * (own + other) - least) / turn));
                const double way = least + turn * revolutions.transform([](int n) { return static_cast<double>(n); }).value_or(nearest);
                const double mu = p.mu;
                return Path{[a, b, own, way, mu, l0 = start.l](double s) {
                    return state_from_equinoctial({.p = std::lerp(a.p, b.p, s), .f = std::lerp(a.f, b.f, s), .g = std::lerp(a.g, b.g, s), .h = std::lerp(a.h, b.h, s), .k = std::lerp(a.k, b.k, s), .l = l0 + std::lerp(own, way, s)}, mu);
                }};
            }));
    }));
}

// How far the flight ends from `to`, and the costate of the mass, which is free at the end and so has the costate 0.
[[nodiscard]] auto arrival(const Scaled& p, const Family& f, const State& to) -> Equations {
    return [&p, f, to](std::span<const double> x) {
        return fly(p, f, x).and_then([&](const OdeSolution& s) -> Result<Vector> {
            const Vector end = s.final_state();
            Vector off(end.begin(), std::next(end.begin(), 7));
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t v = i + kVelocity;
                off[i] -= to.r[i];
                off[v] -= to.v[i];
            }
            off[kMass] = end[kMassCostate];
            return all_finite(off) ? Result<Vector>{std::move(off)} : lost();
        });
    };
}

// The costates of the least energy with the thrust bounded and the mass falling, in the time given.
[[nodiscard]] auto least_energy(const Scaled& p, double duration, std::optional<int> revolutions) -> Result<Vector> {
    return path_of(p, duration, revolutions).and_then([&](const std::function<Result<State>(double)>& path) {
        // Without a bound and with a constant mass, from no thrust at all.
        const Family free{.duration = duration, .bound = kInf, .leak = 0.0, .relative = kRough};
        const auto towards = [&](double s) -> Equations {
            return [&, to = path(s)](std::span<const double> x) { return to.and_then([&](const State& end) { return arrival(p, free, end)(x); }); };
        };
        return follow(towards, Vector(7, 0.0)).and_then([&](const Vector& x) {
            return zip_results(fly(p, free, x), path(1.0)).and_then(unpacked([&](const OdeSolution& flight, const State& end) {
                double most = 1.0;
                for (std::size_t k = 0; k < flight.times().size(); ++k) {
                    most = std::max(most, flight.state(k).transform([&](const Vector& y) { return throttle(p, free, y); }).value_or(1.0));
                }
                // The bound comes down to 1 while the flow of mass sets in.
                const double top = std::log(1.001 * most);
                return follow([&, top, end](double s) { return arrival(p, {.duration = duration, .bound = std::exp((1.0 - s) * top), .leak = s, .relative = kRough}, end); }, x);
            }));
        });
    });
}

[[nodiscard]] auto described(const ThrustProblem& given, const Scaled& p, const Family& f, std::span<const double> x, double cost, std::size_t samples) -> Result<ThrustTransfer> {
    // `cost` is the unit of the cost, in the units of the problem.
    const double speed = p.length / p.time;
    const auto place = [&](const Vec3& r, double t) {
        Vec3 out = times3(p.length, turned_back(p.axes, r));
        for (std::size_t i = 0; i < 3; ++i) {
            out[i] += p.mu > 0.0 ? 0.0 : given.start.r[i] + t * p.time * given.start.v[i];
        }
        return out;
    };
    const auto motion = [&](const Vec3& v) {
        Vec3 out = times3(speed, turned_back(p.axes, v));
        for (std::size_t i = 0; i < 3; ++i) {
            out[i] += p.mu > 0.0 ? 0.0 : given.start.v[i];
        }
        return out;
    };
    return fly(p, f, x).and_then([&](const OdeSolution& flight) {
        ThrustTransfer out;
        const Vector end = flight.final_state();
        out.duration = f.duration * p.time;
        out.final_mass = given.mass * end[kMass];
        out.impulse = p.flow > 0.0 ? -given.exhaust_speed * std::log(end[kMass]) : p.thrust * end[kSpent] * speed;
        for (const OdeEventRecord& e : flight.events()) {
            out.switches.push_back(e.t * p.time);
        }
        out.position_costate = times3(cost / p.length, turned_back(p.axes, part(x, 0)));
        out.velocity_costate = times3(cost / speed, turned_back(p.axes, part(x, 3)));
        out.mass_costate = cost / given.mass * x[6];
        return try_transform(std::views::iota(std::size_t{0}, samples), [&](std::size_t k) {
            const double t = k + 1 == samples ? f.duration : f.duration * static_cast<double>(k) / static_cast<double>(samples - 1);
            return flight.at(t).transform([&](const Vector& y) {
                const Vec3 primer = part(y, kVelocityCostate);
                const double steer = size3(primer);
                const double force = -throttle(p, f, y) * given.thrust / (steer > 0.0 ? steer : 1.0);
                return ThrustPoint{.time = t * p.time, .state = {.r = place(part(y, 0), t), .v = motion(part(y, kVelocity))}, .mass = given.mass * y[kMass], .thrust = times3(force, turned_back(p.axes, primer))};
            });
        }).transform([&](std::vector<ThrustPoint> points) {
            out.points = std::move(points);
            return std::move(out);
        });
    });
}

[[nodiscard]] auto good(const ThrustOptions& o) -> bool {
    return o.samples >= 2 && o.samples <= 1'000'000 && o.revolutions.value_or(0) >= 0 && o.revolutions.value_or(0) <= 10'000;
}

}  // namespace

auto minimum_fuel_transfer(const ThrustProblem& problem, double duration, const ThrustOptions& options) -> Result<ThrustTransfer> {
    if (!good(options)) {
        return refused();
    }
    return scaled(problem, duration).and_then([&](const Scaled& p) {
        const double time = duration / p.time;
        return zip_results(least_energy(p, time, options.revolutions), coasted(p, p.target, time)).and_then(unpacked([&](const Vector& energy, const State& to) {
            // From the least energy to the least fuel, where the engine is on or off: near there the throttle
            // changes in a time of the order of epsilon, until Newton's method finds the switches themselves.
            const auto with = [&](double epsilon) { return arrival(p, {.duration = time, .epsilon = epsilon, .relative = epsilon > 0.0 ? kRough : 1e-12}, to); };
            Vector x = energy;
            double from = 0.0;  // -log10(epsilon)
            Result<Vector> found = lost();
            for (const double digits : {2.0, 3.0, 4.0, 5.0, 6.0}) {
                auto closer = follow([&](double s) { return with(std::pow(10.0, -std::lerp(from, digits, s))); }, x);
                if (!closer) {
                    break;
                }
                x = std::move(*closer);
                from = digits;
                found = newton(with(0.0), x, 1e-10, 12);
                if (found) {
                    break;
                }
            }
            return std::move(found).and_then([&](const Vector& best) { return described(problem, p, {.duration = time, .epsilon = 0.0}, best, problem.mass * p.length / p.time, options.samples); });
        }));
    });
}

auto minimum_time_transfer(const ThrustProblem& problem, double within, const ThrustOptions& options) -> Result<ThrustTransfer> {
    if (!good(options)) {
        return refused();
    }
    return scaled(problem, within).and_then([&](const Scaled& p) {
        const double longest = within / p.time;
        return least_energy(p, longest, options.revolutions).and_then([&](Vector x) -> Result<ThrustTransfer> {
            // With the engine always on, the seven unknowns are the time and the costates of position and velocity, of which only the
            // ratios count. That the time is stationary fixes their size, and nothing else.
            const Equations meet = [&](std::span<const double> z) -> Result<Vector> {
                const double time = z[6];
                if (!(time > 0.0)) {
                    return lost();
                }
                Vector costates(z.begin(), z.end());
                costates[6] = 0.0;
                return coasted(p, p.target, time).and_then([&](const State& to) { return arrival(p, {.duration = time, .always_on = true}, to)(costates); }).transform([&](Vector off) {
                    off[6] = std::inner_product(z.begin(), std::next(z.begin(), 6), z.begin(), -1.0);
                    return off;
                });
            };
            const auto energy_at = [&](double time) -> Equations {
                return [&, time](std::span<const double> y) { return coasted(p, p.target, time).and_then([&](const State& to) { return arrival(p, {.duration = time, .relative = kRough}, to)(y); }); };
            };
            double time = longest;
            double cut = 0.3;
            bool fresh = true;
            for (int round = 0; round < 100; ++round) {
                const double mean = fly(p, {.duration = time}, x).transform([&](const OdeSolution& s) { return s.final_state()[kSpent] / time; }).value_or(0.0);
                if (mean > 0.6 && fresh) {
                    Vector guess = x;
                    const double size = std::sqrt(std::inner_product(x.begin(), std::next(x.begin(), 6), x.begin(), 0.0));
                    std::ranges::for_each(guess, [size](double& v) { v /= size; });
                    guess[6] = time * std::sqrt(mean);
                    const auto found = newton(meet, guess, 1e-10, 25);
                    if (found && (*found)[6] <= time * (1.0 + 1e-9)) {
                        Vector best = *found;
                        const double least = best[6];
                        best[6] = 0.0;
                        const Family full{.duration = least, .always_on = true};
                        return fly(p, full, best).and_then([&](const OdeSolution& s) {
                            // Of the size for which the Hamiltonian vanishes where the costate of the mass does, at the end.
                            const Vector end = s.final_state();
                            const double scale = end[kMass] / (p.thrust * size3(part(end, kVelocityCostate)));
                            best[6] = -end[kMassCostate];
                            std::ranges::for_each(best, [scale](double& v) { v *= scale; });
                            return described(problem, p, full, best, p.time, options.samples);
                        });
                    }
                }
                // A shorter time, as far as the least energy can be followed.
                const double next = time * (1.0 - cut * std::max(1.0 - mean, 1e-3));
                auto closer = newton(energy_at(next), x, 1e-7, 10);
                fresh = closer.has_value();
                if (closer) {
                    x = std::move(*closer);
                    time = next;
                    cut = std::min(0.9, 1.5 * cut);
                } else {
                    cut *= 0.4;
                    if (cut < 1e-4) {
                        break;
                    }
                }
            }
            return lost();
        });
    });
}

}  // namespace nimblecas::astro
