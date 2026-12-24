// Fuzz tests for nimblecas.odesolve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.odesolve;

using namespace nimblecas;

// So that a failing case names its method.
template <>
struct std::formatter<OdeMethod> : std::formatter<int> {
    auto format(OdeMethod m, std::format_context& context) const {
        return std::formatter<int>::format(static_cast<int>(m), context);
    }
};

namespace {

using State = std::span<const double>;
using Slope = std::span<double>;
using Vector = std::vector<double>;
using enum OdeMethod;

auto adaptive_methods() -> fuzz::Domain<OdeMethod> {
    return fuzz::one_of(std::vector{dormand_prince54, dop853, adams, radau5, bdf, rodas4, automatic});
}
auto implicit_methods() -> fuzz::Domain<OdeMethod> { return fuzz::one_of(std::vector{radau5, bdf, rodas4}); }
auto all_methods() -> fuzz::Domain<OdeMethod> {
    return fuzz::one_of(std::vector{automatic, dormand_prince54, dop853, rk4, adams, radau5, bdf, rodas4,
                                    implicit_midpoint, gauss4, gauss6, verlet, yoshida4, yoshida6, yoshida8});
}
auto splits(OdeMethod m) -> bool { return m == verlet || m == yoshida4 || m == yoshida6 || m == yoshida8; }

// y' = A y for a 2 x 2 matrix, and its solution by the matrix exponential: with s half the trace
// and q^2 = s^2 - det, exp(A t) = e^(st) (cosh(qt) I + sinh(qt) / q (A - s I)).
struct Linear {
    double a, b, c, d;

    [[nodiscard]] auto rhs() const -> OdeRhs {
        return [m = *this](double, State y, Slope out) -> Result<void> {
            out[0] = m.a * y[0] + m.b * y[1];
            out[1] = m.c * y[0] + m.d * y[1];
            return {};
        };
    }
    [[nodiscard]] auto exact(const Vector& y0, double t) const -> Vector {
        const double s = 0.5 * (a + d);
        const std::complex<double> q = std::sqrt(std::complex<double>{s * s - (a * d - b * c)});
        const std::complex<double> even = std::cosh(q * t);
        const std::complex<double> odd = std::abs(q * t) < 1e-6 ? std::complex<double>{t} : std::sinh(q * t) / q;
        const double scale = std::exp(s * t);
        return {scale * (even * y0[0] + odd * ((a - s) * y0[0] + b * y0[1])).real(),
                scale * (even * y0[1] + odd * (c * y0[0] + (d - s) * y0[1])).real()};
    }
};

auto largest(State v) -> double {
    double out = 0.0;
    for (double x : v) {
        out = std::max(out, std::abs(x));
    }
    return out;
}
auto gap(State a, State b) -> double {
    double out = a.size() == b.size() ? 0.0 : std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        out = std::max(out, std::abs(a[i] - b[i]));
    }
    return out;
}
// How large the solution gets on [0, t], times how much an error made on the way can grow.
auto growth(const Linear& m, const Vector& y0, double t) -> double {
    double size = largest(y0);
    double amplification = 1.0;
    for (int i = 1; i <= 16; ++i) {
        const double s = t * i / 16.0;
        size = std::max(size, largest(m.exact(y0, s)));
        const auto one = m.exact({1.0, 0.0}, s);
        const auto two = m.exact({0.0, 1.0}, s);
        amplification = std::max(amplification, largest(one) + largest(two));
    }
    return std::max(1.0, size * amplification);
}

auto options(OdeMethod method, double relative) -> OdeOptions {
    return {.method = method, .relative = relative, .absolute = 1e-2 * relative, .max_steps = 200'000};
}
auto refusal(OdeMethod m, MathError e) -> fuzz::Verdict {
    return std::format("method {} refused: {}", m, to_string_view(e));
}
auto says(std::string_view what, double value) -> fuzz::Verdict { return std::format("{} {}", what, value); }

// --- The contract -------------------------------------------------------------

// What any solution must satisfy, whatever was asked: it reaches the end, its nodes advance, its
// values are finite, and the continuous output agrees with the nodes.
auto whole(const OdeSolution& s, double t0, double t1) -> fuzz::Verdict {
    const auto times = s.times();
    if (times.empty() || times.front() != t0 || s.final_time() != t1 || s.stop_reason() != OdeStop::end_reached ||
        !s.events().empty()) {
        return "the solution does not cover the interval";
    }
    for (std::size_t i = 0; i < times.size(); ++i) {
        const std::size_t before = i == 0 ? 0 : i - 1;
        if (i > 0 && (t1 > t0 ? !(times[i] > times[before]) : !(times[i] < times[before]))) {
            return "the nodes do not advance";
        }
        const auto y = s.state(i);
        const auto at = s.at(times[i]);
        if (!y || !at || *y != *at || y->size() != s.dimension() || !fuzz::sound(*y)) {
            return "a node and the continuous output differ";
        }
    }
    if (s.final_state() != *s.state(times.size() - 1) || s.state(times.size())) {
        return "final_state or the range of state";
    }
    for (int i = 0; i <= 8; ++i) {
        const double t = i == 8 ? t1 : t0 + (t1 - t0) * (i / 8.0);
        const auto y = s.at(t);
        if (!y || !fuzz::sound(*y)) {
            return "no finite value inside the interval";
        }
    }
    if (s.statistics().steps + 1 < times.size()) {
        return "fewer steps counted than taken";
    }
    return fuzz::pass();
}

// Without continuous output the nodes, states and events are the same, and only at() between the
// nodes is refused.
auto only_nodes(OdeMethod m, double a, double y0, double t, bool watched) -> fuzz::Verdict {
    const OdeRhs f = [a](double at, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -a * y[0] + std::sin(at);
        return {};
    };
    OdeOptions o = options(m, 1e-6);
    o.initial_step = 0.05;
    if (watched) {
        o.events.push_back({.g = [](double, State y) -> Result<double> { return y[0] - 0.3; }});
    }
    const auto run = [&](bool continuous) {
        o.continuous = continuous;
        return splits(m) ? solve_separable({.velocity = [](double, State v, Slope d) -> Result<void> {
                                                d[0] = v[0];
                                                return {};
                                            },
                                            .force = [a](double at, State q, Slope d) -> Result<void> {
                                                d[0] = -a * q[0] + std::sin(at);
                                                return {};
                                            }},
                                           0.0, Vector{y0}, Vector{0.5}, t, o)
                         : solve_ivp(f, 0.0, Vector{y0, 0.5}, t, o);
    };
    const auto with = run(true);
    const auto without = run(false);
    if (!with || !without) {
        return !with && !without && with.error() == without.error() ? fuzz::skip()
                                                                    : fuzz::Verdict{"only one of them has a solution"};
    }
    if (!std::ranges::equal(with->times(), without->times()) || with->events().size() != without->events().size()) {
        return "different nodes";
    }
    for (std::size_t i = 0; i < with->times().size(); ++i) {
        const double node = with->times()[i];
        if (with->state(i) != without->state(i) || without->at(node) != without->state(i)) {
            return "different states";
        }
    }
    const double inside = std::midpoint(with->times().front(), with->times()[1]);
    return with->at(inside) && without->at(inside) == std::unexpected(MathError::domain_error)
               ? fuzz::pass()
               : fuzz::Verdict{"a value between the nodes"};
}

auto any_problem(OdeMethod m, double a, const Vector& y0, double t0, double t1, double relative, double step)
    -> fuzz::Verdict {
    const OdeRhs f = [a](double t, State y, Slope d) -> Result<void> {
        for (std::size_t i = 0; i < y.size(); ++i) {
            const std::size_t other = (i + 1) % y.size();
            d[i] = a * y[i] * (1.0 - y[other]) + std::sin(t);
        }
        return {};
    };
    const OdeOptions o{.method = m, .relative = relative, .absolute = 1e-8, .initial_step = step, .max_steps = 300};
    const auto run = [&]() -> Result<OdeSolution> {
        if (splits(m)) {
            return solve_separable({.velocity = f, .force = f}, t0, y0, y0, t1, o);
        }
        return solve_ivp(f, t0, y0, t1, o);
    };
    const auto s = run();
    if (!s) {
        const auto again = run();
        return !again && again.error() == s.error() ? fuzz::skip() : fuzz::Verdict{"a different second outcome"};
    }
    if (const auto v = whole(*s, t0, t1)) {
        return v;
    }
    const auto again = run();
    return again && again->final_state() == s->final_state() ? fuzz::pass()
                                                              : fuzz::Verdict{"a different second solution"};
}

// --- Laws ---------------------------------------------------------------------

auto tolerance_bounds_the_error(OdeMethod m, double a, double b, double c, double d, double t, double digits)
    -> fuzz::Verdict {
    const Linear system{a, b, c, d};
    const Vector y0{1.0, 0.5};
    const double relative = std::pow(10.0, -digits);
    const auto s = solve_ivp(system.rhs(), 0.0, y0, t, options(m, relative));
    if (!s) {
        return refusal(m, s.error());
    }
    const double allowed = 100.0 * relative * growth(system, y0, t) * (m == bdf ? 10.0 : 1.0);
    for (const double part : {0.13, 0.5, 0.77, 1.0}) {
        const double at = part == 1.0 ? t : part * t;
        const auto y = s->at(at);
        if (!y) {
            return "no value inside";
        }
        if (const double miss = gap(*y, system.exact(y0, at)); !(miss <= allowed)) {
            return std::format("method {}: at {} off by {}, allowed {}", m, at, miss, allowed);
        }
    }
    return fuzz::pass();
}

// A stiff linear system with eigenvalues -10^p and -q in the basis (1, -2), (1, 1).
auto stiff_linear(OdeMethod m, double p, double q, double t) -> fuzz::Verdict {
    const double fast = std::pow(10.0, p);
    const Linear system{-(2.0 * q + fast) / 3.0, -(q - fast) / 3.0, -(2.0 * q - 2.0 * fast) / 3.0,
                        -(q + 2.0 * fast) / 3.0};
    const auto s = solve_ivp(system.rhs(), 0.0, Vector{2.0, -1.0}, t, options(m, 1e-6));
    if (!s) {
        return refusal(m, s.error());
    }
    const double one = std::exp(-q * t);
    const double two = std::exp(-fast * t);
    const double miss = gap(s->final_state(), Vector{one + two, one - 2.0 * two});
    return miss <= 1e-3 ? fuzz::pass() : says("off by", miss);
}

auto there_and_back(OdeMethod m, double x, double v, double t) -> fuzz::Verdict {
    const OdeRhs pendulum = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -std::sin(y[0]);
        return {};
    };
    const Vector y0{x, v};
    const auto there = solve_ivp(pendulum, 0.0, y0, t, options(m, 1e-8));
    if (!there) {
        return refusal(m, there.error());
    }
    const auto back = solve_ivp(pendulum, t, there->final_state(), 0.0, options(m, 1e-8));
    if (!back) {
        return refusal(m, back.error());
    }
    const double miss = gap(back->final_state(), y0);
    // Near the separatrix an error grows like exp(t).
    return miss <= 1e-5 * (1.0 + std::abs(v)) * std::exp(t) ? fuzz::pass() : says("does not come back:", miss);
}

auto two_methods_agree(OdeMethod one, OdeMethod two, double x, double t) -> fuzz::Verdict {
    // Van der Pol with a small parameter, and a forcing.
    const OdeRhs f = [](double s, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = 2.0 * (1.0 - y[0] * y[0]) * y[1] - y[0] + 0.5 * std::cos(s);
        return {};
    };
    const auto a = solve_ivp(f, 0.0, Vector{x, 0.0}, t, options(one, 1e-8));
    const auto b = solve_ivp(f, 0.0, Vector{x, 0.0}, t, options(two, 1e-8));
    if (!a || !b) {
        return refusal(a ? two : one, a ? b.error() : a.error());
    }
    const double miss = gap(a->final_state(), b->final_state());
    return miss <= 1e-4 ? fuzz::pass()
                        : fuzz::Verdict{std::format("methods {} and {} differ by {}", one, two, miss)};
}

// Multiplying the state and the absolute tolerance by a power of 2 multiplies every value by it,
// exactly, and shifting the time of an autonomous system shifts the solution.
auto scales_and_shifts(OdeMethod m, double a, double b, std::int64_t power, double shift) -> fuzz::Verdict {
    const Linear system{a, b, -b, a};
    const double scale = std::ldexp(1.0, static_cast<int>(power));
    OdeOptions o = options(m, 1e-7);
    const auto s = solve_ivp(system.rhs(), 0.0, Vector{1.0, 0.25}, 2.0, o);
    o.absolute *= scale;
    const auto scaled = solve_ivp(system.rhs(), 0.0, Vector{scale, 0.25 * scale}, 2.0, o);
    const auto shifted = solve_ivp(system.rhs(), shift, Vector{1.0, 0.25}, shift + 2.0, options(m, 1e-7));
    if (!s || !scaled || !shifted) {
        return "refused";
    }
    const Vector y = s->final_state();
    const Vector big = scaled->final_state();
    if (big[0] != scale * y[0] || big[1] != scale * y[1]) {
        return says("not exactly scale invariant:", big[0] / scale - y[0]);
    }
    const double miss = gap(shifted->final_state(), y);
    return miss <= 1e-4 * std::max(1.0, largest(y)) ? fuzz::pass() : says("not shift invariant:", miss);
}

auto halving_the_step(OdeMethod m, double a, double b) -> fuzz::Verdict {
    const Linear system{a, b, -b, a};
    const Vector y0{1.0, 0.0};
    const auto butcher_tableau_result = butcher_tableau(m);
    if (!butcher_tableau_result) { return "butcher_tableau gives an error"; }
    const auto order = static_cast<double>(butcher_tableau_result->order);
    const double h = m == gauss6 ? 0.5 : m == implicit_midpoint ? 0.02 : 0.2;
    const auto error = [&](double step) {
        const auto s = solve_ivp(system.rhs(), 0.0, y0, 2.0, {.method = m, .initial_step = step});
        return s ? gap(s->final_state(), system.exact(y0, 2.0)) : std::numeric_limits<double>::quiet_NaN();
    };
    const double coarse = error(h);
    const double fine = error(h / 2.0);
    if (coarse < 1e-9) {
        return fuzz::skip();  // at the level of rounding
    }
    const double observed = std::log2(coarse / fine);
    return observed > order - 0.7 ? fuzz::pass() : says("observed order", observed);
}

// Symmetric methods retrace their steps to rounding, and Gauss methods keep a quadratic invariant.
auto collocation_is_reversible(OdeMethod m, double x, double w, double h) -> fuzz::Verdict {
    const OdeRhs f = [w](double, State y, Slope d) -> Result<void> {
        d[0] = w * y[1];
        d[1] = -w * y[0];
        return {};
    };
    const Vector y0{x, 1.0};
    const OdeOptions o{.method = m, .initial_step = h, .max_steps = 10'000};
    const auto there = solve_ivp(f, 0.0, y0, 40.0 * h, o);
    if (!there) {
        return refusal(m, there.error());
    }
    const auto y = there->final_state();
    const double change = std::hypot(y[0], y[1]) - std::hypot(x, 1.0);
    if (std::abs(change) > 1e-11 * (1.0 + std::abs(x))) {
        return says("the radius changed by", change);
    }
    const auto back = solve_ivp(f, 40.0 * h, y, 0.0, o);
    if (!back) {
        return refusal(m, back.error());
    }
    const double miss = gap(back->final_state(), y0);
    return miss <= 1e-11 * (1.0 + std::abs(x)) ? fuzz::pass() : says("does not retrace:", miss);
}

auto splitting_is_reversible(OdeMethod m, double x, double v, double h) -> fuzz::Verdict {
    const SeparableSystem pendulum{.velocity =
                                       [](double, State p, Slope d) -> Result<void> {
                                           d[0] = p[0];
                                           return {};
                                       },
                                   .force =
                                       [](double, State q, Slope d) -> Result<void> {
                                           d[0] = -std::sin(q[0]);
                                           return {};
                                       }};
    const OdeOptions o{.method = m, .initial_step = h, .max_steps = 10'000};
    const Vector q{x};
    const Vector p{v};
    const auto there = solve_separable(pendulum, 0.0, q, p, 100.0 * h, o);
    if (!there) {
        return refusal(m, there.error());
    }
    const auto y = there->final_state();
    const std::span<const double> all{y};
    const auto back = solve_separable(pendulum, 100.0 * h, all.first(1), all.subspan(1), 0.0, o);
    if (!back) {
        return refusal(m, back.error());
    }
    const double energy = 0.5 * v * v - std::cos(x);
    const double drift = 0.5 * y[1] * y[1] - std::cos(y[0]) - energy;
    if (std::abs(drift) > 2.0 * h * h * (1.0 + v * v)) {
        return says("energy off by", drift);
    }
    // Near the separatrix, energy 1, rounding grows exponentially with the time.
    const double allowed = std::abs(energy - 1.0) < 0.2 ? 1e-4 : 1e-9;
    const double miss = gap(back->final_state(), Vector{x, v});
    return miss <= allowed * (1.0 + std::abs(x) + std::abs(v)) ? fuzz::pass() : says("does not retrace:", miss);
}

// The oscillator at cos(t + phase): the zeros of x - level, from the closed form.
// y' = 1 and g = (y - centre)^2 - half^2: two crossings, however close.
auto close_pair(OdeMethod m, double centre, double half) -> fuzz::Verdict {
    const OdeRhs rhs = [](double, std::span<const double>, std::span<double> out) -> Result<void> {
        std::ranges::fill(out, 1.0);
        return {};
    };
    OdeOptions o;
    o.method = m;
    o.events = {{.g = [=](double, std::span<const double> y) -> Result<double> {
        return (y[0] - centre) * (y[0] - centre) - half * half;
    }}};
    const std::vector<double> start{0.0};
    const auto s = solve_ivp(rhs, 0.0, start, 1.5, o);  // well past both
    if (!s) {
        return "failed";
    }
    if (s->events().size() != 2) {
        return std::format("{} events", s->events().size());
    }
    return std::abs(s->events()[0].t - (centre - half)) < 1e-9 &&
                   std::abs(s->events()[1].t - (centre + half)) < 1e-9
               ? fuzz::pass()
               : fuzz::Verdict{"wrong times"};
}

auto event_times(OdeMethod m, double phase, double level) -> fuzz::Verdict {
    const OdeRhs f = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -y[0];
        return {};
    };
    OdeOptions o = options(m, 1e-9);
    o.events = {{.g = [level](double, State y) -> Result<double> { return y[0] - level; }}};
    const auto s = solve_ivp(f, 0.0, Vector{std::cos(phase), -std::sin(phase)}, 10.0, o);
    if (!s) {
        return refusal(m, s.error());
    }
    Vector want;
    const double base = std::acos(level);
    for (int k = -2; k <= 3; ++k) {
        for (const double root : {base, -base}) {
            const double t = root - phase + 2.0 * std::numbers::pi * k;
            if (t > 1e-3 && t < 10.0 - 1e-3) {
                want.push_back(t);
            } else if (std::abs(t) <= 1e-3 || std::abs(t - 10.0) <= 1e-3) {
                return fuzz::skip();  // a zero at an end may fall on either side
            }
        }
    }
    std::ranges::sort(want);
    if (s->events().size() != want.size()) {
        return std::format("method {}: {} events, {} zeros", m, s->events().size(), want.size());
    }
    for (std::size_t i = 0; i < want.size(); ++i) {
        const OdeEventRecord& e = s->events()[i];
        if (std::abs(e.t - want[i]) > 1e-4 || e.event != 0 || std::abs(e.before.at(0) - level) > 1e-9 ||
            e.before != e.after) {
            return std::format("method {}: event at {}, zero at {}", m, e.t, want[i]);
        }
    }
    return fuzz::pass();
}

// g = (t - a)^k (b - t) at multiples of the step, so that the zeros are met exactly, and for even k
// only touched at a. The other law draws zeros that no sample meets, all of them crossings.
auto exact_zeros(std::int64_t a, std::int64_t gap_steps, std::int64_t k, std::int64_t direction) -> fuzz::Verdict {
    constexpr double step = 0.125;
    const double first = step * static_cast<double>(a);
    const double second = first + step * static_cast<double>(gap_steps);
    const OdeRhs clock = [](double, State, Slope d) -> Result<void> {
        d[0] = 1.0;
        return {};
    };
    const auto g = [=](double t) { return std::pow(t - first, static_cast<double>(k)) * (second - t); };
    OdeOptions o{.method = OdeMethod::rk4, .initial_step = step};
    o.events = {{.g = [&](double t, State) -> Result<double> { return g(t); }, .direction = static_cast<int>(direction)}};
    const auto s = solve_ivp(clock, 0.0, Vector{0.0}, second + 1.0, o);
    if (!s) {
        return "refused";
    }
    Vector want;
    const bool falls_first = k % 2 == 0;  // positive before a, else rising through it
    if (direction == 0 || direction == (falls_first ? -1 : 1)) {
        want.push_back(first);
    }
    if (direction <= 0) {
        want.push_back(second);
    }
    const auto found = s->events();
    const bool same = std::ranges::equal(found, want, [](const OdeEventRecord& e, double t) { return std::abs(e.t - t) < 1e-12; });
    return same ? fuzz::pass() : fuzz::Verdict{std::format("{} events, {} zeros", found.size(), want.size())};
}

// A ball that bounces on the floor: the times of the impacts are a geometric series.
auto bouncing(OdeMethod m, double height, double restitution) -> fuzz::Verdict {
    const OdeRhs f = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -10.0;
        return {};
    };
    OdeOptions o = options(m, 1e-9);
    o.events = {{.g = [](double, State y) -> Result<double> { return y[0]; },
                 .direction = -1,
                 .reset = [restitution](double, Slope y) -> Result<void> {
                     y[1] = -restitution * y[1];
                     return {};
                 }}};
    double speed = 10.0 * std::sqrt(height / 5.0);
    double t = std::sqrt(height / 5.0);
    for (int i = 0; i < 3; ++i) {
        speed *= restitution;
        t += speed / 5.0;
    }
    // Stop half way through the next flight.
    const auto s = solve_ivp(f, 0.0, Vector{height, 0.0}, t + 0.5 * restitution * speed / 5.0, o);
    if (!s) {
        return refusal(m, s.error());
    }
    if (s->events().size() != 4) {
        return std::format("method {}: {} impacts", m, s->events().size());
    }
    const double miss = std::abs(s->events()[3].t - t);
    return miss <= 1e-5 * (1.0 + t) ? fuzz::pass() : says("the fourth impact is off by", miss);
}

// y' = a y + b z, 0 = c y + d z, written with a mass matrix.
auto algebraic(OdeMethod m, double a, double b, double c, double d, double t) -> fuzz::Verdict {
    const OdeRhs f = [=](double, State y, Slope out) -> Result<void> {
        out[0] = a * y[0] + b * y[1];
        out[1] = c * y[0] + d * y[1];
        return {};
    };
    OdeOptions o = options(m, 1e-8);
    o.mass = {1.0, 0.0, 0.0, 0.0};
    const double z0 = -c / d;
    const auto s = solve_ivp(f, 0.0, Vector{1.0, z0}, t, o);
    if (!s) {
        return refusal(m, s.error());
    }
    const double y = std::exp((a - b * c / d) * t);
    const double miss = gap(s->final_state(), Vector{y, z0 * y});
    if (miss > 1e-4 * std::max(1.0, y * (1.0 + std::abs(z0)))) {
        return says("off by", miss);
    }
    const auto wrong = solve_ivp(f, 0.0, Vector{1.0, z0 + 0.1}, t, o);
    return !wrong && wrong == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                              : fuzz::Verdict{"accepted inconsistent values"};
}

// y'' = k y with y(0) = p, y(1) = q.
auto boundary_problem(double k, double p, double q) -> fuzz::Verdict {
    const OdeRhs f = [k](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = k * y[0];
        return {};
    };
    const BoundaryResidual ends = [p, q](State a, State b, Slope r) -> Result<void> {
        r[0] = a[0] - p;
        r[1] = b[0] - q;
        return {};
    };
    const std::complex<double> w = std::sqrt(std::complex<double>{k});
    const auto exact = [&](double x) {
        if (std::abs(w) < 1e-4) {
            return p + (q - p) * x;
        }
        return ((p * std::sinh(w * (1.0 - x)) + q * std::sinh(w * x)) / std::sinh(w)).real();
    };
    const BvpOptions o{.tolerance = 1e-7};
    const auto collocated = solve_bvp_collocation(f, ends, 0.0, 1.0, [](double) { return Vector{0.0, 0.0}; }, o);
    const auto shot = solve_bvp_shooting(f, ends, 0.0, 1.0, Vector{0.0, 0.0}, o);
    if (!collocated || !shot) {
        return std::format("refused: {} {}", collocated ? "shooting" : "collocation",
                           to_string_view(!collocated ? collocated.error() : shot.error()));
    }
    const double size = std::max({1.0, std::abs(p), std::abs(q)});
    if (collocated->mesh().front() != 0.0 || collocated->mesh().back() != 1.0 || !(collocated->residual() <= 1e-7)) {
        return "the mesh or the residual";
    }
    for (const double x : {0.0, 0.21, 0.5, 0.83, 1.0}) {
        const auto a = collocated->at(x);
        const auto b = shot->at(x);
        if (!a || !b) {
            return "no value";
        }
        if (std::abs(a->at(0) - exact(x)) > 1e-4 * size || std::abs(b->at(0) - exact(x)) > 1e-4 * size) {
            return std::format("at {}: {} and {}, exact {}", x, a->at(0), b->at(0), exact(x));
        }
    }
    return fuzz::pass();
}

// y' = -a y + b, y(0) = y0.
auto sensitivity_law(OdeMethod m, double a, double b, double y0, double t) -> fuzz::Verdict {
    const ParametricRhs f = [](double, State y, State p, Slope d) -> Result<void> {
        d[0] = -p[0] * y[0] + p[1];
        return {};
    };
    const auto s = solve_sensitivities(f, 0.0, Vector{y0}, Vector{a, b}, t, options(m, 1e-8));
    if (!s) {
        return refusal(m, s.error());
    }
    const double e = std::exp(-a * t);
    const double value = b / a + (y0 - b / a) * e;
    const double by_a = -b / (a * a) * (1.0 - e) - t * (y0 - b / a) * e;
    const double by_b = (1.0 - e) / a;
    const auto y = s->state(t);
    const auto j = s->sensitivity(t);
    if (!y || !j || j->size() != 2 || s->augmented().dimension() != 3) {
        return "no value";
    }
    const double miss = std::max({std::abs(y->at(0) - value), std::abs(j->at(0) - by_a), std::abs(j->at(1) - by_b)});
    const double size = std::max({1.0, std::abs(value), std::abs(by_a), std::abs(by_b)});
    return miss <= 1e-4 * size ? fuzz::pass() : says("off by", miss);
}

// y' = 1 / (1 + ((p - offset) / scale)^2) + big: the scale of p, which may be far below 1 and below
// |p|, and the size of f are free. In the law above every scale is near 1.
auto sensitivity_at_any_scale(double scale, double position, bool shifted, double big) -> fuzz::Verdict {
    const double offset = shifted ? 1.0 : 0.0;
    if ((shifted && scale < 1e-8) || (big != 0.0 && scale * 1e-9 > 1.0)) {
        return fuzz::skip();  // the rounding of p, or of f, hides the derivative
    }
    const double p = offset + scale * position;
    const double u = (p - offset) / scale;
    const ParametricRhs f = [=](double, State, State q, Slope d) -> Result<void> {
        const double v = (q[0] - offset) / scale;
        d[0] = big + 1.0 / (1.0 + v * v);
        return {};
    };
    const auto s = solve_sensitivities(f, 0.0, Vector{0.0}, Vector{p}, 1.0);
    if (!s) {
        return "refused";
    }
    const double want = -2.0 * u / ((1.0 + u * u) * (1.0 + u * u)) / scale;
    const auto sensitivity_result = s->sensitivity(1.0);
    if (!sensitivity_result) { return "sensitivity gives an error"; }
    const double got = sensitivity_result->at(0);
    // Relative to the largest slope; f / h rounds, with h at least about 1e-5 of the scale or 6e-9.
    const double allowed = 1e-5 / scale + 1e-7;
    return std::abs(got - want) <= allowed ? fuzz::pass() : fuzz::Verdict{std::format("{} instead of {}", got, want)};
}

// y'' + w^2 y = 1 with y = 0 at both ends, near and at the resonance w = pi, where there is no
// solution. The other law stops before it. An answer must be right.
auto near_resonance(double distance, double tolerance) -> fuzz::Verdict {
    const double square = std::numbers::pi * std::numbers::pi + distance;
    const OdeRhs f = [square](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = 1.0 - square * y[0];
        return {};
    };
    const BoundaryResidual ends = [](State a, State b, Slope r) -> Result<void> {
        r[0] = a[0];
        r[1] = b[0];
        return {};
    };
    const auto s = solve_bvp_collocation(f, ends, 0.0, 1.0, [](double) { return Vector{0.0, 0.0}; }, {.tolerance = tolerance});
    if (!s) {
        // The solution is of size 1 / distance: too large for the tolerance, or for its rounding.
        const bool close = std::abs(distance) < 1e3 * tolerance || std::abs(distance) * tolerance < 1e-11;
        return s == std::unexpected(MathError::not_converged) && close ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    if (distance == 0.0) {
        return "a problem without a solution was solved";
    }
    const double w = std::sqrt(square);
    const double want = (1.0 - 1.0 / std::cos(0.5 * w)) / square;
    const auto at_result = s->at(0.5);
    if (!at_result) { return "at gives an error"; }
    const double got = at_result->at(0);
    return std::abs(got - want) <= 0.5 * std::abs(want) + 1e-3 ? fuzz::pass() : fuzz::Verdict{std::format("{} instead of {}", got, want)};
}

// y' = -L (y - cos(w (t - t0))) from the closed form, for any time scale and start. The stiff law has
// no forcing, so no derivative with respect to t.
auto forced_decay(OdeMethod m, double length, double start, double turns, double stiffness) -> fuzz::Verdict {
    if (length < 1e-9 * std::abs(start) * std::max(1.0, stiffness)) {
        return fuzz::skip();  // the rounding of t, times the rate of decay, exceeds the tolerance
    }
    const double end = start + length;
    const double span = end - start;
    const double w = turns / length;
    const double rate = stiffness / length;
    const OdeRhs f = [=](double t, State y, Slope d) -> Result<void> {
        d[0] = -rate * (y[0] - std::cos(w * (t - start)));
        return {};
    };
    auto o = options(m, 1e-7);
    o.max_steps = 20000;
    const auto s = solve_ivp(f, start, Vector{0.0}, end, o);
    if (!s) {
        // The steps of bdf must be equal to many digits, which times far from 0 do not allow.
        return m == bdf && length < 1e-4 * std::abs(start) ? fuzz::pass() : refusal(m, s.error());
    }
    const double size = rate * rate + w * w;
    const double want = rate / size * (rate * std::cos(w * span) + w * std::sin(w * span) - rate * std::exp(-rate * span));
    const double miss = std::abs(s->final_state()[0] - want);
    return miss <= 1e-4 ? fuzz::pass() : says("off by", miss);
}

auto tableau_rows(OdeMethod m) -> fuzz::Verdict {
    const auto t = butcher_tableau(m);
    if (!t) {
        return t == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"another error"};
    }
    double total = 0.0;
    for (std::size_t i = 0; i < t->stages; ++i) {
        total += t->b.at(i).value();
        double row = 0.0;
        for (std::size_t j = 0; j < t->stages; ++j) {
            row += t->a.at(i * t->stages + j).value();
        }
        if (std::abs(row - t->c.at(i).value()) > 1e-12) {
            return "a row does not sum to c";
        }
    }
    return std::abs(total - 1.0) < 1e-13 ? fuzz::pass() : says("weights sum to", total);
}

auto rosenbrock_rows(std::int64_t row) -> fuzz::Verdict {
    const auto t = rodas4_tableau();
    const auto i = static_cast<std::size_t>(row);
    double a = 0.0;
    double g = 0.0;
    for (std::size_t j = 0; j < t.stages; ++j) {
        a += t.alpha.at(i * t.stages + j);
        g += t.gammas.at(i * t.stages + j);
    }
    return std::abs(a - t.c.at(i)) < 1e-12 && std::abs(g - t.d.at(i)) < 1e-12 ? fuzz::pass()
                                                                              : says("row sum", a);
}

// An end time out of all proportion to the step budget: an error, or the end really reached with a
// finite state. y'' = -y for the methods of bounded step, which cannot cross such a span.
auto extreme_end(OdeMethod m, double sign, double exponent) -> fuzz::Verdict {
    const double t1 = sign * std::pow(10.0, exponent);
    OdeOptions options;
    options.method = m;
    options.max_steps = 200;
    options.initial_step = m == rk4 || m == implicit_midpoint || m == gauss4 || m == gauss6 || splits(m) ? 0.01 : 0.0;
    const Vector q{1.0};
    const Vector p{0.0};
    const Vector both{1.0, 0.0};
    const Linear oscillator{0.0, 1.0, -1.0, 0.0};
    const SeparableSystem separable{
        .velocity = [](double, State v, Slope out) -> Result<void> {
            out[0] = v[0];
            return {};
        },
        .force = [](double, State x, Slope out) -> Result<void> {
            out[0] = -x[0];
            return {};
        }};
    const auto run = splits(m) ? solve_separable(separable, 0.0, q, p, t1, options)
                               : solve_ivp(oscillator.rhs(), 0.0, both, t1, options);
    if (!run) {
        return fuzz::pass();
    }
    const bool implicit = m == radau5 || m == bdf || m == rodas4 || m == automatic;
    if (!implicit) {
        return "claimed to cross a span that its steps cannot";
    }
    return run->final_time() == t1 && std::isfinite(largest(run->final_state())) ? fuzz::pass()
                                                                                : fuzz::Verdict{"part of a solution"};
}

}  // namespace

auto main() -> int {
    const auto part = fuzz::mixed(fuzz::reals(-2.0, 2.0), fuzz::any_real(), 0.05);
    const auto time = fuzz::mixed(fuzz::reals(-3.0, 3.0), fuzz::any_real(), 0.05);
    const auto entry = fuzz::reals(-2.0, 2.0);
    const auto positive = fuzz::reals(0.1, 3.0);
    return fuzz::Suite("fuzz: nimblecas.odesolve", 60)
        .function("solve_ivp on any problem", any_problem, all_methods(), part, fuzz::vectors_of(part, 0, 3), time,
                  time, fuzz::mixed(fuzz::magnitudes(-9.0, -2.0), fuzz::any_real(), 0.05),
                  fuzz::mixed(fuzz::reals(0.0, 0.5), fuzz::any_real(), 0.05))
        .function("solve_ivp against the matrix exponential", tolerance_bounds_the_error, adaptive_methods(),
                  entry, entry, entry, entry, fuzz::reals(-2.0, 3.0), fuzz::reals(3.0, 9.0))
        .function("solve_ivp stiff", stiff_linear, fuzz::one_of(std::vector{radau5, bdf, rodas4, automatic}),
                  fuzz::reals(1.0, 6.0), positive, fuzz::reals(0.1, 4.0))
        .function("solve_ivp there and back", there_and_back, adaptive_methods(), entry, entry,
                  fuzz::reals(0.1, 6.0))
        .function("solve_ivp methods agree", two_methods_agree, adaptive_methods(), adaptive_methods(), entry,
                  fuzz::reals(0.1, 6.0))
        .function("solve_ivp scaling and shift", scales_and_shifts,
                  fuzz::one_of(std::vector{dormand_prince54, dop853, adams}), entry, entry, fuzz::integers(-30, 30),
                  fuzz::reals(-100.0, 100.0))
        .function("solve_ivp order", halving_the_step,
                  fuzz::one_of(std::vector{rk4, implicit_midpoint, gauss4, gauss6}), fuzz::reals(-1.0, 0.5),
                  fuzz::reals(0.5, 2.0))
        .function("solve_ivp collocation is reversible", collocation_is_reversible,
                  fuzz::one_of(std::vector{implicit_midpoint, gauss4, gauss6}), entry, positive,
                  fuzz::reals(0.01, 0.5))
        .function("solve_separable is reversible", splitting_is_reversible,
                  fuzz::one_of(std::vector{verlet, yoshida4, yoshida6, yoshida8}), entry, entry,
                  fuzz::reals(0.01, 0.3))
        .function("solve_ivp two crossings in one step", close_pair, adaptive_methods(),
                  fuzz::reals(0.05, 0.95), fuzz::reals(1e-6, 0.02))
        .function("solve_ivp events", event_times, adaptive_methods(), fuzz::reals(-3.0, 3.0),
                  fuzz::reals(-0.9, 0.9))
        .law("events at exact zeros", exact_zeros, fuzz::integers(1, 20), fuzz::integers(1, 12), fuzz::integers(1, 4),
             fuzz::integers(-1, 1))
        .law("fast forcing at any time", forced_decay, implicit_methods(), fuzz::magnitudes(-10.0, 2.0),
             fuzz::mixed(fuzz::reals(-1.0, 1.0), fuzz::magnitudes(0.0, 6.0, true), 0.5), fuzz::reals(0.1, 20.0),
             fuzz::magnitudes(-1.0, 4.0))
        .law("sensitivities at any scale", sensitivity_at_any_scale, fuzz::magnitudes(-13.0, 3.0), fuzz::reals(-3.0, 3.0),
             fuzz::Arbitrary<bool>::make(), fuzz::one_of(std::vector{0.0, 1.0}))
        .law("a boundary problem near resonance", near_resonance,
             fuzz::mixed(fuzz::magnitudes(-9.0, 0.0, true), fuzz::one_of(std::vector{0.0}), 0.2), fuzz::magnitudes(-9.0, -4.0))
        .function("solve_ivp bouncing", bouncing, adaptive_methods(), fuzz::reals(0.5, 20.0),
                  fuzz::reals(0.3, 0.95))
        .function("solve_ivp with a mass matrix", algebraic, implicit_methods(), entry, entry, entry,
                  fuzz::reals(0.5, 3.0), fuzz::reals(0.1, 2.0))
        .function("solve_bvp_collocation against the closed form", boundary_problem, fuzz::reals(-8.0, 20.0),
                  entry, entry)
        .function("solve_bvp_shooting against the closed form", boundary_problem, fuzz::reals(-4.0, 4.0), entry,
                  entry)
        .function("solve_sensitivities against the closed form", sensitivity_law, adaptive_methods(),
                  fuzz::reals(0.2, 3.0), entry, entry, fuzz::reals(0.1, 4.0))
        .function("butcher_tableau", tableau_rows, all_methods())
        .function("rodas4_tableau", rosenbrock_rows, fuzz::integers(0, 5))
        .law("only nodes", only_nodes, all_methods(), fuzz::reals(-2.0, 9.0), fuzz::reals(-1.0, 1.0), fuzz::reals(0.1, 6.0),
             fuzz::Arbitrary<bool>::make())
        .law("an extreme end time", extreme_end, all_methods(), fuzz::one_of(std::vector{-1.0, 1.0}),
             fuzz::reals(5.0, 308.25))
        .run();
}
