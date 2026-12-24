// Fuzz tests for nimblecas.simulation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. Parameters are drawn from it and each model is compared with the closed form
// or with a linear system written by hand.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed)
        : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double {
        return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0;
    }
    std::mt19937_64 engine;
};

auto num(double v) -> Expr { return Expr::real(v); }
auto u() -> Expr { return Expr::symbol("u"); }

using Time = std::function<double(double)>;

// The variable follows the function, and the energy balances.
auto follows(const Model& m, double end, const std::vector<std::pair<std::string, Time>>& want,
             double tolerance = 1e-5, bool balance = true) -> Verdict {
    SimulationOptions options;
    options.samples = 13;
    const auto run = simulate(m, end, options);
    if (!run) {
        return run.error().message;
    }
    for (const auto& [name, f] : want) {
        const auto values = series(*run, name);
        if (!values) {
            return "no variable " + name;
        }
        auto t = run->times.begin();
        for (const double v : *values) {
            const double expected = f(*t);
            if (!(std::abs(v - expected) <= tolerance * (1.0 + std::abs(expected)))) {
                return std::format("{} = {} instead of {} at t = {}", name, v, expected, *t);
            }
            ++t;
        }
    }
    if (balance) {
        double scale = 1.0;
        for (std::size_t k = 0; k < run->stored.size(); ++k) {
            scale = std::max({scale, std::abs(run->stored[k]), std::abs(run->supplied[k]),
                              std::abs(run->lost[k])});
        }
        auto supplied = run->supplied.begin();
        auto lost = run->lost.begin();
        for (const double e : run->stored) {
            const double gap = e - run->stored.front() - *supplied++ + *lost++;
            if (!(std::abs(gap) <= 1e-5 * scale)) {
                return std::format("energy off by {} of {}", gap, scale);
            }
        }
    }
    return fuzz::pass();
}

auto constant(double v) -> Time {
    return [v](double) { return v; };
}

// source - resistor - capacitor to ground
auto rc_circuit(double v, double r, double c, double v0) -> Model {
    return {.components = {voltage_source("s", num(v)), resistor("r", r), capacitor("c", c, v0),
                           ground("g")},
            .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
}

auto rc_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(-10, 10);
    const double r = x.between(10, 1000);
    const double c = x.between(1e-4, 1e-2);
    const double v0 = x.between(-5, 5);
    const double tau = r * c;
    return follows(rc_circuit(v, r, c, v0), 3 * tau,
                   {{"c.v", [=](double t) { return v + (v0 - v) * std::exp(-t / tau); }}});
}

// The solution between the samples, on both sides of the jump of a held value.
auto between_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(-10, 10);
    const double tau = x.between(0.05, 2);
    const double v0 = x.between(-5, 5);
    const double period = x.between(0.2, 0.7);
    Model m = rc_circuit(v, 100 * tau, 0.01, v0);
    m.components.push_back(source("t", time_symbol()));
    m.components.push_back(sampled_block("held", u(), period));
    m.connections.push_back({"t.y", "held.u"});
    const auto run = simulate(m, 2.0, {.samples = 2, .dense = true});
    if (!run) {
        return run.error().message;
    }
    const auto slot = [&](const std::string& name) { return static_cast<std::size_t>(std::ranges::find(run->names, name) - run->names.begin()); };
    const std::size_t voltage = slot("c.v");
    const std::size_t held = slot("held.y");
    for (int k = 0; k < 20; ++k) {
        const double t = x.between(0, 2);
        const auto all = values_between(*run, t);
        const double want = v + (v0 - v) * std::exp(-t / tau);
        const double last = period * std::floor(t / period);
        const bool near = std::abs(t - last) < 1e-6 || std::abs(t - last - period) < 1e-6;
        if (!all || !(std::abs(all->at(voltage) - want) <= 1e-5 * (1.0 + std::abs(want))) || (!near && !(std::abs(all->at(held) - last) <= 1e-9))) {
            return std::format("another value than {} and {} at {}", want, last, t);
        }
    }
    const auto before = values_between(*run, period, true);
    const auto after = values_between(*run, period);
    if (!before || !after || !(std::abs(before->at(held)) <= 1e-9) || !(std::abs(after->at(held) - period) <= 1e-9)) {
        return "the two sides of a jump";
    }
    return values_between(*run, 2.1) || values_between(*run, -0.1) || values_between(*run, std::nan("")) ? Verdict{"a time outside"} : fuzz::pass();
}

// A mass pushed by a force that the caller gives in pieces: x'' = f(t), a cubic in each piece.
auto stepped_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    Component c;
    c.name = "m";
    c.variables = {"x", "w"};
    c.parameters = {{"f", 0.0}};
    c.equations = {der(Expr::symbol("x")).add(num(-1).mul(Expr::symbol("w"))), der(Expr::symbol("w")).add(num(-1).mul(Expr::symbol("f")))};
    double at = x.between(-1, 1);
    double speed = x.between(-1, 1);
    c.initial = {{"x", at}, {"w", speed}};
    const std::vector<std::string> inputs{"m.f"};
    auto run = SteppedSimulation::start({.components = {c}}, inputs, 4.0);
    const std::size_t pieces = 1 + x.below(4);
    double time = 0.0;
    for (std::size_t k = 0; k < pieces; ++k) {
        if (!run) {
            return run.error().message;
        }
        std::vector<double> f(1 + x.below(4));
        std::ranges::generate(f, [&] { return x.between(-2, 2); });
        const double h = x.between(0.1, 1);
        double power = h;
        double order = 1.0;
        double next = at + speed * h;
        double faster = speed;
        for (const double a : f) {
            faster += a * power / order;
            next += a * power * h / (order * (order + 1.0));
            power *= h;
            order += 1.0;
        }
        const std::vector<std::vector<double>> given{f};
        // The value from which a piece starts stays as it was.
        const auto old = run->value("m.x");
        const auto then = run->advanced(time + h, given);
        if (run->value("m.x") != old || run->time() != time) {
            return "advanced changed the state it began from";
        }
        run = then;
        time += h;
        at = next;
        speed = faster;
        if (!run || !(std::abs(run->value("m.x").value_or(1e9) - at) <= 1e-5) || !(std::abs(run->value("m.w").value_or(1e9) - speed) <= 1e-5) || run->time() != time) {
            return std::format("piece {}: x = {} and w = {} expected at {}", k, at, speed, time);
        }
    }
    const std::vector<std::vector<double>> one{{0.0}};
    return run->value("m.y") || run->advanced(time - 0.05, one) || run->advanced(4.1, one) || run->advanced(time, {}) ? Verdict{"a name, a time or inputs out of range"} : fuzz::pass();
}

// A current source into a resistor beside an inductor.
// A capacitor straight across a source: its current is the derivative of the voltage.
auto constraint_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double a = x.between(-5, 5);
    const double w = x.between(0.2, 4);
    const double c = x.between(0.1, 2);
    const Model m{.components = {voltage_source(
                                     "s", num(a).mul(Expr::apply("sin", {num(w).mul(time_symbol())}))),
                                 capacitor("c", c), ground("g")},
                  .connections = {{"s.p", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
    return follows(m, 3, {{"c.i", [=](double t) { return c * a * w * std::cos(w * t); }}});
}

auto rl_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double i = x.between(-3, 3);
    const double r = x.between(1, 100);
    const double l = x.between(0.1, 2);
    const double i0 = x.between(-1, 1);
    const Model m{.components = {current_source("s", num(i)), resistor("r", r), inductor("l", l, i0),
                                 ground("g")},
                  .connections = {{"s.n", "r.p"}, {"r.p", "l.p"}, {"r.n", "s.p"}, {"l.n", "s.p"},
                                  {"g.p", "s.p"}}};
    return follows(m, 3 * l / r,
                   {{"l.i", [=](double t) { return i + (i0 - i) * std::exp(-t * r / l); }}});
}

auto signal_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double level = x.between(-4, 4);
    const double k = x.between(-3, 3);
    const double r1 = x.between(1, 100);
    const double r2 = x.between(1, 100);
    const Model m{
        .components = {source("in", num(level).mul(time_symbol())), gain("k", k),
                       signal_voltage_source("s"), resistor("a", r1), resistor("b", r2),
                       voltage_sensor("v"), ground("g")},
        .connections = {{"in.y", "k.u"}, {"k.y", "s.u"}, {"s.p", "a.p"}, {"a.n", "b.p"},
                        {"b.n", "s.n"}, {"v.p", "b.p"}, {"v.n", "b.n"}, {"g.p", "s.n"}}};
    return follows(m, 2,
                   {{"v.y", [=](double t) { return level * t * k * r2 / (r1 + r2); }}});
}

auto diode_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(1, 10);
    const double r = x.between(100, 10000);
    auto d = diode("d", 1e-12, 0.025);
    d.guesses = {{"v", 0.6}};
    const Model m{.components = {voltage_source("s", num(v)), resistor("r", r), d, ground("g")},
                  .connections = {{"s.p", "r.p"}, {"r.n", "d.p"}, {"d.n", "s.n"}, {"g.p", "s.n"}}};
    const auto run = simulate(m, 1);
    if (!run) {
        return run.error().message;
    }
    const auto across = series(*run, "d.v");
    const double vd = across ? across->front() : 0.0;
    const double gap = (v - vd) / r - 1e-12 * std::expm1(vd / 0.025);
    return std::abs(gap) <= 1e-9 * v / r ? fuzz::pass() : Verdict{"the currents differ"};
}

auto ideal_diode_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double a = x.between(0.5, 10);
    const double w = x.between(0.5, 3);
    auto d = ideal_diode("d");
    d.discrete = {{"on", 1.0}};
    const Model m{
        .components = {voltage_source(
                           "s", num(a).mul(Expr::apply("sin", {num(w).mul(time_symbol())}))),
                       d, resistor("r", x.between(1, 100)), ground("g")},
        .connections = {{"s.p", "d.p"}, {"d.n", "r.p"}, {"r.n", "s.n"}, {"g.p", "s.n"}}};
    // One period and a quarter: the diode turns off and on again.
    return follows(m, 2.5 * std::numbers::pi / w,
                   {{"r.v", [=](double t) { return std::max(0.0, a * std::sin(w * t)); }}}, 1e-6);
}

auto switch_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(1, 10);
    const double at = x.between(0.2, 1.5);
    const Model m{.components = {voltage_source("s", num(v)), ideal_switch("w", at),
                                 resistor("r", 1), capacitor("c", 1), ground("g")},
                  .connections = {{"s.p", "w.p"}, {"w.n", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"},
                                  {"g.p", "s.n"}}};
    return follows(
        m, 3, {{"c.v", [=](double t) { return t < at ? 0.0 : v * (1 - std::exp(-(t - at))); }}});
}

auto transformer_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(-10, 10);
    const double size = x.between(0.2, 5);
    const double n = x.below(2) == 0 ? size : -size;
    const double r = x.between(1, 100);
    const Model m{.components = {voltage_source("s", num(v)), transformer("t", n), resistor("r", r),
                                 ground("g"), ground("h")},
                  .connections = {{"s.p", "t.p1"}, {"s.n", "t.n1"}, {"g.p", "s.n"}, {"t.p2", "r.p"},
                                  {"t.n2", "r.n"}, {"h.p", "r.n"}}};
    return follows(m, 1, {{"r.v", constant(v / n)}, {"t.i1", constant(v / (n * n * r))}}, 1e-9);
}

// The four controlled sources, controlled by a source across the control pins (voltage) or by
// the current of a resistor in series with them, each into a resistor.
auto controlled_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(-10, 10);
    const double gain = x.between(-5, 5);
    const double control = x.between(1, 100);
    const double load = x.between(1, 100);
    const auto kind = x.below(4);
    const bool by_current = kind >= 2;
    const auto part = kind == 0   ? voltage_controlled_voltage_source("k", gain)
                      : kind == 1 ? voltage_controlled_current_source("k", gain)
                      : kind == 2 ? current_controlled_voltage_source("k", gain)
                                  : current_controlled_current_source("k", gain);
    Model m{.components = {voltage_source("s", num(v)), part, resistor("r", load), ground("g")},
            .connections = {{"g.p", "s.n"}, {"k.n1", "g.p"}, {"k.p2", "r.p"}, {"r.n", "g.p"},
                            {"k.n2", "g.p"}}};
    if (by_current) {
        m.components.push_back(resistor("in", control));
        m.connections.emplace_back("s.p", "in.p");
        m.connections.emplace_back("in.n", "k.p1");
    } else {
        m.connections.emplace_back("s.p", "k.p1");
    }
    const double input = by_current ? v / control : v;
    // A current into p2 comes out of the load.
    const double want = kind == 0 || kind == 2 ? gain * input : -gain * input * load;
    return follows(m, 1, {{"r.v", constant(want)}}, 1e-9);
}

auto op_amp_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(-1, 1);
    const double a = x.between(10, 1000);
    const double b = x.between(10, 1000);
    const Model m{.components = {voltage_source("s", num(v)), resistor("a", a), resistor("b", b),
                                 op_amp("o"), ground("g")},
                  .connections = {{"s.p", "a.p"}, {"a.n", "o.minus"}, {"b.p", "o.minus"},
                                  {"b.n", "o.out"}, {"o.plus", "s.n"}, {"g.p", "s.n"}}};
    return follows(m, 1, {{"o.out_v", constant(-v * b / a)}}, 1e-9);
}

// The speed of a motor against a viscous load settles at v k / (r d + k^2).
auto motor_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(1, 24);
    const double r = x.between(0.5, 3);
    const double l = x.between(0.05, 0.3);
    const double k = x.between(0.1, 1);
    const double j = x.between(0.01, 0.05);
    const double d = x.between(0.05, 0.5);
    const Model m{.components = {voltage_source("s", num(v)), ground("g"), dc_motor("m", r, l, k),
                                 inertia("j", j), torsion_damper("d", d), fixed_angle("w")},
                  .connections = {{"s.p", "m.p"}, {"s.n", "m.n"}, {"g.p", "s.n"},
                                  {"m.shaft", "j.flange"}, {"d.a", "w.flange"},
                                  {"d.b", "j.flange"}}};
    SimulationOptions options;
    options.samples = 2;
    const auto run = simulate(m, 30, options);
    if (!run) {
        return run.error().message;
    }
    const auto speed = series(*run, "j.v");
    const double want = v * k / (r * d + k * k);
    return speed && std::abs(speed->back() - want) <= 1e-5 * want ? fuzz::pass()
                                                                  : Verdict{"steady speed"};
}

// An oscillator against the matrix exponential of the system written by hand.
auto oscillator(std::int64_t seed, bool rotational) -> Verdict {
    Random x(seed);
    const double mass_value = x.between(0.5, 4);
    const double k = x.between(0.5, 9);
    const double d = x.between(0, 2);
    const double q0 = x.between(-2, 2);
    const double v0 = x.between(-2, 2);
    const double f = x.between(-3, 3);
    Model m;
    m.components = rotational
                       ? std::vector<Component>{fixed_angle("w"), torsion_spring("k", k),
                                                torsion_damper("d", d),
                                                inertia("m", mass_value, q0, v0),
                                                torque("f", num(f))}
                       : std::vector<Component>{fixed_point("w"), spring("k", k), damper("d", d),
                                                mass("m", mass_value, q0, v0), force("f", num(f))};
    m.connections = {{"w.flange", "k.a"}, {"w.flange", "d.a"}, {"k.b", "m.flange"},
                     {"d.b", "m.flange"}, {"f.flange", "m.flange"}};
    const auto exact = [=](double t) {
        // state (q - f/k, v)
        lti::RealMatrix a{2, 2, {0.0, t, -k / mass_value * t, -d / mass_value * t}};
        const auto e = lti::expm(a);
        return e ? e->at(0, 0) * (q0 - f / k) + e->at(0, 1) * v0 + f / k
                 : std::numeric_limits<double>::quiet_NaN();
    };
    return follows(m, 3, {{"m.x", exact}}, 1e-5);
}

auto mass_law(std::int64_t seed) -> Verdict { return oscillator(seed, false); }
auto rotor_law(std::int64_t seed) -> Verdict { return oscillator(seed, true); }

auto friction_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double d = x.between(0.5, 3);
    const double m_value = x.between(0.5, 3);
    const double v0 = x.between(-4, 4);
    const Model viscous{.components = {mass("m", m_value, 0, v0), friction("f", d, 0, 1)},
                        .connections = {{"m.flange", "f.flange"}}};
    auto out = follows(viscous, 2,
                       {{"m.v", [=](double t) { return v0 * std::exp(-t * d / m_value); }}});
    if (out) {
        return out;
    }
    // With dry friction too, the balance of energy still holds and the speed falls.
    const Model both{.components = {mass("m", m_value, 0, v0), friction("f", d, 1, 0.1)},
                     .connections = {{"m.flange", "f.flange"}}};
    return follows(both, 2, {});
}

auto gear_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double size = x.between(0.2, 5);
    const double n = x.below(2) == 0 ? size : -size;
    const double j1 = x.between(0.5, 3);
    const double j2 = x.between(0.5, 3);
    const double tau = x.between(-3, 3);
    const Model m{.components = {torque("t", num(tau)), inertia("a", j1), gear("n", n),
                                 inertia("b", j2)},
                  .connections = {{"t.flange", "a.flange"}, {"a.flange", "n.a"},
                                  {"n.b", "b.flange"}}};
    const double acceleration = n * tau / (j2 + n * n * j1);
    return follows(m, 2, {{"b.x", [=](double t) { return acceleration * t * t / 2; }}});
}

auto thermal_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double c = x.between(0.5, 5);
    const double g = x.between(0.2, 3);
    const double outside = x.between(250, 350);
    const double t0 = x.between(250, 450);
    const double q = x.between(-20, 20);
    const bool conv = x.below(2) == 0;
    const Model m{.components = {heat_capacitor("a", c, t0),
                                 conv ? convection("k", g / 2, 2) : thermal_conductor("k", g),
                                 temperature_source("o", num(outside)), heat_source("h", num(q))},
                  .connections = {{"a.port", "k.a"}, {"k.b", "o.port"}, {"h.port", "a.port"}}};
    const double limit = outside + q / g;
    return follows(m, 3,
                   {{"a.x", [=](double t) { return limit + (t0 - limit) * std::exp(-g * t / c); }}},
                   1e-6);
}

auto radiation_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double c = x.between(0.5, 5);
    const double e = x.between(0.1, 1);
    const double area = x.between(0.1, 2);
    const double t0 = x.between(400, 1500);
    const Model m{.components = {heat_capacitor("a", c, t0), radiation("r", e, area),
                                 temperature_source("o", num(0))},
                  .connections = {{"a.port", "r.a"}, {"r.b", "o.port"}}};
    const double k = 5.670374419e-8 * e * area;
    return follows(
        m, 3, {{"a.x", [=](double t) { return std::pow(std::pow(t0, -3) + 3 * k * t / c, -1.0 / 3); }}});
}

auto fluid_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double area = x.between(0.5, 3);
    const double r = x.between(2000, 20000);
    const double h0 = x.between(0, 2);
    const double rise = x.between(0, 20000);
    const double back = x.between(0, 5000);
    // reservoir - pump - pipe - tank
    const Model m{.components = {reservoir("o", back), pump("u", num(rise)), pipe("p", r),
                                 tank("t", area, 1000, 9.81, h0)},
                  .connections = {{"o.port", "u.a"}, {"u.b", "p.a"}, {"p.b", "t.port"}}};
    const double top = (back + rise) / 9810.0;
    const double rate = 9810.0 / (r * area);
    return follows(m, 3,
                   {{"t.h", [=](double t) { return top + (h0 - top) * std::exp(-rate * t); }}});
}

auto block_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double a = x.between(-2, 2);
    const double b = x.between(-2, 2);
    const double pole = x.between(0.3, 3);
    const auto lag = lti::make_state_space({1, 1, {-pole}}, {1, 1, {1.0}}, {1, 1, {1.0}},
                                           {1, 1, {0.0}});
    if (!lag) {
        return "no system";
    }
    const auto linear = linear_block("lag", *lag);
    if (!linear) {
        return "no block";
    }
    const Model m{
        .components = {source("one", num(1)), source("t", time_symbol()), sum_block("s", a, b),
                       product_block("p"), integrator("i", a),
                       function_block("f", u().mul(u()).add(num(b))), *linear},
        .connections = {{"one.y", "s.u1"}, {"t.y", "s.u2"}, {"t.y", "p.u1"}, {"t.y", "p.u2"},
                        {"one.y", "i.u"}, {"t.y", "f.u"}, {"one.y", "lag.u"}}};
    return follows(m, 2,
                   {{"s.y", [=](double t) { return a + b * t; }},
                    {"p.y", [](double t) { return t * t; }},
                    {"i.y", [=](double t) { return a + t; }},
                    {"f.y", [=](double t) { return t * t + b; }},
                    {"lag.y", [=](double t) { return -std::expm1(-pole * t) / pole; }}},
                   1e-5, false);
}

// A delay fed with its own output plus a step counts the periods.
auto counts(double period, double step) -> Verdict {
    const Model m{.components = {source("one", num(step)), sum_block("s", 1, 1),
                                 unit_delay("d", period)},
                  .connections = {{"one.y", "s.u1"}, {"d.y", "s.u2"}, {"s.y", "d.u"}}};
    return follows(m, 4.5 * period,
                   {{"d.y", [=](double t) { return step * std::floor(t / period + 1e-9); }}}, 1e-9,
                   false);
}

auto sampled_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double step = x.between(0.1, 2);
    const double start = x.between(-3, 3);
    if (auto v = counts(step, start)) {
        return v;
    }
    const double period = x.between(0.1, 0.7);
    const double offset = x.between(0, 0.3);
    const Model m{.components = {source("t", time_symbol()),
                                 sampled_block("h", u(), period, offset),
                                 unit_delay("d", period, -1.0)},
                  .connections = {{"t.y", "h.u"}, {"t.y", "d.u"}}};
    // Away from the sampling instants both are known.
    SimulationOptions options;
    options.samples = 17;
    const auto run = simulate(m, 2, options);
    if (!run) {
        return run.error().message;
    }
    const auto h = series(*run, "h.y");
    const auto d = series(*run, "d.y");
    if (!h || !d) {
        return "no series";
    }
    for (std::size_t k = 0; k < run->times.size(); ++k) {
        const double t = run->times[k];
        const double held = t < offset ? 0.0 : offset + period * std::floor((t - offset) / period);
        const double ticks = std::floor(t / period);
        const double before = ticks < 1 ? -1.0 : (ticks - 1) * period;
        const bool near_h = std::abs(std::remainder(t - offset, period)) < 1e-9;
        const bool near_d = t > 0 && std::abs(std::remainder(t, period)) < 1e-9;
        if (!near_h && std::abs(h->at(k) - held) > 1e-9) {
            return std::format("hold {} instead of {} at {}", h->at(k), held, t);
        }
        if (!near_d && std::abs(d->at(k) - before) > 1e-9) {
            return std::format("delay {} instead of {} at {}", d->at(k), before, t);
        }
    }
    return fuzz::pass();
}

// A ladder of resistors and capacitors, every capacitor to ground.
auto ladder(Random& x, std::size_t n) -> Model {
    Model m{.components = {voltage_source("s", num(1)), ground("g")},
            .connections = {{"g.p", "s.n"}}};
    std::string last = "s.p";
    for (std::size_t i = 0; i < n; ++i) {
        const auto r = "r" + std::to_string(i);
        const auto c = "c" + std::to_string(i);
        m.components.push_back(resistor(r, x.between(0.5, 3)));
        m.components.push_back(capacitor(c, x.between(0.2, 2)));
        m.connections.emplace_back(last, r + ".p");
        m.connections.emplace_back(r + ".n", c + ".p");
        m.connections.emplace_back(c + ".n", "s.n");
        last = c + ".p";
    }
    return m;
}

auto final_of(const Model& m, const std::string& name) -> std::optional<double> {
    SimulationOptions options;
    options.samples = 2;
    const auto run = simulate(m, 1.5, options);
    if (!run) {
        return std::nullopt;
    }
    const auto v = series(*run, name);
    return v ? std::optional<double>{v->back()} : std::nullopt;
}

// Renaming and reordering components and connections changes nothing.
auto include_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = 1 + x.below(3);
    auto m = ladder(x, n);
    const auto want = final_of(m, "c0.v");
    auto shuffled = m;
    std::ranges::shuffle(shuffled.components, x.engine);
    std::ranges::shuffle(shuffled.connections, x.engine);
    for (auto& [a, b] : shuffled.connections) {
        if (x.below(2) == 0) {
            std::swap(a, b);
        }
    }
    const auto renamed = include(Model{}, shuffled, "z");
    const auto one = final_of(shuffled, "c0.v");
    const auto two = final_of(renamed, "z_c0.v");
    if (!want || !one || !two) {
        return "a simulation failed";
    }
    return std::abs(*one - *want) <= 1e-7 && std::abs(*two - *want) <= 1e-7
               ? fuzz::pass()
               : Verdict{"the order or the names changed the result"};
}

auto flatten_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = 1 + x.below(4);
    const auto flat = flatten(ladder(x, n));
    if (!flat) {
        return flat.error().message;
    }
    return flat->equations.size() == flat->variables.size() ? fuzz::pass()
                                                            : Verdict{"not square"};
}

// A capacitor in parallel with another raises the index; the states do not double.
auto analyze_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = 1 + x.below(3);
    auto m = ladder(x, n);
    m.components.push_back(capacitor("extra", x.between(0.2, 2)));
    m.connections.emplace_back("extra.p", "c0.p");
    m.connections.emplace_back("extra.n", "c0.n");
    const auto flat = flatten(m);
    if (!flat) {
        return flat.error().message;
    }
    const auto s = analyze(*flat);
    if (!s) {
        return s.error().message;
    }
    std::size_t solved = 0;
    for (const auto& block : s->blocks) {
        solved += block.equations.size();
    }
    return s->index == 2 && s->states.size() == n && s->system.size() == s->unknowns.size() &&
                   solved == s->system.size()
               ? fuzz::pass()
               : Verdict{std::format("index {} with {} states", s->index, s->states.size())};
}

// Damage to a good model is refused, and the message names a part of it.
auto simulate_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = 1 + x.below(3);
    auto m = ladder(x, n);
    std::string expected;
    switch (x.below(4)) {
        case 0: {  // an equation too few
            auto& c = m.components.at(x.below(m.components.size()));
            c.equations.pop_back();
            expected = "";
            break;
        }
        case 1: {  // an equation too many
            auto& c = m.components.at(2);
            c.equations.push_back(Expr::symbol("i").add(Expr::integer(-1)));
            expected = "overdetermined";
            break;
        }
        case 2:
            m.components.push_back(resistor("loose", 1));
            expected = "loose";
            break;
        default:
            m.components.erase(m.components.begin() + 1);  // the ground
            m.connections.erase(m.connections.begin());
            break;
    }
    const auto run = simulate(m, 1);
    if (run) {
        return "a damaged model was simulated";
    }
    const auto& text = run.error().message;
    const bool names = text.find(expected) != std::string::npos &&
                       (text.find('c') != std::string::npos || text.find('s') != std::string::npos ||
                        text.find('r') != std::string::npos);
    return names ? fuzz::pass() : Verdict{text};
}

// The linear model of the ladder, stepped exactly, matches the simulation.
auto linearize_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = 1 + x.below(3);
    const auto m = ladder(x, n);
    const std::vector<std::string> out{"c0.v"};
    const auto lin = linearize(m, {}, out);
    if (!lin) {
        return lin.error().message;
    }
    // x(t) = x_rest + exp(a t) (0 - x_rest), and every voltage rests at 1.
    auto at = lin->a;
    for (double& v : at.entries()) {
        v *= 1.5;
    }
    const auto e = lti::expm(at);
    const auto got = final_of(m, "c0.v");
    if (!e || !got) {
        return "no value";
    }
    double want = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        double state = 1.0;
        for (std::size_t k = 0; k < n; ++k) {
            state -= e->at(j, k);
        }
        want += lin->c.at(0, j) * state;
    }
    return std::abs(want - *got) <= 1e-6 ? fuzz::pass()
                                         : Verdict{std::format("{} instead of {}", want, *got)};
}

auto der_law(std::int64_t seed) -> Verdict {
    const auto name = "v" + std::to_string(seed % 97);
    const auto once = der(Expr::symbol(name));
    return once.is_equivalent_to(Expr::symbol(name + "'")) &&
                   der(once).is_equivalent_to(Expr::symbol(name + "''")) &&
                   time_symbol().is_equivalent_to(Expr::symbol("time"))
               ? fuzz::pass()
               : Verdict{"primes"};
}

// x' = a - k x^3 rests at the cube root of a / k, with slope -3 k x^2.
auto rest_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double a = r.between(0.2, 5);
    const double k = r.between(0.2, 5);
    const Model m{.components = {function_block("f", num(a).add(num(-k).mul(u().mul(u()).mul(u())))),
                                 integrator("i", r.between(0.3, 3))},
                  .connections = {{"i.y", "f.u"}, {"f.y", "i.u"}},
                  .open = {}};
    const std::vector<std::string> none;
    const auto rest = operating_point(m, none, none);
    if (!rest) {
        return rest.error().message;
    }
    const double x = std::cbrt(a / k);
    if (std::abs(rest->states.at(0).second - x) > 1e-8 * (1 + x) ||
        std::abs(rest->linear.a.at(0, 0) + 3 * k * x * x) > 1e-6 * (1 + 3 * k * x * x)) {
        return std::format("rest at {} instead of {}", rest->states.at(0).second, x);
    }
    const double elsewhere = r.between(-3, 3);
    const std::vector<std::pair<std::string, double>> point{{rest->states.at(0).first, elsewhere}};
    const auto there = linearize_at(m, point, none, none);
    return there && std::abs(there->a.at(0, 0) + 3 * k * elsewhere * elsewhere) < 1e-8
               ? fuzz::pass()
               : Verdict{std::format("slope at {}", elsewhere)};
}

// The source text holds what it should, and refusals are errors: the compiled comparison is in
// blocks_tests.
auto source_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Model m{.components = {voltage_source("s", num(r.between(-5, 5))),
                                 resistor("r", r.between(1, 100)),
                                 capacitor("c", r.between(0.001, 1)), ground("g")},
                  .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}},
                  .open = {}};
    std::string name;
    for (std::uint64_t k = r.below(8); k > 0; --k) {
        name += static_cast<char>(33 + r.below(90));
    }
    const bool usable =
        !name.empty() && std::isdigit(static_cast<unsigned char>(name.front())) == 0 &&
        std::ranges::all_of(name, [](char c) {
            return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
        });
    const auto source = step_source(m, name);
    if (source.has_value() != usable) {
        return "name " + name;
    }
    return !source || (source->find(name + "_step(") != std::string::npos &&
                       source->find(name + "_start{") != std::string::npos)
               ? fuzz::pass()
               : Verdict{"no step in the source"};
}

// The generated text of a model with one event: there for every falling ball, and refused for a
// name that is none.
auto event_source_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    Component ball;
    ball.name = "ball";
    ball.variables = {"h", "w"};
    ball.equations = {der(Expr::symbol("h")).add(num(-1).mul(Expr::symbol("w"))),
                      der(Expr::symbol("w")).add(num(r.between(1, 20)))};
    ball.initial = {{"h", r.between(0.1, 5)}, {"w", r.between(-3, 3)}};
    ball.events = {{.when = Expr::symbol("h"), .direction = -1,
                    .assign = {{"w", num(-r.between(0.1, 1)).mul(Expr::symbol("w"))}}}};
    const Model m{.components = {ball}, .connections = {}, .open = {}};
    const auto text = model_source(m, "falling");
    const auto again = model_source(m, "falling");
    if (!text || !again || *text != *again) {
        return "no source, or two different ones";
    }
    if (!text->contains("falling_advance") || !text->contains("falling_action0")) {
        return "a function is missing";
    }
    return model_source(m, std::to_string(seed % 10) + "x") ? "a bad name was taken"
                                                            : fuzz::pass();
}

// A matrix gain across a bus of constants is the matrix times the vector.
auto matrix_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const std::size_t rows = 1 + engine() % 4;
    const std::size_t cols = 2 + engine() % 4;
    lti::RealMatrix k = lti::zeros(rows, cols);
    for (double& v : k.entries()) {
        v = -2.0 + 0.25 * static_cast<double>(engine() % 17);
    }
    const auto gain_part = matrix_gain("k", k);
    const auto through = matrix_gain("v", {1, 1, {1.0}});
    if (!gain_part || !through) {
        return "matrix_gain refused";
    }
    Model m{.components = {*gain_part}, .connections = {}, .open = {}};
    std::vector<double> x;
    for (std::size_t j = 0; j < cols; ++j) {
        x.push_back(0.5 * static_cast<double>(engine() % 9) - 2.0);
        const auto name = std::format("s{}", j + 1);
        m.components.push_back(source(name, Expr::real(x.back())));
        m.connections.emplace_back(name + ".y", std::format("k.u{}", j + 1));
    }
    if (bus("a.y", "b.u", cols).size() != cols || bus("a.y", "b.u", cols).back().second !=
                                                      std::format("b.u{}", cols)) {
        return "bus names";
    }
    const auto run = simulate(m, 1.0, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    auto entry = k.entries().begin();
    for (std::size_t i = 0; i < rows; ++i) {
        double want = 0.0;
        for (const double v : x) {
            want += *entry++ * v;
        }
        const auto got = series(*run, rows == 1 ? std::string("k.y") : std::format("k.y{}", i + 1));
        if (!got || !(std::abs(got->back() - want) <= 1e-9 * (1 + std::abs(want)))) {
            return std::format("row {}: not {}", i, want);
        }
    }
    return fuzz::pass();
}

// A model prepared once gives for any resistance and capacitance what the circuit does.
auto repeated_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const auto some = [&engine] { return 0.2 + 0.1 * static_cast<double>(engine() % 40); };
    const double level = some();
    const Model rc{.components = {voltage_source("s", Expr::real(level)), resistor("r", 1.0),
                                  capacitor("c", 1.0), ground("g")},
                   .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}},
                   .open = {}};
    const std::vector<std::string> which{"r.R", "c.C"};
    const auto again = repeated_simulation(rc, which, 1.0, {.samples = 2});
    if (!again) {
        return again.error().message;
    }
    for (int i = 0; i < 3; ++i) {
        const double resistance = some();
        const double capacitance = some();
        const std::array<double, 2> x{resistance, capacitance};
        if (!again) { return "again gives an error"; }
        const auto run = std::invoke(*again, x);
        if (!run) {
            return run.error().message;
        }
        const auto v = series(*run, "c.v");
        const double want = level * -std::expm1(-1.0 / (resistance * capacitance));
        if (!v || !(std::abs(v->back() - want) <= 1e-6 * level)) {
            return std::format("R {} C {}: not {}", resistance, capacitance, want);
        }
    }
    return fuzz::pass();
}

// A Gaussian pulse of any width and time into a first-order lag leaves all of itself behind,
// and a fast sine on an event is counted to the last rising.
auto short_input_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const double width = 0.01 + 0.005 * static_cast<double>(engine() % 20);
    const double centre = 1.0 + 0.1 * static_cast<double>(engine() % 30);
    const double end = centre + 1.0;
    const double rate = 50.0 + static_cast<double>(engine() % 250);
    const double level = -0.9 + 0.1 * static_cast<double>(engine() % 19);
    const auto time = Expr::symbol("time");
    const auto bell =
        Expr::real(1.0 / (width * std::sqrt(2 * std::numbers::pi)))
            .mul(Expr::apply("exp", {Expr::real(-0.5 / (width * width))
                                         .mul(Expr::power(time.add(Expr::real(-centre)),
                                                          Expr::integer(2)))}));
    Component lag{.name = "l"};
    lag.variables = {"x"};
    lag.discrete = {{"count", 0.0}};
    lag.equations = {der(Expr::symbol("x"))
                         .add(Expr::symbol("x"))
                         .add(Expr::integer(-1).mul(bell))};
    lag.initial = {{"x", 0.0}};
    lag.events = {{.when = Expr::apply("sin", {Expr::real(rate).mul(time)})
                               .add(Expr::real(-level)),
                   .direction = 1,
                   .assign = {{"count", Expr::symbol("count").add(Expr::integer(1))}}}};
    const auto run =
        simulate(Model{.components = {lag}}, end, {.samples = 2, .max_events = 100000});
    if (!run) {
        return run.error().message;
    }
    const auto x = series(*run, "l.x");
    const auto n = series(*run, "l.count");
    const double want = std::exp(-1.0 + width * width / 2);
    if (!x || !(std::abs(x->back() - want) <= 1e-5)) {
        return std::format("x {} not {}: width {} centre {}", x ? x->back() : 0.0, want, width,
                           centre);
    }
    // sin(rate t) rises through level at (asin(level) + 2 pi k) / rate.
    const double first = std::asin(level) > 1e-12 ? std::asin(level)  // a start on the level is none
                                                : std::asin(level) + 2 * std::numbers::pi;
    const double risings = std::floor((rate * end - first) / (2 * std::numbers::pi)) + 1;
    if (!n || n->back() != risings) {
        return std::format("{} events not {}: rate {} level {} end {}", n ? n->back() : 0.0,
                           risings, rate, level, end);
    }
    return fuzz::pass();
}

// x' = -k x(t - tau) with x = 1 up to t = 0 is, by the method of steps, the sum over n up to
// floor(t / tau) + 1 of (-k)^n (t - (n - 1) tau)^n / n!.
auto delay_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const double tau = 0.05 + 0.01 * static_cast<double>(engine() % 150);
    const double k = 0.1 + 0.05 * static_cast<double>(engine() % 40);
    const Model loop{.components = {integrator("x", 1.0), transport_delay("late", tau, 1.0),
                                    gain("g", -k)},
                     .connections = {{"x.y", "late.u"}, {"late.y", "g.u"}, {"g.y", "x.u"}},
                     .open = {}};
    const double end = 4.0 * tau;
    const auto run = simulate(loop, end, {.samples = 9});
    if (!run) {
        return run.error().message;
    }
    const auto x = series(*run, "x.y");
    if (!x) {
        return "no series";
    }
    auto time = run->times.begin();
    for (const double found : *x) {
        const double t = *time++;
        double want = 0.0;
        double size = 1.0;
        double term = 1.0;  // (-k)^n (t - (n - 1) tau)^n / n!
        for (int n = 0; n <= 5 && (n == 0 || t - (n - 1) * tau > 0.0); ++n) {
            term = 1.0;
            for (int m = 1; m <= n; ++m) {
                term *= -k * (t - (n - 1) * tau) / m;
            }
            want += term;
            size += std::abs(term);
        }
        if (!(std::abs(found - want) <= 1e-6 * size)) {
            return std::format("x({}) = {} not {}: k {} tau {}", t, found, want, k, tau);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.simulation", 25)
        .function("der", der_law, seed)
        .function("time_symbol", der_law, seed)
        .function("include", include_law, seed)
        .function("resistor", rc_law, seed)
        .function("capacitor", rc_law, seed)
        .function("voltage_source", rc_law, seed)
        .function("ground", constraint_law, seed)
        .function("inductor", rl_law, seed)
        .function("current_source", rl_law, seed)
        .function("signal_voltage_source", signal_law, seed)
        .function("voltage_sensor", signal_law, seed)
        .function("diode", diode_law, seed)
        .function("ideal_diode", ideal_diode_law, seed)
        .function("ideal_switch", switch_law, seed)
        .function("transformer", transformer_law, seed)
        .function("voltage_controlled_voltage_source", controlled_law, seed)
        .function("voltage_controlled_current_source", controlled_law, seed)
        .function("current_controlled_voltage_source", controlled_law, seed)
        .function("current_controlled_current_source", controlled_law, seed)
        .function("op_amp", op_amp_law, seed)
        .function("dc_motor", motor_law, seed)
        .function("mass", mass_law, seed)
        .function("spring", mass_law, seed)
        .function("damper", mass_law, seed)
        .function("fixed_point", mass_law, seed)
        .function("force", mass_law, seed)
        .function("friction", friction_law, seed)
        .function("inertia", rotor_law, seed)
        .function("torsion_spring", rotor_law, seed)
        .function("torsion_damper", rotor_law, seed)
        .function("fixed_angle", rotor_law, seed)
        .function("torque", rotor_law, seed)
        .function("gear", gear_law, seed)
        .function("heat_capacitor", thermal_law, seed)
        .function("thermal_conductor", thermal_law, seed)
        .function("convection", thermal_law, seed)
        .function("heat_source", thermal_law, seed)
        .function("temperature_source", thermal_law, seed)
        .function("radiation", radiation_law, seed)
        .function("tank", fluid_law, seed)
        .function("pipe", fluid_law, seed)
        .function("pump", fluid_law, seed)
        .function("reservoir", fluid_law, seed)
        .function("source", block_law, seed)
        .function("gain", signal_law, seed)
        .function("sum_block", block_law, seed)
        .function("product_block", block_law, seed)
        .function("integrator", block_law, seed)
        .function("function_block", block_law, seed)
        .function("linear_block", block_law, seed)
        .function("sampled_block", sampled_law, seed)
        .function("unit_delay", sampled_law, seed)
        .function("flatten", flatten_law, seed)
        .function("analyze", analyze_law, seed)
        .function("simulate", simulate_law, seed)
        .function("series", rc_law, seed)
        .function("operating_point", rest_law, seed)
        .function("linearize_at", rest_law, seed)
        .function("step_source", source_law, seed)
        .function("model_source", event_source_law, seed)
        .function("linearize", linearize_law, seed)
        .function("transport_delay", delay_law, seed)
        .function("simulate", short_input_law, seed)
        .function("repeated_simulation", repeated_law, seed)
        .function("values_between", between_law, seed)
        .function("SteppedSimulation::start", stepped_law, seed)
        .function("SteppedSimulation::advanced", stepped_law, seed)
        .function("SteppedSimulation::time", stepped_law, seed)
        .function("SteppedSimulation::value", stepped_law, seed)
        .function("matrix_gain", matrix_law, seed)
        .function("bus", matrix_law, seed)
        .run();
}
