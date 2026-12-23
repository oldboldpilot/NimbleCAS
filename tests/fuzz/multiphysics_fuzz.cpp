// Fuzz tests for nimblecas.multiphysics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. Parameters are drawn from it; each model is compared with its closed form, or
// with a conservation law where there is none.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.multiphysics;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed)
        : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 11) {}
    auto between(double lo, double hi) -> double {
        return lo + (hi - lo) * static_cast<double>(engine() % 1000001) / 1000000.0;
    }
    std::mt19937_64 engine;
};

auto num(double v) -> Expr { return Expr::real(v); }
using Time = std::function<double(double)>;

// The variable follows the function and, if asked, the energy balances.
auto follows(const Model& m, double end, const std::vector<std::pair<std::string, Time>>& want,
             bool balance, double tolerance = 1e-5, double absolute = 1e-10) -> Verdict {
    if (const auto units = check_units(m); !units) {
        return units.error().message;
    }
    SimulationOptions options;
    options.samples = 9;
    options.absolute = absolute;
    const auto run = simulate(m, end, options);
    if (!run) {
        return run.error().message;
    }
    for (const auto& [name, f] : want) {
        const auto values = series(*run, name);
        if (!values) {
            return "no variable " + name;
        }
        double scale = 1e-30;
        for (const double t : run->times) {
            scale = std::max(scale, std::abs(f(t)));
        }
        auto t = run->times.begin();
        for (const double v : *values) {
            const double expected = f(*t);
            if (!(std::abs(v - expected) <= tolerance * scale)) {
                return std::format("{} = {} instead of {} at t = {}", name, v, expected, *t);
            }
            ++t;
        }
    }
    if (balance) {
        double scale = 1.0;  // joules: errors below this are not of interest
        for (std::size_t k = 0; k < run->stored.size(); ++k) {
            scale = std::max({scale, std::abs(run->stored[k]), std::abs(run->supplied[k]),
                              std::abs(run->lost[k])});
        }
        auto supplied = run->supplied.begin();
        auto lost = run->lost.begin();
        for (const double e : run->stored) {
            const double gap = e - run->stored.front() - *supplied++ + *lost++;
            if (!(std::abs(gap) <= 1e-4 * scale)) {
                return std::format("energy off by {} of {}", gap, scale);
            }
        }
    }
    return fuzz::pass();
}

auto coil_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(0.5, 10);
    const double r = x.between(1, 50);
    const double n = x.between(20, 300);
    const double rel = x.between(1e4, 1e6);
    const double l = n * n / rel;
    const Model m{.components = {voltage_source("s", num(v)), resistor("r", r), winding("w", n),
                                 reluctance("core", rel), ground("g"), magnetic_ground("h")},
                  .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"}, {"g.p", "s.n"},
                                  {"w.a", "core.a"}, {"w.b", "core.b"}, {"h.port", "core.b"}}};
    return follows(m, 3 * l / r,
                   {{"r.i", [=](double t) { return v / r * (1 - std::exp(-t * r / l)); }}}, true,
                   // The flux of a small core is near 1e-8: the default absolute tolerance of
                   // 1e-10 would allow more error than the check does.
                   1e-5, 1e-15);
}

auto saturation_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(1, 10);
    const double sat = x.between(5e-5, 5e-4);
    const Model m{.components = {voltage_source("s", num(v)), resistor("r", 10), winding("w", 100),
                                 saturable_core("core", 1e5, sat), ground("g"),
                                 magnetic_ground("h")},
                  .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"}, {"g.p", "s.n"},
                                  {"w.a", "core.a"}, {"w.b", "core.b"}, {"h.port", "core.b"}}};
    return follows(m, 0.05, {}, true);
}

// The armature on a spring: energy passes between field, spring and mass. The drive stays below
// pull-in, mmf^2 < 8 k gap^3 / (27 mu area), beyond which the armature has no rest position.
auto magnet_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const Model m{
        .components = {voltage_source("s", num(x.between(1, 2.5))), resistor("r", 10),
                       winding("w", 200), electromagnet("e", 4e-7 * std::numbers::pi, 1e-3, 2e-3),
                       mass("m", 0.1), spring("k", x.between(3000, 5000)), damper("d", 5),
                       fixed_point("f"), ground("g"), magnetic_ground("h")},
        .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"}, {"g.p", "s.n"},
                        {"w.a", "e.a"}, {"w.b", "e.b"}, {"h.port", "e.b"},
                        {"e.flange", "m.flange"}, {"k.a", "f.flange"}, {"k.b", "m.flange"},
                        {"d.a", "f.flange"}, {"d.b", "m.flange"}}};
    return follows(m, 0.05, {}, true);
}

auto heating_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double v = x.between(1, 20);
    const double r = x.between(10, 200);
    const double c = x.between(0.5, 5);
    const double g = x.between(0.2, 2);
    const double beta = x.between(0, 1) < 0.5 ? 0.0 : x.between(500, 3000);
    const Model m{.components = {voltage_source("s", num(v)), thermistor("r", r, beta, 300),
                                 heat_capacitor("c", c, 300), thermal_conductor("k", g),
                                 temperature_source("a", num(300)), ground("g")},
                  .connections = {{"s.p", "r.p"}, {"r.n", "s.n"}, {"g.p", "s.n"},
                                  {"r.port", "c.port"}, {"k.a", "c.port"}, {"k.b", "a.port"}}};
    std::vector<std::pair<std::string, Time>> want;
    if (beta == 0.0) {
        want.emplace_back("c.x", [=](double t) {
            return 300 + v * v / (r * g) * (1 - std::exp(-g * t / c));
        });
    }
    return follows(m, 2 * c / g, want, true);
}

auto peltier_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double alpha = x.between(0.01, 0.1);
    const double r = x.between(0.5, 5);
    const double load = x.between(1, 20);
    const double hot = x.between(350, 500);
    const Model m{.components = {thermoelectric("p", alpha, r, x.between(0.05, 0.5)),
                                 resistor("load", load), heat_capacitor("h", 5, hot),
                                 heat_capacitor("c", 5, 300), ground("g")},
                  .connections = {{"p.p", "load.p"}, {"p.n", "load.n"}, {"g.p", "p.n"},
                                  {"p.a", "h.port"}, {"p.b", "c.port"}}};
    return follows(m, 5, {}, true);
}

auto pipe_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double p = x.between(100, 5000);
    const double r = x.between(1e3, 1e5);
    const double c = x.between(1, 20);
    const Model m{.components = {reservoir("o", 0), pump("u", num(p)), heated_pipe("p", r),
                                 heat_capacitor("c", c, 300), reservoir("back", 0)},
                  .connections = {{"o.port", "u.a"}, {"u.b", "p.a"}, {"p.b", "back.port"},
                                  {"p.port", "c.port"}}};
    return follows(m, 2, {{"c.x", [=](double t) { return 300 + p * p / r / c * t; }}}, true);
}

auto piezo_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double k = x.between(50, 500);
    const double g = x.between(0.005, 0.05);
    const double c = x.between(1e-6, 1e-4);
    const double mass_value = x.between(0.5, 3);
    const Model m{.components = {piezo("z", k, g, c), mass("m", mass_value, 0.01, 0),
                                 fixed_point("w"), current_source("s", num(0)), ground("g")},
                  .connections = {{"z.a", "w.flange"}, {"z.b", "m.flange"}, {"s.p", "z.p"},
                                  {"s.n", "z.n"}, {"g.p", "s.n"}}};
    const double w = std::sqrt((k + g * g / c) / mass_value);
    const double rest = 0.01 * (g * g / c) / (k + g * g / c);
    return follows(m, 6 / w,
                   {{"m.x", [=](double t) { return rest + (0.01 - rest) * std::cos(w * t); }}},
                   true);
}

auto piston_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double a = x.between(0.01, 1);
    const double c = x.between(1e-5, 1e-2);
    const double mass_value = x.between(0.5, 5);
    const Model m{.components = {piston("p", a), accumulator("a", c), mass("m", mass_value, 0, 1)},
                  .connections = {{"p.port", "a.port"}, {"p.flange", "m.flange"}}};
    const double w = a / std::sqrt(c * mass_value);
    return follows(m, 6 / w, {{"m.v", [=](double t) { return std::cos(w * t); }}}, true);
}

auto drain_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double area = x.between(0.5, 3);
    const double k = x.between(2e-4, 2e-3);
    const double h0 = x.between(0.5, 2);
    const Model m{.components = {tank("t", area, 1000, 10, h0), orifice("o", k, 1e-3),
                                 reservoir("r", 0)},
                  .connections = {{"t.port", "o.a"}, {"o.b", "r.port"}}};
    const double slope = k * 100 / (2 * area);
    const double end = std::sqrt(h0) / slope / 2;
    return follows(
        m, end, {{"t.h", [=](double t) { return std::pow(std::sqrt(h0) - slope * t, 2); }}}, true);
}

auto gas_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double va = x.between(0.5, 3);
    const double vb = x.between(0.5, 3);
    const double pa = x.between(1e5, 5e5);
    const double pb = x.between(1e5, 5e5);
    const double g = x.between(1e-7, 1e-6);
    const Model m{.components = {gas_volume("a", va, 287, 300, pa), gas_restriction("r", g),
                                 gas_volume("b", vb, 287, 300, pb)},
                  .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
    const double rate = g * 287 * 300 * (1 / va + 1 / vb);
    const double end = (pa * va + pb * vb) / (va + vb);
    return follows(m, 3 / rate,
                   {{"a.port_x", [=](double t) { return end + (pa - end) * std::exp(-rate * t); }}},
                   false);
}

auto gas_source_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double supply = x.between(2e5, 6e5);
    const double g = x.between(1e-7, 1e-6);
    const Model m{.components = {gas_reservoir("s", supply), gas_restriction("r", g),
                                 gas_volume("v", 1, 287, 300, 1e5)},
                  .connections = {{"s.port", "r.a"}, {"r.b", "v.port"}}};
    const double rate = g * 287 * 300;
    return follows(
        m, 3 / rate,
        {{"v.port_x", [=](double t) { return supply + (1e5 - supply) * std::exp(-rate * t); }}},
        false);
}

auto kinetics_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double kf = x.between(0.2, 3);
    const double kb = x.between(0, 2);
    const double c0 = x.between(0.5, 4);
    const std::array<unsigned, 1> one{1};
    const auto r = reaction("x", 1, kf, kb, one, one);
    if (!r) {
        return "refused";
    }
    const Model m{.components = {species("a", 1, c0), *r, species("b", 1, 0)},
                  .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"}}};
    const double eq = kb * c0 / (kf + kb);
    const auto a = [=](double t) { return eq + (c0 - eq) * std::exp(-(kf + kb) * t); };
    return follows(m, 2, {{"a.port_x", a}, {"b.port_x", [=](double t) { return c0 - a(t); }}},
                   false);
}

// A + 2 B -> C: the atoms are conserved whatever the rates.
auto conservation_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::array<unsigned, 2> in{1, 2};
    const std::array<unsigned, 1> out{1};
    const double forward = x.between(0.2, 2);
    const double backward = x.between(0, 1);
    const auto r = reaction("x", 1, forward, backward, in, out);
    if (!r) {
        return "refused";
    }
    const Model m{.components = {species("a", 1, x.between(0.5, 2)),
                                 species("b", 1, x.between(0.5, 2)), species("c", 1, 0), *r},
                  .connections = {{"a.port", "x.r0"}, {"b.port", "x.r1"}, {"x.p0", "c.port"}}};
    const auto run = simulate(m, 3);
    if (!run) {
        return run.error().message;
    }
    const auto a = series(*run, "a.port_x");
    const auto b = series(*run, "b.port_x");
    const auto c = series(*run, "c.port_x");
    if (!a || !b || !c) {
        return "no series";
    }
    const double first = a->front() + c->front();
    const double second = b->front() + 2 * c->front();
    for (std::size_t k = 0; k < a->size(); ++k) {
        if (std::abs(a->at(k) + c->at(k) - first) > 1e-7 ||
            std::abs(b->at(k) + 2 * c->at(k) - second) > 1e-7 || a->at(k) < -1e-9 ||
            b->at(k) < -1e-9) {
            return std::format("not conserved at {}", run->times[k]);
        }
    }
    return fuzz::pass();
}

auto arrhenius_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double t0 = x.between(320, 400);
    const double heat = x.between(-5000, 5000);
    const Model held{.components = {species("a", 1, 1), species("b", 1, 0),
                                    arrhenius_reaction("x", 1, 1e6, 4e4, heat),
                                    temperature_source("t", num(t0))},
                     .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"}, {"x.port", "t.port"}}};
    const double k = 1e6 * std::exp(-4e4 / (8.31446261815324 * t0));
    return follows(held, 2 / k, {{"a.port_x", [=](double t) { return std::exp(-k * t); }}}, false);
}

// Released from an angle, a pendulum keeps its length and its energy.
auto swing_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double l = x.between(0.5, 2);
    const double a = x.between(0.2, 2.8);
    const Model m{.components = {point_mass_2d("m", x.between(0.5, 3), l * std::sin(a),
                                               -l * std::cos(a), 0, 0, 9.81),
                                 rod_2d("l", l), anchor_2d("o", 0, 0)},
                  .connections = {{"o.x", "l.ax"}, {"o.y", "l.ay"}, {"l.bx", "m.x"},
                                  {"l.by", "m.y"}}};
    return follows(m, 3, {{"l.tension", [](double) { return 0.0; }}}, true,
                   std::numeric_limits<double>::infinity());
}

auto body_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double mass_value = x.between(0.5, 3);
    const double inertia_value = x.between(0.1, 2);
    const double arm = x.between(0.3, 1.5);
    const Model m{.components = {rigid_body_2d("b", mass_value, inertia_value, -arm, 0, 1, 0, 0,
                                               9.81),
                                 point_mass_2d("tip", 1, 0, 0, 0, 0, 0), anchor_2d("o", 0, 0)},
                  .connections = {{"o.x", "b.px"}, {"o.y", "b.py"}},
                  .open = {"tip.x", "tip.y"}};
    // The pivot is at rx from the centre, which the start must agree with.
    auto consistent = m;
    const double r = -consistent.components[0].parameters.at(2).second;
    consistent.components[0].initial[0].second = r;
    return follows(consistent, 2, {}, true);
}

auto orbit_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double k = x.between(2, 20);
    const double stretch = x.between(-0.3, 0.3);
    const double m_value = x.between(0.5, 2);
    const Model m{.components = {point_mass_2d("m", m_value, 0.6 * (1 + stretch),
                                               0.8 * (1 + stretch), 0, 0, 0),
                                 spring_2d("k", k, 1), anchor_2d("o", 0, 0)},
                  .connections = {{"o.x", "k.ax"}, {"o.y", "k.ay"}, {"k.bx", "m.x"},
                                  {"k.by", "m.y"}}};
    const double w = std::sqrt(k / m_value);
    return follows(m, 5 / w,
                   {{"k.distance", [=](double t) { return 1 + stretch * std::cos(w * t); }}}, true);
}

auto conical_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double l = x.between(0.5, 2);
    const double a = x.between(0.2, 1.2);
    const double w = std::sqrt(9.81 / (l * std::cos(a)));
    const Model m{.components = {point_mass_3d("m", x.between(0.5, 3),
                                               {l * std::sin(a), 0, -l * std::cos(a)},
                                               {0, w * l * std::sin(a), 0}, 9.81),
                                 rod_3d("l", l), anchor_3d("o", {0, 0, 0})},
                  .connections = {{"o.x", "l.ax"}, {"o.y", "l.ay"}, {"o.z", "l.az"},
                                  {"l.bx", "m.x"}, {"l.by", "m.y"}, {"l.bz", "m.z"}}};
    return follows(m, 5 / w,
                   {{"m.x_x", [=](double t) { return l * std::sin(a) * std::cos(w * t); }}}, true,
                   1e-4);
}

// Under gravity and nothing else a mass flies on a parabola.
auto flight_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double m_value = x.between(0.5, 3);
    const double x0 = x.between(-2, 2);
    const double y0 = x.between(-2, 2);
    const double vx = x.between(-3, 3);
    const double vy = x.between(-3, 3);
    const Model m{.components = {point_mass_2d("m", m_value, x0, y0, vx, vy, 9.81)},
                  .open = {"m.x", "m.y"}};
    return follows(m, 1,
                   {{"m.x_x", [=](double t) { return x0 + vx * t; }},
                    {"m.y_x", [=](double t) { return y0 + vy * t - 4.905 * t * t; }}},
                   true);
}

auto flight_in_space_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double m_value = x.between(0.5, 3);
    const std::array<double, 3> from{x.between(-2, 2), x.between(-2, 2), x.between(-2, 2)};
    const std::array<double, 3> speed{x.between(-3, 3), x.between(-3, 3), x.between(-3, 3)};
    const Model m{.components = {point_mass_3d("m", m_value, from, speed, 9.81)},
                  .open = {"m.x", "m.y", "m.z"}};
    return follows(m, 1,
                   {{"m.x_x", [=](double t) { return from[0] + speed[0] * t; }},
                    {"m.y_x", [=](double t) { return from[1] + speed[1] * t; }},
                    {"m.z_x", [=](double t) { return from[2] + speed[2] * t - 4.905 * t * t; }}},
                   true);
}

// A mass on a spring below a fixed point, moving along the vertical.
auto hanging_spring_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double ax = x.between(-2, 2);
    const double ay = x.between(-2, 2);
    const double k = x.between(20, 60);
    const double m_value = x.between(0.5, 2);
    const double stretch = x.between(-0.2, 0.2);
    const double rest = ay - 1 - m_value * 9.81 / k;
    const Model m{.components = {point_mass_2d("m", m_value, ax, rest + stretch, 0, 0, 9.81),
                                 spring_2d("k", k, 1), anchor_2d("o", ax, ay)},
                  .connections = {{"o.x", "k.ax"}, {"o.y", "k.ay"}, {"k.bx", "m.x"},
                                  {"k.by", "m.y"}}};
    const double w = std::sqrt(k / m_value);
    return follows(m, 3 / w,
                   {{"m.y_x", [=](double t) { return rest + stretch * std::cos(w * t); }}}, true);
}

// A mass at rest on a rod below a fixed point: the rod pulls with its weight.
auto hanging_rod_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::array<double, 3> at{x.between(-2, 2), x.between(-2, 2), x.between(-2, 2)};
    const double l = x.between(0.5, 2);
    const double m_value = x.between(0.5, 3);
    const Model m{.components = {point_mass_3d("m", m_value, {at[0], at[1], at[2] - l},
                                               {0, 0, 0}, 9.81),
                                 rod_3d("l", l), anchor_3d("o", at)},
                  .connections = {{"o.x", "l.ax"}, {"o.y", "l.ay"}, {"o.z", "l.az"},
                                  {"l.bx", "m.x"}, {"l.by", "m.y"}, {"l.bz", "m.z"}}};
    // tension is the force per length along the rod.
    return follows(m, 1,
                   {{"m.z_x", [=](double) { return at[2] - l; }},
                    {"l.tension", [=](double) { return m_value * 9.81 / l; }}},
                   true);
}

// A volt set equal to an ampere is refused whatever surrounds it.
auto units_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    auto c = resistor("part", x.between(1, 100));
    if (!check_units({.components = {c}})) {
        return "a resistor is refused";
    }
    const auto v = Expr::symbol("v");
    const auto i = Expr::symbol("i");
    const std::array<Expr, 4> wrong{v.add(i), v.mul(v).add(i), Expr::apply("sin", {v}),
                                    der(v).add(Expr::integer(-1).mul(v))};
    c.equations.push_back(wrong.at(static_cast<std::size_t>(x.engine() % wrong.size())));
    const auto out = check_units({.components = {c}});
    return !out && out.error().message.find("part") != std::string::npos
               ? fuzz::pass()
               : Verdict{"accepted " + c.equations.back().to_string()};
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.multiphysics", 15)
        .function("reluctance", coil_law, seed)
        .function("winding", coil_law, seed)
        .function("magnetic_ground", coil_law, seed)
        .function("saturable_core", saturation_law, seed)
        .function("electromagnet", magnet_law, seed)
        .function("thermistor", heating_law, seed)
        .function("thermoelectric", peltier_law, seed)
        .function("heated_pipe", pipe_law, seed)
        .function("piezo", piezo_law, seed)
        .function("piston", piston_law, seed)
        .function("accumulator", piston_law, seed)
        .function("orifice", drain_law, seed)
        .function("gas_volume", gas_law, seed)
        .function("gas_restriction", gas_law, seed)
        .function("gas_reservoir", gas_source_law, seed)
        .function("species", kinetics_law, seed)
        .function("reaction", conservation_law, seed)
        .function("arrhenius_reaction", arrhenius_law, seed)
        .function("point_mass_2d", flight_law, seed)
        .function("anchor_2d", hanging_spring_law, seed)
        .function("rod_2d", swing_law, seed)
        .function("rigid_body_2d", body_law, seed)
        .function("spring_2d", orbit_law, seed)
        .function("point_mass_3d", flight_in_space_law, seed)
        .function("anchor_3d", hanging_rod_law, seed)
        .function("rod_3d", conical_law, seed)
        .function("check_units", units_law, seed)
        .run();
}
