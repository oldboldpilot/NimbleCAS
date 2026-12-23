// Tests for nimblecas.multiphysics. Every expected value is a closed form, stated beside it.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.multiphysics;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto num(double v) -> Expr { return Expr::real(v); }
using Time = std::function<double(double)>;

auto run(TestContext& t, const Model& m, double end) -> Trajectory {
    SimulationOptions options;
    options.samples = 21;
    const auto r = simulate(m, end, options);
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? *r : Trajectory{};
}

// The largest difference of a variable from a function of time, relative to the largest value.
auto worst(const Trajectory& t, const std::string& name, const Time& want) -> double {
    const auto values = series(t, name);
    if (!values) {
        return std::numeric_limits<double>::infinity();
    }
    double out = 0.0;
    double scale = 1e-30;
    auto time = t.times.begin();
    for (const double v : *values) {
        const double w = want(*time++);
        out = std::max(out, std::abs(v - w));
        scale = std::max(scale, std::abs(w));
    }
    return out / scale;
}

auto imbalance(const Trajectory& t, double least = 1e-30) -> double {
    double out = 0.0;
    double scale = least;
    auto supplied = t.supplied.begin();
    auto lost = t.lost.begin();
    for (const double e : t.stored) {
        scale = std::max({scale, std::abs(e), std::abs(*supplied), std::abs(*lost)});
        out = std::max(out, std::abs(e - t.stored.front() - *supplied++ + *lost++));
    }
    return out / scale;
}

// voltage source - resistor - winding, the winding on a core of one reluctance
auto coil(const Component& core, double volts) -> Model {
    return {.components = {voltage_source("s", num(volts)), resistor("r", 10), winding("w", 100),
                           core, ground("g"), magnetic_ground("h")},
            .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"}, {"g.p", "s.n"},
                            {"w.a", "core.a"}, {"w.b", "core.b"}, {"h.port", "core.b"}}};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.multiphysics")
        .test("magnetics",
              [](TestContext& t) {
                  // Inductance turns^2 / reluctance = 0.1 H behind 10 ohm.
                  const auto a = run(t, coil(reluctance("core", 1e5), 1), 0.05);
                  t.expect(worst(a, "r.i",
                                 [](double s) { return 0.1 * (1 - std::exp(-100 * s)); }) < 1e-6,
                           "inductor");
                  t.expect(imbalance(a) < 1e-6, "energy");
                  // The saturating core settles where r phi (1 + (phi/sat)^2) = turns i = 10.
                  const auto b = run(t, coil(saturable_core("core", 1e5, 1e-4), 1), 0.2);
                  const auto phi = series(b, "core.flux");
                  // The winding drives the flux against the direction of the core's pins.
                  t.expect(phi && std::abs(1e5 * phi->back() *
                                               (1 + std::pow(phi->back() / 1e-4, 2)) +
                                           10.0) < 1e-4 &&
                               phi->back() < 0,
                           "saturation");
                  t.expect(imbalance(b) < 1e-6, "energy with saturation");
                  // Held armature: force (N i)^2 mu A / (2 gap^2).
                  const Model m{
                      .components = {current_source("s", num(2).mul(Expr::apply(
                                                             "sin", {time_symbol()}))),
                                     winding("w", 50), electromagnet("e", 4e-7 * std::numbers::pi,
                                                                     1e-3, 1e-3),
                                     fixed_point("f"), ground("g"), magnetic_ground("h")},
                      .connections = {{"s.n", "w.p"}, {"w.n", "s.p"}, {"g.p", "s.p"},
                                      {"w.a", "e.a"}, {"w.b", "e.b"}, {"h.port", "e.b"},
                                      {"e.flange", "f.flange"}}};
                  const auto c = run(t, m, 3);
                  t.expect(worst(c, "f.f",
                                 [](double s) {
                                     const double mmf = 100 * std::sin(s);
                                     return mmf * mmf * 4e-7 * std::numbers::pi * 1e-3 / 2e-6;
                                 }) < 1e-6,
                           "pull");
              })
        .test("thermal couplings",
              [](TestContext& t) {
                  // 10 V on 100 ohm: 1 W into capacity 2 with conductance 0.5 to 300 K.
                  const Model heater{
                      .components = {voltage_source("s", num(10)), thermistor("r", 100, 0, 300),
                                     heat_capacitor("c", 2, 300), thermal_conductor("k", 0.5),
                                     temperature_source("a", num(300)), ground("g")},
                      .connections = {{"s.p", "r.p"}, {"r.n", "s.n"}, {"g.p", "s.n"},
                                      {"r.port", "c.port"}, {"k.a", "c.port"}, {"k.b", "a.port"}}};
                  const auto a = run(t, heater, 8);
                  t.expect(worst(a, "c.x",
                                 [](double s) { return 300 + 2 * (1 - std::exp(-s / 4)); }) < 1e-8,
                           "heating");
                  t.expect(imbalance(a) < 1e-6, "heater energy");
                  // Generator: i into p is -seebeck dT / (load + r).
                  const Model generator{
                      .components = {thermoelectric("p", 0.05, 2, 0.1), resistor("load", 8),
                                     temperature_source("h", num(400)),
                                     temperature_source("c", num(300)), ground("g")},
                      .connections = {{"p.p", "load.p"}, {"p.n", "load.n"}, {"g.p", "p.n"},
                                      {"p.a", "h.port"}, {"p.b", "c.port"}}};
                  const auto b = run(t, generator, 1);
                  t.expect(worst(b, "load.i", [](double) { return 0.5; }) < 1e-10, "current");
                  // Heat from the hot side: k dT + seebeck Ta i - r i^2 / 2 = 10 + 10 - 0.25.
                  t.expect(worst(b, "p.a_f", [](double) { return 19.75; }) < 1e-10, "hot side");
                  // Flow 0.1 through 1e4 Pa s/m3 dissipates 100 W into capacity 10.
                  const Model pipe_model{
                      .components = {reservoir("o", 0), pump("u", num(1000)),
                                     heated_pipe("p", 1e4), heat_capacitor("c", 10, 300),
                                     reservoir("back", 0)},
                      .connections = {{"o.port", "u.a"}, {"u.b", "p.a"}, {"p.b", "back.port"},
                                      {"p.port", "c.port"}}};
                  const auto c = run(t, pipe_model, 2);
                  t.expect(worst(c, "c.x", [](double s) { return 300 + 10 * s; }) < 1e-9,
                           "fluid heat");
                  t.expect(imbalance(c) < 1e-6, "pipe energy");
              })
        .test("piezo, piston, orifice",
              [](TestContext& t) {
                  // Open circuit the stiffness is k + coupling^2 / capacitance, shorted it is k.
                  const auto resonator = [](const Component& source, double v0) {
                      return Model{
                          .components = {piezo("z", 100, 0.02, 1e-5), mass("m", 1, v0, 0),
                                         fixed_point("w"), source, ground("g")},
                          .connections = {{"z.a", "w.flange"}, {"z.b", "m.flange"},
                                          {"s.p", "z.p"}, {"s.n", "z.n"}, {"g.p", "s.n"}}};
                  };
                  const auto open = run(t, resonator(current_source("s", num(0)), 0.01), 1);
                  // The charge at the start is kept: the rest position is 2/7 of the release.
                  t.expect(worst(open, "m.x",
                                 [](double s) {
                                     return 0.01 * (2.0 + 5.0 * std::cos(std::sqrt(140.0) * s)) / 7.0;
                                 }) < 1e-6,
                           "open circuit");
                  t.expect(imbalance(open) < 1e-6, "open energy");
                  const auto shorted = run(t, resonator(voltage_source("s", num(0)), 0.01), 1);
                  t.expect(worst(shorted, "m.x",
                                 [](double s) { return 0.01 * std::cos(10 * s); }) < 1e-6,
                           "short circuit");
                  // A mass on a piston against a closed volume: omega^2 = area^2 / (c m).
                  const Model gas_spring{
                      .components = {piston("p", 0.1), accumulator("a", 1e-4), mass("m", 4, 0, 1)},
                      .connections = {{"p.port", "a.port"}, {"p.flange", "m.flange"}}};
                  const auto b = run(t, gas_spring, 1);
                  t.expect(worst(b, "m.v", [](double s) { return std::cos(5 * s); }) < 1e-6,
                           "gas spring");
                  t.expect(imbalance(b) < 1e-6, "piston energy");
                  // Torricelli: sqrt(h) = sqrt(h0) - k sqrt(rho g) t / (2 area).
                  const Model drain{.components = {tank("t", 2, 1000, 10, 1),
                                                   orifice("o", 1e-3, 1e-3), reservoir("r", 0)},
                                    .connections = {{"t.port", "o.a"}, {"o.b", "r.port"}}};
                  const auto c = run(t, drain, 20);
                  t.expect(worst(c, "t.h",
                                 [](double s) { return std::pow(1 - 0.025 * s, 2); }) < 1e-6,
                           "drain");
                  t.expect(imbalance(c) < 1e-6, "drain energy");
              })
        .test("gas and reactions",
              [](TestContext& t) {
                  // Two volumes: the difference decays with g r t (1/V1 + 1/V2).
                  const Model g{.components = {gas_volume("a", 1, 287, 300, 2e5),
                                               gas_restriction("r", 1e-6),
                                               gas_volume("b", 2, 287, 300, 1e5)},
                                .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
                  const auto a = run(t, g, 10);
                  const double rate = 1e-6 * 287 * 300 * 1.5;
                  const double final_pressure = 4e5 / 3;
                  t.expect(worst(a, "a.port_x",
                                 [&](double s) {
                                     return final_pressure + 2e5 / 3 * std::exp(-rate * s);
                                 }) < 1e-7,
                           "pressures");
                  t.expect(worst(a, "b.mass",
                                 [&](double s) {
                                     const double pb =
                                         final_pressure - 1e5 / 3 * std::exp(-rate * s);
                                     return pb * 2 / (287.0 * 300.0);
                                 }) < 1e-7,
                           "mass");
                  // A <-> B with rates 2 and 1 from cA = 3: 1 + 2 exp(-3 t).
                  const std::array<unsigned, 1> one{1};
                  const std::array<unsigned, 1> two{2};
                  const auto reversible = reaction("x", 0.5, 2, 1, one, one);
                  const auto dimer = reaction("x", 1, 0.5, 0, two, one);
                  t.expect(reversible && dimer && !reaction("x", 1, 1, 1, {}, one), "stoichiometry");
                  if (!reversible || !dimer) {
                      return;
                  }
                  const Model r{.components = {species("a", 0.5, 3), *reversible,
                                               species("b", 0.5, 0)},
                                .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"}}};
                  const auto b = run(t, r, 2);
                  t.expect(worst(b, "a.port_x",
                                 [](double s) { return 1 + 2 * std::exp(-3 * s); }) < 1e-7,
                           "reversible");
                  // 2 A -> B at rate 0.5 cA^2: cA = c0 / (1 + 2 k c0 t), cA + 2 cB constant.
                  const Model d{.components = {species("a", 1, 2), *dimer, species("b", 1, 0)},
                                .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"}}};
                  const auto c = run(t, d, 2);
                  t.expect(worst(c, "a.port_x", [](double s) { return 2 / (1 + 2 * s); }) < 1e-7,
                           "second order");
                  t.expect(worst(c, "b.port_x",
                                 [](double s) { return 1 - 1 / (1 + 2 * s); }) < 1e-7,
                           "conservation");
                  // At a held temperature the Arrhenius rate is a constant first order rate.
                  const Model h{
                      .components = {species("a", 1, 1), species("b", 1, 0),
                                     arrhenius_reaction("x", 1, 1e6, 4e4, 1000),
                                     temperature_source("t", num(350))},
                      .connections = {{"a.port", "x.r0"}, {"x.p0", "b.port"},
                                      {"x.port", "t.port"}}};
                  const auto e = run(t, h, 1);
                  const double k = 1e6 * std::exp(-4e4 / (8.31446261815324 * 350));
                  t.expect(worst(e, "a.port_x", [=](double s) { return std::exp(-k * s); }) < 1e-7,
                           "arrhenius");
                  // The heat released leaves through the port: -1000 J per mole consumed.
                  t.expect(worst(e, "t.f",
                                 [=](double s) { return 1000 * k * std::exp(-k * s); }) < 1e-7,
                           "heat");
              })
        .test("bodies in the plane and in space",
              [](TestContext& t) {
                  // K(1/2) = 1.8540746773013719 (mpmath ellipk(0.5)).
                  constexpr double kk = 1.8540746773013719;
                  const Model simple{
                      .components = {point_mass_2d("m", 2, 1, 0, 0, 0, 9.81), rod_2d("l", 1),
                                     anchor_2d("o", 0, 0)},
                      .connections = {{"o.x", "l.ax"}, {"o.y", "l.ay"}, {"l.bx", "m.x"},
                                      {"l.by", "m.y"}}};
                  const auto a = run(t, simple, 4 * std::sqrt(1 / 9.81) * kk);
                  const auto x = series(a, "m.x_x");
                  t.expect(x && std::abs(x->back() - 1) < 1e-5 && std::abs(x->at(10) + 1) < 1e-5,
                           "point pendulum");
                  t.expect(imbalance(a, 19.62) < 1e-6, "energy");
                  // A body of inertia 0.5 about its centre, 1 from the pivot.
                  const Model compound{
                      .components = {rigid_body_2d("b", 1, 0.5, -1, 0, 1, 0, 0, 9.81),
                                     anchor_2d("o", 0, 0)},
                      .connections = {{"o.x", "b.px"}, {"o.y", "b.py"}}};
                  const auto b = run(t, compound, 4 * std::sqrt(1.5 / 9.81) * kk);
                  const auto angle = series(b, "b.angle");
                  t.expect(angle && std::abs(angle->back()) < 1e-5 &&
                               std::abs(angle->at(10) + std::numbers::pi) < 1e-5,
                           "compound pendulum");
                  t.expect(imbalance(b, 9.81) < 1e-6, "compound energy");
                  // Radial motion on a spring: 1 + 0.2 cos(sqrt(k/m) t).
                  const Model spring{
                      .components = {point_mass_2d("m", 1, 0.72, 0.96, 0, 0, 0),
                                     spring_2d("k", 9, 1), anchor_2d("o", 0, 0)},
                      .connections = {{"o.x", "k.ax"}, {"o.y", "k.ay"}, {"k.bx", "m.x"},
                                      {"k.by", "m.y"}}};
                  const auto c = run(t, spring, 3);
                  t.expect(worst(c, "k.distance",
                                 [](double s) { return 1 + 0.2 * std::cos(3 * s); }) < 1e-6,
                           "planar spring");
                  t.expect(imbalance(c, 0.1) < 1e-6, "spring energy");
                  // Conical pendulum at 0.5 rad: omega^2 = g / (l cos 0.5).
                  const double w = std::sqrt(9.81 / std::cos(0.5));
                  const Model conical{
                      .components = {point_mass_3d("m", 1, {std::sin(0.5), 0, -std::cos(0.5)},
                                                   {0, w * std::sin(0.5), 0}, 9.81),
                                     rod_3d("l", 1), anchor_3d("o", {0, 0, 0})},
                      .connections = {{"o.x", "l.ax"}, {"o.y", "l.ay"}, {"o.z", "l.az"},
                                      {"l.bx", "m.x"}, {"l.by", "m.y"}, {"l.bz", "m.z"}}};
                  const auto d = run(t, conical, 3);
                  t.expect(worst(d, "m.x_x",
                                 [=](double s) { return std::sin(0.5) * std::cos(w * s); }) < 1e-5,
                           "conical pendulum");
              })
        .test("a heavy physical pendulum from the horizontal",
              [](TestContext& t) {
                  // T = 4 sqrt(I / (m g d)) K(sin 45), I = J + m d^2 about the pivot,
                  // K(sin 45) = 1.8540746773013719.
                  const double m = 0.7632950000000001;
                  const double j = 1.9915659;
                  const double d = 1.1536224;
                  const double period =
                      4 * std::sqrt((j + m * d * d) / (m * 9.81 * d)) * 1.8540746773013719;
                  const Model model{
                      .components = {rigid_body_2d("b", m, j, -d, 0, d, 0, 0, 9.81),
                                     anchor_2d("o", 0, 0)},
                      .connections = {{"o.x", "b.px"}, {"o.y", "b.py"}},
                      .open = {}};
                  for (const double part : {0.25, 0.5, 1.0}) {
                      const auto a = run(t, model, part * period);
                      const auto x = series(a, "b.x");
                      const auto y = series(a, "b.y");
                      t.expect(x && y &&
                                   std::abs(x->back() - d * std::cos(2 * std::numbers::pi * part) *
                                                            (part == 0.25 ? 0 : 1)) < 1e-5 &&
                                   std::abs(y->back() - (part == 0.25 ? -d : 0.0)) < 1e-5,
                               std::format("at {} periods: {} {}", part, x ? x->back() : 0.0,
                                           y ? y->back() : 0.0));
                      t.expect(imbalance(a, 8.6) < 1e-6,
                               std::format("energy {}", imbalance(a, 8.6)));
                  }
                  // Few samples over a long run: each step of the solver may be large, and the
                  // angle must stay on the side the motion is on.
                  for (const std::size_t samples : {3UL, 9UL}) {
                      for (const double end : {2.0, 3.0, 10.0}) {
                          SimulationOptions options;
                          options.samples = samples;
                          const auto a = simulate(model, end, options);
                          t.expect(a.has_value(), a ? "" : a.error().message);
                          if (!a) {
                              continue;
                          }
                          const auto y = series(*a, "b.y");
                          t.expect(imbalance(*a, 8.6) < 1e-6 && y &&
                                       std::ranges::all_of(*y, [](double v) { return v < 1e-6; }),
                                   std::format("{} samples to {}: {}", samples, end,
                                               imbalance(*a, 8.6)));
                      }
                  }
              })
        .test("a small core",
              [](TestContext& t) {
                  // L = n^2 / reluctance = 4e-4 H and tau = L / r = 8e-6 s; the flux is near 1e-7.
                  const Model m{
                      .components = {voltage_source("s", num(0.5)), resistor("r", 50),
                                     winding("w", 20), reluctance("core", 1e6), ground("g"),
                                     magnetic_ground("h")},
                      .connections = {{"s.p", "r.p"}, {"r.n", "w.p"}, {"w.n", "s.n"},
                                      {"g.p", "s.n"}, {"w.a", "core.a"}, {"w.b", "core.b"},
                                      {"h.port", "core.b"}},
                      .open = {}};
                  SimulationOptions options;
                  options.samples = 9;
                  options.absolute = 1e-15;
                  const auto a = simulate(m, 2.4e-5, options);
                  t.expect(a.has_value(), a ? "" : a.error().message);
                  if (!a) {
                      return;
                  }
                  const auto i = series(*a, "r.i");
                  t.expect(i.has_value(), "current");
                  if (!i) {
                      return;
                  }
                  auto at = a->times.begin();
                  for (const double v : *i) {
                      t.expect(std::abs(v - 0.01 * (1 - std::exp(-*at++ / 8e-6))) < 1e-9, "rise");
                  }
              })
        .test("dimensions",
              [](TestContext& t) {
                  const std::array<unsigned, 1> one{1};
                  const auto x = reaction("x", 1, 1, 1, one, one);
                  const Model all{.components = {
                      resistor("a", 1), capacitor("b", 1), inductor("c", 1),
                      voltage_source("d", num(5).mul(Expr::apply("sin", {num(2).mul(time_symbol())}))),
                      current_source("e", num(1)), signal_voltage_source("f"), voltage_sensor("g"),
                      ground("h"), diode("i", 1e-12, 0.025), ideal_diode("j"),
                      ideal_switch("k", 1), transformer("l", 2), op_amp("m"),
                      dc_motor("n", 1, 1, 1), mass("o", 1), spring("p", 1, 1), damper("q", 1),
                      fixed_point("r"), force("s", num(1)), friction("t", 1, 1, 0.1),
                      inertia("u", 1), torsion_spring("v", 1), torsion_damper("w", 1),
                      fixed_angle("y"), torque("z", num(1)), gear("a1", 2),
                      heat_capacitor("a2", 1, 300), thermal_conductor("a3", 1),
                      convection("a4", 1, 1), radiation("a5", 1, 1), heat_source("a6", num(1)),
                      temperature_source("a7", num(300)), tank("a8", 1, 1000, 10, 1),
                      pipe("a9", 1), pump("b1", num(1)), reservoir("b2", 1),
                      reluctance("b3", 1), saturable_core("b4", 1, 1), winding("b5", 1),
                      magnetic_ground("b6"), electromagnet("b7", 1, 1, 1),
                      thermistor("b8", 1, 1000, 300), thermoelectric("b9", 1, 1, 1),
                      heated_pipe("c1", 1), piezo("c2", 1, 1, 1), piston("c3", 1),
                      orifice("c4", 1, 1), accumulator("c5", 1), gas_volume("c6", 1, 287, 300, 1),
                      gas_restriction("c7", 1), gas_reservoir("c8", 1), species("c9", 1, 1),
                      *x, arrhenius_reaction("d1", 1, 1, 1, 1),
                      point_mass_2d("d2", 1, 0, 0, 0, 0, 9.81), anchor_2d("d3", 0, 0),
                      rod_2d("d4", 1), spring_2d("d5", 1, 1),
                      rigid_body_2d("d6", 1, 1, 1, 0, 0, 0, 0, 9.81),
                      point_mass_3d("d7", 1, {0, 0, 0}, {0, 0, 0}, 9.81),
                      anchor_3d("d8", {0, 0, 0}), rod_3d("d9", 1)}};
                  const auto ok = check_units(all);
                  t.expect(ok.has_value(), ok ? "" : ok.error().message);
                  // A voltage set equal to a current, and an energy that is a power.
                  auto bad = resistor("bad", 1);
                  bad.equations.push_back(
                      Expr::symbol("v").add(Expr::integer(-1).mul(Expr::symbol("i"))));
                  const auto wrong = check_units({.components = {bad}});
                  t.expect(!wrong && wrong.error().message.find("bad") != std::string::npos,
                           "volts are not amperes");
                  auto leak = capacitor("leak", 1);
                  leak.stored = Expr::symbol("v").mul(Expr::symbol("i"));
                  t.expect(!check_units({.components = {leak}}), "power is not energy");
              })
        .run();
}
