// Tests for nimblecas.simulation. Every expected value is a closed form of the circuit or
// mechanism, derived by hand and given at the case; energy balances are checked against the
// quadratures of source and loss power.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto num(double v) -> Expr { return Expr::real(v); }

// Largest difference of a variable from a function of time.
auto worst(const Trajectory& t, std::string_view name, const std::function<double(double)>& want)
    -> double {
    const auto values = series(t, name);
    if (!values) {
        return std::numeric_limits<double>::infinity();
    }
    double out = 0.0;
    auto time = t.times.begin();
    for (const double v : *values) {
        out = std::max(out, std::abs(v - want(*time++)));
    }
    return out;
}

// Largest |stored(t) - stored(0) - supplied(t) + lost(t) + jumped(t)|.
auto imbalance(const Trajectory& t) -> double {
    double out = 0.0;
    auto supplied = t.supplied.begin();
    auto lost = t.lost.begin();
    auto jumped = t.jumped.begin();
    for (const double e : t.stored) {
        out = std::max(out,
                       std::abs(e - t.stored.front() - *supplied++ + *lost++ + *jumped++));
    }
    return out;
}

auto run(TestContext& t, const Model& m, double end, std::size_t samples = 41) -> Trajectory {
    SimulationOptions options;
    options.samples = samples;
    const auto r = simulate(m, end, options);
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? *r : Trajectory{};
}

// A point mass m on a rod of length l in the vertical plane, in Cartesian coordinates.
auto pendulum(double m, double l, double g) -> Model {
    const auto v = [](const std::string& n) { return Expr::symbol(n); };
    const auto minus = [](const Expr& a, const Expr& b) { return a.add(Expr::integer(-1).mul(b)); };
    Component p;
    p.name = "p";
    p.variables = {"x", "y", "u", "w", "force"};
    p.equations = {minus(der(v("x")), v("u")), minus(der(v("y")), v("w")),
                   num(m).mul(der(v("u"))).add(v("force").mul(v("x"))),
                   num(m).mul(der(v("w"))).add(v("force").mul(v("y"))).add(num(m * g)),
                   minus(v("x").mul(v("x")).add(v("y").mul(v("y"))), num(l * l))};
    p.initial = {{"x", l}, {"y", 0.0}, {"u", 0.0}, {"w", 0.0}};
    p.stored = num(0.5 * m).mul(v("u").mul(v("u")).add(v("w").mul(v("w")))).add(num(m * g).mul(v("y")));
    return {.components = {p}};
}

auto rc() -> Model {
    return {.components = {voltage_source("s", num(5)), resistor("r", 1000), capacitor("c", 1e-3),
                           ground("g")},
            .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
}

auto message(const Model& m) -> std::string {
    const auto r = simulate(m, 1);
    return r ? "no error" : r.error().message;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.simulation")
        .test("a model prepared once and simulated with other values",
              [](TestContext& t) {
                  auto supply = voltage_source("s", Expr::symbol("level"));
                  supply.parameters.emplace_back("level", 2.0);
                  const Model rc{.components = {supply, resistor("r", 1000),
                                                capacitor("c", 1e-3), ground("g")},
                                 .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"},
                                                 {"g.p", "s.n"}},
                                 .open = {}};
                  const std::vector<std::string> which{"r.R", "s.level"};
                  const auto again = repeated_simulation(rc, which, 1.0, {.samples = 2});
                  t.expect(again.has_value(), again ? "" : again.error().message);
                  if (!again) {
                      return;
                  }
                  for (const std::array<double, 2>& x :
                       {std::array<double, 2>{500, 3}, std::array<double, 2>{2000, -1}}) {
                      const auto run = std::invoke(*again, x);
                      t.expect(run.has_value(), run ? "" : run.error().message);
                      if (!run) {
                          return;
                      }
                      const auto v = series(*run, "c.v");
                      const double want = x[1] * -std::expm1(-1.0 / (x[0] * 1e-3));
                      t.expect(v && std::abs(v->back() - want) < 1e-6,
                               v ? std::format("{} {}", v->back(), want) : "none");
                  }
                  const std::array<double, 1> few{1.0};
                  const std::vector<std::string> unknown{"r.none"};
                  t.expect_that(again, [&](const auto& value) { return !value(few).has_value() && !repeated_simulation(rc, unknown, 1.0).has_value(); }, "refusals");
              })
        .test("inputs that are fast or short are not stepped over",
              [](TestContext& t) {
                  // x' = -x beside an event on sin(1000 t): 1592 risings in (0, 10).
                  const auto time = Expr::symbol("time");
                  Component watch{.name = "w"};
                  watch.variables = {"x"};
                  watch.discrete = {{"count", 0.0}};
                  watch.equations = {der(Expr::symbol("x")).add(Expr::symbol("x"))};
                  watch.initial = {{"x", 1.0}};
                  watch.events = {
                      {.when = Expr::apply("sin", {Expr::integer(1000).mul(time)})
                                   .add(Expr::real(-0.5)),
                       .direction = 1,
                       .assign = {{"count", Expr::symbol("count").add(Expr::integer(1))}}}};
                  const auto counted = simulate(Model{.components = {watch}}, 10.0,
                                                {.samples = 2, .max_events = 5000});
                  t.expect(counted.has_value(), counted ? "" : counted.error().message);
                  if (counted) {
                      const auto n = series(*counted, "w.count");
                      t.expect(n && n->back() == 1592.0,
                               n ? std::format("{}", n->back()) : "none");
                  }
                  // A Gaussian pulse of area 1 and width 0.05 at t = 5 into x' = -x + u:
                  // x(8) = exp(-3 + width^2 / 2). And a rectangle 1e-3 long, of area 1.
                  const double width = 0.05;
                  const auto bell = Expr::real(1.0 / (width * std::sqrt(2 * std::numbers::pi)))
                                        .mul(Expr::apply(
                                            "exp", {Expr::real(-0.5 / (width * width))
                                                        .mul(Expr::power(
                                                            time.add(Expr::integer(-5)),
                                                            Expr::integer(2)))}));
                  const auto after = [&](double from) {
                      return Expr::apply("sign", {time.add(Expr::real(-from))});
                  };
                  const auto box = Expr::integer(500).mul(
                      after(2.0).add(Expr::integer(-1).mul(after(2.001))));
                  for (const auto& [input, want] :
                       {std::pair{bell, std::exp(-3 + width * width / 2)},
                        std::pair{box, 1000.0 * std::exp(-6.0) * std::expm1(0.001)}}) {
                      Component lag{.name = "l"};
                      lag.variables = {"x"};
                      lag.equations = {der(Expr::symbol("x"))
                                           .add(Expr::symbol("x"))
                                           .add(Expr::integer(-1).mul(input))};
                      lag.initial = {{"x", 0.0}};
                      const auto r = simulate(Model{.components = {lag}}, 8.0, {.samples = 2});
                      t.expect(r.has_value(), r ? "" : r.error().message);
                      if (r) {
                          const auto x = series(*r, "l.x");
                          t.expect(x && std::abs(x->back() - want) < 1e-6,
                                   x ? std::format("{} not {}", x->back(), want) : "none");
                      }
                  }
              })
        .test("exact transport delay",
              [](TestContext& t) {
                  // x' = -x(t - 1) with x = 1 before: the method of steps gives polynomials.
                  auto plant = integrator("x", 1.0);
                  const Model loop{.components = {plant, transport_delay("late", 1.0, 1.0),
                                                  gain("minus", -1.0)},
                                   .connections = {{"x.y", "late.u"}, {"late.y", "minus.u"},
                                                   {"minus.y", "x.u"}},
                                   .open = {}};
                  const auto r = simulate(loop, 3.0, {.relative = 1e-10, .absolute = 1e-12,
                                                      .samples = 7});
                  t.expect(r.has_value(), r ? "" : r.error().message);
                  if (!r) {
                      return;
                  }
                  const auto x = series(*r, "x.y");
                  t.expect(x.has_value(), "series");
                  if (!x) {
                      return;
                  }
                  const auto exact = [](double at) {
                      double v = 1.0 - at;
                      if (at > 1.0) {
                          v += (at - 1) * (at - 1) / 2;
                      }
                      if (at > 2.0) {
                          v -= (at - 2) * (at - 2) * (at - 2) / 6;
                      }
                      return v;
                  };
                  auto time = r->times.begin();
                  for (const double v : *x) {
                      const double at = *time++;
                      t.expect(std::abs(v - exact(at)) < 1e-8,
                               std::format("{}: {} {}", at, v, exact(at)));
                  }
                  // A wave through two delays comes out shifted, and a jump arrives on time.
                  const Model line{
                      .components = {source("s", Expr::apply("sin", {Expr::symbol("time")})),
                                     transport_delay("a", 0.3), transport_delay("b", 0.45),
                                     integrator("i")},
                      .connections = {{"s.y", "a.u"}, {"a.y", "b.u"}, {"b.y", "i.u"}},
                      .open = {}};
                  const auto w = simulate(line, 4.0, {.relative = 1e-10, .absolute = 1e-12,
                                                      .samples = 5});
                  t.expect(w.has_value(), w ? "" : w.error().message);
                  if (!w) {
                      return;
                  }
                  const auto out = series(*w, "b.y");
                  const auto sum = series(*w, "i.y");
                  t.expect(out && sum &&
                               std::abs(out->back() - std::sin(4.0 - 0.75)) < 1e-8 &&
                               std::abs(sum->back() - (1 - std::cos(4.0 - 0.75))) < 1e-8,
                           out && sum ? std::format("{} {}", out->back(), sum->back()) : "none");
                  // A held staircase, late: the integral, and an event at the delayed step.
                  Component counter{.name = "n"};
                  counter.variables = {"u", "y"};
                  counter.discrete = {{"seen", 0.0}};
                  counter.equations = {Expr::symbol("y").add(
                      Expr::integer(-1).mul(Expr::symbol("seen")))};
                  counter.events = {{.when = Expr::symbol("u").add(Expr::real(-0.75)),
                                     .direction = 1,
                                     .assign = {{"seen", Expr::symbol("time")}}}};
                  counter.pins = {{"u", Domain::input, "u", ""}};
                  const Model stairs{
                      .components = {source("s", Expr::symbol("time")),
                                     sampled_block("z", Expr::symbol("u"), 0.5),
                                     transport_delay("d", 0.25), integrator("i"), counter},
                      .connections = {{"s.y", "z.u"}, {"z.y", "d.u"}, {"d.y", "i.u", },
                                      {"d.y", "n.u"}},
                      .open = {}};
                  const auto q = simulate(stairs, 2.0, {.samples = 3});
                  t.expect(q.has_value(), q ? "" : q.error().message);
                  if (!q) {
                      return;
                  }
                  const auto area = series(*q, "i.y");
                  const auto seen = series(*q, "n.y");
                  t.expect(area && seen && std::abs(area->back() - 1.125) < 1e-9 &&
                               std::abs(seen->back() - 1.25) < 1e-9,
                           area && seen ? std::format("{} {}", area->back(), seen->back())
                                        : "none");
                  t.expect(!linearize(loop, {}, {}).has_value() &&
                               model_source(loop, "m").has_value() && !step_source(loop, "m").has_value() &&
                               !simulate(Model{.components = {transport_delay("d", 0.0),
                                                              source("s", Expr::real(1))},
                                               .connections = {{"s.y", "d.u"}},
                                               .open = {}},
                                         1.0)
                                    .has_value(),
                           "refusals");
              })
        .test("RC and RLC circuits, energy and linearization",
              [](TestContext& t) {
                  const auto a = run(t, rc(), 3);
                  t.expect(worst(a, "c.v", [](double s) { return 5 * (1 - std::exp(-s)); }) < 1e-6,
                           "v = 5 (1 - e^-t)");
                  t.expect(imbalance(a) < 1e-8, "energy");
                  // Series RLC: L = 1, R = 2, C = 1/5: i = 10 / 2 e^-t sin 2t for a 10 V step.
                  const Model rlc{.components = {voltage_source("s", num(10)), resistor("r", 2),
                                                 inductor("l", 1), capacitor("c", 0.2), ground("g")},
                                  .connections = {{"s.p", "r.p"}, {"r.n", "l.p"}, {"l.n", "c.p"},
                                                  {"c.n", "s.n"}, {"g.p", "s.n"}}};
                  const auto b = run(t, rlc, 4);
                  t.expect(worst(b, "l.i",
                                 [](double s) { return 5 * std::exp(-s) * std::sin(2 * s); }) < 1e-6,
                           "current");
                  t.expect(imbalance(b) < 1e-7, "energy");
                  const std::vector<std::string> in{"r.R"};
                  const std::vector<std::string> out{"c.v"};
                  t.with(linearize(rc(), {}, out), "linearize gives a value", [&](const auto& lin) {
                      t.expect(lin.a.rows() == 1 && std::abs(lin.a.at(0, 0) + 1) < 1e-12 &&
                                   std::abs(lin.c.at(0, 0) - 1) < 1e-12,
                               "x' = -x");
                  });
                  // d/dR of x' = (5 - x) / (R C) at x = 0, R = 1000, C = 1e-3: -5 / (R^2 C).
                  t.with(linearize(rc(), in, out), "linearize gives a value", [&](const auto& by_r) {
                      t.expect(std::abs(by_r.b.at(0, 0) + 5e-3) < 1e-12, "parameter as input");
                  });
              })
        .test("high index: parallel capacitors and a gear",
              [](TestContext& t) {
                  // Two capacitors in parallel act as their sum: tau = 1000 * 3e-3 = 3.
                  auto m = rc();
                  m.components.push_back(capacitor("c2", 2e-3));
                  m.connections.emplace_back("c2.p", "c.p");
                  m.connections.emplace_back("c2.n", "c.n");
                  const auto a = run(t, m, 3);
                  t.expect(a.structure.index == 2, "index 2");
                  t.expect(worst(a, "c2.v",
                                 [](double s) { return 5 * (1 - std::exp(-s / 3)); }) < 1e-6,
                           "voltage");
                  t.expect(imbalance(a) < 1e-8, "energy");
                  // A capacitor of 2 straight across sin t takes the current 2 cos t.
                  const Model direct{
                      .components = {voltage_source("s", Expr::apply("sin", {time_symbol()})),
                                     capacitor("c", 2), ground("g")},
                      .connections = {{"s.p", "c.p"}, {"c.n", "s.n"}, {"g.p", "s.n"}}};
                  const auto d = run(t, direct, 3);
                  t.expect(worst(d, "c.i", [](double s) { return 2 * std::cos(s); }) < 1e-9,
                           "derivative of a source");
                  // Inertias 2 and 3 through a gear of ratio 4 (angle a = 4 angle b), torque 1 on
                  // the first: phi_b'' = 4 / (3 + 16 * 2) = 4 / 35.
                  const Model g{.components = {torque("t", num(1)), inertia("j1", 2), gear("n", 4),
                                               inertia("j2", 3)},
                                .connections = {{"t.flange", "j1.flange"}, {"j1.flange", "n.a"},
                                                {"n.b", "j2.flange"}}};
                  const auto b = run(t, g, 2);
                  t.expect(worst(b, "j2.x", [](double s) { return 2.0 / 35 * s * s; }) < 1e-7,
                           "angle");
                  t.expect(imbalance(b) < 1e-8, "energy");
              })
        .test("mechanics",
              [](TestContext& t) {
                  // m = 1, k = 4, d = 0: s = cos 2t.
                  const Model m{.components = {fixed_point("w"), spring("k", 4), mass("m", 1, 1.0)},
                                .connections = {{"w.flange", "k.a"}, {"k.b", "m.flange"}}};
                  const auto a = run(t, m, 5);
                  t.expect(worst(a, "m.x", [](double s) { return std::cos(2 * s); }) < 1e-5, "cos");
                  t.expect(imbalance(a) < 1e-6, "energy");
                  // With d = 2 in parallel: s = e^-t (cos wt + sin wt / w), w = sqrt 3.
                  auto damped = m;
                  damped.components.push_back(damper("d", 2));
                  damped.connections.emplace_back("d.a", "w.flange");
                  damped.connections.emplace_back("d.b", "m.flange");
                  const auto b = run(t, damped, 4);
                  const double w = std::sqrt(3.0);
                  t.expect(worst(b, "m.x",
                                 [w](double s) {
                                     return std::exp(-s) * (std::cos(w * s) + std::sin(w * s) / w);
                                 }) < 1e-6,
                           "damped");
                  t.expect(imbalance(b) < 1e-7, "energy");
                  // Viscous friction alone: v = 3 e^-2t.
                  const Model f{.components = {mass("m", 1, 0, 3), friction("f", 2, 0, 1)},
                                .connections = {{"m.flange", "f.flange"}}};
                  const auto c = run(t, f, 2);
                  t.expect(worst(c, "m.v", [](double s) { return 3 * std::exp(-2 * s); }) < 1e-6,
                           "friction");
                  t.expect(imbalance(c) < 1e-7, "energy");
                  // DC motor at rest driven by 12 V: the speed tends to V / K with no load.
                  const Model motor{
                      .components = {voltage_source("s", num(12)), ground("g"),
                                     dc_motor("m", 1, 0.5, 0.2), inertia("j", 0.02)},
                      .connections = {{"s.p", "m.p"}, {"s.n", "m.n"}, {"g.p", "s.n"},
                                      {"m.shaft", "j.flange"}}};
                  const auto d = run(t, motor, 20);
                  t.expect_that(series(d, "j.v"), [&](const auto& value) { return !d.times.empty() && std::abs(value.back() - 60.0) < 1e-3; }, "no load speed");
                  t.expect(imbalance(d) < 1e-5, "energy");
              })
        .test("thermal and fluid",
              [](TestContext& t) {
                  // Two bodies of capacity 2 and 3 joined by G = 1 tend to the weighted mean; the
                  // difference decays as e^{-t (1/2 + 1/3)}.
                  const Model m{.components = {heat_capacitor("a", 2, 400), thermal_conductor("k", 1),
                                               heat_capacitor("b", 3, 300)},
                                .connections = {{"a.port", "k.a"}, {"k.b", "b.port"}}};
                  const auto a = run(t, m, 4);
                  t.expect(worst(a, "a.x",
                                 [](double s) { return 340 + 60 * std::exp(-s * 5.0 / 6.0); }) < 1e-5,
                           "temperature");
                  t.expect(imbalance(a) < 1e-6, std::format("energy a {}", imbalance(a)));
                  // Cooling by radiation into 0 K: T^-3 = T0^-3 + 3 k t / C.
                  const Model r{.components = {heat_capacitor("a", 1, 1000), radiation("r", 1, 1),
                                               temperature_source("cold", num(0))},
                                .connections = {{"a.port", "r.a"}, {"r.b", "cold.port"}}};
                  const auto b = run(t, r, 5);
                  t.expect(worst(b, "a.x",
                                 [](double s) {
                                     return std::pow(1e-9 + 3 * 5.670374419e-8 * s, -1.0 / 3.0);
                                 }) < 1e-4,
                           "radiation");
                  // A tank draining through a pipe to 0 pressure: h = h0 e^{-rho g t / (R A)}.
                  const Model tankful{
                      .components = {tank("t", 2, 1000, 9.81, 1.5), pipe("p", 5000),
                                     reservoir("o", 0)},
                      .connections = {{"t.port", "p.a"}, {"p.b", "o.port"}}};
                  const auto c = run(t, tankful, 2);
                  // flow out of the tank = p / R
                  t.expect(worst(c, "t.h",
                                 [](double s) { return 1.5 * std::exp(-9810 * s / 10000); }) < 1e-6,
                           "level");
                  t.expect(imbalance(c) < 1e-7 * c.stored.front(), std::format("energy c {}", imbalance(c)));
                  // A pump of 2000 Pa fills through the pipe to the level 2000 / (rho g).
                  const Model filled{
                      .components = {reservoir("o", 0), pump("u", num(2000)), pipe("p", 5000),
                                     tank("t", 2, 1000, 9.81, 0)},
                      .connections = {{"o.port", "u.a"}, {"u.b", "p.a"}, {"p.b", "t.port"}}};
                  const auto d = run(t, filled, 3);
                  const double top = 2000 / 9810.0;
                  t.expect(worst(d, "t.h",
                                 [top](double s) { return top * (1 - std::exp(-0.981 * s)); }) < 1e-6,
                           "filling");
                  t.expect(imbalance(d) < 1e-4, "energy");
              })
        .test("blocks, sampled parts and algebraic loops",
              [](TestContext& t) {
                  t.with(lti::make_state_space({1, 1, {-2}}, {1, 1, {1}}, {1, 1, {1}},
                                                       {1, 1, {0}}), "make_state_space gives a value", [&](const auto& k) {
                      // y' = 1 - y (integrator in unit feedback), and a loop z = 1 - 3 z.
                      t.with(linear_block("lag", k), "linear_block gives a value", [&](const auto& value) {
                          const Model m{.components = {source("one", num(1)), sum_block("e", 1, -1),
                                                       integrator("i"), sum_block("f", 1, -1),
                                                       gain("g", 3), value},
                                        .connections = {{"one.y", "e.u1"}, {"i.y", "e.u2"}, {"e.y", "i.u"},
                                                        {"one.y", "f.u1"}, {"g.y", "f.u2"}, {"f.y", "g.u"},
                                                        {"one.y", "lag.u"}}};
                          const auto a = run(t, m, 3);
                          t.expect(worst(a, "i.y", [](double s) { return 1 - std::exp(-s); }) < 1e-6, "y");
                          t.expect(worst(a, "f.y", [](double) { return 0.25; }) < 1e-9, "algebraic loop");
                          t.expect(worst(a, "lag.y",
                                         [](double s) { return (1 - std::exp(-2 * s)) / 2; }) < 1e-6,
                                   "linear block");
                          bool loop = false;
                          for (const auto& block : a.structure.blocks) {
                              loop = loop || (block.unknowns.size() > 1 && !block.tearing.empty());
                          }
                          t.expect(loop, "the loop is a block with a tearing variable");
                      });
                  });
                  // x(k+1) = x(k) + 0.5 (1 - x(k)) every 0.5 from 0: x = 1 - 2^-k, held.
                  const Model d{.components = {source("one", num(1)), sum_block("e", 1, -1),
                                               gain("g", 0.5), sum_block("s", 1, 1),
                                               unit_delay("z", 0.5)},
                                .connections = {{"one.y", "e.u1"}, {"z.y", "e.u2"}, {"e.y", "g.u"},
                                                {"g.y", "s.u1"}, {"z.y", "s.u2"}, {"s.y", "z.u"}}};
                  const auto b = run(t, d, 2.25, 10);
                  const auto z = series(b, "z.y");
                  // samples at 0.25 steps; the delay gives the value of one period before
                  t.expect(z && std::abs(z->at(9) - 0.9375) < 1e-12, std::format("discrete recursion {}", z ? std::format("{}", *z) : "none"));
                  // Two rates: a counter sampled at 1 and at 0.25 of the time itself.
                  const Model two{.components = {source("t", time_symbol()),
                                                 sampled_block("slow", Expr::symbol("u"), 1.0),
                                                 sampled_block("fast", Expr::symbol("u"), 0.25)},
                                  .connections = {{"t.y", "slow.u"}, {"t.y", "fast.u"}}};
                  const auto c = run(t, two, 1.6, 17);
                  t.expect_that(zip_results(series(c, "slow.y"), series(c, "fast.y")), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return std::abs(first.back() - 1.0) < 1e-9 && std::abs(second.back() - 1.5) < 1e-9;
                  }, "multirate");
              })
        .test("events: switch, diode, bouncing ball and chattering",
              [](TestContext& t) {
                  auto m = rc();
                  m.components.push_back(ideal_switch("w", 1.0));
                  m.connections = {{"s.p", "w.p"}, {"w.n", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"},
                                   {"g.p", "s.n"}};
                  const auto a = run(t, m, 3, 31);
                  t.expect(worst(a, "c.v",
                                 [](double s) {
                                     return s < 1 ? 0.0 : 5 * (1 - std::exp(-(s - 1)));
                                 }) < 1e-6,
                           "switch");
                  t.expect(a.events.size() == 1 && std::abs(a.events.front().time - 1) < 1e-9,
                           "one event");
                  // Half-wave rectifier into a resistor.
                  const auto sine = Expr::apply("sin", {time_symbol()});
                  auto ideal = ideal_diode("d");
                  ideal.discrete = {{"on", 1.0}};
                  const Model h{.components = {voltage_source("s", sine), ideal, resistor("r", 10),
                                               ground("g")},
                                .connections = {{"s.p", "d.p"}, {"d.n", "r.p"}, {"r.n", "s.n"},
                                                {"g.p", "s.n"}}};
                  const auto b = run(t, h, 10, 101);
                  t.expect(worst(b, "r.v",
                                 [](double s) { return std::max(0.0, std::sin(s)); }) < 1e-7,
                           "rectified");
                  // A ball dropped from 1 with restitution 0.8 under gravity 10 hits at
                  // sqrt(0.2) and then every 2 v / g.
                  auto ball = mass("m", 1, 1.0, 0.0);
                  ball.events = {{.when = Expr::symbol("x"), .direction = -1,
                                  .assign = {{"v", num(-0.8).mul(Expr::symbol("v"))}}}};
                  const Model fall{.components = {ball, force("g", num(-10))},
                                   .connections = {{"m.flange", "g.flange"}}};
                  const auto c = run(t, fall, 1.5);
                  const double first = std::sqrt(0.2);
                  t.expect(c.events.size() >= 2 && std::abs(c.events.at(0).time - first) < 1e-7 &&
                               std::abs(c.events.at(1).time - first - 1.6 * first) < 1e-7,
                           "bounces");
                  // The bounces accumulate at sqrt(0.2) (1 + 2 * 0.8 / 0.2) = 9 sqrt(0.2).
                  const auto late = simulate(fall, 6);
                  t.expect(!late && late.error().message.find("m") != std::string::npos,
                           "events that accumulate are reported");
              })
        .test("a pendulum past the horizontal: the states are chosen again",
              [](TestContext& t) {
                  // Released level, the period is 4 sqrt(l / g) K(1/2), K(1/2) = 1.8540746773013719
                  // (mpmath ellipk(0.5)).
                  const double period = 4 * std::sqrt(1 / 9.81) * 1.8540746773013719;
                  const auto a = run(t, pendulum(2, 1, 9.81), 2 * period, 81);
                  t.expect(a.reselections >= 4, std::format("chosen again {}", a.reselections));
                  const auto x = series(a, "p.x");
                  const auto y = series(a, "p.y");
                  t.expect(x && y && std::abs(x->at(40) - 1) < 1e-5 && std::abs(y->back()) < 1e-4,
                           "period");
                  t.expect(x && std::abs(x->at(20) + 1) < 1e-5, "half period");
                  double off = 0.0;
                  if (x && y) {
                      auto other = y->begin();
                      for (const double value : *x) {
                          off = std::max(off, std::abs(std::hypot(value, *other++) - 1));
                      }
                  }
                  t.expect(off < 1e-9, std::format("the rod keeps its length {}", off));
                  t.expect(imbalance(a) < 1e-4, std::format("energy {}", imbalance(a)));
              })
        .test("energy through jumps",
              [](TestContext& t) {
                  // Height 1, restitution 0.8: after the first bounce 0.64 of the energy is left.
                  Component ball;
                  ball.name = "m";
                  ball.variables = {"y", "v"};
                  const auto y = Expr::symbol("y");
                  const auto v = Expr::symbol("v");
                  ball.equations = {der(y).add(Expr::integer(-1).mul(v)), der(v).add(num(10))};
                  ball.initial = {{"y", 1.0}, {"v", 0.0}};
                  ball.stored = num(0.5).mul(v.mul(v)).add(num(10).mul(y));
                  ball.events = {{.when = y, .direction = -1,
                                  .assign = {{"v", num(-0.8).mul(v)}}}};
                  const auto a = run(t, {.components = {ball}}, 1, 11);
                  t.expect(!a.jumped.empty() && std::abs(a.jumped.back() - 3.6) < 1e-7,
                           "jumped energy");
                  t.expect(imbalance(a) < 1e-7, "balance");
              })
        .test("hostile models name the component",
              [](TestContext& t) {
                  auto open = rc();
                  open.connections.pop_back();
                  t.expect(message(open).find("g.p") != std::string::npos, message(open));
                  // Two voltage sources in parallel.
                  auto two = rc();
                  two.components.push_back(voltage_source("s2", num(1)));
                  two.connections.emplace_back("s2.p", "s.p");
                  two.connections.emplace_back("s2.n", "s.n");
                  t.expect(!simulate(two, 1), "conflicting sources");
                  t.expect(message(two) != "no error", message(two));
                  // No ground: the potentials are not determined.
                  auto floating = rc();
                  floating.components.pop_back();
                  floating.connections.pop_back();
                  t.expect(!simulate(floating, 1), "no ground");
                  auto over = rc();
                  over.components.front().equations.push_back(
                      Expr::symbol("i").add(Expr::integer(-1)));
                  t.expect(message(over).find("overdetermined") != std::string::npos,
                           message(over));
                  auto under = rc();
                  under.components.at(1).equations.pop_back();
                  t.expect(message(under).find("underdetermined") != std::string::npos,
                           message(under));
                  auto wrong = rc();
                  wrong.connections.emplace_back("r.p", "nothing.p");
                  t.expect(message(wrong).find("nothing.p") != std::string::npos, message(wrong));
                  auto unfed = Model{.components = {gain("g", 2)}};
                  t.expect(message(unfed).find("g.u") != std::string::npos, message(unfed));
                  auto clash = rc();
                  clash.components.push_back(capacitor("c2", 1e-3, 1.0));
                  clash.connections.emplace_back("c2.p", "c.p");
                  clash.connections.emplace_back("c2.n", "c.n");
                  t.expect(message(clash).find("initial") != std::string::npos, message(clash));
              })
        .test("hierarchy, transformer, op-amp and diode",
              [](TestContext& t) {
                  // The same divider built from a sub-model.
                  const Model leg{.components = {resistor("a", 1000), resistor("b", 3000)},
                                  .connections = {{"a.n", "b.p"}}};
                  auto m = include(Model{.components = {voltage_source("s", num(8)), ground("g")}},
                                   leg, "d");
                  m.connections.emplace_back("s.p", "d_a.p");
                  m.connections.emplace_back("d_b.n", "s.n");
                  m.connections.emplace_back("g.p", "s.n");
                  const auto a = run(t, m, 1, 2);
                  t.expect(worst(a, "d_b.v", [](double) { return 6.0; }) < 1e-9, "divider");
                  // v1 = 4 v2 across 100 ohm: v2 = 2.5 for 10 V, and i1 = i_load / 4.
                  const Model tr{.components = {voltage_source("s", num(10)), transformer("t", 4),
                                                resistor("r", 100), ground("g"), ground("g2")},
                                 .connections = {{"s.p", "t.p1"}, {"s.n", "t.n1"}, {"g.p", "s.n"},
                                                 {"t.p2", "r.p"}, {"t.n2", "r.n"},
                                                 {"g2.p", "r.n"}}};
                  const auto b = run(t, tr, 1, 2);
                  t.expect(worst(b, "r.v", [](double) { return 2.5; }) < 1e-9 &&
                               worst(b, "t.i1", [](double) { return 0.025 / 4; }) < 1e-9,
                           "transformer");
                  // Inverting amplifier with gain -10.
                  const Model amp{
                      .components = {voltage_source("s", num(0.3)), resistor("in", 100),
                                     resistor("fb", 1000), op_amp("o"), ground("g")},
                      .connections = {{"s.p", "in.p"}, {"in.n", "o.minus"}, {"fb.p", "o.minus"},
                                      {"fb.n", "o.out"}, {"o.plus", "s.n"}, {"g.p", "s.n"}}};
                  const auto c = run(t, amp, 1, 2);
                  t.expect(worst(c, "o.out_v", [](double) { return -3.0; }) < 1e-9, "op-amp");
                  // Diode with 1 kOhm from 5 V: v solves (5 - v) / 1000 = 1e-12 (e^(v/0.025) - 1).
                  const Model d{.components = {voltage_source("s", num(5)), resistor("r", 1000),
                                               diode("d", 1e-12, 0.025), ground("g")},
                                .connections = {{"s.p", "r.p"}, {"r.n", "d.p"}, {"d.n", "s.n"},
                                                {"g.p", "s.n"}}};
                  auto guessed = d;
                  guessed.components.at(2).guesses = {{"v", 0.6}};
                  const auto e = run(t, guessed, 1, 2);
                  const auto v = series(e, "d.v");
                  t.expect(v && std::abs((5 - v->front()) / 1000 -
                                         1e-12 * (std::exp(v->front() / 0.025) - 1)) < 1e-12,
                           "diode");
              })
        .test("options out of range are refused, not adjusted",
              [](TestContext& t) {
                  const auto with = [](std::uint8_t stage, int direction) {
                      Component c;
                      c.name = "m";
                      c.variables = {"y"};
                      c.discrete = {{"d", 0.0}};
                      c.equations = {der(Expr::symbol("y")).add(num(-1))};
                      c.initial = {{"y", 0.0}};
                      c.samplers.push_back(
                          {.period = 1.0, .offset = 0.5, .assign = {{"d", num(7)}}, .stage = stage});
                      c.events.push_back({.when = Expr::symbol("y").add(num(-10)),
                                          .direction = direction,
                                          .assign = {}});
                      return Model{.components = {c}, .connections = {}, .open = {}};
                  };
                  const auto last = simulate(with(2, -1), 1);
                  const auto d = last ? series(*last, "m.d") : make_error<std::vector<double>>(
                                                                   MathError::domain_error);
                  t.expect(d && d->back() == 7, "stage 2 acts");
                  for (const auto& bad : {with(3, 0), with(255, 0), with(1, 2), with(1, -2)}) {
                      const auto run = simulate(bad, 1);
                      t.expect(!run && run.error().code == MathError::domain_error, "simulate");
                      const auto source = model_source(bad, "m");
                      t.expect(!source && source.error().code == MathError::domain_error,
                               "model_source");
                  }
              })
        .test("the solution between the samples",
              [](TestContext& t) {
                  // The ball of the events test: x = 1 - 5 t^2 until sqrt(0.2), then it leaves with 0.8 of
                  // its speed 10 sqrt(0.2), and between two bounces x is the parabola through 0.
                  auto ball = mass("m", 1, 1.0, 0.0);
                  ball.events = {{.when = Expr::symbol("x"), .direction = -1,
                                  .assign = {{"v", num(-0.8).mul(Expr::symbol("v"))}}}};
                  const Model fall{.components = {ball, force("g", num(-10))},
                                   .connections = {{"m.flange", "g.flange"}}};
                  const double first = std::sqrt(0.2);
                  t.with(simulate(fall, 1.0, {.samples = 2, .dense = true}), "a run", [&](const Trajectory& a) {
                      const auto of = [&](std::string_view name, double time, bool before = false) {
                          return values_between(a, time, before).transform([&](const std::vector<double>& v) {
                              return v.at(static_cast<std::size_t>(std::ranges::find(a.names, name) - a.names.begin()));
                          }).value_or(std::numeric_limits<double>::quiet_NaN());
                      };
                      double miss = 0.0;
                      for (int k = 0; k <= 1000; ++k) {
                          const double s = k / 1000.0;
                          const double u = s - first;
                          miss = std::max(miss, std::abs(of("m.x", s) - (u < 0 ? 1 - 5 * s * s : 8 * first * u - 5 * u * u)));
                      }
                      t.expect(miss < 1e-6, std::format("positions between two samples: {}", miss));
                      const double hit = a.events.empty() ? 0.0 : a.events.front().time;
                      t.expect(std::abs(of("m.v", hit, true) + 10 * first) < 1e-6 && std::abs(of("m.v", hit) - 8 * first) < 1e-6,
                               "both sides of the bounce");
                      t.expect_error(values_between(a, 1.5), MathError::domain_error, "after the end");
                  });
                  t.with(simulate(fall, 1.0), "a run without it", [&](const Trajectory& a) {
                      t.expect(a.pieces.empty(), "nothing kept that was not asked for");
                      t.expect_error(values_between(a, 0.5), MathError::domain_error, "no dense output");
                  });
              })
        .test("a model in pieces with inputs",
              [](TestContext& t) {
                  // x'' = f with f a parameter, from rest at 0; a counter goes up when x passes 1.
                  const auto s = [](const std::string& n) { return Expr::symbol(n); };
                  Component c;
                  c.name = "m";
                  c.variables = {"x", "v"};
                  c.parameters = {{"f", 0.0}};
                  c.discrete = {{"passed", 0.0}};
                  c.equations = {der(s("x")).add(num(-1).mul(s("v"))), der(s("v")).add(num(-1).mul(s("f")))};
                  c.initial = {{"x", 0.0}, {"v", 0.0}};
                  c.events = {{.when = s("x").add(num(-1)), .direction = 1, .assign = {{"passed", s("passed").add(num(1))}}}};
                  const std::vector<std::string> inputs{"m.f"};
                  const auto value = [](const SteppedSimulation& a, std::string_view name) {
                      return a.value(name).value_or(std::numeric_limits<double>::quiet_NaN());
                  };
                  const auto near = [](double a, double b) { return std::abs(a - b) < 1e-8; };
                  const auto begin = SteppedSimulation::start({.components = {c}}, inputs, 10.0);
                  t.with(begin, "start", [&](const SteppedSimulation& a) {
                      t.expect(a.time() == 0.0 && value(a, "m.f") == 0.0, "the parameter's own value at first");
                      // f = 1 + 2 t - 3 t^2: v = t + t^2 - t^3 and x = t^2/2 + t^3/3 - t^4/4.
                      t.with(a.advanced(1.0, std::vector<std::vector<double>>{{1.0, 2.0, -3.0}}), "first piece", [&](const SteppedSimulation& b) {
                          t.expect(near(value(b, "m.v"), 1.0) && near(value(b, "m.x"), 7.0 / 12.0) && near(value(b, "m.f"), 0.0), "a parabola");
                          t.expect(a.time() == 0.0 && value(a, "m.x") == 0.0, "the state it came from is as it was");
                          // From there f = 2 since the piece begins: x = 7/12 + u + u^2.
                          t.with(b.advanced(1.5, std::vector<std::vector<double>>{{2.0}}), "second piece", [&](const SteppedSimulation& d) {
                              t.expect(near(value(d, "m.x"), 7.0 / 12.0 + 0.75) && value(d, "m.passed") == 1.0, "a constant, and the event on the way");
                              const auto again = b.advanced(1.25, std::vector<std::vector<double>>{{2.0}}).and_then([](const SteppedSimulation& half) {
                                  return half.advanced(1.5, std::vector<std::vector<double>>{{2.0}});
                              });
                              t.expect_that(again, [&](const SteppedSimulation& e) { return near(value(e, "m.x"), value(d, "m.x")) && value(e, "m.passed") == 1.0; },
                                            "the same piece in two halves");
                          });
                          t.expect(!b.advanced(0.5, std::vector<std::vector<double>>{{0.0}}) && !b.advanced(11.0, std::vector<std::vector<double>>{{0.0}}) &&
                                       !b.advanced(2.0, {}) && !b.advanced(2.0, std::vector<std::vector<double>>{{1.0, 1.0, 1.0, 1.0, 1.0}}),
                                   "a time that is past or beyond the horizon, and wrong inputs");
                      });
                      t.expect_error(a.value("m.nothing"), MathError::domain_error, "no such variable");
                  });
                  t.expect(!SteppedSimulation::start({.components = {c}}, std::vector<std::string>{"m.x"}, 1.0), "an input that is no parameter");
              })
        .test("a trial step outside the domain",
              [](TestContext& t) {
                  // y' = -k (y - 1) goes from 0 to 1 and z' = sqrt(top - y) has a value all
                  // along it for top > 1, but a long step of an explicit method tried on the
                  // stiff part takes y beyond top. Such a step has to be shortened.
                  const auto y = Expr::symbol("y");
                  const auto z = Expr::symbol("z");
                  for (const double k : {1e3, 1e5}) {
                      for (const double top : {1.001, 1.02, 1.2, 2.0, 5.0}) {
                          for (const double tol : {1e-2, 1e-3, 1e-6}) {
                              Component c;
                              c.name = "m";
                              c.variables = {"y", "z"};
                              c.equations = {
                                  der(y).add(num(k).mul(y.add(num(-1)))),
                                  der(z).add(num(-1).mul(Expr::apply("sqrt", {num(top).add(num(-1).mul(y))})))};
                              c.initial = {{"y", 0.0}, {"z", 0.0}};
                              const auto run = simulate(
                                  {.components = {c}, .connections = {}, .open = {}}, 1,
                                  {.relative = tol, .absolute = tol * 1e-3, .samples = 3});
                              t.expect(run.has_value(), std::format("{} {} {} {}", k, top, tol,
                                                                    run ? "" : run.error().message));
                          }
                      }
                  }
              })
        .run();
}
