// Tests for nimblecas.blocks, and for the generated step of nimblecas.simulation. Every expected
// value is a closed form or a hand calculation stated beside it.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.blocks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

#include "step_model.inc"
#include "plant_step.inc"
#include "plant_hybrid.inc"
#include "plant_loop.inc"

namespace {

auto num(double v) -> Expr { return Expr::real(v); }
auto u() -> Expr { return Expr::symbol("u"); }

auto run(TestContext& t, const Model& m, double end, std::size_t samples = 21) -> Trajectory {
    SimulationOptions options;
    options.samples = samples;
    const auto r = simulate(m, end, options);
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? *r : Trajectory{};
}

auto column(const Trajectory& t, const std::string& name) -> std::vector<double> {
    return series(t, name).value_or(std::vector<double>{});
}

auto last(const Trajectory& t, const std::string& name) -> double {
    const auto v = column(t, name);
    return v.empty() ? std::numeric_limits<double>::quiet_NaN() : v.back();
}

auto minus_half() -> Expr {
    return Expr::symbol("level").add(Expr::real(-0.5));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.blocks")
        .test("lookup table",
              [](TestContext& t) {
                  const auto table = lookup_block("f", {0, 1, 3}, {2, 4, 0});
                  t.expect(table.has_value() && !lookup({0, 0}, {1, 2}, u()).has_value(), "checks");
                  if (!table) {
                      return;
                  }
                  // Driven by u = time - 1 from -1 to 4: held, up, down, held.
                  const Model m{.components = {source("s", time_symbol().add(num(-1))), *table},
                                .connections = {{"s.y", "f.u"}},
                                .open = {}};
                  const auto a = run(t, m, 5, 11);
                  const std::vector<double> want{2, 2, 2, 3, 4, 3, 2, 1, 0, 0, 0};
                  const auto got = column(a, "f.y");
                  t.expect(got.size() == want.size() &&
                               std::ranges::equal(got, want,
                                                  [](double x, double y) {
                                                      return std::abs(x - y) < 1e-12;
                                                  }),
                           "values");
              })
        .test("two-dimensional lookup table",
              [](TestContext& t) {
                  // f = 1 + 2 x + 3 y + x y is bilinear, so the table gives it back inside.
                  const std::vector<double> xs{0, 1, 4};
                  const std::vector<double> ys{-1, 2};
                  std::vector<std::vector<double>> values;
                  for (const double x : xs) {
                      values.emplace_back();
                      for (const double y : ys) {
                          values.back().push_back(1 + 2 * x + 3 * y + x * y);
                      }
                  }
                  const auto block = lookup_2d_block("f", xs, ys, values);
                  t.expect(block.has_value() &&
                               !lookup_2d_block("f", xs, ys, {{1, 2}}).has_value(),
                           "checks");
                  if (!block) {
                      return;
                  }
                  // x = time, y = 3 - time: outside in y until time 1 and outside in x from 4.
                  const Model m{.components = {source("x", time_symbol()),
                                               source("y", num(3).add(time_symbol().mul(num(-1)))),
                                               *block},
                                .connections = {{"x.y", "f.u1"}, {"y.y", "f.u2"}},
                                .open = {}};
                  const auto a = run(t, m, 5, 21);
                  const auto got = column(a, "f.y");
                  t.expect(got.size() == a.times.size(), "series");
                  auto value = got.begin();
                  for (const double time : a.times) {
                      const double x = std::clamp(time, 0.0, 4.0);
                      const double y = std::clamp(3 - time, -1.0, 2.0);
                      if (value != got.end()) {
                          t.expect(std::abs(*value++ - (1 + 2 * x + 3 * y + x * y)) < 1e-12,
                                   "value");
                      }
                  }
              })
        .test("hierarchical and parallel chart",
              [](TestContext& t) {
                  // Every action appends a digit to `log`, so it records the order.
                  const auto log = Expr::symbol("log");
                  const auto digit = [&](int d) {
                      return std::vector<Action>{{"log", log.mul(num(10)).add(num(d))}};
                  };
                  const auto after = [](double when) { return time_symbol().add(num(-when)); };
                  Region main_region{
                      .name = "a",
                      .states = {{.name = "off", .entry = digit(1), .during = digit(9),
                                  .exit = digit(2)},
                                 {.name = "on", .initial = 2, .entry = digit(3), .exit = digit(4)},
                                 {.name = "low", .parent = 1, .entry = digit(5), .exit = digit(6)},
                                 {.name = "high", .parent = 1, .entry = digit(7),
                                  .exit = digit(8)}},
                      .initial = 0,
                      // The inner transition listed first still loses to the outer one.
                      .transitions = {{.from = 0, .to = 1,
                                       // Between times 1 and 3 only.
                                       .guard = Expr::apply("min", {after(1),
                                                                    after(3).mul(num(-1))}),
                                       .actions = digit(0)},
                                      {.from = 3, .to = 2, .guard = after(3)},
                                      {.from = 2, .to = 3, .guard = after(2)},
                                      {.from = 1, .to = 0, .guard = after(3)}}};
                  // The second region sees the first one's state of the same run.
                  Region second{.name = "b",
                                .states = {{.name = "no"}, {.name = "yes"}},
                                .initial = 0,
                                .transitions = {{.from = 0, .to = 1,
                                                 .guard = num(0.5).add(
                                                     Expr::apply("abs", {Expr::symbol("a").add(
                                                                            num(-3))})
                                                         .mul(num(-1)))}}};
                  const Chart chart{.inputs = {}, .memory = {{"log", 0}},
                                    .regions = {main_region, second}};
                  const auto block = chart_block("m", chart, 1.0, 0.5);
                  t.expect(block.has_value(), "block");
                  if (!block) {
                      return;
                  }
                  const Model m{.components = {*block}, .connections = {},
                                .open = {}};
                  const auto a = run(t, m, 5, 11);
                  const std::vector<double> times{0, 1, 2, 3, 4, 5};
                  t.expect(last(a, "m.log") == 12035678419.0,
                           std::format("order {}", last(a, "m.log")));
                  const auto state = column(a, "m.a");
                  const auto other = column(a, "m.b");
                  const std::vector<double> want{0, 0, 0, 2, 2, 3, 3, 0, 0, 0, 0};
                  t.expect(state == want, "states");
                  t.expect(other.size() == 11 && other.at(4) == 0 && other.at(5) == 1,
                           "same run");
                  Chart bad = chart;
                  bad.regions.front().states.at(1).initial = 0;
                  t.expect(!chart_block("m", bad, 1.0).has_value(), "initial not a child");
              })
        .test("fixed point",
              [](TestContext& t) {
                  const FixedFormat q{.bits = 8, .fraction = 4};  // -8 ... 7.9375 in steps of 1/16
                  t.expect(quantize(1.03125, q) == 1.0625, "halves go up");
                  t.expect(quantize(-1.03125, q) == -1.0, "also below zero");
                  t.expect(quantize(100, q) == 7.9375 && quantize(-100, q) == -8.0, "saturates");
                  auto w = q;
                  w.overflow = Overflow::wrap;
                  w.rounding = Rounding::down;
                  t.expect(quantize(8.0, w) == -8.0 && quantize(17.1, w) == 1.0625, "wraps");
                  t.expect(!quantize(1, {.bits = 60}).has_value() && !quantize(1e300, w), "refuses");
                  const auto block = quantizer("q", q, 0.5);
                  t.expect(block.has_value(), "block");
                  if (!block) {
                      return;
                  }
                  const Model m{.components = {source("s", num(0.3).mul(time_symbol())), *block},
                                .connections = {{"s.y", "q.u"}},
                                .open = {}};
                  const auto a = run(t, m, 1.2, 4);
                  // Samples at 0, 0.5, 1: 0, 0.15 -> 0.125, 0.3 -> 0.3125.
                  const auto got = column(a, "q.y");
                  t.expect(got == std::vector<double>{0.0, 0.0, 0.125, 0.3125}, "held");
              })
        .test("a guard that jumps",
              [](TestContext& t) {
                  // The held value of time, sampled every 0.3, passes 0.5 by a jump at t = 0.6:
                  // the machine goes over there.
                  const Machine machine{.states = 2, .inputs = {"level"},
                                        .transitions = {{0, 1, minus_half(), {}}}};
                  const auto chart = state_machine("m", machine);
                  t.expect(chart.has_value(), "machine");
                  if (!chart) {
                      return;
                  }
                  Model model;
                  model.components = {sampled_block("held", u(), 0.3),
                                      source("clock", Expr::symbol("time")), *chart};
                  model.connections = {{"clock.y", "held.u"}, {"held.y", "m.level"}};
                  const auto r = run(t, model, 1.0);
                  t.expect(last(r, "m.state") == 1.0, "state after the jump");
              })
        .test("sampled systems",
              [](TestContext& t) {
                  // y(k) = 0.5 y(k-1) + u(k-1) with u = 1: y(k) = 2 (1 - 2^-k), and with
                  // feedthrough, y + u, one more.
                  for (const double d : {0.0, 1.0}) {
                      const auto f = discrete_block("f", {.a = {1, 1, {0.5}}, .b = {1, 1, {1}},
                                                          .c = {1, 1, {1}}, .d = {1, 1, {d}},
                                                          .dt = 0.5});
                      t.expect(f.has_value(), "builds");
                      if (!f) {
                          return;
                      }
                      const Model m{.components = {source("one", num(1)), *f},
                                    .connections = {{"one.y", "f.u"}}, .open = {}};
                      const auto r = run(t, m, 2.25, 10);
                      t.expect(std::abs(last(r, "f.y") - (2 * (1 - 1.0 / 16) + d)) < 1e-12,
                               std::format("value {}", last(r, "f.y")));
                  }
                  const auto continuous = discrete_block(
                      "f", {.a = {1, 1, {0}}, .b = {1, 1, {1}}, .c = {1, 1, {1}},
                            .d = {1, 1, {0}}});
                  t.expect(!continuous && continuous == std::unexpected(MathError::domain_error),
                           "continuous refused");
              })
        .test("discontinuities",
              [](TestContext& t) {
                  // Towards 1 from 0 at no more than 2 a second, then a lag of 0.1 s: the limit
                  // holds while (1 - y) / 0.1 > 2, to y = 0.8 at t = 0.4.
                  const auto rate = rate_limiter("r", 2, 2, 0.1);
                  // The integral of cos, held at 0.5 from asin 0.5 to pi/2, then sin t - 0.5
                  // until it reaches -0.5 (sin t = 0), held to 3 pi/2, then sin t + 0.5.
                  const auto held = limited_integrator("i", -0.5, 0.5, 0);
                  // Play 1 around sin 4t looked at often: at t = pi/8 u = 1, y = 0.5; at
                  // 3 pi/8 u = -1, y = -0.5; at pi/2 u = 0 from below, y still -0.5.
                  const auto play = backlash("b", 1, std::numbers::pi / 800);
                  t.expect(rate.has_value() && held.has_value() && play.has_value(), "build");
                  if (!rate || !held || !play) {
                      return;
                  }
                  const auto time = Expr::symbol("time");
                  const Model m{
                      .components = {source("one", num(1)), *rate,
                                     source("c", Expr::apply("cos", {time})), *held,
                                     source("s", Expr::apply("sin", {num(4).mul(time)})), *play},
                      .connections = {{"one.y", "r.u"}, {"c.y", "i.u"}, {"s.y", "b.u"}},
                      .open = {}};
                  const auto a = run(t, m, 0.4, 2);
                  t.expect(std::abs(last(a, "r.y") - 0.8) < 1e-6, "rate limit");
                  const auto b = run(t, m, 2, 2);
                  t.expect(std::abs(last(b, "i.y") - (std::sin(2.0) - 0.5)) < 1e-6,
                           std::format("upper {}", last(b, "i.y")));
                  t.expect(std::abs(last(b, "r.y") - (1 - 0.2 * std::exp(-16.0))) < 1e-6,
                           "lag");
                  const auto c = run(t, m, 6, 2);
                  t.expect(std::abs(last(c, "i.y") - (std::sin(6.0) + 0.5)) < 1e-6,
                           std::format("lower {}", last(c, "i.y")));
                  const auto d = run(t, m, std::numbers::pi / 2, 2);
                  t.expect(std::abs(last(d, "b.y") + 0.5) < 1e-3,
                           std::format("play {}", last(d, "b.y")));
                  const auto on_limit = limited_integrator("i", 0, 1, 0);
                  t.expect(!on_limit && on_limit == std::unexpected(MathError::domain_error),
                           "start on a limit");
              })
        .test("controlled sources",
              [](TestContext& t) {
                  // A source of 2 V controls each of the four, each into 10 ohm; the current
                  // controlled ones take the 2 / 4 A of a 4 ohm resistor in series.
                  Model m;
                  m.components = {voltage_source("s", num(2)), ground("g"), resistor("in", 4),
                                  voltage_controlled_voltage_source("e", 3),
                                  voltage_controlled_current_source("gm", 0.25),
                                  current_controlled_voltage_source("h", 6),
                                  current_controlled_current_source("f", 5),
                                  resistor("re", 10), resistor("rg", 10), resistor("rh", 10),
                                  resistor("rf", 10)};
                  m.connections = {{"s.n", "g.p"},     {"s.p", "e.p1"},    {"e.n1", "g.p"},
                                   {"s.p", "gm.p1"},   {"gm.n1", "g.p"},   {"s.p", "in.p"},
                                   {"in.n", "h.p1"},   {"h.n1", "f.p1"},   {"f.n1", "g.p"},
                                   {"e.p2", "re.p"},   {"re.n", "g.p"},    {"e.n2", "g.p"},
                                   {"gm.p2", "rg.p"},  {"rg.n", "g.p"},    {"gm.n2", "g.p"},
                                   {"h.p2", "rh.p"},   {"rh.n", "g.p"},    {"h.n2", "g.p"},
                                   {"f.p2", "rf.p"},   {"rf.n", "g.p"},    {"f.n2", "g.p"}};
                  const auto r = run(t, m, 1, 2);
                  // e: 6 V. gm: 0.5 A into p2 comes out of the resistor: -5 V. h: 3 V.
                  // f: 2.5 A likewise: -25 V.
                  t.expect(std::abs(last(r, "re.v") - 6) < 1e-12, "vcvs");
                  t.expect(std::abs(last(r, "rg.v") + 5) < 1e-12, "vccs");
                  t.expect(std::abs(last(r, "rh.v") - 3) < 1e-12, "ccvs");
                  t.expect(std::abs(last(r, "rf.v") + 25) < 1e-12, "cccs");
              })
        .test("direct feedthrough takes no time",
              [](TestContext& t) {
                  // time sampled every 0.5, then tripled by a second sampled part, then one more
                  // added by a discrete gain: all at the same instant. Listed against the order.
                  const auto plus = discrete_block(
                      "g", {.a = {1, 1, {0}}, .b = {1, 1, {0}}, .c = {1, 1, {0}},
                            .d = {1, 1, {1}}, .dt = 0.5});
                  t.expect(plus.has_value(), "builds");
                  if (!plus) {
                      return;
                  }
                  const Model m{.components = {*plus,
                                               sampled_block("three", num(3).mul(u()), 0.5),
                                               sampled_block("held", u(), 0.5),
                                               source("clock", Expr::symbol("time"))},
                                .connections = {{"clock.y", "held.u"}, {"held.y", "three.u"},
                                                {"three.y", "g.u"}},
                                .open = {}};
                  const auto r = run(t, m, 1.2, 2);
                  t.expect(std::abs(last(r, "g.y") - 3.0) < 1e-12,
                           std::format("through {}", last(r, "g.y")));
                  // Two parts that each need the other's value now.
                  const Model loop{.components = {sampled_block("a", u().add(num(1)), 0.5),
                                                  sampled_block("b", u(), 0.5)},
                                   .connections = {{"a.y", "b.u"}, {"b.y", "a.u"}},
                                   .open = {}};
                  const auto refused = simulate(loop, 1.0);
                  t.expect(!refused && refused.error().message.contains("a, b"),
                           refused ? "accepted" : refused.error().message);
              })
        .test("reset, anti-windup and vector signals",
              [](TestContext& t) {
                  // Ramp at rate 1 limited to 2, reset to 0.5 and again far beyond the limit.
                  const auto ramp = reset_integrator("r", 0.0, -1.0, 2.0);
                  t.expect(ramp.has_value(), "builds");
                  if (!ramp) {
                      return;
                  }
                  const auto time = Expr::symbol("time");
                  const auto at = [&](double from) {
                      return Expr::apply("max", {num(0), Expr::apply("sign", {time.add(
                                                             num(-from))})});
                  };
                  const Model m{.components = {*ramp, source("u", num(1)),
                                               source("go", at(1.0).add(at(2.5).mul(num(-1)))
                                                                .add(at(4.0))),
                                               source("to", num(0.5).add(at(3.0).mul(num(9))))},
                                .connections = {{"u.y", "r.u"}, {"go.y", "r.reset"},
                                                {"to.y", "r.to"}},
                                .open = {}};
                  const auto r = simulate(m, 5.0, {.relative = 1e-9, .samples = 11});
                  t.expect(r.has_value(), r ? "" : r.error().message);
                  if (!r) {
                      return;
                  }
                  const auto y = series(*r, "r.y");
                  // 0 to 1, reset to .5 at 1, up to 2 at 2.5 and held, reset at 4 to the limit.
                  const std::array<double, 11> want{0, .5, .5, 1, 1.5, 2, 2, 2, 2, 2, 2};
                  t.expect(y.has_value(), "series");
                  if (y) {
                      auto expected = want.begin();
                      auto when = r->times.begin();
                      for (const double v : *y) {
                          if (std::abs(*when - 1.0) > 1e-9) {
                              t.expect(std::abs(v - *expected) < 1e-6,
                                       std::format("y({}) = {}", *when, v));
                          }
                          ++when;
                          ++expected;
                      }
                  }
                  // A PI controller held at 1 on a constant error 1: with tracking T the integral
                  // settles at high - kp e + ki e T, and leaves the limit as soon as e turns.
                  const auto pid = anti_windup_pid(
                      "c", {.kp = 0.5, .ki = 2.0, .low = -1.0, .high = 1.0, .tracking = 0.1});
                  t.expect(pid.has_value(), "pid");
                  if (!pid) {
                      return;
                  }
                  const Model held{.components = {*pid, source("e", num(1))},
                                   .connections = {{"e.y", "c.u"}},
                                   .open = {}};
                  const auto q = simulate(held, 5.0, {.relative = 1e-9, .samples = 3});
                  t.expect(q.has_value(), q ? "" : q.error().message);
                  if (!q) {
                      return;
                  }
                  const auto i = series(*q, "c.i");
                  const auto out = series(*q, "c.y");
                  t.expect(i && out && std::abs(i->back() - (1 - 0.5 + 2 * 0.1)) < 1e-7 &&
                               std::abs(out->back() - 1.0) < 1e-12,
                           i ? std::format("{}", i->back()) : "none");
                  // A rotation as a two-state system in vector form, read through a matrix gain.
                  const auto turn = linear_block(
                      "o", {.a = {2, 2, {0, 1, -1, 0}}, .b = {2, 2, {1, 0, 0, 1}},
                            .c = {2, 2, {1, 0, 0, 1}}, .d = {2, 2, {0, 0, 0, 0}}});
                  const auto pick = matrix_gain("k", {1, 2, {3, 4}});
                  t.expect(turn && pick, "vector parts");
                  if (!turn || !pick) {
                      return;
                  }
                  Model v{.components = {*turn, *pick, source("a", num(1)), source("b", num(0))},
                          .connections = bus("o.y", "k.u", 2),
                          .open = {}};
                  v.connections.emplace_back("a.y", "o.u1");
                  v.connections.emplace_back("b.y", "o.u2");
                  const auto w = simulate(v, 2.0, {.relative = 1e-10, .samples = 3});
                  t.expect(w.has_value(), w ? "" : w.error().message);
                  if (w) {
                      const auto k = series(*w, "k.y");
                      // x1 = sin t, x2 = cos t - 1.
                      const double want_k = 3 * std::sin(2.0) + 4 * (std::cos(2.0) - 1);
                      t.expect(k && std::abs(k->back() - want_k) < 1e-7, "matrix gain");
                  }
                  // Two outputs, each with feedthrough from one input only: the second may feed
                  // the first input back.
                  const auto two = discrete_block(
                      "d", {.a = {0, 0, {}}, .b = {0, 2, {}}, .c = {2, 0, {}},
                            .d = {2, 2, {0, 2, 3, 0}}, .dt = 0.5});
                  t.expect(two.has_value(), "two by two");
                  if (!two) {
                      return;
                  }
                  // y1 = 2 u2, y2 = 3 u1, with u1 = y1 would be a loop through u2 = 1 only.
                  const Model chain{.components = {*two, source("one", num(1))},
                                    .connections = {{"one.y", "d.u2"}, {"d.y1", "d.u1"}},
                                    .open = {}};
                  const auto c = simulate(chain, 1.2, {.samples = 2});
                  t.expect(c.has_value(), c ? "" : c.error().message);
                  if (c) {
                      const auto y2 = series(*c, "d.y2");
                      t.expect(y2 && std::abs(y2->back() - 6.0) < 1e-12, "in turn");
                  }
              })
        .test("a simplex astride a minimum",
              [](TestContext& t) {
                  // v(0.5) of an RC circuit charged from the level: the least cost, zero, is at
                  // the level that gave the wanted voltage. A first simplex from 1 stops with
                  // two corners of equal cost on each side of it.
                  const double e = 9.75;
                  const double tau = 1831.6796 * 0.0009560906;
                  const double wanted = e * -std::expm1(-0.5 / tau);
                  Model m;
                  m.components = {voltage_source("s", Expr::symbol("level")), ground("g"),
                                  resistor("r", 1831.6796), capacitor("c", 0.0009560906)};
                  m.components.front().parameters.emplace_back("level", 0.0);
                  m.connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "g.p"},
                                   {"s.n", "g.p"}};
                  const auto best = optimize_parameters(
                      m, {"s.level"}, {1.0}, 0.5, [&](const Trajectory& run_of) {
                          return std::pow(last(run_of, "c.v") - wanted, 2);
                      });
                  t.expect(best.has_value(), "searched");
                  t.expect(best && std::abs(best->x.front() - e) < 1e-3,
                           std::format("level {}", best ? best->x.front() : 0.0));
              })
        .test("state machine",
              [](TestContext& t) {
                  // A thermostat: off (0) until x falls through 1, on (1) until it rises through 2.
                  // x' = -x when off and 3 - x when on, from 2.
                  const auto x = Expr::symbol("x");
                  const auto count = Expr::symbol("count");
                  const Machine thermostat{
                      .states = 2,
                      .initial = 0,
                      .inputs = {"x"},
                      .memory = {{"count", 0}},
                      .transitions = {
                          {.from = 0, .to = 1, .guard = num(1).add(num(-1).mul(x)),
                           .actions = {{"count", count.add(num(1))}}},
                          {.from = 1, .to = 0, .guard = x.add(num(-2)), .actions = {}}}};
                  const auto machine = state_machine("t", thermostat);
                  t.expect(machine.has_value(), "builds");
                  if (!machine) {
                      return;
                  }
                  const Model m{
                      .components = {*machine,
                                     function_block("f", num(3).mul(u())),
                                     integrator("i", 2), sum_block("e", 1, -1)},
                      .connections = {{"i.y", "t.x"}, {"t.y", "f.u"}, {"f.y", "e.u1"},
                                      {"i.y", "e.u2"}, {"e.y", "i.u"}},
                      .open = {}};
                  const auto a = run(t, m, 4);
                  // Off for ln 2, then on for ln 2 (from 1 to 2 towards 3), and so on.
                  t.expect(!a.events.empty() &&
                               std::abs(a.events.front().time - std::log(2.0)) < 1e-6,
                           "first switch");
                  t.expect(a.events.size() == 5 &&
                               std::abs(a.events.back().time - 5 * std::log(2.0)) < 1e-6,
                           std::format("switches {}", a.events.size()));
                  t.expect(last(a, "t.count_out") == 3.0, "counted");
                  t.expect(!state_machine("t", {.states = 1}).has_value(), "one state");
              })
        .test("enabled and triggered",
              [](TestContext& t) {
                  const Subsystem clock{.inputs = {},
                                        .states = {{"x", num(1), 0.0}},
                                        .outputs = {{"y", Expr::symbol("x")}}};
                  const auto enabled = enabled_subsystem("c", clock);
                  t.expect(enabled.has_value() && !triggered_subsystem("c", clock), "kinds");
                  if (!enabled) {
                      return;
                  }
                  // High while sin(pi t + 1/2) > 0.
                  const auto wave =
                      Expr::apply("sin",
                                  {num(std::numbers::pi).mul(time_symbol()).add(num(0.5))})
                          .add(num(0.5));
                  const Model m{.components = {source("s", wave), *enabled},
                                .connections = {{"s.y", "c.enable"}},
                                .open = {}};
                  const auto a = run(t, m, 4);
                  // Three stretches within [0, 4], two time units together.
                  t.expect(std::abs(last(a, "c.y") - 2.0) < 1e-5,
                           std::format("run time {}", last(a, "c.y")));
                  const Subsystem hold{.inputs = {"v"},
                                       .states = {},
                                       .outputs = {{"y", Expr::symbol("v")}}};
                  const auto sampler = triggered_subsystem("h", hold);
                  if (!sampler) {
                      return;
                  }
                  const Model h{.components = {source("s", wave), source("v", time_symbol()),
                                               *sampler},
                                .connections = {{"s.y", "h.trigger"}, {"v.y", "h.v"}},
                                .open = {}};
                  const auto b = run(t, h, 3.5);
                  // The last rising edge before 3.5 is at 2 - 1 / (2 pi).
                  t.expect(std::abs(last(b, "h.y") - (2 - 0.5 / std::numbers::pi)) < 1e-6, "held");
              })
        .test("two rates",
              [](TestContext& t) {
                  const Model m{.components = {source("s", time_symbol()),
                                               sampled_block("fast", u(), 0.1),
                                               sampled_block("slow", u(), 0.35)},
                                .connections = {{"s.y", "fast.u"}, {"s.y", "slow.u"}},
                                .open = {}};
                  const auto a = run(t, m, 0.98, 2);
                  t.expect(std::abs(last(a, "fast.y") - 0.9) < 1e-9, "fast");
                  t.expect(std::abs(last(a, "slow.y") - 0.7) < 1e-9, "slow");
              })
        .test("a model from text, swept and tuned",
              [](TestContext& t) {
                  const auto m = parse_model(
                      "# RC\n"
                      "voltage_source s 2\n"
                      "resistor r 1000\n"
                      "capacitor c 1e-3\n"
                      "ground g\n"
                      "connect s.p r.p\nconnect r.n c.p\nconnect c.n s.n\nconnect g.p s.n\n");
                  t.expect(m.has_value(), m ? "" : m.error().message);
                  const auto bad = parse_model("resistor r\n");
                  t.expect(!bad && bad.error().message.find("line 1") != std::string::npos, "line");
                  if (!m) {
                      return;
                  }
                  // v(1) = 2 (1 - exp(-1 / (R C)))
                  const std::vector<double> r{500, 1000, 2000};
                  const auto s = sweep(*m, "r.R", r, 1, "c.v");
                  t.expect(s.has_value() && s->size() == 3, s ? "sweep" : s.error().message);
                  if (s && s->size() == 3) {
                      auto value = s->begin();
                      for (const double ohm : r) {
                          t.expect(std::abs(*value++ - 2 * (1 - std::exp(-1 / (ohm * 1e-3)))) < 1e-6,
                                   "charge");
                      }
                  }
                  t.expect(!with_parameter(*m, "r.q", 1).has_value(), "unknown");
                  // The resistance that puts 1 V on the capacitor at t = 1 is 1 / (C ln 2).
                  const auto best = optimize_parameters(*m, {"r.R"}, {1000}, 1,
                                                        [](const Trajectory& run_of) {
                                                            const double e =
                                                                last(run_of, "c.v") - 1.0;
                                                            return e * e;
                                                        });
                  t.expect(best && std::abs(best->x.front() - 1000 / std::log(2.0)) < 0.05,
                           std::format("tuned {}", best ? best->x.front() : -1.0));
              })
        .test("operating point",
              [](TestContext& t) {
                  // x' = 2 - x^3 rests at the cube root of 2, with slope -3 x^2 there.
                  const Model m{.components = {function_block("f", num(2).add(num(-1).mul(
                                                                  u().mul(u()).mul(u())))),
                                               integrator("i", 1)},
                                .connections = {{"i.y", "f.u"}, {"f.y", "i.u"}},
                                .open = {}};
                  const std::vector<std::string> none;
                  const auto at_rest = operating_point(m, none, none);
                  t.expect(at_rest.has_value(), at_rest ? "" : at_rest.error().message);
                  if (!at_rest) {
                      return;
                  }
                  const double root = std::cbrt(2.0);
                  t.expect(std::abs(at_rest->states.front().second - root) < 1e-9, "point");
                  t.expect(std::abs(at_rest->linear.a.at(0, 0) + 3 * root * root) < 1e-7, "slope");
                  const std::vector<std::pair<std::string, double>> at_two{
                      {at_rest->states.front().first, 2.0}};
                  const auto there = linearize_at(m, at_two, none, none);
                  t.expect(there && std::abs(there->a.at(0, 0) + 12) < 1e-9, "at two");
              })
        .test("linearisation with badly scaled equations",
              [](TestContext& t) {
                  // c v' = (level - v) / r with r = 2e6 and c = 3e-12.
                  auto drive = voltage_source("s", Expr::symbol("level"));
                  drive.parameters.emplace_back("level", 5.0);
                  const Model m{.components = {drive, resistor("r", 2e6), capacitor("c", 3e-12),
                                               ground("g")},
                                .connections = {{"s.p", "r.p"}, {"r.n", "c.p"}, {"c.n", "s.n"},
                                                {"g.p", "s.n"}},
                                .open = {}};
                  const std::vector<std::string> in{"s.level"};
                  const std::vector<std::string> out{"r.i"};
                  const auto lin = linearize(m, in, out);
                  t.expect(lin.has_value(), lin ? "" : lin.error().message);
                  if (!lin) {
                      return;
                  }
                  const double rate = 1.0 / (2e6 * 3e-12);
                  t.expect(std::abs(lin->a.at(0, 0) / -rate - 1) < 1e-10 &&
                               std::abs(lin->b.at(0, 0) / rate - 1) < 1e-10 &&
                               std::abs(lin->c.at(0, 0) * -2e6 - 1) < 1e-10 &&
                               std::abs(lin->d.at(0, 0) * 2e6 - 1) < 1e-10,
                           "matrices");
              })
        .test("generated code with events and samplers against the simulation",
              [](TestContext& t) {
                  const auto reference = run(t, event_model(), 3, 4);
                  auto m = hybrid_init();
                  const auto at = [&](std::string_view name) {
                      const auto found = std::ranges::find(hybrid_names, name);
                      return found == hybrid_names.end()
                                 ? std::nan("")
                                 : m.v.at(static_cast<std::size_t>(found - hybrid_names.begin()));
                  };
                  std::size_t row = 0;
                  for (const double time : reference.times) {
                      t.expect(time == 0 || hybrid_advance(m, time - m.time), "advance");
                      for (const std::string name : {"ball.h", "ball.w", "room.temp", "ctl.heater",
                                                     "ctl.switches", "copy.held", "late.out", "m.state",
                                                     "twice.held"}) {
                          const auto values = column(reference, name);
                          const double want = row < values.size() ? values.at(row) : 0;
                          t.expect(std::abs(at(name) - want) < 2e-5,
                                   std::format("{} at {}: {} {}", name, time, at(name), want));
                      }
                      ++row;
                  }
                  t.expect(at("ctl.switches") >= 2, "switched");
                  t.expect(at("m.state") == 1.0, "the event at a jump");
                  t.expect(at("twice.held") == 2 * at("copy.held"), "in the order of dependence");
                  t.expect(!model_source(event_model(), "a b").has_value(), "name");
              })
        .test("generated code with loops that need iteration and with delays",
              [](TestContext& t) {
                  // Halving the step divides the error by 16 or so, down to the tolerance of the reference.
                  const auto reference = run(t, loop_model(), 2, 9);
                  std::array<double, 2> worst{};
                  auto error = worst.begin();
                  for (const double dt : {0.01, 0.0025}) {
                      auto m = loops_init();
                      std::size_t row = 0;
                      for (const double time : reference.times) {
                          while (m.time < time - 1e-9) {
                              t.expect(loops_advance(m, std::min(dt, time - m.time)), "advance");
                          }
                          for (const std::string name : {"cubic.y", "tank.y", "pipe.y", "second.y", "c.v", "d.i"}) {
                              const auto values = column(reference, name);
                              const auto found = std::ranges::find(loops_names, name);
                              const double have = found == loops_names.end() ? std::nan("") : m.v.at(static_cast<std::size_t>(found - loops_names.begin()));
                              *error = std::max(*error, std::abs(have - (row < values.size() ? values.at(row) : 0)));
                          }
                          ++row;
                      }
                      ++error;
                  }
                  t.expect(worst.front() < 2e-3 && worst.back() < 2e-6, std::format("errors {} and {}", worst.front(), worst.back()));
              })
        .test("generated step against the simulation",
              [](TestContext& t) {
                  const auto reference = run(t, step_model(), 2, 2);
                  auto x = plant_start;
                  const int steps = 20000;
                  const double dt = 2.0 / steps;
                  for (int k = 0; k < steps; ++k) {
                      plant_step(k * dt, dt, x);
                  }
                  auto value = x.begin();
                  for (const auto name : plant_states) {
                      const double want = last(reference, std::string(name));
                      t.expect(std::abs(*value - want) < 1e-6,
                               std::format("{} {} {}", name, *value, want));
                      ++value;
                  }
                  t.expect(!step_source(step_model(), "1x").has_value(), "name");
                  const Model switching{.components = {ideal_diode("d"), resistor("r", 1),
                                                       voltage_source("s", num(1)), ground("g")},
                                        .connections = {{"s.p", "d.p"}, {"d.n", "r.p"},
                                                        {"r.n", "s.n"}, {"g.p", "s.n"}},
                                        .open = {}};
                  const auto refused = step_source(switching, "a");
                  t.expect(!refused && refused.error().code == MathError::not_implemented,
                           "events");
              })
        .run();
}
