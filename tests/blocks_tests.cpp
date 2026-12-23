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
                                                     "ctl.switches", "copy.held", "late.out", "m.state"}) {
                          const auto values = column(reference, name);
                          const double want = row < values.size() ? values.at(row) : 0;
                          t.expect(std::abs(at(name) - want) < 2e-5,
                                   std::format("{} at {}: {} {}", name, time, at(name), want));
                      }
                      ++row;
                  }
                  t.expect(at("ctl.switches") >= 2, "switched");
                  t.expect(at("m.state") == 1.0, "the event at a jump");
                  t.expect(!model_source(event_model(), "a b").has_value(), "name");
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
