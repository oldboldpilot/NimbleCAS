// Tests for nimblecas.fields. Every expected value is a closed form, of the continuous problem or
// of the discrete one, stated beside it.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.fields;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto num(double v) -> Expr { return Expr::real(v); }
constexpr double pi = std::numbers::pi;

auto run(TestContext& t, const Model& m, double end) -> Trajectory {
    SimulationOptions options;
    options.samples = 11;
    const auto r = simulate(m, end, options);
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? *r : Trajectory{};
}

auto last(const Trajectory& t, const std::string& name) -> double {
    const auto v = series(t, name);
    return v && !v->empty() ? v->back() : std::numeric_limits<double>::quiet_NaN();
}

auto imbalance(const Trajectory& t) -> double {
    double out = 0.0;
    double scale = 1.0;
    auto supplied = t.supplied.begin();
    auto lost = t.lost.begin();
    for (const double e : t.stored) {
        scale = std::max({scale, std::abs(e), std::abs(*supplied), std::abs(*lost)});
        out = std::max(out, std::abs(e - t.stored.front() - *supplied++ + *lost++));
    }
    return out / scale;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fields")
        .test("heat conduction",
              [](TestContext& t) {
                  // Ends held at 300 and 400: the steady profile is linear, the flow k A dT / L.
                  const auto rod = heat_rod("r", {.elements = 4, .length = 2, .area = 0.5,
                                                  .conductivity = 8, .capacity = 1,
                                                  .temperature = 300});
                  t.expect(rod.has_value() && !heat_rod("r", {.elements = 0}), "sizes");
                  if (!rod) {
                      return;
                  }
                  const auto ramp = num(400).add(
                      num(-100).mul(Expr::apply("exp", {num(-20).mul(time_symbol())})));
                  const Model m{.components = {temperature_source("a", num(300)), *rod,
                                               temperature_source("b", ramp)},
                                .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
                  const auto a = run(t, m, 10);
                  t.expect(std::abs(last(a, "r.T1") - 325) < 1e-6, "profile");
                  t.expect(std::abs(last(a, "r.b_f") - 200) < 1e-5, "flow");
                  // Both ends open: the heat stays.
                  const Model alone{.components = {*rod}, .open = {"r.a", "r.b"}};
                  const auto b = run(t, alone, 1);
                  t.expect(std::abs(last(b, "r.T0") - 300) < 1e-9 && imbalance(b) < 1e-9,
                           "insulated");
              })
        .test("spectral against the exact mode",
              [](TestContext& t) {
                  // u = sin(pi x) exp(-pi^2 d t)
                  const auto rod = spectral_rod("r", 14, 1, 0.1, 2,
                                                [](double x) { return std::sin(pi * x); });
                  t.expect(rod.has_value(), "builds");
                  if (!rod) {
                      return;
                  }
                  const Model m{.components = {temperature_source("a", num(0)), *rod,
                                               temperature_source("b", num(0))},
                                .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
                  const auto a = run(t, m, 1);
                  const double decay = std::exp(-pi * pi * 0.1);
                  t.expect(std::abs(last(a, "r.u7") - decay) < 1e-7, "middle");
                  t.expect(std::abs(last(a, "r.a_f") + 2 * pi * decay) < 1e-6, "end flow");
              })
        .test("electrothermal and thermoelastic",
              [](TestContext& t) {
                  // Insulated, without temperature dependence: every node rises at i^2 r / (c A).
                  const Rod plain{.elements = 4, .length = 2, .area = 0.5, .conductivity = 1,
                                  .capacity = 10, .temperature = 300};
                  const auto wire = electrothermal_rod("w", plain, 3, 0, 300);
                  t.expect(wire.has_value(), "builds");
                  if (!wire) {
                      return;
                  }
                  const Model m{.components = {current_source("s", num(2)), *wire, ground("g")},
                                .connections = {{"s.n", "w.p"}, {"w.n", "s.p"}, {"g.p", "s.p"}},
                                .open = {"w.a", "w.b"}};
                  const auto a = run(t, m, 1);
                  // R = 3 * 2 / 0.5 = 12, power 48, capacity 10 * 0.5 * 2 = 10.
                  t.expect(std::abs(last(a, "w.T2") - 304.8) < 1e-7, "heating");
                  t.expect(imbalance(a) < 1e-7, "energy");
                  // A bar between two walls of its own length heated by dT pushes E A alpha dT.
                  const auto bar = thermoelastic_bar(
                      "b", {.elements = 3, .length = 1, .area = 2e-4, .conductivity = 50,
                            .capacity = 1000, .temperature = 0},
                      1e-5, 2e11);
                  t.expect(bar.has_value(), "builds");
                  if (!bar) {
                      return;
                  }
                  const Model walls{
                      .components = {*bar, heat_source("q", num(100)), fixed_point("l", 0),
                                     fixed_point("r", 0)},
                      .connections = {{"q.port", "b.a"}, {"l.flange", "b.left"},
                                      {"r.flange", "b.right"}},
                      .open = {"b.b"}};
                  const auto c = run(t, walls, 2);
                  // Mean rise 100 * 2 / (1000 * 2e-4 * 1) = 1000, push 2e11 * 2e-4 * 1e-5 * 1000.
                  t.expect(std::abs(std::abs(last(c, "b.right_f")) - 4e5) < 1e-2, "thrust");
              })
        .test("cantilever",
              [](TestContext& t) {
                  const auto beam = cantilever("b", {.elements = 4, .length = 2, .rigidity = 100,
                                                     .line_density = 3});
                  t.expect(beam.has_value() && !cantilever("b", {.elements = 30}), "sizes");
                  if (!beam) {
                      return;
                  }
                  const Model m{.components = {*beam, force("f", num(0))},
                                .connections = {{"f.flange", "b.tip"}}};
                  const std::vector<std::string> in;
                  const std::vector<std::string> out{"b.w4"};
                  const auto lin = linearize(m, in, out);
                  t.expect(lin.has_value(), lin ? "" : lin.error().message);
                  if (!lin) {
                      return;
                  }
                  // (beta L)^2 sqrt(E I / (m L^4)) with beta L = 1.875104068711961 and
                  // 4.694091132974175, the roots of cos x cosh x = -1.
                  const auto poles = lti::poles(*lin);
                  t.expect(poles.has_value(), "poles");
                  if (!poles) {
                      return;
                  }
                  std::vector<double> w;
                  for (const auto& p : *poles) {
                      if (p.imag() > 0) {
                          w.push_back(p.imag());
                      }
                  }
                  std::ranges::sort(w);
                  const double unit = std::sqrt(100.0 / (3 * 16.0));
                  t.expect(w.size() == 8 && std::abs(w.at(0) / (3.5160152685 * unit) - 1) < 1e-4 &&
                               std::abs(w.at(1) / (22.0344915647 * unit) - 1) < 2e-3,
                           "frequencies");
                  // Damped under a tip load: the deflection is F L^3 / (3 E I) = 5 * 8 / 300.
                  const Model loaded{
                      .components = {*beam, force("f", num(5)), damper("d", 20),
                                     fixed_point("w")},
                      .connections = {{"f.flange", "b.tip"}, {"d.b", "b.tip"},
                                      {"d.a", "w.flange"}}};
                  const auto a = run(t, loaded, 40);
                  t.expect(std::abs(last(a, "b.tip_x") - 40.0 / 300) < 1e-5,
                           std::format("deflection {}", last(a, "b.tip_x")));
                  t.expect(imbalance(a) < 1e-5, "energy");
              })
        .test("diffusion with reaction",
              [](TestContext& t) {
                  // cos(pi x) is a mode of the lumped scheme too: rate (4 d / h^2) sin^2(pi h / 2)
                  const auto decay = num(-0.5).mul(Expr::symbol("u"));
                  const auto field = reaction_diffusion(
                      "f", 10, 1, 1, 0.2, decay, [](double x) { return std::cos(pi * x); });
                  t.expect(field.has_value(), "builds");
                  if (!field) {
                      return;
                  }
                  const auto a = run(t, {.components = {*field}, .open = {"f.a", "f.b"}}, 1);
                  const double rate = 4 * 0.2 * 100 * std::pow(std::sin(pi / 20), 2) + 0.5;
                  t.expect(std::abs(last(a, "f.u0") - std::exp(-rate)) < 1e-7, "mode");
                  // A uniform logistic start stays uniform: 1 / (1 + 4 exp(-t)) from 0.2.
                  const auto u = Expr::symbol("u");
                  const auto logistic = reaction_diffusion(
                      "f", 5, 1, 1, 1, u.add(num(-1).mul(u.mul(u))), [](double) { return 0.2; });
                  if (!logistic) {
                      return;
                  }
                  const auto b = run(t, {.components = {*logistic}, .open = {"f.a", "f.b"}}, 2);
                  t.expect(std::abs(last(b, "f.u3") - 1 / (1 + 4 * std::exp(-2.0))) < 1e-7,
                           "logistic");
              })
        .test("waves in a liquid line",
              [](TestContext& t) {
                  // Held at one end, closed at the other: the lowest mode of the ladder is
                  // (2 c / h) sin(pi / (4 n)), towards pi c / (2 L).
                  const Line line{.sections = 12, .length = 3, .area = 0.01, .density = 1000,
                                  .bulk_modulus = 1e9, .resistance = 0, .pressure = 0};
                  const auto pipe_line = fluid_line("l", line);
                  t.expect(pipe_line.has_value(), "builds");
                  if (!pipe_line) {
                      return;
                  }
                  const Model m{.components = {reservoir("o", 0), *pipe_line},
                                .connections = {{"o.port", "l.a"}},
                                .open = {"l.b"}};
                  const std::vector<std::string> in;
                  const std::vector<std::string> out{"l.p12"};
                  const auto lin = linearize(m, in, out);
                  t.expect(lin.has_value(), lin ? "" : lin.error().message);
                  if (!lin) {
                      return;
                  }
                  const auto poles = lti::poles(*lin);
                  t.expect(poles.has_value(), "poles");
                  if (!poles) {
                      return;
                  }
                  double lowest = std::numeric_limits<double>::infinity();
                  for (const auto& p : *poles) {
                      if (p.imag() > 1) {
                          lowest = std::min(lowest, p.imag());
                      }
                  }
                  const double c = 1000.0;  // sqrt(1e9 / 1000)
                  const double want = 2 * c / 0.25 * std::sin(pi / 48);
                  t.expect(std::abs(lowest / want - 1) < 1e-8,
                           std::format("{} {}", lowest, want));
              })
        .run();
}
