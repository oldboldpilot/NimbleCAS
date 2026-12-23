// Tests for nimblecas.plate_fields: strips with exact answers, a square whose conductance is
// known by duality, and the series solution of the heating of a strip.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.finite_elements;
import nimblecas.plate_fields;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

// The ends x = 0 and x = width of a strip.
auto ends(double width) -> std::vector<PlatePort> {
    return {{"a", [](const FePoint& x) { return x[0] < 1e-9; }},
            {"b", [width](const FePoint& x) { return x[0] > width - 1e-9; }}};
}

// Contacts round two opposite corners of the unit square, ending at the middles of its sides.
// Exchanging contacts and insulation turns the figure by a quarter, so the conductance equals
// the sheet conductance (the product of dual conductances is its square).
auto corners() -> std::vector<PlatePort> {
    return {{"a", [](const FePoint& x) { return x[0] + x[1] < 0.5 + 1e-9; }},
            {"b", [](const FePoint& x) { return x[0] + x[1] > 1.5 - 1e-9; }}};
}

auto driven(Component plate, const Component& hot, const Component& cold) -> Model {
    const std::string n = plate.name;
    return {.components = {std::move(plate), hot, cold},
            .connections = {{hot.name + ".port", n + ".a"}, {cold.name + ".port", n + ".b"}},
            .open = {}};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.plate_fields")
        .test("conductance of a strip and of a square with corner contacts",
              [](TestContext& t) {
                  // A strip 3 long and 2 wide: G = sheet * 2 / 3, exact for linear elements.
                  const auto mesh = rectangle_mesh(3, 2, 3, 2);
                  const auto strip = mesh.and_then(
                      [](const SimplexMesh& m) { return plate_conductance(m, 5.0, ends(3)); });
                  t.expect(strip.has_value(), "strip");
                  if (strip) {
                      t.expect(std::abs(strip->conductance[0][0] - 10.0 / 3) < 1e-9 &&
                                   std::abs(strip->conductance[0][1] + 10.0 / 3) < 1e-9 &&
                                   strip->change[0][0] < 1e-9 && strip->ports.size() == 2,
                               "values");
                  }
                  double before = 1e9;
                  for (const std::size_t n : {4U, 8U, 16U}) {
                      const auto square = rectangle_mesh(1, 1, n, n).and_then(
                          [](const SimplexMesh& m) { return plate_conductance(m, 2.0, corners()); });
                      t.expect(square.has_value(), "square");
                      if (!square) {
                          return;
                      }
                      const double g = square->conductance[0][0];
                      const double error = g - 2.0;
                      t.expect(error > 0 && error < 0.6 * before, std::format("above, falling: {}", g));
                      // The change under refinement is of the size of the error that is left.
                      t.expect(square->change[0][0] > 0.3 * error, "estimate");
                      before = error;
                  }
                  t.expect(before < 0.06, std::format("{}", before));
              })
        .test("the transient: modes, the series solution and the cost of the mesh",
              [](TestContext& t) {
                  // A strip 1 long, diffusivity 1, the end a raised by one: the flow into b is
                  // -(1 + 2 sum (-1)^n exp(-n^2 pi^2 t)) times its conductance.
                  const std::vector<double> times{0.02, 0.1, 0.4};
                  const auto exact = [](double at) {
                      double sum = 1.0;
                      for (int n = 1; n < 60; ++n) {
                          sum += 2.0 * (n % 2 == 0 ? 1.0 : -1.0) * std::exp(-n * n * pi * pi * at);
                      }
                      return -0.1 * sum;
                  };
                  double before = 1.0;
                  for (const std::size_t n : {8U, 16U}) {
                      const auto mesh = rectangle_mesh(1, 0.1, n, 1);
                      const auto found = mesh.and_then([&](const SimplexMesh& m) {
                          return plate_step_error(m, {}, ends(1), times);
                      });
                      const auto modes = mesh.and_then(
                          [&](const SimplexMesh& m) { return plate_modes(m, {}, ends(1)); });
                      t.expect(found.has_value() && modes.has_value(), "found");
                      if (!found || !modes) {
                          return;
                      }
                      for (std::size_t k = 0; k < times.size(); ++k) {
                          const auto coarse = plate_step_flow(*modes, 1, 0, times.at(k));
                          t.expect(coarse.has_value(), "flow");
                          if (!coarse) {
                              return;
                          }
                          const double error = std::abs(*coarse - exact(times.at(k)));
                          const double estimate = found->change.at(k).at(1).at(0);
                          t.expect(estimate > 0.5 * error && estimate < 1.2 * error,
                                   std::format("{} of {}", estimate, error));
                          if (k == 1) {
                              t.expect(error < 0.4 * before, "second order");
                              before = error;
                          }
                      }
                  }
                  // The modes are those of the equations that the simulation integrates: hold b
                  // at 0 and raise a, and the heat that has left at b by t = 0.1 is the integral.
                  const auto mesh = rectangle_mesh(1, 1, 4, 4);
                  const auto modes = mesh.and_then(
                      [](const SimplexMesh& m) { return plate_modes(m, {}, ends(1)); });
                  const auto plate = mesh.and_then(
                      [](const SimplexMesh& m) { return heat_plate("p", m, {}, ends(1)); });
                  t.expect(modes.has_value() && plate.has_value(), "built");
                  if (!modes || !plate) {
                      return;
                  }
                  // A port cannot jump in the simulation: a ramps up fast and the mean is used.
                  const auto rise = Expr::symbol("time").mul(Expr::real(1000.0));
                  const auto r = simulate(
                      driven(*plate, temperature_source("a", rise),
                             temperature_source("b", Expr::real(0))),
                      0.001, {.relative = 1e-10, .absolute = 1e-12, .samples = 2});
                  t.expect(r.has_value(), "simulated");
                  if (!r) {
                      return;
                  }
                  // Under the ramp the flow into b is 1000 times the integral of the step flow.
                  double integral = modes->conductance.at(1).at(0) * 0.001;
                  for (std::size_t k = 0; k < modes->rates.at(0).size(); ++k) {
                      const double rate = modes->rates.at(0).at(k);
                      integral += modes->residues.at(0).at(1).at(k) *
                                  -std::expm1(-rate * 0.001) / rate;
                  }
                  const auto found = series(*r, "p.b_f");
                  t.expect(found.has_value() &&
                               std::abs(found->back() - 1000 * integral) < 1e-7,
                           found ? std::format("{} {}", found->back(), 1000 * integral) : "none");
                  t.expect(!plate_step_error(*mesh, {}, ends(1), {}).has_value(), "no times");
              })
        .test("a network part in a circuit",
              [](TestContext& t) {
                  const auto g = rectangle_mesh(3, 2, 3, 2).and_then(
                      [](const SimplexMesh& m) { return plate_conductance(m, 5.0, ends(3)); });
                  const auto part = g.and_then([](const PlateConductance& c) {
                      return plate_network("plate", c, Domain::electrical);
                  });
                  t.expect(part.has_value(), "part");
                  if (!part) {
                      return;
                  }
                  Model m{.components = {*part, voltage_source("v", Expr::integer(6)),
                                         ground("g")},
                          .connections = {{"v.p", "plate.a"},
                                          {"plate.b", "g.p"},
                                          {"v.n", "g.p"}},
                          .open = {}};
                  const auto run = simulate(m, 1, {.samples = 2});
                  t.expect(run.has_value(), run ? "" : run.error().message);
                  if (run) {
                      const auto i = series(*run, "plate.a_f");
                      t.expect(i && std::abs(i->back() - 6 * 10.0 / 3) < 1e-9, "Ohm");
                  }
              })
        .test("heating a strip",
              [](TestContext& t) {
                  // T = 0 at first, then T(0) = 1 and T(1) = 0: the ends are states of the plate, so the
                  // sources start at 0 and rise at once, in 1e-6.
                  const auto plate = rectangle_mesh(1, 0.25, 16, 2).and_then(
                      [](const SimplexMesh& m) { return heat_plate("plate", m, {}, ends(1)); });
                  t.expect(plate.has_value(), "plate");
                  if (!plate) {
                      return;
                  }
                  const auto rise = Expr::integer(1).add(Expr::integer(-1).mul(Expr::apply(
                      "exp", {Expr::integer(-1'000'000).mul(time_symbol())})));
                  const auto model = driven(*plate, temperature_source("hot", rise),
                                            temperature_source("cold", Expr::integer(0)));
                  const auto run = simulate(model, 0.1, {.samples = 2});
                  t.expect(run.has_value(), run ? "" : run.error().message);
                  if (!run) {
                      return;
                  }
                  double exact = 0.5;
                  for (int n = 1; n <= 20; ++n) {
                      exact -= 2.0 / (n * pi) * std::sin(n * pi * 0.5) *
                               std::exp(-n * n * pi * pi * 0.1);
                  }
                  // Vertex 8 is at (0.5, 0).
                  const auto middle = series(*run, "plate.T8");
                  t.expect(middle && std::abs(middle->back() - exact) < 3e-3,
                           std::format("{} {}", middle ? middle->back() : -1.0, exact));
              })
        .test("what is refused",
              [](TestContext& t) {
                  const auto mesh = rectangle_mesh(1, 1, 2, 2);
                  if (!mesh) {
                      t.expect(false, "mesh");
                      return;
                  }
                  const auto code = [&](const std::vector<PlatePort>& ports, double sheet) {
                      const auto g = plate_conductance(*mesh, sheet, ports);
                      return g ? std::optional<MathError>{} : std::optional{g.error()};
                  };
                  const auto all = [](const FePoint&) { return true; };
                  const auto none = [](const FePoint&) { return false; };
                  const auto bad = std::optional{MathError::domain_error};
                  t.expect(code(ends(1), 0.0) == bad, "sheet");
                  t.expect(code({{"a", all}, {"b", all}}, 1) == bad, "shared");
                  t.expect(code({{"a", none}, ends(1)[1]}, 1) == bad, "empty port");
                  t.expect(code({ends(1)[0]}, 1) == bad, "one port");
                  t.expect(code({ends(1)[0], {"a", ends(1)[1].holds}}, 1) == bad, "names");
                  const auto large = rectangle_mesh(1, 1, 20, 20).and_then(
                      [](const SimplexMesh& m) { return heat_plate("p", m, {}, ends(1)); });
                  t.expect(large == std::unexpected(MathError::not_implemented), "large");
                  t.expect(!plate_network("p", {}, Domain::electrical), "empty relation");
              })
        .run();
}
