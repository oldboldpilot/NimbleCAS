// Tests for nimblecas.thermofluid: published property values and closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.multiphysics;
import nimblecas.thermofluid;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto close(double a, double b, double relative) -> bool {
    return std::abs(a - b) <= relative * std::abs(b);
}

template <class T>
auto part(TestContext& t, Result<T> made) -> T {
    t.expect(made.has_value(), "component");
    return made ? std::move(*made) : T{};
}

struct Run {
    Trajectory trajectory;
    bool ok = false;

    [[nodiscard]] auto all(std::string_view name) const -> std::vector<double> {
        return series(trajectory, name).value_or(std::vector<double>{});
    }
    [[nodiscard]] auto first(std::string_view name) const -> double {
        const auto values = all(name);
        return values.empty() ? std::nan("") : values.front();
    }
    [[nodiscard]] auto last(std::string_view name) const -> double {
        const auto values = all(name);
        return values.empty() ? std::nan("") : values.back();
    }
};

auto run(TestContext& t, const Model& model, double end) -> Run {
    auto r = simulate(model, end, {.samples = 11});
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? Run{std::move(*r), true} : Run{};
}

// Connects all the pins of a gas connection.
auto pipe_to(Model& m, const std::string& one, const std::string& two) -> void {
    m.connections.emplace_back(one, two);
    m.connections.emplace_back(one + "_h", two + "_h");
}

auto air() -> std::vector<GasSpecies> {
    return {gas_species("air").value_or(GasSpecies{})};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.thermofluid")
        .test("saturation line against IAPWS-IF97 verification values",
              [](TestContext& t) {
                  // IF97, tables 35 and 36.
                  for (const auto& [at, p] : {std::pair{300.0, 0.353658941e4},
                                              std::pair{500.0, 0.263889776e7},
                                              std::pair{600.0, 0.123443146e8}}) {
                      const auto got = water_saturation_pressure(at);
                      t.expect(got && close(*got, p, 1e-8), "pressure");
                  }
                  for (const auto& [at, temperature] : {std::pair{0.1e6, 372.755919},
                                                        std::pair{1e6, 453.035632},
                                                        std::pair{10e6, 584.149488}}) {
                      const auto got = water_saturation_temperature(at);
                      t.expect(got && close(*got, temperature, 1e-8), "temperature");
                  }
              })
        .test("saturated water and steam against steam tables",
              [](TestContext& t) {
                  const auto at = water_saturation(373.15);
                  t.expect(at && close(at->pressure, 101.418e3, 1e-4) &&
                               close(at->liquid_density, 958.35, 1e-4) &&
                               close(at->vapour_density, 0.5982, 3e-4) &&
                               close(at->liquid_enthalpy, 419.17e3, 3e-4) &&
                               close(at->vapour_enthalpy, 2675.6e3, 1e-4),
                           at ? std::format("{} {} {} {} {}", at->pressure, at->liquid_density,
                                            at->vapour_density, at->liquid_enthalpy,
                                            at->vapour_enthalpy)
                              : "none");
                  const auto hot = water_saturation(573.15);
                  t.expect(hot && close(hot->pressure, 8.5879e6, 1e-4) &&
                               close(hot->liquid_enthalpy, 1345.0e3, 2e-3) &&
                               close(hot->vapour_enthalpy, 2749.6e3, 2e-3),
                           hot ? std::format("{} {} {}", hot->pressure, hot->liquid_enthalpy,
                                             hot->vapour_enthalpy)
                               : "none");
                  t.expect(!water_saturation(700).has_value(), "range");
              })
        .test("moist air",
              [](TestContext& t) {
                  // 25 C, 50 %, one atmosphere: w = 0.00988, h = 50.3 kJ/kg, dew point 13.9 C,
                  // wet bulb 17.9 C (ASHRAE psychrometric chart).
                  const auto w = humidity_ratio(298.15, 101325, 0.5);
                  t.expect(w && close(*w, 0.00988, 2e-3), "ratio");
                  const double ratio = w.value_or(0.0);
                  const auto h = moist_air_enthalpy(298.15, ratio);
                  const auto dew = dew_point(101325, ratio);
                  const auto wet = wet_bulb(298.15, 101325, ratio);
                  const auto back = relative_humidity(298.15, 101325, ratio);
                  t.expect(h && close(*h, 50.3e3, 5e-3), "enthalpy");
                  t.expect(dew && std::abs(*dew - 273.15 - 13.86) < 0.05, "dew point");
                  t.expect(wet && std::abs(*wet - 273.15 - 17.9) < 0.1, "wet bulb");
                  t.expect(back && close(*back, 0.5, 1e-12), "back");
              })
        .test("heat exchanger effectiveness",
              [](TestContext& t) {
                  // Kays and London: counterflow with equal capacities is N / (1 + N).
                  const auto equal = heat_exchanger_effectiveness(3, 1, Arrangement::counterflow);
                  const auto near =
                      heat_exchanger_effectiveness(3, 1 - 1e-6, Arrangement::counterflow);
                  const auto parallel = heat_exchanger_effectiveness(50, 1, Arrangement::parallel);
                  const auto boil = heat_exchanger_effectiveness(1, 0, Arrangement::one_isothermal);
                  const auto shell = heat_exchanger_effectiveness(1, 1, Arrangement::shell_and_tube);
                  t.expect(equal && near && close(*equal, 0.75, 1e-12) && close(*near, 0.75, 1e-5),
                           "counterflow");
                  t.expect(parallel && close(*parallel, 0.5, 1e-12), "parallel");
                  t.expect(boil && close(*boil, 1 - std::exp(-1.0), 1e-12), "isothermal");
                  // 2 / (2 + sqrt 2 coth(sqrt 2 / 2))
                  t.expect(shell && close(*shell, 2 / (2 + std::sqrt(2.0) /
                                                               std::tanh(std::sqrt(0.5))),
                                          1e-12),
                           "shell and tube");
              })
        .test("charging a rigid adiabatic tank",
              [](TestContext& t) {
                  // First law: T2 = g Ts / (1 + (p1 / p2) (g Ts / T1 - 1)).
                  const auto gas = air();
                  const std::array<double, 1> y{1};
                  const double p1 = 1e5;
                  const double t1 = 300;
                  const double p2 = 5e5;
                  const double ts = 320;
                  Model m;
                  m.components = {
                      part(t, thermal_gas_reservoir("supply", gas, p2, ts, y)),
                      part(t, thermal_gas_restriction("valve", gas, 2e-6)),
                      part(t, thermal_gas_volume("tank", gas, 0.1, p1, t1, y))};
                  pipe_to(m, "supply.port", "valve.a");
                  pipe_to(m, "valve.b", "tank.port");
                  m.open = {"tank.wall"};
                  const auto r = run(t, m, 40);
                  const double g = heat_capacity_ratio(gas.front()).value_or(0);
                  const double want = g * ts / (1 + p1 / p2 * (g * ts / t1 - 1));
                  t.expect(close(r.last("tank.port_x"), p2, 1e-3),
                           std::format("p {}", r.last("tank.port_x")));
                  t.expect(close(r.last("tank.temperature"), want, 1e-3),
                           std::format("{} {}", r.last("tank.temperature"), want));
              })
        .test("discharging a tank is isentropic",
              [](TestContext& t) {
                  const auto gas = air();
                  const std::array<double, 1> y{1};
                  Model m;
                  m.components = {
                      part(t, thermal_gas_volume("tank", gas, 0.1, 8e5, 400, y)),
                      part(t, thermal_gas_restriction("valve", gas, 1e-6)),
                      part(t, thermal_gas_reservoir("out", gas, 1e5, 300, y))};
                  pipe_to(m, "tank.port", "valve.a");
                  pipe_to(m, "valve.b", "out.port");
                  m.open = {"tank.wall"};
                  const auto r = run(t, m, 1);
                  const double g = heat_capacity_ratio(gas.front()).value_or(0);
                  const double p = r.last("tank.port_x");
                  t.expect(p < 7e5 && p > 1.1e5, std::format("p {}", p));
                  t.expect(close(r.last("tank.temperature"), 400 * std::pow(p / 8e5, (g - 1) / g),
                                 1e-5),
                           std::format("T {}", r.last("tank.temperature")));
                  // Energy: what the tank lost went to the reservoir.
                  const auto& tr = r.trajectory;
                  t.expect(r.ok && std::abs(tr.stored.back() - tr.stored.front() -
                                            tr.supplied.back()) < 1e-6 * tr.stored.front(),
                           "energy");
              })
        .test("a gas mixture fills with the composition of its source",
              [](TestContext& t) {
                  const std::vector<GasSpecies> gas{
                      gas_species("nitrogen").value_or(GasSpecies{}),
                      gas_species("carbon_dioxide").value_or(GasSpecies{})};
                  const std::array<double, 2> source{0.3, 0.7};
                  const std::array<double, 2> start{1, 0};
                  Model m;
                  m.components = {
                      part(t, thermal_gas_reservoir("supply", gas, 9e5, 300, source)),
                      part(t, thermal_gas_restriction("valve", gas, 2e-6)),
                      part(t, thermal_gas_volume("tank", gas, 0.1, 1e5, 300, start))};
                  pipe_to(m, "supply.port", "valve.a");
                  m.connections.emplace_back("supply.port_y1", "valve.a_y1");
                  pipe_to(m, "valve.b", "tank.port");
                  m.connections.emplace_back("valve.b_y1", "tank.port_y1");
                  m.open = {"tank.wall"};
                  const auto r = run(t, m, 20);
                  // Each species: what came in added to what was there.
                  const double mass = r.last("tank.mass");
                  const double want = 0.7 * (mass - r.first("tank.mass")) / mass;
                  t.expect(want > 0.3 && close(r.last("tank.y1"), want, 1e-4),
                           std::format("y {} {}", r.last("tank.y1"), want));
                  const auto whole = gas_mixture(gas, source);
                  t.expect(whole && close(whole->cp, 0.3 * 1039 + 0.7 * 846, 1e-12) &&
                               close(1 / whole->molar_mass, 0.3 / 28.013e-3 + 0.7 / 44.01e-3,
                                     1e-12),
                           "mixture");
              })
        .test("boiling in a closed tank",
              [](TestContext& t) {
                  // Heated at constant power with the valves shut: the state is the saturated
                  // state of the same mass and volume and the added energy.
                  const double volume = 0.05;
                  const double power = 5000;
                  Model m;
                  m.components = {part(t, two_phase_tank("drum", volume, 373.15, 0.4)),
                                  heat_source("heater", Expr::real(power))};
                  m.connections = {{"heater.port", "drum.wall"}};
                  m.open = {"drum.steam", "drum.steam_h", "drum.water", "drum.water_h"};
                  const auto r = run(t, m, 600);
                  const double energy = r.first("drum.energy") + power * 600;
                  const auto want = two_phase_state(r.last("drum.mass"), energy, volume);
                  t.expect(want && close(r.last("drum.temperature"), want->temperature, 1e-6) &&
                               close(r.last("drum.pressure"), want->pressure, 1e-5) &&
                               close(r.last("drum.quality"), want->quality, 1e-5),
                           std::format("T {} p {}", r.last("drum.temperature"),
                                       r.last("drum.pressure")));
                  t.expect(want && want->temperature > 400, "it boiled up");
              })
        .test("letting steam out of a drum",
              [](TestContext& t) {
                  const auto sink = water_saturation(373.15);
                  Model m;
                  m.components = {
                      part(t, two_phase_tank("drum", 0.05, 423.15, 0.4)),
                      part(t, water_restriction("valve", 2e-8)),
                      part(t, water_reservoir("out", 101418, sink ? sink->vapour_enthalpy : 0))};
                  pipe_to(m, "drum.steam", "valve.a");
                  pipe_to(m, "valve.b", "out.port");
                  m.open = {"drum.water", "drum.water_h", "drum.wall"};
                  const auto r = run(t, m, 60);
                  const auto& tr = r.trajectory;
                  t.expect(r.last("drum.mass") < r.first("drum.mass") - 0.1 &&
                               r.last("drum.temperature") < 423.15 - 1,
                           std::format("m {} T {}", r.last("drum.mass"),
                                       r.last("drum.temperature")));
                  const auto want = two_phase_state(r.last("drum.mass"), r.last("drum.energy"),
                                                    0.05);
                  t.expect(want && close(r.last("drum.temperature"), want->temperature, 1e-6),
                           "saturated");
                  t.expect(r.ok && std::abs(tr.stored.back() - tr.stored.front() -
                                            tr.supplied.back()) <
                                       1e-6 * std::abs(tr.supplied.back()),
                           "energy");
              })
        .test("a counterflow exchanger between two streams",
              [](TestContext& t) {
                  // 0.2 kg/s at 360 K gives heat to 0.3 kg/s at 290 K, UA = 800 W/K.
                  const std::vector<GasSpecies> liquid{
                      {.name = "w", .molar_mass = 18e-3, .cp = 4180}};
                  const std::array<double, 1> y{1};
                  Model m;
                  m.components = {
                      part(t, heat_exchanger("hx", 4180, 4180, 800, Arrangement::counterflow,
                                             1e-5)),
                      part(t, thermal_gas_reservoir("in1", liquid, 1.2e5, 360, y)),
                      part(t, thermal_gas_reservoir("out1", liquid, 1e5, 300, y)),
                      part(t, thermal_gas_reservoir("in2", liquid, 1.3e5, 290, y)),
                      part(t, thermal_gas_reservoir("out2", liquid, 1e5, 300, y))};
                  pipe_to(m, "in1.port", "hx.a1");
                  pipe_to(m, "hx.b1", "out1.port");
                  pipe_to(m, "in2.port", "hx.a2");
                  pipe_to(m, "hx.b2", "out2.port");
                  const auto r = run(t, m, 1);
                  const auto e = heat_exchanger_effectiveness(800 / (0.2 * 4180), 2.0 / 3,
                                                              Arrangement::counterflow);
                  const double heat = e.value_or(0) * 0.2 * 4180 * 70;
                  t.expect(close(r.last("hx.a1_f"), 0.2, 1e-9), "flow");
                  t.expect(close(r.last("hx.heat"), heat, 1e-6),
                           std::format("{} {}", r.last("hx.heat"), heat));
                  t.expect(close(r.last("hx.outlet1"), 360 - heat / (0.2 * 4180), 1e-6), "outlet");
              })
        .run();
}
