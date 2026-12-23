// Fuzz laws for nimblecas.thermofluid: identities between the properties, and conservation in
// small networks.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.thermofluid;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

auto judged(bool held, std::string_view what) -> Verdict {
    return held ? fuzz::pass() : Verdict{std::string(what)};
}

auto close(double a, double b, double relative) -> bool {
    return std::abs(a - b) <= relative * std::max(std::abs(b), 1e-12);
}

auto pipe_to(Model& m, const std::string& one, const std::string& two) -> void {
    m.connections.emplace_back(one, two);
    m.connections.emplace_back(one + "_h", two + "_h");
}

auto saturation_pressure_law(double t) -> Verdict {
    const auto p = water_saturation_pressure(t);
    const bool inside = t >= 273.15 && t <= 647.096;
    if (!p) {
        return judged(!inside, "refused inside the range");
    }
    // The other formulation of the same line.
    const auto other = water_saturation(std::max(t, 273.16));
    return judged(inside && other && (t < 273.16 || close(other->pressure, *p, 5e-4)),
                  "the two saturation lines disagree");
}

auto saturation_temperature_law(double t) -> Verdict {
    const auto back = water_saturation_pressure(t).and_then(water_saturation_temperature);
    return judged(!back ? t < 273.16 || t > 647.09 : close(*back, t, 1e-9), "not an inverse");
}

// Clapeyron: h'' - h' = T (v'' - v') dp/dT.
auto clapeyron_law(double t) -> Verdict {
    const auto at = water_saturation(t);
    const auto up = water_saturation(t + 1e-4);
    const auto down = water_saturation(t - 1e-4);
    if (!at || !up || !down) {
        return Verdict{"refused"};
    }
    const double slope = (up->pressure - down->pressure) / 2e-4;
    const double want = t * (1 / at->vapour_density - 1 / at->liquid_density) * slope;
    return judged(close(at->vapour_enthalpy - at->liquid_enthalpy, want, 3e-3) &&
                      at->liquid_density > at->vapour_density,
                  "Clapeyron");
}

auto two_phase_law(double t, double quality) -> Verdict {
    const auto line = water_saturation(t);
    if (!line) {
        return Verdict{"refused"};
    }
    const double vl = 1 / line->liquid_density;
    const double vv = 1 / line->vapour_density;
    const double v = vl + quality * (vv - vl);
    const double u = line->liquid_enthalpy - line->pressure * vl +
                     quality * (line->vapour_enthalpy - line->liquid_enthalpy -
                                line->pressure * (vv - vl));
    const auto found = two_phase_state(2.0, 2.0 * u, 2.0 * v);
    return judged(found && close(found->temperature, t, 1e-8) &&
                      std::abs(found->quality - quality) < 1e-7 &&
                      close(found->pressure, line->pressure, 1e-7),
                  "state not recovered");
}

auto moist_law(double t, double rh, double p) -> Verdict {
    const auto w = humidity_ratio(t, p, rh);
    if (!w) {
        const auto full = water_saturation_pressure(t);
        return judged(!full || rh * *full >= p, "refused a possible state");
    }
    const auto back = relative_humidity(t, p, *w);
    const auto h = moist_air_enthalpy(t, *w);
    const auto dry = moist_air_enthalpy(t, 0.0);
    bool held = back && std::abs(*back - rh) < 1e-10 && h && dry && *h >= *dry;
    const auto dew = dew_point(p, *w);
    if (dew) {
        held = held && *dew <= t + 1e-6;
        const auto wet = wet_bulb(t, p, *w);
        // Below freezing has no wet bulb here.
        held = held && (wet ? *wet <= t + 1e-6 && *wet >= *dew - 1e-6 : *dew < 290);
    }
    return judged(held, "moist air");
}

auto exchanger_formula_law(double ntu, double ratio) -> Verdict {
    const auto of = [&](double n, Arrangement a) {
        return heat_exchanger_effectiveness(n, ratio, a).value_or(-1);
    };
    const double counter = of(ntu, Arrangement::counterflow);
    const double parallel = of(ntu, Arrangement::parallel);
    const double shell = of(ntu, Arrangement::shell_and_tube);
    const double boiling = of(ntu, Arrangement::one_isothermal);
    const double slack = 1e-6;
    return judged(parallel >= 0 && shell >= parallel - slack && counter >= shell - slack &&
                      counter <= boiling + slack && boiling <= 1 &&
                      of(ntu + 0.5, Arrangement::counterflow) >= counter - slack,
                  "ordering");
}

auto mixture_law(double fraction) -> Verdict {
    const auto a = gas_species("helium");
    const auto b = gas_species("argon");
    if (!a || !b) {
        return Verdict{"no species"};
    }
    const std::array<GasSpecies, 2> both{*a, *b};
    const std::array<double, 2> y{fraction, 1 - fraction};
    const auto mix = gas_mixture(both, y);
    if (!mix) {
        return Verdict{"refused"};
    }
    const auto r = gas_constant_of(*mix);
    const auto ra = gas_constant_of(*a);
    const auto rb = gas_constant_of(*b);
    const auto g = heat_capacity_ratio(*mix);
    // The gas constant adds by mass; two monatomic gases stay monatomic.
    return judged(r && ra && rb && g && close(*r, fraction * *ra + (1 - fraction) * *rb, 1e-12) &&
                      std::abs(*g - 1.667) < 2e-2,
                  "mixture");
}

// From one reservoir through a volume to another: in the end the volume holds the gas of the
// source, and energy balances all the way.
auto gas_network_law(double pressure, double temperature, double fraction) -> Verdict {
    const std::array<GasSpecies, 2> gas{gas_species("nitrogen").value_or(GasSpecies{}),
                                        gas_species("methane").value_or(GasSpecies{})};
    const std::array<double, 2> source{1 - fraction, fraction};
    const std::array<double, 2> pure{1, 0};
    const auto supply = thermal_gas_reservoir("in", gas, pressure, temperature, source);
    const auto first = thermal_gas_restriction("v1", gas, 2e-6);
    const auto tank = thermal_gas_volume("tank", gas, 0.01, 1e5, 300, pure);
    const auto second = thermal_gas_restriction("v2", gas, 2e-6);
    const auto out = thermal_gas_reservoir("out", gas, 1e5, 300, pure);
    if (!supply || !first || !tank || !second || !out) {
        return Verdict{"a component was refused"};
    }
    Model m;
    m.components = {*supply, *first, *tank, *second, *out};
    pipe_to(m, "in.port", "v1.a");
    pipe_to(m, "v1.b", "tank.port");
    pipe_to(m, "tank.port", "v2.a");
    pipe_to(m, "v2.b", "out.port");
    m.connections.insert(m.connections.end(), {{"in.port_y1", "v1.a_y1"},
                                               {"v1.b_y1", "tank.port_y1"},
                                               {"tank.port_y1", "v2.a_y1"},
                                               {"v2.b_y1", "out.port_y1"}});
    m.open = {"tank.wall"};
    const auto r = simulate(m, 60, {.relative = 1e-7, .absolute = 1e-9, .samples = 3});
    if (!r) {
        return Verdict{r.error().message};
    }
    const auto t = series(*r, "tank.temperature");
    const auto y = series(*r, "tank.y1");
    const auto p = series(*r, "tank.port_x");
    const double balance = r->stored.back() - r->stored.front() - r->supplied.back();
    return judged(t && y && p && close(t->back(), temperature, 2e-3) &&
                      std::abs(y->back() - fraction) < 2e-3 &&
                      close(p->back(), 0.5 * (pressure + 1e5), 2e-2) &&
                      std::abs(balance) < 1e-4 * std::abs(r->stored.front()),
                  "steady state or energy");
}

// Water let into a drum of steam and water from a reservoir: the drum stays saturated and the
// energy that enters is stored.
auto drum_law(double temperature, double fraction, double extra) -> Verdict {
    const auto start = water_saturation(temperature);
    if (!start) {
        return Verdict{"refused"};
    }
    const auto drum = two_phase_tank("drum", 0.1, temperature, fraction);
    const auto valve = water_restriction("valve", 1e-8);
    const auto feed = water_reservoir("feed", start->pressure + extra, start->liquid_enthalpy);
    if (!drum || !valve || !feed) {
        return Verdict{"a component was refused"};
    }
    Model m;
    m.components = {*drum, *valve, *feed};
    pipe_to(m, "feed.port", "valve.a");
    pipe_to(m, "valve.b", "drum.water");
    m.open = {"drum.steam", "drum.steam_h", "drum.wall"};
    const auto r = simulate(m, 5, {.relative = 1e-7, .absolute = 1e-9, .samples = 3});
    if (!r) {
        return Verdict{r.error().message};
    }
    const auto mass = series(*r, "drum.mass");
    const auto energy = series(*r, "drum.energy");
    const auto t = series(*r, "drum.temperature");
    if (!mass || !energy || !t) {
        return Verdict{"no series"};
    }
    const auto same = two_phase_state(mass->back(), energy->back(), 0.1);
    const double balance = r->stored.back() - r->stored.front() - r->supplied.back();
    return judged(mass->back() > mass->front() && same &&
                      close(same->temperature, t->back(), 1e-6) &&
                      std::abs(balance) < 1e-5 * std::abs(r->supplied.back()) + 1e-3,
                  "drum");
}

// The exchanger agrees with the effectiveness for its flows.
auto stream_law(std::int64_t kind, double first, double second, double ua) -> Verdict {
    const auto arrangement = static_cast<Arrangement>(kind);
    const std::array<GasSpecies, 1> gas{
        GasSpecies{.name = "w", .molar_mass = 18e-3, .cp = 4000}};
    const std::array<double, 1> y{1};
    const auto hx = heat_exchanger("hx", 4000, 4000, ua, arrangement, 1e-5);
    const auto in1 = thermal_gas_reservoir("in1", gas, 1e5 + first * 1e5, 360, y);
    const auto out1 = thermal_gas_reservoir("out1", gas, 1e5, 300, y);
    const auto in2 = thermal_gas_reservoir("in2", gas, 1e5 + second * 1e5, 290, y);
    const auto out2 = thermal_gas_reservoir("out2", gas, 1e5, 300, y);
    if (!hx || !in1 || !out1 || !in2 || !out2) {
        return Verdict{"a component was refused"};
    }
    Model m;
    m.components = {*hx, *in1, *out1, *in2, *out2};
    pipe_to(m, "in1.port", "hx.a1");
    pipe_to(m, "hx.b1", "out1.port");
    pipe_to(m, "in2.port", "hx.a2");
    pipe_to(m, "hx.b2", "out2.port");
    const auto r = simulate(m, 1, {.samples = 2});
    if (!r) {
        return Verdict{r.error().message};
    }
    const double low = 4000 * std::min(first, second);
    const auto e = heat_exchanger_effectiveness(ua / low, std::min(first, second) /
                                                              std::max(first, second),
                                                arrangement);
    const auto heat = series(*r, "hx.heat");
    return judged(e && heat && close(heat->back(), *e * low * 70, 1e-5), "heat");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("nimblecas.thermofluid", 100)
        .function("water_saturation_pressure", saturation_pressure_law, reals(200, 700))
        .function("water_saturation_temperature", saturation_temperature_law, reals(273.16, 647))
        .function("water_saturation", clapeyron_law, reals(274, 640))
        .function("two_phase_state", two_phase_law, reals(274, 620), reals(0, 1))
        .function("humidity_ratio", moist_law, reals(274, 360), reals(0, 1), reals(5e4, 2e5))
        .function("relative_humidity", moist_law, reals(274, 330), reals(0, 1), reals(8e4, 1.2e5))
        .function("moist_air_enthalpy", moist_law, reals(274, 360), reals(0, 1), reals(5e4, 2e5))
        .function("dew_point", moist_law, reals(285, 330), reals(0.3, 1), reals(8e4, 1.2e5))
        .function("wet_bulb", moist_law, reals(285, 360), reals(0, 1), reals(5e4, 2e5))
        .function("heat_exchanger_effectiveness", exchanger_formula_law, reals(0, 8), reals(0, 1))
        .function("gas_species", mixture_law, reals(0, 1))
        .function("gas_mixture", mixture_law, reals(0, 1))
        .function("gas_constant_of", mixture_law, reals(0, 1))
        .function("heat_capacity_ratio", mixture_law, reals(0, 1))
        .function("thermal_gas_volume", gas_network_law, reals(2e5, 9e5), reals(250, 500),
                  reals(0, 1))
        .function("thermal_gas_restriction", gas_network_law, reals(1.2e5, 3e5), reals(280, 320),
                  reals(0, 1))
        .function("thermal_gas_reservoir", gas_network_law, reals(2e5, 5e5), reals(200, 700),
                  reals(0, 1))
        .function("two_phase_tank", drum_law, reals(300, 550), reals(0.2, 0.7), reals(1e3, 2e5))
        .function("water_restriction", drum_law, reals(320, 450), reals(0.3, 0.6), reals(1e3, 5e4))
        .function("water_reservoir", drum_law, reals(330, 500), reals(0.2, 0.5), reals(1e4, 1e5))
        .function("heat_exchanger", stream_law, integers(0, 3), reals(0.05, 1), reals(0.05, 1),
                  reals(10, 5000))
        .run();
}
