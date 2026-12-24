// Tests for nimblecas.electronic_parts: small circuits with closed forms, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.electronic_parts;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Links = std::vector<std::pair<std::string, std::string>>;
using Time = std::function<double(double)>;

auto num(double v) -> Expr { return Expr::real(v); }
auto wave(const std::string& f, double rate) -> Expr { return Expr::apply(f, {num(rate).mul(time_symbol())}); }

// Whether the variable follows the function to `tolerance`, and the energy balances.
auto follows(TestContext& t, const Model& m, double end, const std::string& name, const Time& want, double tolerance, std::string_view what) -> void {
    const auto r = simulate(m, end, {.samples = 38});
    if (!r) {
        t.expect(false, std::format("{}: {}", what, r.error().message));
        return;
    }
    const auto values = series(*r, name).value_or(std::vector<double>(r->times.size(), std::numeric_limits<double>::quiet_NaN()));
    double miss = 0.0;
    double gap = 0.0;
    for (std::size_t k = 0; k < r->times.size(); ++k) {
        const double off = std::abs(values[k] - want(r->times[k]));
        miss = off <= miss ? miss : off;
        gap = std::max(gap, std::abs(r->stored[k] - r->stored.front() - r->supplied[k] + r->lost[k] + r->jumped[k]));
    }
    t.expect(miss <= tolerance, std::format("{}: off by {}", what, miss));
    t.expect(gap <= 1e-6 * (1.0 + std::abs(r->supplied.back())), std::format("{}: energy off by {}", what, gap));
}
auto constant(double v) -> Time {
    return [v](double) { return v; };
}
// The part with sources between its pins and the ground.
auto held(const Component& part, const std::vector<std::pair<std::string, double>>& volts, const std::string& grounded) -> Model {
    Model m{.components = {part, ground("g")}, .connections = {{"g.p", part.name + "." + grounded}}};
    for (const auto& [pin, v] : volts) {
        m.components.push_back(voltage_source("v" + pin, num(v)));
        m.connections.push_back({"v" + pin + ".p", part.name + "." + pin});
        m.connections.push_back({"v" + pin + ".n", "g.p"});
    }
    return m;
}

auto semiconductors(TestContext& t) -> void {
    const auto zener = zener_diode("z", 1e-9, 0.05, 5.0);
    follows(t, held(zener, {{"p", 0.5}}, "n"), 1, "z.i", constant(1e-9 * std::expm1(10.0)), 1e-12, "forward");
    follows(t, held(zener, {{"p", -5.5}}, "n"), 1, "z.i", constant(-1e-9 * std::exp(10.0) - 1e-9), 1e-12, "breakdown");
    follows(t, held(zener, {{"p", -2.0}}, "n"), 1, "z.i", constant(-1e-9), 1e-12, "between the two");
    // vbe = 0.6 and vbc = -4.4: the base-collector diode is shut, and its current is -Is.
    const TransistorData d{.saturation = 1e-12, .thermal = 0.025, .forward = 50, .reverse = 2};
    const double f = 1e-12 * std::expm1(24.0);
    follows(t, held(npn_transistor("q", d), {{"b", 0.6}, {"c", 5.0}}, "e"), 1, "q.c_i", constant(f + 1.5e-12), 1e-9, "the collector of an npn");
    follows(t, held(npn_transistor("q", d), {{"b", 0.6}, {"c", 5.0}}, "e"), 1, "q.b_i", constant(f / 50 - 0.5e-12), 1e-10, "its base");
    follows(t, held(pnp_transistor("q", d), {{"b", -0.6}, {"c", -5.0}}, "e"), 1, "q.c_i", constant(-f - 1.5e-12), 1e-9, "a pnp turns the signs");
    // vgs = 3 over the threshold 1 with k = 2: below vds = 2 the current is k ((vgs - 1) vds - vds^2 / 2), above it k/2 (vgs - 1)^2.
    follows(t, held(nmos_transistor("m", 2, 1), {{"g", 3.0}, {"d", 1.0}}, "s"), 1, "m.d_i", constant(3), 1e-9, "an nmos like a resistor");
    follows(t, held(nmos_transistor("m", 2, 1, 0.1), {{"g", 3.0}, {"d", 5.0}}, "s"), 1, "m.d_i", constant(6), 1e-9, "and saturated, 1.5 times 4");
    follows(t, held(nmos_transistor("m", 2, 1), {{"g", 0.9}, {"d", 5.0}}, "s"), 1, "m.d_i", constant(0), 1e-12, "and shut");
    follows(t, held(nmos_transistor("m", 2, 1), {{"g", 2.0}, {"d", -1.0}}, "s"), 1, "m.d_i", constant(-3), 1e-9, "backwards the drain is the source");
    follows(t, held(pmos_transistor("m", 2, 1), {{"g", -3.0}, {"d", -1.0}}, "s"), 1, "m.d_i", constant(-3), 1e-9, "a pmos");
}

auto switches(TestContext& t) -> void {
    // 1 V through 1 ohm and the switch, whose input is the time: 1000 ohm until 0.4, then 1 ohm.
    const Model lamp{.components = {voltage_source("v", num(1)), resistor("r", 1), controlled_switch("s", 1, 999, 0.4), source("clock", time_symbol()), ground("g")},
                     .connections = {{"v.p", "r.p"}, {"r.n", "s.p"}, {"s.n", "v.n"}, {"g.p", "v.n"}, {"clock.y", "s.u"}}};
    follows(t, lamp, 1, "s.i", [](double x) { return x < 0.4 ? 1e-3 : 0.5; }, 1e-9, "a controlled switch");
    // sin t through 2 ohm, fired by a gate above 0.6 from t = 0.6 on, each time until pi: then not before the voltage is positive again.
    const Model rectifier{.components = {voltage_source("v", wave("sin", 1)), resistor("r", 2), thyristor("s", 0.6), source("clock", time_symbol()), ground("g")},
                          .connections = {{"v.p", "r.p"}, {"r.n", "s.p"}, {"s.n", "v.n"}, {"g.p", "v.n"}, {"clock.y", "s.u"}}};
    follows(t, rectifier, 9, "s.i", [](double x) { return x < 0.6 ? 0.0 : std::max(0.0, 0.5 * std::sin(x)); }, 1e-7, "a thyristor");
    // 10 A through 1 ohm melt 50 A^2 s in half a second.
    follows(t, {.components = {voltage_source("v", num(10)), fuse("f", 1, 50), ground("g")}, .connections = {{"v.p", "f.p"}, {"f.n", "v.n"}, {"g.p", "v.n"}}}, 1, "f.i", [](double x) { return x < 0.5 ? 10.0 : 0.0; }, 1e-7, "a fuse");
}

auto pulses(TestContext& t) -> void {
    // Pulses of 0.3 of a period of 0.1, switched between 12 V and 0: their integral after whole periods is 0.3 12 t. The
    // samples of `follows` are 1/37 apart, so whole periods are looked at alone.
    const Model m{.components = {source("duty", num(0.3)), pulse_width("w", 0.1), half_bridge("h"), voltage_source("v", num(12)), resistor("r", 4), voltage_sensor("seen"), integrator("area"), ground("g")},
                  .connections = {{"duty.y", "w.u"}, {"w.y", "h.u"}, {"v.p", "h.p"}, {"v.n", "h.n"}, {"h.out", "r.p"}, {"r.n", "h.n"}, {"g.p", "v.n"}, {"seen.p", "r.p"}, {"seen.n", "r.n"}, {"seen.y", "area.u"}}};
    follows(t, m, 3.7, "area.y", [](double x) { return 3.6 * x; }, 1e-7, "pulses at the ends of their periods");
    follows(t, m, 3.7 * 37 / 370 * 1.03, "seen.y", [](double x) { return std::fmod(x, 0.1) < 0.03 ? 12.0 : 0.0; }, 1e-9, "within a period");
}

auto coils(TestContext& t) -> void {
    // 6 V on the first coil, the second one shorted: i2 = -m/l2 i1, and v1 = (l1 - m^2 / l2) i1'.
    const Model shorted{.components = {voltage_source("v", num(6)), coupled_inductors("k", 2, 0.5, 0.8), ground("g")},
                        .connections = {{"v.p", "k.p1"}, {"k.n1", "v.n"}, {"g.p", "v.n"}, {"k.p2", "g.p"}, {"k.n2", "g.p"}}};
    follows(t, shorted, 2, "k.i1", [](double x) { return 6.0 * x / 0.72; }, 1e-7, "the first coil");
    follows(t, shorted, 2, "k.i2", [](double x) { return -1.6 * 6.0 * x / 0.72; }, 1e-7, "the second coil");
}

auto others(TestContext& t) -> void {
    // The wiper goes from b to a in one second, with nothing drawn from it.
    const Model divider{.components = {voltage_source("v", num(10)), potentiometer("k", 100), source("place", num(1).add(num(-1).mul(time_symbol()))), voltage_sensor("seen"), ground("g")},
                        .connections = {{"v.p", "k.a"}, {"v.n", "k.b"}, {"g.p", "v.n"}, {"place.y", "k.u"}, {"seen.p", "k.w"}, {"seen.n", "k.b"}}};
    follows(t, divider, 1, "seen.y", [](double x) { return 10.0 * x; }, 1e-9, "a potentiometer");
    // Q c' = -(V0 + s c) / (R + r): the voltage without current decays with s / (Q (R + r)).
    const Model drained{.components = {battery("b", {.capacity = 20, .empty = 3, .slope = 2, .resistance = 0.5, .charge = 0.8}), current_sensor("a"), resistor("r", 1.5), ground("g")},
                        .connections = {{"b.p", "a.p"}, {"a.n", "r.p"}, {"r.n", "b.n"}, {"g.p", "b.n"}}};
    const auto open = [](double x) { return 4.6 * std::exp(-x / 20.0); };
    follows(t, drained, 5, "b.charge", [&](double x) { return 0.5 * (open(x) - 3.0); }, 1e-7, "the charge of a battery");
    follows(t, drained, 5, "a.y", [&](double x) { return 0.5 * open(x); }, 1e-7, "the current as a signal");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.electronic_parts")
        .test("semiconductors", semiconductors)
        .test("switches", switches)
        .test("pulses", pulses)
        .test("coupled coils", coils)
        .test("the other parts", others)
        .run();
}
