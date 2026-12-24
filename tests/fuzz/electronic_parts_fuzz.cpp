// Fuzz tests for nimblecas.electronic_parts (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. Parameters are drawn from it, and each circuit is compared with its closed form or its law.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.electronic_parts;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    std::mt19937_64 engine;
};
auto num(double v) -> Expr { return Expr::real(v); }
using Row = std::function<double(std::string_view)>;
// A check at each sample: the time and the values of the variables by name; the text says what is wrong.
using Check = std::function<Verdict(double t, const Row& at)>;

auto watched(const Model& m, double end, std::size_t samples, const Check& check) -> Verdict {
    const auto r = simulate(m, end, {.samples = samples});
    if (!r) {
        return r.error().message;
    }
    double scale = 1.0;
    for (std::size_t k = 0; k < r->times.size(); ++k) {
        const auto row = [&](std::string_view name) {
            const auto found = std::ranges::find(r->names, name);
            return found == r->names.end() ? std::numeric_limits<double>::quiet_NaN() : r->values[k].at(static_cast<std::size_t>(std::distance(r->names.begin(), found)));
        };
        if (const Verdict v = check(r->times[k], row)) {
            return std::format("{} at t = {}", *v, r->times[k]);
        }
        scale = std::max({scale, std::abs(r->supplied[k]), std::abs(r->lost[k]), std::abs(r->stored[k])});
        const double gap = r->stored[k] - r->stored.front() - r->supplied[k] + r->lost[k] + r->jumped[k];
        if (!(std::abs(gap) <= 1e-5 * scale)) {
            return std::format("energy off by {} of {}", gap, scale);
        }
    }
    return fuzz::pass();
}
auto same(double have, double want, double scale, std::string_view what) -> Verdict {
    return std::abs(have - want) <= 1e-5 * scale ? fuzz::pass() : Verdict{std::format("{}: {} instead of {}", what, have, want)};
}
auto first_of(std::initializer_list<Verdict> all) -> Verdict {
    const auto found = std::ranges::find_if(all, [](const Verdict& v) { return v.has_value(); });
    return found == all.end() ? fuzz::pass() : *found;
}

// A supply with a resistor to the pin a of the part, and the pin b on the ground.
auto fed(const Component& part, const Expr& volts, double ohms, const std::string& a, const std::string& b) -> Model {
    return {.components = {voltage_source("v", volts), resistor("r", ohms), part, ground("g")}, .connections = {{"v.p", "r.p"}, {"r.n", part.name + "." + a}, {part.name + "." + b, "v.n"}, {"g.p", "v.n"}}};
}

auto zener_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double is = std::pow(10.0, r.between(-12, -7));
    const double vt = r.between(0.02, 0.08);
    const double vz = r.between(2, 8);
    const double ohms = r.between(10, 1000);
    const double volts = r.between(2, 20);
    // From -volts to volts in one second.
    return watched(fed(zener_diode("z", is, vt, vz), num(volts).mul(num(-1).add(num(2).mul(time_symbol()))), ohms, "p", "n"), 1, 21, [&](double t, const Row& at) {
        const double v = at("z.v");
        const double i = at("z.i");
        const double want = is * std::expm1(v / vt) - is * (std::exp(-(v + vz) / vt) - std::exp(-vz / vt));
        return first_of({same(i, (volts * (2.0 * t - 1.0) - v) / ohms, volts / ohms, "the resistor"), same(i, want, volts / ohms, "the diode"), v > -vz - 40.0 * vt && v < 40.0 * vt ? fuzz::pass() : Verdict{"a voltage beyond both knees"}});
    });
}

auto bipolar_law(std::int64_t seed, bool npn) -> Verdict {
    Random r(seed);
    const TransistorData d{.saturation = std::pow(10.0, r.between(-15, -10)), .thermal = r.between(0.02, 0.04), .forward = r.between(20, 300), .reverse = r.between(0.5, 5)};
    const double supply = r.between(1, 15);
    const double sign = npn ? 1.0 : -1.0;
    const double load = r.between(100, 5000);
    const double drive = r.between(1e3, 1e5);
    const double base = r.between(0, 5);
    const Model m{.components = {voltage_source("vc", num(sign * supply)), voltage_source("vb", num(sign * base).mul(time_symbol())), resistor("rc", load), resistor("rb", drive), npn ? npn_transistor("q", d) : pnp_transistor("q", d), ground("g")},
                  .connections = {{"vc.p", "rc.p"}, {"rc.n", "q.c"}, {"vb.p", "rb.p"}, {"rb.n", "q.b"}, {"q.e", "g.p"}, {"vc.n", "g.p"}, {"vb.n", "g.p"}}};
    return watched(m, 1, 11, [&](double, const Row& at) {
        const double f = d.saturation * std::expm1(sign * (at("q.b_v") - at("q.e_v")) / d.thermal);
        const double b = d.saturation * std::expm1(sign * (at("q.b_v") - at("q.c_v")) / d.thermal);
        const double most = supply / load + base / drive;
        return first_of({same(sign * at("q.c_i"), f - b - b / d.reverse, most, "the collector"), same(sign * at("q.b_i"), f / d.forward + b / d.reverse, most, "the base"), same(at("q.c_i") + at("q.b_i") + at("q.e_i"), 0, most, "the sum"),
                         same(at("q.c_i"), (sign * supply - at("q.c_v")) / load, most, "the load")});
    });
}
auto npn_law(std::int64_t seed) -> Verdict { return bipolar_law(seed, true); }
auto pnp_law(std::int64_t seed) -> Verdict { return bipolar_law(seed, false); }

auto channel_law(std::int64_t seed, bool n) -> Verdict {
    Random r(seed);
    const double k = r.between(1e-3, 1);
    const double threshold = r.between(0.3, 3);
    const double modulation = r.below(2) == 0 ? 0.0 : r.between(0, 0.1);
    const double supply = r.between(-10, 10);
    const double load = r.between(1, 100);
    const double sign = n ? 1.0 : -1.0;
    const Model m{.components = {voltage_source("vd", num(sign * supply)), voltage_source("vg", num(sign * 8).mul(time_symbol())), resistor("rd", load), n ? nmos_transistor("m", k, threshold, modulation) : pmos_transistor("m", k, threshold, modulation), ground("g")},
                  .connections = {{"vd.p", "rd.p"}, {"rd.n", "m.d"}, {"vg.p", "m.g"}, {"m.s", "g.p"}, {"vd.n", "g.p"}, {"vg.n", "g.p"}}};
    return watched(m, 1, 17, [&](double t, const Row& at) {
        // The textbook's three cases, for the higher end as the drain.
        const double vd = sign * at("m.d_v");
        const double gate = 8.0 * t - std::min(vd, 0.0) - threshold;
        const double span = std::abs(vd);
        const double i = gate <= 0.0 ? 0.0 : (span < gate ? k * (gate - 0.5 * span) * span : 0.5 * k * gate * gate) * (1.0 + modulation * span);
        const double most = 10.0 / load + 1e-6;
        return first_of({same(sign * at("m.d_i"), std::copysign(i, vd), most, "the channel"), same(sign * at("m.d_i"), (supply - vd) / load, most, "the load"), same(at("m.g_i"), 0, most, "the gate")});
    });
}
auto nmos_law(std::int64_t seed) -> Verdict { return channel_law(seed, true); }
auto pmos_law(std::int64_t seed) -> Verdict { return channel_law(seed, false); }

auto switch_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double on = r.between(0.01, 1);
    const double off = r.between(100, 1e5);
    const double threshold = r.between(-0.9, 0.9);
    const double volts = r.between(1, 10);
    const double rate = r.between(1, 5);
    Model m = fed(controlled_switch("s", on, off, threshold), num(volts), 1.0, "p", "n");
    m.components.push_back(source("wave", Expr::apply("sin", {num(rate).mul(time_symbol())})));
    m.connections.push_back({"wave.y", "s.u"});
    return watched(m, 3, 47, [&](double t, const Row& at) {
        const double over = std::sin(rate * t) - threshold;
        return std::abs(over) < 1e-6 ? fuzz::pass() : same(at("s.i"), volts / (1.0 + (over > 0 ? on : off)), volts, "the current");
    });
}

// Fired at an angle in each positive half wave: the current is that of the resistor until the wave ends.
auto thyristor_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double volts = r.between(1, 300);
    const double ohms = r.between(1, 100);
    const double angle = r.between(0.2, 2.9);
    Model m = fed(thyristor("s", 0.0), num(volts).mul(Expr::apply("sin", {time_symbol()})), ohms, "p", "n");
    // sin(t - angle) is positive from the angle on, and stays so to the end of the half wave.
    m.components.push_back(source("gate", Expr::apply("sin", {time_symbol().add(num(-angle))})));
    m.connections.push_back({"gate.y", "s.u"});
    return watched(m, 12, 53, [&](double t, const Row& at) {
        const double phase = std::fmod(t, 2.0 * std::numbers::pi);
        const double wave = volts * std::sin(phase) / ohms;
        const bool near = std::abs(phase - angle) < 1e-6;
        return near ? fuzz::pass() : same(at("s.i"), phase > angle && phase < std::numbers::pi ? wave : 0.0, volts / ohms, "the current");
    });
}

// Pulses into a bridge: the mean over the whole periods is the duty times the supply.
auto pulse_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double period = r.between(0.05, 0.5);
    const double duty = r.between(0.02, 0.98);
    const double volts = r.between(-20, 20);
    const double ohms = r.between(1, 50);
    const double periods = static_cast<double>(1 + r.below(12));
    const Model m{.components = {source("duty", num(duty)), pulse_width("w", period), half_bridge("h"), voltage_source("v", num(volts)), resistor("r", ohms), voltage_sensor("seen"), integrator("area"), ground("g")},
                  .connections = {{"duty.y", "w.u"}, {"w.y", "h.u"}, {"v.p", "h.p"}, {"v.n", "h.n"}, {"h.out", "r.p"}, {"r.n", "h.n"}, {"g.p", "v.n"}, {"seen.p", "r.p"}, {"seen.n", "r.n"}, {"seen.y", "area.u"}}};
    return watched(m, periods * period, static_cast<std::size_t>(periods) + 1, [&](double t, const Row& at) {
        return first_of({same(at("area.y"), duty * volts * t, 1.0 + std::abs(volts), "the integral"), same(at("h.out_v"), at("w.y") * volts, 1.0 + std::abs(volts), "the bridge")});
    });
}

auto fuse_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double volts = r.between(1, 100);
    const double ohms = r.between(0.1, 2);
    const double inside = r.between(0.01, 1);
    const double melting = r.between(0.1, 1000);
    const double current = volts / (ohms + inside);
    const double melts = melting / (current * current);
    return watched(fed(fuse("f", inside, melting), num(volts), ohms, "p", "n"), 2.0 * melts, 24, [&](double t, const Row& at) { return same(at("f.i"), t < melts ? current : 0.0, current, "the current"); });
}

// Two coils with resistors on both sides: r1 i1 + l1 i1' + m i2' = v and r2 i2 + m i1' + l2 i2' = 0, checked by the flux: the integral
// of the first over the whole time ends with i1 = v / r1 and i2 = 0.
auto coils_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double l1 = r.between(0.1, 3);
    const double l2 = r.between(0.1, 3);
    const double m = r.between(-0.95, 0.95) * std::sqrt(l1 * l2);
    const double r1 = r.between(0.5, 5);
    const double r2 = r.between(0.5, 5);
    const double volts = r.between(-10, 10);
    const double a = r.between(-2, 2);
    const double b = r.between(-2, 2);
    Model c = fed(coupled_inductors("k", l1, l2, m, a, b), num(volts), r1, "p1", "n1");
    c.components.push_back(resistor("load", r2));
    c.connections.push_back({"k.p2", "load.p"});
    c.connections.push_back({"load.n", "k.n2"});
    c.connections.push_back({"k.n2", "g.p"});
    // Eigenvalues of the 2 by 2 system: the closed form by its two exponentials.
    const double det = l1 * l2 - m * m;
    const double p = (r1 * l2 + r2 * l1) / det;
    const double q = r1 * r2 / det;
    const double root = std::sqrt(p * p - 4.0 * q);
    const double fast = -0.5 * (p + root);
    const double slow = q / fast;
    const double final = volts / r1;
    const double slope = (l2 * (volts - r1 * a) + m * r2 * b) / det;
    const double one = (slope - slow * (a - final)) / (fast - slow);
    return watched(c, 3.0 / -slow, 19, [&](double t, const Row& at) { return same(at("k.i1"), final + one * std::exp(fast * t) + (a - final - one) * std::exp(slow * t), 5.0 + std::abs(final) + std::abs(one), "the first current"); });
}

// The wiper loaded by a resistor: Thevenin's source u v behind u (1 - u) R.
auto divider_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double volts = r.between(-10, 10);
    const double whole = r.between(10, 1e4);
    const double load = r.between(10, 1e4);
    const Model m{.components = {voltage_source("v", num(volts)), potentiometer("k", whole), source("place", time_symbol()), resistor("r", load), current_sensor("a"), ground("g")},
                  .connections = {{"v.p", "k.a"}, {"v.n", "k.b"}, {"g.p", "v.n"}, {"place.y", "k.u"}, {"k.w", "a.p"}, {"a.n", "r.p"}, {"r.n", "g.p"}}};
    return watched(m, 1, 13, [&](double t, const Row& at) { return same(at("a.y"), (1.0 - t) * volts / (load + t * (1.0 - t) * whole), std::abs(volts) / load + 1e-9, "the current"); });
}

auto battery_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const BatteryData d{.capacity = r.between(5, 5000), .empty = r.between(1, 12), .slope = r.between(0.1, 3), .resistance = r.between(0.01, 1), .charge = r.between(0.2, 1)};
    const double volts = r.between(0, 16);
    const double ohms = r.between(0.1, 10);
    const double rate = d.slope / (d.capacity * (ohms + d.resistance));
    const double rest = (volts - d.empty) / d.slope;
    return watched(fed(battery("b", d), num(volts), ohms, "p", "n"), 1.0 / rate, 15, [&](double t, const Row& at) { return same(at("b.charge"), rest + (d.charge - rest) * std::exp(-rate * t), 1.0 + std::abs(rest), "the charge"); });
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.electronic_parts", 40)
        .function("zener_diode", zener_law, seed)
        .function("npn_transistor", npn_law, seed)
        .function("pnp_transistor", pnp_law, seed)
        .function("nmos_transistor", nmos_law, seed)
        .function("pmos_transistor", pmos_law, seed)
        .function("controlled_switch", switch_law, seed)
        .function("thyristor", thyristor_law, seed)
        .function("half_bridge", pulse_law, seed)
        .function("pulse_width", pulse_law, seed)
        .function("fuse", fuse_law, seed)
        .function("coupled_inductors", coils_law, seed)
        .function("potentiometer", divider_law, seed)
        .function("battery", battery_law, seed)
        .function("current_sensor", divider_law, seed)
        .run();
}
