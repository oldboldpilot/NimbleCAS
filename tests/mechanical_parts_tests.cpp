// Tests for nimblecas.mechanical_parts: small mechanisms with closed forms, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.mechanical_parts;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Time = std::function<double(double)>;

auto num(double v) -> Expr { return Expr::real(v); }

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
    t.expect(gap <= 1e-6 * (1.0 + std::abs(r->supplied.back()) + r->stored.front()), std::format("{}: energy off by {}", what, gap));
}

auto transmissions(TestContext& t) -> void {
    // 3 Nm on a pinion of radius 0.5 with a rack of 4 kg: the inertia 2 + 4 / 4 = 3 turns with 1 rad/s^2.
    const Model rack{.components = {torque("t", num(3)), inertia("j", 2), rack_and_pinion("k", 0.5), mass("m", 4)}, .connections = {{"t.flange", "j.flange"}, {"j.flange", "k.shaft"}, {"k.rack", "m.flange"}}};
    follows(t, rack, 2, "m.x", [](double x) { return 0.25 * x * x; }, 1e-8, "a rack");
    // 1 Nm through a gear of 2 with an efficiency of 0.8 onto an inertia of 4: 1.6 / 4 rad/s^2.
    const Model gear{.components = {torque("t", num(1)), lossy_gear("k", 2, 0.8, 1e-9), inertia("j", 4)}, .connections = {{"t.flange", "k.a"}, {"k.b", "j.flange"}}};
    follows(t, gear, 2, "j.v", [](double x) { return 0.4 * x; }, 1e-6, "a gear with a loss");
    // The ring held: the carrier turns with w(sun) / 4 and carries 4 times the torque: 2 / (1 + 16 / 16) on the sun.
    const Model planets{.components = {torque("t", num(2)), inertia("sun", 1), planetary_gear("k", 3), fixed_angle("held"), inertia("arm", 16)}, .connections = {{"t.flange", "sun.flange"}, {"sun.flange", "k.sun"}, {"k.ring", "held.flange"}, {"k.carrier", "arm.flange"}}};
    follows(t, planets, 2, "sun.v", [](double x) { return x; }, 1e-8, "a planetary gear, the sun");
    follows(t, planets, 2, "arm.v", [](double x) { return 0.25 * x; }, 1e-8, "and the carrier");
    // 6 Nm on the shaft of a differential of ratio 3 give 9 to each side: 9 / 1 and 9 / 3 rad/s^2.
    const Model wheels{.components = {torque("t", num(6)), differential_gear("k", 3), inertia("l", 1), inertia("r", 3)}, .connections = {{"t.flange", "k.shaft"}, {"k.left", "l.flange"}, {"k.right", "r.flange"}}};
    follows(t, wheels, 2, "l.v", [](double x) { return 9 * x; }, 1e-7, "a differential, the light side");
    follows(t, wheels, 2, "r.v", [](double x) { return 3 * x; }, 1e-7, "and the heavy one");
    // A belt between a held wheel and an inertia 0.5 on radius 2: a torsion spring 4 k = 32 with the frequency 8.
    const Model belt{.components = {fixed_angle("held", 0.1), belt_drive("k", 1, 2, 8, 0), inertia("j", 0.5)}, .connections = {{"held.flange", "k.a"}, {"k.b", "j.flange"}}};
    follows(t, belt, 1, "j.x", [](double x) { return 0.05 * (1 - std::cos(8 * x)); }, 1e-7, "a belt");
    // From the middle of a play of 0.4 with 1 rad/s: free for 0.2, then half a swing on the spring with the frequency 5.
    const Model play{.components = {fixed_angle("held"), shaft_play("k", 25, 0.4), inertia("j", 1, 0, 1)}, .connections = {{"held.flange", "k.a"}, {"k.b", "j.flange"}}};
    const double turn = std::numbers::pi / 5;
    follows(t, play, 1, "j.x", [&](double x) { return x < 0.2 ? x : x < 0.2 + turn ? 0.2 + 0.2 * std::sin(5 * (x - 0.2)) : 0.2 - (x - 0.2 - turn); }, 1e-6, "play in a shaft");
}

auto friction_and_stops(TestContext& t) -> void {
    // Dry friction 2 with a sharp smoothing stops an inertia of 1 from 3 rad/s: 3 t - t^2 until 1.5.
    const Model brake{.components = {inertia("j", 1, 0, 3), rotational_friction("f", 0, 2, 1e-4)}, .connections = {{"j.flange", "f.flange"}}};
    follows(t, brake, 1.4, "j.x", [](double x) { return 3 * x - x * x; }, 1e-3, "friction about an axis");
    // A clutch that carries 2 between inertias 1 and 2, turning with 3 and 0: they meet at 1 s with 1 rad/s.
    const Model coupling{.components = {inertia("a", 1, 0, 3), clutch("k", 1e-3), inertia("b", 2), source("press", num(2))}, .connections = {{"a.flange", "k.a"}, {"k.b", "b.flange"}, {"press.y", "k.u"}}};
    follows(t, coupling, 2, "b.v", [](double x) { return std::min(x, 1.0); }, 2e-3, "a clutch that slips and holds");
    // From 0 with 2 m/s to a stop at 1 without damping: half a swing with the frequency 10, then back with the same speed.
    const double swing = std::numbers::pi / 10;
    const Model stop{.components = {mass("m", 1, 0, 2), end_stop("s", -5, 1, 100, 0)}, .connections = {{"m.flange", "s.flange"}}};
    follows(t, stop, 1.2, "m.x", [&](double x) { return x < 0.5 ? 2 * x : x < 0.5 + swing ? 1 + 0.2 * std::sin(10 * (x - 0.5)) : 1 - 2 * (x - 0.5 - swing); }, 1e-6, "a stop");
    const Model turned{.components = {inertia("j", 1, 0, -2), rotary_end_stop("s", -1, 5, 100, 0)}, .connections = {{"j.flange", "s.flange"}}};
    follows(t, turned, 1.2, "j.x", [&](double x) { return x < 0.5 ? -2 * x : x < 0.5 + swing ? -1 - 0.2 * std::sin(10 * (x - 0.5)) : -1 + 2 * (x - 0.5 - swing); }, 1e-6, "a stop on the other side about an axis");
    // With damping 0.1 the stop takes energy, and does not pull at the end.
    const auto r = simulate({.components = {mass("m", 1, 0, 2), end_stop("s", -5, 1, 100, 0.1)}, .connections = {{"m.flange", "s.flange"}}}, 1.5, {.samples = 200});
    t.expect(r.has_value() && r->lost.back() > 0.05 && r->lost.back() < 2.0, "a stop that takes energy");
    if (r) {
        const auto force = series(*r, "s.flange_f").value_or(std::vector<double>{});
        t.expect(!force.empty() && std::ranges::min(force) > -1e-9 && std::ranges::max(force) > 10.0, "and only pushes");
    }
}

auto sensors(TestContext& t) -> void {
    const Expr push = num(6);
    const Model line{.components = {force("f", push), force_sensor("s"), mass("m", 3, 1), fixed_point("held", 0.5), motion_sensor("d")}, .connections = {{"f.flange", "s.a"}, {"s.b", "m.flange"}, {"held.flange", "d.a"}, {"m.flange", "d.b"}}};
    follows(t, line, 2, "s.f", [](double) { return 6.0; }, 1e-9, "a force");
    follows(t, line, 2, "d.x", [](double x) { return 0.5 + x * x; }, 1e-8, "a distance");
    follows(t, line, 2, "d.v", [](double x) { return 2 * x; }, 1e-8, "a speed");
    const Model turning{.components = {torque("f", push), torque_sensor("s"), inertia("m", 3), fixed_angle("held"), rotary_motion_sensor("d")}, .connections = {{"f.flange", "s.a"}, {"s.b", "m.flange"}, {"held.flange", "d.a"}, {"m.flange", "d.b"}}};
    follows(t, turning, 2, "s.f", [](double) { return 6.0; }, 1e-9, "a torque");
    follows(t, turning, 2, "d.v", [](double x) { return 2 * x; }, 1e-8, "an angular speed");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mechanical_parts")
        .test("transmissions", transmissions)
        .test("friction and stops", friction_and_stops)
        .test("sensors", sensors)
        .run();
}
