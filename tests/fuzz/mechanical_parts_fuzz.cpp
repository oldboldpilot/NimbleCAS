// Fuzz tests for nimblecas.mechanical_parts (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. Parameters are drawn from it, and each mechanism is compared with its closed form or its law.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.mechanical_parts;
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

auto watched(const Model& m, double end, const Check& check) -> Verdict {
    const auto r = simulate(m, end, {.samples = 24});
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
        // The simulation bounds the error of each step by 1e-8, and some of these run through many.
        if (!(std::abs(gap) <= 1e-4 * scale)) {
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

auto rack_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double push = r.between(-10, 10);
    const double j = r.between(0.1, 5);
    const double m = r.between(0.1, 5);
    const double radius = r.between(0.1, 2);
    const double rate = push / (j + m * radius * radius);
    return watched({.components = {torque("t", num(push)), inertia("j", j), rack_and_pinion("k", radius), mass("m", m)}, .connections = {{"t.flange", "j.flange"}, {"j.flange", "k.shaft"}, {"k.rack", "m.flange"}}}, 2,
                   [&](double t, const Row& at) { return same(at("m.x"), 0.5 * radius * rate * t * t, 1 + std::abs(rate), "the rack"); });
}

// Driven from either side: the inertia behind the gear gets the torque times the ratio and the efficiency.
auto gear_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double push = r.between(0.5, 10) * (r.below(2) == 0 ? 1.0 : -1.0);
    const double j = r.between(0.1, 5);
    const double ratio = r.between(0.3, 5);
    const double share = r.between(0.4, 1);
    const bool forward = r.below(2) == 0;
    const std::string in = forward ? "k.a" : "k.b";
    const std::string out = forward ? "k.b" : "k.a";
    const double rate = push * (forward ? ratio : 1.0 / ratio) * share / j;
    return watched({.components = {torque("t", num(push)), lossy_gear("k", ratio, share, 1e-8), inertia("j", j)}, .connections = {{"t.flange", in}, {out, "j.flange"}}}, 1.5,
                   [&](double t, const Row& at) { return same(at("j.v"), rate * t, 1 + 10 * std::abs(rate), "the driven side"); });
}

// Three inertias on a planetary gear, each with its torque: the accelerations by Lagrange's multiplier for w_s + k w_r = (1 + k) w_c.
auto planets_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double k = r.between(0.5, 5);
    const std::array<double, 3> way{1.0, -(1.0 + k), k};
    const std::array<std::string, 3> pins{"sun", "carrier", "ring"};
    Model m{.components = {planetary_gear("k", k)}};
    std::array<double, 3> j{};
    std::array<double, 3> push{};
    double top = 0.0;
    double under = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        j[i] = r.between(0.2, 4);
        push[i] = r.between(-5, 5);
        top += way[i] * push[i] / j[i];
        under += way[i] * way[i] / j[i];
        const std::string own = std::format("j{}", i);
        m.components.push_back(inertia(own, j[i]));
        m.components.push_back(torque("t" + own, num(push[i])));
        m.connections.push_back({own + ".flange", "k." + pins[i]});
        m.connections.push_back({own + ".flange", "t" + own + ".flange"});
    }
    return watched(m, 1.5, [&](double t, const Row& at) {
        Verdict out;
        for (std::size_t i = 0; i < 3 && !out; ++i) {
            const double rate = (push[i] - way[i] * top / under) / j[i];
            out = same(at(std::format("j{}.v", i)), rate * t, 30, pins[i]);
        }
        return out;
    });
}

auto differential_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double push = r.between(-10, 10);
    const double ratio = r.between(0.5, 5);
    const double left = r.between(0.2, 5);
    const double right = r.between(0.2, 5);
    return watched({.components = {torque("t", num(push)), differential_gear("k", ratio), inertia("l", left), inertia("r", right)}, .connections = {{"t.flange", "k.shaft"}, {"k.left", "l.flange"}, {"k.right", "r.flange"}}}, 1.5, [&](double t, const Row& at) {
        const double each = 0.5 * ratio * push;
        return first_of({same(at("l.v"), each / left * t, 1 + std::abs(each) / left, "left"), same(at("r.v"), each / right * t, 1 + std::abs(each) / right, "right"), same(at("k.shaft_x"), 0.5 * ratio * (at("l.x") + at("r.x")), 100, "the shaft")});
    });
}

// Two wheels on a belt: the stretch is a damped oscillator with 1 / J = ra^2 / ja + rb^2 / jb.
auto belt_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double ra = r.between(0.2, 2);
    const double rb = r.between(0.2, 2);
    const double ja = r.between(0.2, 3);
    const double jb = r.between(0.2, 3);
    const double inverse = ra * ra / ja + rb * rb / jb;
    const double k = r.between(1, 50);
    const double w = std::sqrt(k * inverse);
    const double part = r.between(0, 0.9);  // of the critical damping
    const double d = 2 * part * w / inverse;
    const double speed = r.between(-3, 3);
    const double fast = w * std::sqrt(1 - part * part);
    return watched({.components = {inertia("a", ja, 0, speed), belt_drive("k", ra, rb, k, d), inertia("b", jb)}, .connections = {{"a.flange", "k.a"}, {"k.b", "b.flange"}}}, 3,
                   [&](double t, const Row& at) { return same(ra * at("a.x") - rb * at("b.x"), ra * speed / fast * std::exp(-part * w * t) * std::sin(fast * t), 1 + ra * std::abs(speed) / fast, "the stretch"); });
}

// The torque from the angles as they are.
auto play_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double k = r.between(1, 100);
    const double gap = r.between(0, 1);
    return watched({.components = {inertia("a", r.between(0.2, 3), r.between(-1, 1), r.between(-2, 2)), shaft_play("k", k, gap), inertia("b", r.between(0.2, 3), 0, r.between(-2, 2))}, .connections = {{"a.flange", "k.a"}, {"k.b", "b.flange"}}}, 3, [&](double, const Row& at) {
        const double off = at("a.x") - at("b.x");
        return same(at("k.a_f"), std::copysign(k * std::max(0.0, std::abs(off) - 0.5 * gap), off), 1 + k, "the torque");
    });
}

auto friction_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double d = r.between(0.1, 3);
    const double j = r.between(0.2, 3);
    const double speed = r.between(-5, 5);
    const double dry = r.below(2) == 0 ? 0.0 : r.between(0, 2);
    return watched({.components = {inertia("j", j, 0, speed), rotational_friction("f", d, dry, 0.1)}, .connections = {{"j.flange", "f.flange"}}}, 2, [&](double t, const Row& at) {
        const double w = at("j.v");
        return first_of({same(at("f.flange_f"), d * w + dry * std::tanh(w / 0.1), 20, "the torque"), dry == 0.0 ? same(w, speed * std::exp(-d / j * t), 5, "the speed") : fuzz::pass()});
    });
}

// The momentum of both sides stays, and the torque is the one of the difference.
auto clutch_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double ja = r.between(0.2, 3);
    const double jb = r.between(0.2, 3);
    const double a = r.between(-5, 5);
    const double b = r.between(-5, 5);
    const double press = r.between(0, 5);
    const double width = r.between(0.05, 1);
    return watched({.components = {inertia("a", ja, 0, a), clutch("k", width), inertia("b", jb, 0, b), source("press", num(press))}, .connections = {{"a.flange", "k.a"}, {"k.b", "b.flange"}, {"press.y", "k.u"}}}, 2, [&](double, const Row& at) {
        return first_of({same(ja * at("a.v") + jb * at("b.v"), ja * a + jb * b, 30, "the momentum"), same(at("k.a_f"), press * std::tanh((at("a.v") - at("b.v")) / width), 5, "the torque")});
    });
}

auto stop_law(std::int64_t seed, bool turning) -> Verdict {
    Random r(seed);
    const double low = r.between(-2, -0.1);
    const double high = r.between(0.1, 2);
    const double k = r.between(10, 1000);
    const double damping = r.below(2) == 0 ? 0.0 : r.between(0, 0.5);
    const double speed = r.between(-3, 3);
    const double m = r.between(0.3, 3);
    const Component part = turning ? rotary_end_stop("s", low, high, k, damping) : end_stop("s", low, high, k, damping);
    const Component moving = turning ? inertia("m", m, 0, speed) : mass("m", m, 0, speed);
    return watched({.components = {moving, part}, .connections = {{"m.flange", "s.flange"}}}, 4, [&](double, const Row& at) {
        const double x = at("m.x");
        const double v = at("m.v");
        const double want = x > high ? k * (x - high) * std::max(0.0, 1 + damping * v) : x < low ? -k * (low - x) * std::max(0.0, 1 - damping * v) : 0.0;
        // No faster than it began, and without damping as fast when it is free.
        const bool fair = std::abs(v) <= std::abs(speed) + 1e-4 && (damping > 0.0 || x > high || x < low || std::abs(std::abs(v) - std::abs(speed)) <= 1e-4);
        return first_of({same(at("s.flange_f"), want, 1 + k, "the force"), fair ? fuzz::pass() : Verdict{std::format("a speed {} from {}", v, speed)}});
    });
}
auto end_law(std::int64_t seed) -> Verdict { return stop_law(seed, false); }
auto rotary_law(std::int64_t seed) -> Verdict { return stop_law(seed, true); }

// Between a driver and a body on a spring: the sensors read what the parts have, and change nothing.
auto sensor_law(std::int64_t seed, bool turning) -> Verdict {
    Random r(seed);
    const double push = r.between(-5, 5);
    const double m = r.between(0.3, 3);
    const double k = r.between(0.5, 20);
    const double w = std::sqrt(k / m);
    const std::vector<Component> parts = turning ? std::vector{torque("f", num(push)), torque_sensor("s"), inertia("m", m), torsion_spring("k", k), fixed_angle("held"), rotary_motion_sensor("d")}
                                                 : std::vector{force("f", num(push)), force_sensor("s"), mass("m", m), spring("k", k), fixed_point("held"), motion_sensor("d")};
    return watched({.components = parts, .connections = {{"f.flange", "s.a"}, {"s.b", "m.flange"}, {"m.flange", "k.b"}, {"k.a", "held.flange"}, {"held.flange", "d.a"}, {"m.flange", "d.b"}}}, 3, [&](double t, const Row& at) {
        const double scale = 1 + std::abs(push) * (1 + 1 / k);
        return first_of({same(at("s.f"), push, scale, "the force"), same(at("d.x"), push / k * (1 - std::cos(w * t)), scale, "the distance"), same(at("d.v"), push / k * w * std::sin(w * t), scale * (1 + w), "the speed")});
    });
}
auto line_sensor_law(std::int64_t seed) -> Verdict { return sensor_law(seed, false); }
auto turning_sensor_law(std::int64_t seed) -> Verdict { return sensor_law(seed, true); }

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.mechanical_parts", 40)
        .function("rack_and_pinion", rack_law, seed)
        .function("lossy_gear", gear_law, seed)
        .function("planetary_gear", planets_law, seed)
        .function("differential_gear", differential_law, seed)
        .function("belt_drive", belt_law, seed)
        .function("shaft_play", play_law, seed)
        .function("rotational_friction", friction_law, seed)
        .function("clutch", clutch_law, seed)
        .function("end_stop", end_law, seed)
        .function("rotary_end_stop", rotary_law, seed)
        .function("motion_sensor", line_sensor_law, seed)
        .function("force_sensor", line_sensor_law, seed)
        .function("rotary_motion_sensor", turning_sensor_law, seed)
        .function("torque_sensor", turning_sensor_law, seed)
        .run();
}
