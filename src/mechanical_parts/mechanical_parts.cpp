// The equations of the mechanical components.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mechanical_parts;

import std;
import nimblecas.symbolic;
import nimblecas.simulation;

namespace nimblecas::sim {
namespace {

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto num(double v) -> Expr { return Expr::real(v); }
auto operator+(const Expr& a, const Expr& b) -> Expr { return a.add(b); }
auto operator-(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto operator*(const Expr& a, const Expr& b) -> Expr { return a.mul(b); }
auto operator/(const Expr& a, const Expr& b) -> Expr { return a.mul(Expr::power(b, Expr::integer(-1))); }
auto call(const std::string& f, const Expr& a) -> Expr { return Expr::apply(f, {a}); }
auto larger(const Expr& a, const Expr& b) -> Expr { return Expr::apply("max", {a, b}); }
const Expr kZero = Expr::integer(0);
const Expr kOne = Expr::integer(1);

auto named(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    return c;
}
// A pin with the position pin_x and the force pin_f into the part.
auto add_pin(Component& c, const std::string& pin, Domain domain) -> void {
    c.variables.push_back(pin + "_x");
    c.variables.push_back(pin + "_f");
    c.pins.push_back({.name = pin, .domain = domain, .across = pin + "_x", .through = pin + "_f"});
}
auto between(std::string name, Domain domain) -> Component {
    Component c = named(std::move(name));
    add_pin(c, "a", domain);
    add_pin(c, "b", domain);
    return c;
}
auto add_parameter(Component& c, const std::string& name, double value) -> Expr {
    c.parameters.emplace_back(name, value);
    return s(name);
}
// A variable of its own for the rate of a position, so that it has a value wherever the position is constrained.
auto add_rate(Component& c, const std::string& name, const std::string& position) -> Expr {
    c.variables.push_back(name);
    c.equations.push_back(s(name) - der(s(position)));
    return s(name);
}
auto add_output(Component& c, const std::string& name, const Expr& value) -> void {
    c.variables.push_back(name);
    c.pins.push_back({.name = name, .domain = Domain::output, .across = name, .through = ""});
    c.equations.push_back(s(name) - value);
}

auto stopped(std::string name, Domain domain, double low, double high, double stiffness, double damping) -> Component {
    Component c = named(std::move(name));
    add_pin(c, "flange", domain);
    const Expr first = add_parameter(c, "low", low);
    const Expr last = add_parameter(c, "high", high);
    const Expr k = add_parameter(c, "k", stiffness);
    const Expr d = add_parameter(c, "d", damping);
    const Expr v = add_rate(c, "v", "flange_x");
    const Expr over = larger(s("flange_x") - last, kZero);
    const Expr under = larger(first - s("flange_x"), kZero);
    c.equations.push_back(s("flange_f") - k * over * larger(kOne + d * v, kZero) + k * under * larger(kOne - d * v, kZero));
    // Nothing is assigned: the integration has to stop where the force begins.
    c.events = {{.when = s("flange_x") - last, .direction = 0, .assign = {}}, {.when = first - s("flange_x"), .direction = 0, .assign = {}}};
    c.stored = num(0.5) * k * (over * over + under * under);
    c.loss = s("flange_f") * v - k * (over - under) * v;
    return c;
}
auto watching(std::string name, Domain domain) -> Component {
    Component c = between(std::move(name), domain);
    c.equations = {s("a_f"), s("b_f")};
    add_output(c, "x", s("b_x") - s("a_x"));
    add_output(c, "v", der(s("x")));
    return c;
}
auto weighing(std::string name, Domain domain) -> Component {
    Component c = between(std::move(name), domain);
    c.equations = {s("a_x") - s("b_x"), s("a_f") + s("b_f")};
    add_output(c, "f", s("a_f"));
    return c;
}

}  // namespace

auto rack_and_pinion(std::string name, double radius) -> Component {
    Component c = named(std::move(name));
    add_pin(c, "shaft", Domain::rotational);
    add_pin(c, "rack", Domain::translational);
    const Expr r = add_parameter(c, "r", radius);
    c.equations = {s("rack_x") - r * s("shaft_x"), s("shaft_f") + r * s("rack_f")};
    return c;
}

auto lossy_gear(std::string name, double ratio, double efficiency, double smoothing) -> Component {
    Component c = between(std::move(name), Domain::rotational);
    const Expr n = add_parameter(c, "n", ratio);
    const Expr share = add_parameter(c, "eta", efficiency);
    const Expr width = add_parameter(c, "ws", smoothing);
    const Expr wa = add_rate(c, "wa", "a_x");
    const Expr wb = add_rate(c, "wb", "b_x");
    c.equations.push_back(s("a_x") - n * s("b_x"));
    // The torque at b is that of a without loss, times eta when the power a_f wa is positive and over eta when it is negative. Written with
    // |a_f| it grows with a_f at every speed, so that there is one solution.
    const Expr mean = num(0.5) * (share + kOne / share);
    const Expr half = num(0.5) * (share - kOne / share);
    c.equations.push_back(s("b_f") + n * (mean * s("a_f") + half * call("abs", s("a_f")) * call("tanh", wa / width)));
    c.loss = s("a_f") * wa + s("b_f") * wb;
    return c;
}

auto planetary_gear(std::string name, double teeth) -> Component {
    Component c = named(std::move(name));
    for (const std::string pin : {"sun", "carrier", "ring"}) {
        add_pin(c, pin, Domain::rotational);
    }
    const Expr k = add_parameter(c, "k", teeth);
    c.equations = {s("sun_x") + k * s("ring_x") - (kOne + k) * s("carrier_x"), s("ring_f") - k * s("sun_f"), s("carrier_f") + (kOne + k) * s("sun_f")};
    return c;
}

auto differential_gear(std::string name, double ratio) -> Component {
    Component c = named(std::move(name));
    for (const std::string pin : {"shaft", "left", "right"}) {
        add_pin(c, pin, Domain::rotational);
    }
    const Expr n = add_parameter(c, "n", ratio);
    c.equations = {s("shaft_x") - num(0.5) * n * (s("left_x") + s("right_x")), s("left_f") - s("right_f"), s("left_f") + num(0.5) * n * s("shaft_f")};
    return c;
}

auto belt_drive(std::string name, double ra, double rb, double stiffness, double damping) -> Component {
    Component c = between(std::move(name), Domain::rotational);
    const Expr first = add_parameter(c, "ra", ra);
    const Expr second = add_parameter(c, "rb", rb);
    const Expr k = add_parameter(c, "k", stiffness);
    const Expr d = add_parameter(c, "d", damping);
    const Expr wa = add_rate(c, "wa", "a_x");
    const Expr wb = add_rate(c, "wb", "b_x");
    c.variables.emplace_back("pull");
    const Expr stretch = first * s("a_x") - second * s("b_x");
    const Expr rate = first * wa - second * wb;
    c.equations.push_back(s("pull") - k * stretch - d * rate);
    c.equations.push_back(s("a_f") - first * s("pull"));
    c.equations.push_back(s("b_f") + second * s("pull"));
    c.stored = num(0.5) * k * stretch * stretch;
    c.loss = d * rate * rate;
    return c;
}

auto shaft_play(std::string name, double stiffness, double gap) -> Component {
    Component c = between(std::move(name), Domain::rotational);
    const Expr k = add_parameter(c, "k", stiffness);
    const Expr half = num(0.5) * add_parameter(c, "gap", gap);
    const Expr off = s("a_x") - s("b_x");
    const Expr excess = larger(off - half, kZero) - larger(kZero - off - half, kZero);
    c.equations.push_back(s("a_f") - k * excess);
    c.equations.push_back(s("a_f") + s("b_f"));
    // As for a stop, one event for each side.
    c.events = {{.when = off - half, .direction = 0, .assign = {}}, {.when = kZero - off - half, .direction = 0, .assign = {}}};
    c.stored = num(0.5) * k * excess * excess;
    return c;
}

auto rotational_friction(std::string name, double viscous, double coulomb, double smoothing) -> Component {
    Component c = named(std::move(name));
    add_pin(c, "flange", Domain::rotational);
    const Expr d = add_parameter(c, "d", viscous);
    const Expr dry = add_parameter(c, "Tc", coulomb);
    const Expr width = add_parameter(c, "ws", smoothing);
    const Expr w = add_rate(c, "w", "flange_x");
    c.equations.push_back(s("flange_f") - d * w - dry * call("tanh", w / width));
    c.loss = s("flange_f") * w;
    return c;
}

auto clutch(std::string name, double smoothing) -> Component {
    Component c = between(std::move(name), Domain::rotational);
    c.variables.emplace_back("u");
    c.pins.push_back({.name = "u", .domain = Domain::input, .across = "u", .through = ""});
    const Expr width = add_parameter(c, "ws", smoothing);
    const Expr wa = add_rate(c, "wa", "a_x");
    const Expr wb = add_rate(c, "wb", "b_x");
    c.equations.push_back(s("a_f") - s("u") * call("tanh", (wa - wb) / width));
    c.equations.push_back(s("a_f") + s("b_f"));
    c.loss = s("a_f") * (wa - wb);
    return c;
}

auto end_stop(std::string name, double low, double high, double stiffness, double damping) -> Component { return stopped(std::move(name), Domain::translational, low, high, stiffness, damping); }
auto rotary_end_stop(std::string name, double low, double high, double stiffness, double damping) -> Component { return stopped(std::move(name), Domain::rotational, low, high, stiffness, damping); }
auto motion_sensor(std::string name) -> Component { return watching(std::move(name), Domain::translational); }
auto rotary_motion_sensor(std::string name) -> Component { return watching(std::move(name), Domain::rotational); }
auto force_sensor(std::string name) -> Component { return weighing(std::move(name), Domain::translational); }
auto torque_sensor(std::string name) -> Component { return weighing(std::move(name), Domain::rotational); }

}  // namespace nimblecas::sim
