// The equations of the electronic components.
// @author Olumuyiwa Oluwasanmi

module nimblecas.electronic_parts;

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
const Expr kOne = Expr::integer(1);

// A part with one electrical pin for each name: the voltage at `pin` is pin_v and the current into it pin_i.
auto with_pins(std::string name, std::initializer_list<std::string> pins) -> Component {
    Component c;
    c.name = std::move(name);
    Expr sum = Expr::integer(0);
    for (const std::string& pin : pins) {
        c.variables.push_back(pin + "_v");
        c.variables.push_back(pin + "_i");
        c.pins.push_back({.name = pin, .domain = Domain::electrical, .across = pin + "_v", .through = pin + "_i"});
        sum = sum + s(pin + "_i");
    }
    c.equations.push_back(sum);
    return c;
}
auto voltage(const std::string& a, const std::string& b) -> Expr { return s(a + "_v") - s(b + "_v"); }
auto current(const std::string& pin) -> Expr { return s(pin + "_i"); }

// Pins p and n with the voltage v and the current i.
auto two_pins(std::string name) -> Component {
    Component c = with_pins(std::move(name), {"p", "n"});
    c.variables.insert(c.variables.end(), {"v", "i"});
    c.equations.push_back(s("v") - voltage("p", "n"));
    c.equations.push_back(s("i") - current("p"));
    return c;
}
auto add_input(Component& c, const std::string& name) -> Expr {
    c.variables.push_back(name);
    c.pins.push_back({.name = name, .domain = Domain::input, .across = name, .through = ""});
    return s(name);
}
auto add_output(Component& c, const std::string& name, const Expr& value) -> void {
    c.variables.push_back(name);
    c.pins.push_back({.name = name, .domain = Domain::output, .across = name, .through = ""});
    c.equations.push_back(s(name) - value);
}
auto add_parameter(Component& c, const std::string& name, double value) -> Expr {
    c.parameters.emplace_back(name, value);
    return s(name);
}

// `sign` is 1 for npn and -1 for pnp: the same equations for the voltages and currents times it.
auto bipolar(std::string name, const TransistorData& d, std::int64_t sign) -> Component {
    Component c = with_pins(std::move(name), {"c", "b", "e"});
    const Expr way = Expr::integer(sign);
    const Expr saturation = add_parameter(c, "Is", d.saturation);
    const Expr thermal = add_parameter(c, "Vt", d.thermal);
    const Expr forward = add_parameter(c, "Bf", d.forward);
    const Expr reverse = add_parameter(c, "Br", d.reverse);
    c.variables.insert(c.variables.end(), {"vbe", "vbc"});
    c.equations.push_back(s("vbe") - way * voltage("b", "e"));
    c.equations.push_back(s("vbc") - way * voltage("b", "c"));
    const Expr f = saturation * (call("exp", s("vbe") / thermal) - kOne);
    const Expr r = saturation * (call("exp", s("vbc") / thermal) - kOne);
    c.equations.push_back(way * current("c") - (f - r - r / reverse));
    c.equations.push_back(way * current("b") - (f / forward + r / reverse));
    c.loss = voltage("c", "e") * current("c") + voltage("b", "e") * current("b");
    return c;
}

auto field_effect(std::string name, double k, double threshold, double modulation, std::int64_t sign) -> Component {
    Component c = with_pins(std::move(name), {"d", "g", "s"});
    const Expr way = Expr::integer(sign);
    const Expr gain = add_parameter(c, "K", k);
    const Expr start = add_parameter(c, "Vth", threshold);
    const Expr slope = add_parameter(c, "lambda", modulation);
    const auto part = [&](const std::string& end) {
        const Expr over = Expr::apply("max", {way * voltage("g", end) - start, Expr::integer(0)});
        return over * over;
    };
    c.equations.push_back(current("g"));
    c.equations.push_back(way * current("d") - num(0.5) * gain * (part("s") - part("d")) * (kOne + slope * call("abs", voltage("d", "s"))));
    c.loss = voltage("d", "s") * current("d");
    return c;
}

}  // namespace

auto zener_diode(std::string name, double saturation, double thermal, double breakdown) -> Component {
    Component c = two_pins(std::move(name));
    const Expr is = add_parameter(c, "Is", saturation);
    const Expr vt = add_parameter(c, "Vt", thermal);
    const Expr vz = add_parameter(c, "Vz", breakdown);
    const Expr back = call("exp", Expr::integer(-1) * (s("v") + vz) / vt) - call("exp", Expr::integer(-1) * vz / vt);
    c.equations.push_back(s("i") - is * (call("exp", s("v") / vt) - kOne - back));
    c.loss = s("v") * s("i");
    return c;
}

auto npn_transistor(std::string name, const TransistorData& data) -> Component { return bipolar(std::move(name), data, 1); }
auto pnp_transistor(std::string name, const TransistorData& data) -> Component { return bipolar(std::move(name), data, -1); }
auto nmos_transistor(std::string name, double k, double threshold, double modulation) -> Component { return field_effect(std::move(name), k, threshold, modulation, 1); }
auto pmos_transistor(std::string name, double k, double threshold, double modulation) -> Component { return field_effect(std::move(name), k, threshold, modulation, -1); }

auto controlled_switch(std::string name, double on, double off, double threshold) -> Component {
    Component c = two_pins(std::move(name));
    const Expr over = add_input(c, "u") - add_parameter(c, "threshold", threshold);
    const Expr closed = num(0.5) * (kOne + call("sign", over));
    const Expr r = add_parameter(c, "off", off) * (kOne - closed) + add_parameter(c, "on", on) * closed;
    c.equations.push_back(s("v") - r * s("i"));
    // Nothing is assigned: the integration has to stop where the resistance jumps.
    c.events = {{.when = over, .direction = 0, .assign = {}}};
    c.loss = s("v") * s("i");
    return c;
}

auto thyristor(std::string name, double threshold) -> Component {
    Component c = two_pins(std::move(name));
    const Expr gate = add_input(c, "u") - add_parameter(c, "threshold", threshold);
    c.discrete = {{"on", 0.0}};
    const Expr off = kOne - s("on");
    c.equations.push_back(s("on") * s("v") + off * s("i"));
    c.events = {{.when = s("on") * s("i"), .direction = -1, .assign = {{"on", Expr::integer(0)}}},
                {.when = off * Expr::apply("min", {s("v"), gate}), .direction = 1, .assign = {{"on", kOne}}}};
    return c;
}

auto half_bridge(std::string name) -> Component {
    Component c = with_pins(std::move(name), {"p", "n", "out"});
    const Expr u = add_input(c, "u");
    c.equations.push_back(voltage("out", "n") - u * voltage("p", "n"));
    c.equations.push_back(current("p") + u * current("out"));
    return c;
}

auto pulse_width(std::string name, double period) -> Component {
    Component c;
    c.name = std::move(name);
    const Expr u = add_input(c, "u");
    const Expr t = add_parameter(c, "T", period);
    c.discrete = {{"on", 0.0}, {"begin", 0.0}};
    add_output(c, "y", s("on"));
    c.samplers = {{.period = period, .offset = 0.0, .assign = {{"on", num(0.5) * (kOne + call("sign", u))}, {"begin", time_symbol()}}}};
    c.events = {{.when = s("on") * ((time_symbol() - s("begin")) / t - u), .direction = 1, .assign = {{"on", Expr::integer(0)}}}};
    return c;
}

auto fuse(std::string name, double resistance, double melting) -> Component {
    Component c = two_pins(std::move(name));
    const Expr r = add_parameter(c, "R", resistance);
    const Expr limit = add_parameter(c, "melting", melting);
    c.variables.emplace_back("dose");
    c.discrete = {{"open", 0.0}};
    c.equations.push_back((kOne - s("open")) * (s("v") - r * s("i")) + s("open") * s("i"));
    c.equations.push_back(der(s("dose")) - s("i") * s("i"));
    c.initial = {{"dose", 0.0}};
    c.events = {{.when = s("dose") - limit, .direction = 1, .assign = {{"open", kOne}}}};
    c.loss = s("v") * s("i");
    return c;
}

auto coupled_inductors(std::string name, double l1, double l2, double m, double i1, double i2) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"p1_v", "p1_i", "n1_v", "n1_i", "p2_v", "p2_i", "n2_v", "n2_i", "i1", "i2"};
    for (const std::string pin : {"p1", "n1", "p2", "n2"}) {
        c.pins.push_back({.name = pin, .domain = Domain::electrical, .across = pin + "_v", .through = pin + "_i"});
    }
    const Expr first = add_parameter(c, "L1", l1);
    const Expr second = add_parameter(c, "L2", l2);
    const Expr both = add_parameter(c, "M", m);
    c.equations = {s("i1") - s("p1_i"), s("i2") - s("p2_i"), s("p1_i") + s("n1_i"), s("p2_i") + s("n2_i"), voltage("p1", "n1") - first * der(s("i1")) - both * der(s("i2")),
                   voltage("p2", "n2") - both * der(s("i1")) - second * der(s("i2"))};
    c.initial = {{"i1", i1}, {"i2", i2}};
    c.stored = num(0.5) * first * s("i1") * s("i1") + both * s("i1") * s("i2") + num(0.5) * second * s("i2") * s("i2");
    return c;
}

auto potentiometer(std::string name, double resistance) -> Component {
    Component c = with_pins(std::move(name), {"a", "w", "b"});
    const Expr u = add_input(c, "u");
    const Expr r = add_parameter(c, "R", resistance);
    c.equations.push_back(voltage("a", "w") - u * r * current("a"));
    c.equations.push_back(voltage("b", "w") - (kOne - u) * r * current("b"));
    c.loss = u * r * current("a") * current("a") + (kOne - u) * r * current("b") * current("b");
    return c;
}

auto battery(std::string name, const BatteryData& data) -> Component {
    Component c = two_pins(std::move(name));
    const Expr capacity = add_parameter(c, "Q", data.capacity);
    const Expr empty = add_parameter(c, "V0", data.empty);
    const Expr slope = add_parameter(c, "slope", data.slope);
    const Expr r = add_parameter(c, "R", data.resistance);
    c.variables.emplace_back("charge");
    const Expr charge = s("charge");
    c.equations.push_back(s("v") - empty - slope * charge - r * s("i"));
    c.equations.push_back(capacity * der(charge) - s("i"));
    c.initial = {{"charge", data.charge}};
    c.stored = capacity * (empty * charge + num(0.5) * slope * charge * charge);
    c.loss = r * s("i") * s("i");
    return c;
}

auto current_sensor(std::string name) -> Component {
    Component c = two_pins(std::move(name));
    c.equations.push_back(s("v"));
    add_output(c, "y", s("i"));
    return c;
}

}  // namespace nimblecas::sim
