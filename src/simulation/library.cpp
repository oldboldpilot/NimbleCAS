// The component libraries.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;

namespace nimblecas::sim {

namespace {

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto neg(const Expr& e) -> Expr { return Expr::integer(-1).mul(e); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(neg(b)); }
auto times(const Expr& a, const Expr& b) -> Expr { return a.mul(b); }
auto over(const Expr& a, const Expr& b) -> Expr {
    return a.mul(Expr::power(b, Expr::integer(-1)));
}
auto squared(const Expr& a) -> Expr { return a.pow(Expr::integer(2)); }
auto half(const Expr& a) -> Expr { return Expr::real(0.5).mul(a); }

// p and n with v = p_v - n_v and i into p.
auto two_pin(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"v", "i", "p_v", "p_i", "n_v", "n_i"};
    c.equations = {minus(s("v"), minus(s("p_v"), s("n_v"))), minus(s("p_i"), s("i")),
                   s("n_i").add(s("i"))};
    c.pins = {{"p", Domain::electrical, "p_v", "p_i"}, {"n", Domain::electrical, "n_v", "n_i"}};
    return c;
}

// Ends a and b of one domain.
auto two_ended(std::string name, Domain domain) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"a_x", "a_f", "b_x", "b_f"};
    c.pins = {{"a", domain, "a_x", "a_f"}, {"b", domain, "b_x", "b_f"}};
    return c;
}

auto one_ended(std::string name, Domain domain, std::string pin) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"x", "f"};
    c.pins = {{std::move(pin), domain, "x", "f"}};
    return c;
}

// A body with inertia m: x' = v, m v' = f.
auto body(std::string name, Domain domain, double m, double x0, double v0) -> Component {
    auto c = one_ended(std::move(name), domain, "flange");
    c.variables.push_back("v");
    c.parameters = {{"m", m}};
    c.equations = {minus(s("v"), der(s("x"))), minus(times(s("m"), der(s("v"))), s("f"))};
    c.initial = {{"x", x0}, {"v", v0}};
    c.stored = half(times(s("m"), squared(s("v"))));
    return c;
}

auto elastic(std::string name, Domain domain, double k, double length) -> Component {
    auto c = two_ended(std::move(name), domain);
    c.parameters = {{"k", k}, {"length", length}};
    const auto stretch = minus(minus(s("b_x"), s("a_x")), s("length"));
    c.equations = {minus(s("b_f"), times(s("k"), stretch)), s("a_f").add(s("b_f"))};
    c.stored = half(times(s("k"), squared(stretch)));
    return c;
}

auto viscous(std::string name, Domain domain, double d) -> Component {
    auto c = two_ended(std::move(name), domain);
    c.variables.push_back("w");
    c.parameters = {{"d", d}};
    c.equations = {minus(s("w"), minus(der(s("b_x")), der(s("a_x")))),
                   minus(s("b_f"), times(s("d"), s("w"))), s("a_f").add(s("b_f"))};
    c.loss = times(s("d"), squared(s("w")));
    return c;
}

auto held(std::string name, Domain domain, double position, std::string pin) -> Component {
    auto c = one_ended(std::move(name), domain, std::move(pin));
    c.parameters = {{"position", position}};
    c.equations = {minus(s("x"), s("position"))};
    return c;
}

// Pushes on what is connected with the given value: the flow into the source is its negative.
auto driver(std::string name, Domain domain, const Expr& value, std::string pin, bool rate)
    -> Component {
    auto c = one_ended(std::move(name), domain, std::move(pin));
    c.equations = {s("f").add(value)};
    if (rate) {
        // The speed is a variable of its own, so that the power has a value wherever the
        // position is constrained.
        c.variables.push_back("w");
        c.equations.push_back(minus(s("w"), der(s("x"))));
        c.supply = times(value, s("w"));
    } else {
        c.supply = value;
    }
    return c;
}

auto block(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"y"};
    c.pins = {{"y", Domain::output, "y", ""}};
    return c;
}

auto with_input(Component c, const std::string& input) -> Component {
    c.variables.push_back(input);
    c.pins.push_back({input, Domain::input, input, ""});
    return c;
}

}  // namespace

auto resistor(std::string name, double resistance) -> Component {
    auto c = two_pin(std::move(name));
    c.parameters = {{"R", resistance}};
    c.equations.push_back(minus(s("v"), times(s("R"), s("i"))));
    c.loss = times(s("v"), s("i"));
    return c;
}

auto capacitor(std::string name, double capacitance, double v0) -> Component {
    auto c = two_pin(std::move(name));
    c.parameters = {{"C", capacitance}};
    c.equations.push_back(minus(times(s("C"), der(s("v"))), s("i")));
    c.initial = {{"v", v0}};
    c.stored = half(times(s("C"), squared(s("v"))));
    return c;
}

auto inductor(std::string name, double inductance, double i0) -> Component {
    auto c = two_pin(std::move(name));
    c.parameters = {{"L", inductance}};
    c.equations.push_back(minus(times(s("L"), der(s("i"))), s("v")));
    c.initial = {{"i", i0}};
    c.stored = half(times(s("L"), squared(s("i"))));
    return c;
}

auto voltage_source(std::string name, const Expr& value) -> Component {
    auto c = two_pin(std::move(name));
    c.equations.push_back(minus(s("v"), value));
    c.supply = neg(times(s("v"), s("i")));
    return c;
}

auto current_source(std::string name, const Expr& value) -> Component {
    auto c = two_pin(std::move(name));
    c.equations.push_back(minus(s("i"), value));
    c.supply = neg(times(s("v"), s("i")));
    return c;
}

auto signal_voltage_source(std::string name) -> Component {
    auto c = with_input(two_pin(std::move(name)), "u");
    c.equations.push_back(minus(s("v"), s("u")));
    c.supply = neg(times(s("v"), s("i")));
    return c;
}

auto voltage_sensor(std::string name) -> Component {
    auto c = two_pin(std::move(name));
    c.variables.push_back("y");
    c.pins.push_back({"y", Domain::output, "y", ""});
    c.equations.push_back(s("i"));
    c.equations.push_back(minus(s("y"), s("v")));
    return c;
}

auto ground(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"v", "i"};
    c.equations = {s("v")};
    c.pins = {{"p", Domain::electrical, "v", "i"}};
    return c;
}

auto diode(std::string name, double saturation, double thermal) -> Component {
    auto c = two_pin(std::move(name));
    c.parameters = {{"Is", saturation}, {"Vt", thermal}};
    c.equations.push_back(minus(
        s("i"), times(s("Is"), minus(Expr::apply("exp", {over(s("v"), s("Vt"))}), Expr::integer(1)))));
    c.loss = times(s("v"), s("i"));
    return c;
}

auto ideal_diode(std::string name) -> Component {
    auto c = two_pin(std::move(name));
    c.discrete = {{"on", 0.0}};
    // on: v = 0; off: i = 0.
    c.equations.push_back(times(s("on"), s("v")).add(times(minus(Expr::integer(1), s("on")), s("i"))));
    // Each condition is identically zero in the other mode, so rounding there cannot fire it.
    c.events = {{.when = times(s("on"), s("i")), .direction = -1,
                 .assign = {{"on", Expr::integer(0)}}},
                {.when = times(minus(Expr::integer(1), s("on")), s("v")), .direction = 1,
                 .assign = {{"on", Expr::integer(1)}}}};
    return c;
}

auto ideal_switch(std::string name, double closes_at) -> Component {
    auto c = two_pin(std::move(name));
    c.parameters = {{"at", closes_at}};
    c.discrete = {{"closed", closes_at <= 0.0 ? 1.0 : 0.0}};
    c.equations.push_back(
        times(s("closed"), s("v")).add(times(minus(Expr::integer(1), s("closed")), s("i"))));
    c.events = {{.when = minus(time_symbol(), s("at")),
                 .direction = 1,
                 .assign = {{"closed", Expr::integer(1)}}}};
    return c;
}

auto transformer(std::string name, double ratio) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"v1", "i1", "v2", "i2", "p1_v", "p1_i", "n1_v", "n1_i",
                   "p2_v", "p2_i", "n2_v", "n2_i"};
    c.parameters = {{"n", ratio}};
    c.equations = {minus(s("v1"), minus(s("p1_v"), s("n1_v"))),
                   minus(s("v2"), minus(s("p2_v"), s("n2_v"))),
                   minus(s("p1_i"), s("i1")),
                   s("n1_i").add(s("i1")),
                   minus(s("p2_i"), s("i2")),
                   s("n2_i").add(s("i2")),
                   minus(s("v1"), times(s("n"), s("v2"))),
                   times(s("n"), s("i1")).add(s("i2"))};
    c.pins = {{"p1", Domain::electrical, "p1_v", "p1_i"}, {"n1", Domain::electrical, "n1_v", "n1_i"},
              {"p2", Domain::electrical, "p2_v", "p2_i"}, {"n2", Domain::electrical, "n2_v", "n2_i"}};
    return c;
}

namespace {

// Two ports: `control` is the equation of the first, `output` that of the second.
auto two_port(std::string name, double k, const Expr& control, const Expr& output) -> Component {
    auto c = transformer(std::move(name), k);
    c.parameters = {{"k", k}};
    c.equations.erase(c.equations.end() - 2, c.equations.end());
    c.equations.push_back(control);
    c.equations.push_back(output);
    // The control takes no power, so what comes out of the second port is put in by the source.
    c.supply = times(Expr::integer(-1), times(s("v2"), s("i2")));
    return c;
}

}  // namespace

auto voltage_controlled_voltage_source(std::string name, double gain) -> Component {
    return two_port(std::move(name), gain, s("i1"), minus(s("v2"), times(s("k"), s("v1"))));
}

auto voltage_controlled_current_source(std::string name, double conductance) -> Component {
    return two_port(std::move(name), conductance, s("i1"),
                    minus(s("i2"), times(s("k"), s("v1"))));
}

auto current_controlled_voltage_source(std::string name, double resistance) -> Component {
    return two_port(std::move(name), resistance, s("v1"),
                    minus(s("v2"), times(s("k"), s("i1"))));
}

auto current_controlled_current_source(std::string name, double gain) -> Component {
    return two_port(std::move(name), gain, s("v1"), minus(s("i2"), times(s("k"), s("i1"))));
}

auto op_amp(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    c.variables = {"plus_v", "plus_i", "minus_v", "minus_i", "out_v", "out_i"};
    c.equations = {minus(s("plus_v"), s("minus_v")), s("plus_i"), s("minus_i")};
    c.pins = {{"plus", Domain::electrical, "plus_v", "plus_i"},
              {"minus", Domain::electrical, "minus_v", "minus_i"},
              {"out", Domain::electrical, "out_v", "out_i"}};
    c.supply = neg(times(s("out_v"), s("out_i")));
    return c;
}

auto dc_motor(std::string name, double resistance, double inductance, double constant) -> Component {
    auto c = two_pin(std::move(name));
    c.variables.insert(c.variables.end(), {"phi", "tau"});
    c.parameters = {{"R", resistance}, {"L", inductance}, {"K", constant}};
    c.equations.push_back(minus(s("v"), times(s("R"), s("i"))
                                            .add(times(s("L"), der(s("i"))))
                                            .add(times(s("K"), der(s("phi"))))));
    c.equations.push_back(s("tau").add(times(s("K"), s("i"))));
    c.pins.push_back({"shaft", Domain::rotational, "phi", "tau"});
    c.initial = {{"i", 0.0}};
    c.stored = half(times(s("L"), squared(s("i"))));
    c.loss = times(s("R"), squared(s("i")));
    return c;
}

auto mass(std::string name, double m, double s0, double v0) -> Component {
    return body(std::move(name), Domain::translational, m, s0, v0);
}

auto spring(std::string name, double stiffness, double length) -> Component {
    return elastic(std::move(name), Domain::translational, stiffness, length);
}

auto damper(std::string name, double coefficient) -> Component {
    return viscous(std::move(name), Domain::translational, coefficient);
}

auto fixed_point(std::string name, double position) -> Component {
    return held(std::move(name), Domain::translational, position, "flange");
}

auto force(std::string name, const Expr& value) -> Component {
    return driver(std::move(name), Domain::translational, value, "flange", true);
}

auto friction(std::string name, double viscous_part, double coulomb, double smoothing) -> Component {
    auto c = one_ended(std::move(name), Domain::translational, "flange");
    c.variables.push_back("w");
    c.parameters = {{"d", viscous_part}, {"Fc", coulomb}, {"vs", smoothing}};
    c.equations = {minus(s("w"), der(s("x"))),
                   minus(s("f"), times(s("d"), s("w"))
                                     .add(times(s("Fc"), Expr::apply("tanh", {over(s("w"), s("vs"))}))))};
    c.loss = times(s("f"), s("w"));
    return c;
}

auto inertia(std::string name, double j, double phi0, double w0) -> Component {
    return body(std::move(name), Domain::rotational, j, phi0, w0);
}

auto torsion_spring(std::string name, double stiffness, double angle) -> Component {
    return elastic(std::move(name), Domain::rotational, stiffness, angle);
}

auto torsion_damper(std::string name, double coefficient) -> Component {
    return viscous(std::move(name), Domain::rotational, coefficient);
}

auto fixed_angle(std::string name, double angle) -> Component {
    return held(std::move(name), Domain::rotational, angle, "flange");
}

auto torque(std::string name, const Expr& value) -> Component {
    return driver(std::move(name), Domain::rotational, value, "flange", true);
}

auto gear(std::string name, double ratio) -> Component {
    auto c = two_ended(std::move(name), Domain::rotational);
    c.parameters = {{"n", ratio}};
    c.equations = {minus(s("a_x"), times(s("n"), s("b_x"))), times(s("n"), s("a_f")).add(s("b_f"))};
    return c;
}

auto heat_capacitor(std::string name, double capacity, double t0) -> Component {
    auto c = one_ended(std::move(name), Domain::thermal, "port");
    c.parameters = {{"C", capacity}};
    c.equations = {minus(times(s("C"), der(s("x"))), s("f"))};
    c.initial = {{"x", t0}};
    c.stored = times(s("C"), s("x"));
    return c;
}

auto thermal_conductor(std::string name, double conductance) -> Component {
    auto c = two_ended(std::move(name), Domain::thermal);
    c.parameters = {{"G", conductance}};
    c.equations = {minus(s("a_f"), times(s("G"), minus(s("a_x"), s("b_x")))), s("a_f").add(s("b_f"))};
    return c;
}

auto convection(std::string name, double coefficient, double area) -> Component {
    return thermal_conductor(std::move(name), coefficient * area);
}

auto radiation(std::string name, double emissivity, double area) -> Component {
    auto c = two_ended(std::move(name), Domain::thermal);
    c.parameters = {{"k", 5.670374419e-8 * emissivity * area}};
    const auto fourth = [](const Expr& t) { return t.pow(Expr::integer(4)); };
    c.equations = {minus(s("a_f"), times(s("k"), minus(fourth(s("a_x")), fourth(s("b_x"))))),
                   s("a_f").add(s("b_f"))};
    c.guesses = {{"a_x", 300.0}, {"b_x", 300.0}};
    return c;
}

auto heat_source(std::string name, const Expr& value) -> Component {
    return driver(std::move(name), Domain::thermal, value, "port", false);
}

auto temperature_source(std::string name, const Expr& value) -> Component {
    auto c = one_ended(std::move(name), Domain::thermal, "port");
    c.equations = {minus(s("x"), value)};
    c.supply = neg(s("f"));
    return c;
}

auto tank(std::string name, double area, double density, double gravity, double h0) -> Component {
    auto c = one_ended(std::move(name), Domain::fluid, "port");
    c.variables.push_back("h");
    c.parameters = {{"A", area}, {"rho", density}, {"g", gravity}};
    c.equations = {minus(times(s("A"), der(s("h"))), s("f")),
                   minus(s("x"), times(times(s("rho"), s("g")), s("h")))};
    c.initial = {{"h", h0}};
    c.stored = half(times(times(times(s("rho"), s("g")), s("A")), squared(s("h"))));
    return c;
}

auto pipe(std::string name, double resistance) -> Component {
    auto c = two_ended(std::move(name), Domain::fluid);
    c.parameters = {{"R", resistance}};
    c.equations = {minus(minus(s("a_x"), s("b_x")), times(s("R"), s("a_f"))), s("a_f").add(s("b_f"))};
    c.loss = times(s("R"), squared(s("a_f")));
    return c;
}

auto pump(std::string name, const Expr& pressure_rise) -> Component {
    auto c = two_ended(std::move(name), Domain::fluid);
    c.equations = {minus(minus(s("b_x"), s("a_x")), pressure_rise), s("a_f").add(s("b_f"))};
    c.supply = times(pressure_rise, s("a_f"));
    return c;
}

auto reservoir(std::string name, double pressure) -> Component {
    auto c = one_ended(std::move(name), Domain::fluid, "port");
    c.parameters = {{"p", pressure}};
    c.equations = {minus(s("x"), s("p"))};
    c.supply = neg(times(s("x"), s("f")));
    return c;
}

auto source(std::string name, const Expr& value) -> Component {
    auto c = block(std::move(name));
    c.equations = {minus(s("y"), value)};
    return c;
}

auto gain(std::string name, double k) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.parameters = {{"k", k}};
    c.equations = {minus(s("y"), times(s("k"), s("u")))};
    return c;
}

auto sum_block(std::string name, double k1, double k2) -> Component {
    auto c = with_input(with_input(block(std::move(name)), "u1"), "u2");
    c.parameters = {{"k1", k1}, {"k2", k2}};
    c.equations = {minus(s("y"), times(s("k1"), s("u1")).add(times(s("k2"), s("u2"))))};
    return c;
}

auto product_block(std::string name) -> Component {
    auto c = with_input(with_input(block(std::move(name)), "u1"), "u2");
    c.equations = {minus(s("y"), times(s("u1"), s("u2")))};
    return c;
}

auto integrator(std::string name, double y0) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.equations = {minus(der(s("y")), s("u"))};
    c.initial = {{"y", y0}};
    return c;
}

auto function_block(std::string name, const Expr& of_u) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.equations = {minus(s("y"), of_u)};
    return c;
}

auto sampled_block(std::string name, const Expr& of_u, double period, double offset) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.discrete = {{"held", 0.0}};
    c.equations = {minus(s("y"), s("held"))};
    c.samplers = {{.period = period, .offset = offset, .assign = {{"held", of_u}}}};
    return c;
}

auto unit_delay(std::string name, double period, double y0) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.discrete = {{"out", y0}, {"next", y0}};
    c.equations = {minus(s("y"), s("out"))};
    // The old sample comes out before anything is computed, the new one is taken after.
    c.samplers = {{.period = period, .offset = 0.0, .assign = {{"out", s("next")}}, .stage = 0},
                  {.period = period, .offset = 0.0, .assign = {{"next", s("u")}}, .stage = 2}};
    return c;
}

auto transport_delay(std::string name, double tau, double history) -> Component {
    auto c = with_input(block(std::move(name)), "u");
    c.equations = {minus(s("y"), s("late"))};
    c.delays = {{.variable = "late", .input = s("u"), .tau = tau, .history = history}};
    return c;
}

auto linear_block(std::string name, const lti::StateSpace& system) -> Result<Component> {
    const auto none = [](const std::vector<double>& d) {
        return std::ranges::all_of(d, [](double v) { return v == 0.0; });
    };
    return lti::validate(system).and_then([&]() -> Result<Component> {
        const std::size_t m = system.b.cols();
        const std::size_t p = system.c.rows();
        if (system.dt != 0.0 || m < 1 || m > 64 || p < 1 || p > 64 || !none(system.input_delay) ||
            !none(system.output_delay)) {
            return make_error<Component>(MathError::domain_error);
        }
        const auto port = [](char kind, std::size_t i, std::size_t count) {
            return count == 1 ? std::string(1, kind) : std::format("{}{}", kind, i + 1);
        };
        Component c;
        c.name = std::move(name);
        for (std::size_t j = 0; j < m; ++j) {
            c = with_input(std::move(c), port('u', j, m));
        }
        const std::size_t n = system.a.rows();
        const auto x = [](std::size_t i) { return Expr::symbol("x" + std::to_string(i)); };
        for (std::size_t i = 0; i < n; ++i) {
            c.variables.push_back("x" + std::to_string(i));
            c.initial.emplace_back("x" + std::to_string(i), 0.0);
            std::vector<Expr> rate;
            for (std::size_t j = 0; j < m; ++j) {
                rate.push_back(times(Expr::real(system.b.at(i, j)), s(port('u', j, m))));
            }
            for (std::size_t j = 0; j < n; ++j) {
                rate.push_back(times(Expr::real(system.a.at(i, j)), x(j)));
            }
            c.equations.push_back(minus(der(x(i)), Expr::sum(std::move(rate))));
        }
        for (std::size_t k = 0; k < p; ++k) {
            const auto y = port('y', k, p);
            c.variables.push_back(y);
            c.pins.push_back({y, Domain::output, y, ""});
            std::vector<Expr> out;
            for (std::size_t j = 0; j < m; ++j) {
                out.push_back(times(Expr::real(system.d.at(k, j)), s(port('u', j, m))));
            }
            for (std::size_t i = 0; i < n; ++i) {
                out.push_back(times(Expr::real(system.c.at(k, i)), x(i)));
            }
            c.equations.push_back(minus(s(y), Expr::sum(std::move(out))));
        }
        return c;
    });
}

auto matrix_gain(std::string name, const lti::RealMatrix& k) -> Result<Component> {
    if (k.rows() == 0 || k.cols() == 0) {
        return make_error<Component>(MathError::domain_error);
    }
    const lti::StateSpace system{.a = lti::zeros(0, 0),
                                 .b = lti::zeros(0, k.cols()),
                                 .c = lti::zeros(k.rows(), 0),
                                 .d = k};
    return linear_block(std::move(name), system);
}

auto bus(std::string_view from, std::string_view to, std::size_t width)
    -> std::vector<std::pair<std::string, std::string>> {
    std::vector<std::pair<std::string, std::string>> out;
    for (std::size_t i = 1; i <= width; ++i) {
        out.emplace_back(std::format("{}{}", from, i), std::format("{}{}", to, i));
    }
    return out;
}

}  // namespace nimblecas::sim
