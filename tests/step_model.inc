// The model whose generated step is compared with the simulation. Included by the generator and
// by the test, after their imports.
inline auto step_model() -> nimblecas::sim::Model {
    using namespace nimblecas;
    using namespace nimblecas::sim;
    const auto drive = Expr::apply("sin", {Expr::integer(3).mul(time_symbol())});
    // A circuit, and a nonlinear loop of blocks: y' = drive - sin(y) - y^3 / 10.
    const auto u = Expr::symbol("u");
    const auto restoring = Expr::apply("sin", {u}).add(Expr::real(0.1).mul(u.mul(u).mul(u)));
    return {.components = {voltage_source("s", drive), resistor("r", 10),
                           inductor("l", 0.5), capacitor("c", 0.02, 0.5),
                           resistor("load", 25), ground("g"), source("in", drive),
                           function_block("f", restoring), sum_block("e", 4, -1),
                           integrator("i", 0.3)},
            .connections = {{"s.p", "r.p"}, {"r.n", "l.p"}, {"l.n", "c.p"}, {"l.n", "load.p"},
                            {"c.n", "s.n"}, {"load.n", "s.n"}, {"g.p", "s.n"}, {"in.y", "e.u1"},
                            {"i.y", "f.u"}, {"f.y", "e.u2"}, {"e.y", "i.u"}},
            .open = {}};
}

// A ball that bounces, a room kept warm by a chart that looks every 0.07 s, and a sampled and
// delayed copy of the temperature.
inline auto event_model() -> nimblecas::sim::Model {
    using namespace nimblecas;
    using namespace nimblecas::sim;
    const auto s = [](const std::string& name) { return Expr::symbol(name); };
    const auto num = [](double v) { return Expr::real(v); };
    Component ball;
    ball.name = "ball";
    ball.variables = {"h", "w"};
    ball.equations = {der(s("h")).add(num(-1).mul(s("w"))), der(s("w")).add(num(9.81))};
    ball.initial = {{"h", 1.0}, {"w", 0.0}};
    ball.events = {{.when = s("h"), .direction = -1, .assign = {{"w", num(-0.8).mul(s("w"))}}}};

    Component room;
    room.name = "room";
    room.variables = {"temp", "on"};
    room.equations = {der(s("temp"))
                          .add(num(-3).mul(s("on")))
                          .add(num(0.5).mul(s("temp")))};
    room.pins = {{"temp", Domain::output, "temp", ""}, {"on", Domain::input, "on", ""}};
    room.initial = {{"temp", 0.5}};

    const auto below = [&](double limit) { return num(limit).add(num(-1).mul(s("t"))); };
    const Chart chart{
        .inputs = {"t"},
        .memory = {{"switches", 0}},
        .regions = {{.name = "heater",
                     .states = {{.name = "off"}, {.name = "on"}},
                     .initial = 0,
                     .transitions = {{.from = 0, .to = 1, .guard = below(1),
                                      .actions = {{"switches", s("switches").add(num(1))}}},
                                     {.from = 1, .to = 0,
                                      .guard = s("t").add(num(-2))}}}}};
    const auto controller = chart_block("ctl", chart, 0.07, 0.01);
    // A held value of time passes 0.5 by a jump, at t = 0.6: an event acts at the jump.
    const Machine watch{.states = 2,
                        .inputs = {"level"},
                        .transitions = {{.from = 0, .to = 1,
                                         .guard = s("level").add(num(-0.5)), .actions = {}}}};
    // "twice" reads "copy" at the same instants and is listed before it: it acts after it.
    return {.components = {ball, room, controller.value_or(Component{}),
                           sampled_block("twice", Expr::integer(2).mul(Expr::symbol("u")), 0.11),
                           sampled_block("copy", Expr::symbol("u"), 0.11),
                           unit_delay("late", 0.11, -1), source("clock", time_symbol()),
                           sampled_block("held", Expr::symbol("u"), 0.3),
                           state_machine("m", watch).value_or(Component{})},
            .connections = {{"room.temp", "ctl.t"}, {"ctl.heater", "room.on"},
                            {"room.temp", "copy.u"}, {"room.temp", "late.u"},
                            {"clock.y", "held.u"}, {"held.y", "m.level"}, {"copy.y", "twice.u"}},
            .open = {}};
}

// A tank fed through a delay that follows a chain of two loops solved by iteration: y + y^3 / 4 = x for the
// drive, and a diode with its resistor. The held value jumps, and so the delayed one does 0.25 and 0.5 later.
inline auto loop_model() -> nimblecas::sim::Model {
    using namespace nimblecas;
    using namespace nimblecas::sim;
    const auto s = [](const std::string& name) { return Expr::symbol(name); };
    const auto num = [](double v) { return Expr::real(v); };
    Component cubic;
    cubic.name = "cubic";
    cubic.variables = {"y"};
    cubic.equations = {s("y").add(num(0.25).mul(s("y").mul(s("y")).mul(s("y")))).add(num(-1).mul(Expr::apply("sin", {Expr::integer(2).mul(time_symbol())})))};
    cubic.pins = {{"y", Domain::output, "y", ""}};
    return {.components = {cubic, sampled_block("held", Expr::symbol("u"), 0.3), transport_delay("pipe", 0.25, 0.5),
                           transport_delay("second", 0.25), integrator("tank", 0.1), sum_block("net", 1, -2),
                           voltage_source("s", Expr::apply("sin", {Expr::integer(5).mul(time_symbol())})), resistor("r", 10),
                           diode("d", 1e-6, 0.05), capacitor("c", 0.01), ground("g")},
            .connections = {{"cubic.y", "held.u"}, {"held.y", "pipe.u"}, {"pipe.y", "net.u1"}, {"tank.y", "second.u"},
                            {"second.y", "net.u2"}, {"net.y", "tank.u"}, {"s.p", "r.p"}, {"r.n", "d.p"}, {"d.n", "c.p"},
                            {"c.n", "s.n"}, {"g.p", "s.n"}},
            .open = {}};
}
