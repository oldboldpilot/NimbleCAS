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
