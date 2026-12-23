// @author Olumuyiwa Oluwasanmi

module nimblecas.multiphysics;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

namespace nimblecas::sim {

namespace {

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto num(double v) -> Expr { return Expr::real(v); }
auto neg(const Expr& e) -> Expr { return Expr::integer(-1).mul(e); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(neg(b)); }
auto times(const Expr& a, const Expr& b) -> Expr { return a.mul(b); }
auto over(const Expr& a, const Expr& b) -> Expr {
    return a.mul(Expr::power(b, Expr::integer(-1)));
}
auto squared(const Expr& a) -> Expr { return a.pow(Expr::integer(2)); }
auto half(const Expr& a) -> Expr { return num(0.5).mul(a); }
auto root(const Expr& a) -> Expr { return Expr::apply("sqrt", {a}); }

auto named(std::string name) -> Component {
    Component c;
    c.name = std::move(name);
    return c;
}

// A pin with variables called after it.
auto port(Component& c, const std::string& pin, Domain domain) -> std::pair<Expr, Expr> {
    const auto across = pin + "_x";
    const auto through = pin + "_f";
    c.variables.push_back(across);
    c.variables.push_back(through);
    c.pins.push_back({pin, domain, across, through});
    return {s(across), s(through)};
}

// Pins a and b through which one quantity passes: its drop is across(a) - across(b), into a.
struct Passage {
    Expr drop;
    Expr flow;
};
auto passage(Component& c, const std::string& a, const std::string& b, Domain domain) -> Passage {
    const auto [ax, af] = port(c, a, domain);
    const auto [bx, bf] = port(c, b, domain);
    c.equations.push_back(af.add(bf));
    return {.drop = minus(ax, bx), .flow = af};
}

auto variable(Component& c, const std::string& name) -> Expr {
    c.variables.push_back(name);
    return s(name);
}

auto parameter(Component& c, const std::string& name, double value) -> Expr {
    c.parameters.emplace_back(name, value);
    return s(name);
}

}  // namespace

auto reluctance(std::string name, double value) -> Component {
    auto c = named(std::move(name));
    const auto p = passage(c, "a", "b", Domain::magnetic);
    const auto flux = variable(c, "flux");
    const auto r = parameter(c, "r", value);
    c.equations.push_back(minus(p.drop, times(r, flux)));
    c.equations.push_back(minus(der(flux), p.flow));
    c.initial = {{"flux", 0.0}};
    c.stored = half(times(r, squared(flux)));
    return c;
}

auto saturable_core(std::string name, double r, double saturation) -> Component {
    auto c = named(std::move(name));
    const auto p = passage(c, "a", "b", Domain::magnetic);
    const auto flux = variable(c, "flux");
    const auto k = parameter(c, "r", r);
    const auto most = parameter(c, "saturation", saturation);
    const auto ratio = squared(over(flux, most));
    c.equations.push_back(minus(p.drop, times(times(k, flux), Expr::integer(1).add(ratio))));
    c.equations.push_back(minus(der(flux), p.flow));
    c.initial = {{"flux", 0.0}};
    c.stored = times(times(k, squared(flux)), half(Expr::integer(1).add(half(ratio))));
    return c;
}

auto winding(std::string name, double turns) -> Component {
    auto c = named(std::move(name));
    const auto e = passage(c, "p", "n", Domain::electrical);
    const auto m = passage(c, "a", "b", Domain::magnetic);
    const auto n = parameter(c, "turns", turns);
    c.equations.push_back(minus(e.drop, times(n, m.flow)));
    c.equations.push_back(m.drop.add(times(n, e.flow)));
    return c;
}

auto magnetic_ground(std::string name) -> Component {
    auto c = named(std::move(name));
    c.equations = {port(c, "port", Domain::magnetic).first};
    return c;
}

auto electromagnet(std::string name, double permeability, double area, double gap) -> Component {
    auto c = named(std::move(name));
    const auto m = passage(c, "a", "b", Domain::magnetic);
    const auto [x, f] = port(c, "flange", Domain::translational);
    const auto flux = variable(c, "flux");
    const auto mu = parameter(c, "mu", permeability);
    const auto a = parameter(c, "area", area);
    const auto g = parameter(c, "gap", gap);
    const auto reluctance_of_gap = over(minus(g, x), times(mu, a));
    c.equations.push_back(minus(m.drop, times(reluctance_of_gap, flux)));
    c.equations.push_back(minus(der(flux), m.flow));
    // The force into the component, from the energy flux^2 (gap - x) / (2 mu area).
    c.equations.push_back(f.add(half(over(squared(flux), times(mu, a)))));
    c.initial = {{"flux", 0.0}};
    c.stored = half(times(reluctance_of_gap, squared(flux)));
    return c;
}

auto thermistor(std::string name, double r0, double beta, double t0) -> Component {
    auto c = named(std::move(name));
    const auto e = passage(c, "p", "n", Domain::electrical);
    const auto [t, q] = port(c, "port", Domain::thermal);
    const auto r = parameter(c, "r0", r0);
    const auto b = parameter(c, "beta", beta);
    const auto base = parameter(c, "t0", t0);
    const auto exponent = times(b, minus(over(Expr::integer(1), t), over(Expr::integer(1), base)));
    c.equations.push_back(
        minus(e.drop, times(times(r, Expr::apply("exp", {exponent})), e.flow)));
    c.equations.push_back(q.add(times(e.drop, e.flow)));
    return c;
}

auto thermoelectric(std::string name, double seebeck, double resistance, double conductance)
    -> Component {
    auto c = named(std::move(name));
    const auto e = passage(c, "p", "n", Domain::electrical);
    const auto [ta, qa] = port(c, "a", Domain::thermal);
    const auto [tb, qb] = port(c, "b", Domain::thermal);
    const auto alpha = parameter(c, "seebeck", seebeck);
    const auto r = parameter(c, "r", resistance);
    const auto k = parameter(c, "k", conductance);
    const auto joule = half(times(r, squared(e.flow)));
    const auto conducted = times(k, minus(ta, tb));
    c.equations.push_back(minus(e.drop, times(r, e.flow).add(times(alpha, minus(ta, tb)))));
    c.equations.push_back(
        minus(qa, minus(conducted, times(times(alpha, e.flow), ta).add(joule))));
    c.equations.push_back(
        minus(qb, minus(minus(times(times(alpha, e.flow), tb), joule), conducted)));
    return c;
}

auto heated_pipe(std::string name, double resistance) -> Component {
    auto c = named(std::move(name));
    const auto f = passage(c, "a", "b", Domain::fluid);
    const auto [t, q] = port(c, "port", Domain::thermal);
    const auto r = parameter(c, "r", resistance);
    c.equations.push_back(minus(f.drop, times(r, f.flow)));
    c.equations.push_back(q.add(times(r, squared(f.flow))));
    return c;
}

auto piezo(std::string name, double stiffness, double coupling, double capacitance) -> Component {
    auto c = named(std::move(name));
    const auto e = passage(c, "p", "n", Domain::electrical);
    const auto [ax, af] = port(c, "a", Domain::translational);
    const auto [bx, bf] = port(c, "b", Domain::translational);
    const auto k = parameter(c, "k", stiffness);
    const auto g = parameter(c, "coupling", coupling);
    const auto cap = parameter(c, "c", capacitance);
    const auto v = variable(c, "v");
    const auto x = variable(c, "x");
    c.equations.push_back(minus(v, e.drop));
    c.equations.push_back(minus(x, minus(bx, ax)));
    c.equations.push_back(minus(bf, minus(times(k, x), times(g, v))));
    c.equations.push_back(af.add(bf));
    c.equations.push_back(minus(e.flow, times(g, der(x)).add(times(cap, der(v)))));
    c.initial = {{"v", 0.0}};
    c.stored = half(times(k, squared(x))).add(half(times(cap, squared(v))));
    return c;
}

auto piston(std::string name, double area) -> Component {
    auto c = named(std::move(name));
    const auto [p, q] = port(c, "port", Domain::fluid);
    const auto [x, f] = port(c, "flange", Domain::translational);
    const auto a = parameter(c, "area", area);
    c.equations.push_back(minus(q, times(a, der(x))));
    c.equations.push_back(f.add(times(p, a)));
    return c;
}

auto orifice(std::string name, double k, double smoothing) -> Component {
    auto c = named(std::move(name));
    const auto f = passage(c, "a", "b", Domain::fluid);
    const auto gain = parameter(c, "k", k);
    const auto small = parameter(c, "smoothing", smoothing);
    const auto quartic = root(root(squared(f.drop).add(squared(small))));
    c.equations.push_back(minus(f.flow, over(times(gain, f.drop), quartic)));
    c.loss = times(f.drop, f.flow);
    return c;
}

auto accumulator(std::string name, double compliance, double p0) -> Component {
    auto c = named(std::move(name));
    const auto [p, q] = port(c, "port", Domain::fluid);
    const auto k = parameter(c, "c", compliance);
    c.equations.push_back(minus(q, times(k, der(p))));
    c.initial = {{"port_x", p0}};
    c.stored = half(times(k, squared(p)));
    return c;
}

auto gas_volume(std::string name, double volume, double gas_constant, double temperature, double p0)
    -> Component {
    auto c = named(std::move(name));
    const auto [p, m] = port(c, "port", Domain::pneumatic);
    const auto v = parameter(c, "volume", volume);
    const auto r = parameter(c, "r", gas_constant);
    const auto t = parameter(c, "t", temperature);
    const auto mass = variable(c, "mass");
    c.equations.push_back(minus(times(times(mass, r), t), times(p, v)));
    c.equations.push_back(minus(der(mass), m));
    c.initial = {{"port_x", p0}};
    c.guesses = {{"mass", p0 * volume / (gas_constant * temperature)}};
    return c;
}

auto gas_restriction(std::string name, double conductance) -> Component {
    auto c = named(std::move(name));
    const auto f = passage(c, "a", "b", Domain::pneumatic);
    const auto g = parameter(c, "g", conductance);
    c.equations.push_back(minus(f.flow, times(g, f.drop)));
    return c;
}

auto gas_reservoir(std::string name, double pressure) -> Component {
    auto c = named(std::move(name));
    const auto p = port(c, "port", Domain::pneumatic).first;
    c.equations = {minus(p, parameter(c, "p", pressure))};
    return c;
}

auto species(std::string name, double volume, double c0) -> Component {
    auto c = named(std::move(name));
    const auto [amount, flow] = port(c, "port", Domain::chemical);
    const auto v = parameter(c, "volume", volume);
    c.equations.push_back(minus(flow, times(v, der(amount))));
    c.initial = {{"port_x", c0}};
    return c;
}

auto reaction(std::string name, double volume, double forward, double backward,
              std::span<const unsigned> reactants, std::span<const unsigned> products)
    -> Result<Component> {
    const auto none = [](unsigned n) { return n == 0; };
    if (reactants.empty() || std::ranges::any_of(reactants, none) ||
        std::ranges::any_of(products, none)) {
        return make_error<Component>(MathError::domain_error);
    }
    auto c = named(std::move(name));
    const auto v = parameter(c, "volume", volume);
    const auto kf = parameter(c, "forward", forward);
    const auto kb = parameter(c, "backward", backward);
    const auto rate = variable(c, "rate");
    const auto side = [&](const std::string& prefix, std::span<const unsigned> numbers,
                          const Expr& k, double sign) {
        Expr product = k;
        std::size_t i = 0;
        for (const unsigned nu : numbers) {
            const auto [amount, flow] = port(c, prefix + std::to_string(i++), Domain::chemical);
            product = times(product, amount.pow(Expr::integer(nu)));
            c.equations.push_back(
                minus(flow, times(num(sign * static_cast<double>(nu)), times(v, rate))));
        }
        return product;
    };
    const auto ahead = side("r", reactants, kf, 1.0);
    const auto back = side("p", products, kb, -1.0);
    c.equations.push_back(minus(rate, minus(ahead, back)));
    return c;
}

auto arrhenius_reaction(std::string name, double volume, double factor, double activation,
                        double heat) -> Component {
    auto c = named(std::move(name));
    const auto [a, fa] = port(c, "r0", Domain::chemical);
    const auto [b, fb] = port(c, "p0", Domain::chemical);
    const auto [t, q] = port(c, "port", Domain::thermal);
    const auto v = parameter(c, "volume", volume);
    const auto k = parameter(c, "factor", factor);
    const auto ea = parameter(c, "activation", activation);
    const auto h = parameter(c, "heat", heat);
    const auto gas = parameter(c, "gas_constant", 8.31446261815324);
    const auto rate = variable(c, "rate");
    c.equations.push_back(minus(
        rate, times(times(k, Expr::apply("exp", {neg(over(ea, times(gas, t)))})), a)));
    c.equations.push_back(minus(fa, times(v, rate)));
    c.equations.push_back(fb.add(times(v, rate)));
    const auto released = times(times(h, v), rate);
    c.equations.push_back(q.add(released));
    c.supply = released;
    return c;
}

namespace {

// The coordinates of one end, and the force into the component along each.
auto corner(Component& c, const std::string& prefix, std::span<const std::string> axes)
    -> std::vector<std::pair<Expr, Expr>> {
    std::vector<std::pair<Expr, Expr>> out;
    for (const auto& axis : axes) {
        out.push_back(port(c, prefix + axis, Domain::translational));
    }
    return out;
}

// A point mass with a pin per coordinate; gravity against the last.
auto point_mass(std::string name, double m, std::span<const std::string> axes,
                std::span<const double> position, std::span<const double> velocity, double gravity)
    -> Component {
    auto c = named(std::move(name));
    const auto mass_value = parameter(c, "m", m);
    const auto g = parameter(c, "g", gravity);
    auto at = position.begin();
    auto speed = velocity.begin();
    std::size_t left = axes.size();
    std::vector<Expr> kinetic;
    for (const auto& axis : axes) {
        const auto [x, f] = port(c, axis, Domain::translational);
        const auto u = variable(c, "d" + axis);
        const bool up = --left == 0;
        c.equations.push_back(minus(u, der(x)));
        const auto weight = times(mass_value, g);
        c.equations.push_back(
            minus(times(mass_value, der(u)), up ? minus(f, weight) : f));
        c.initial.emplace_back(axis + "_x", *at++);
        c.initial.emplace_back("d" + axis, *speed++);
        kinetic.push_back(half(times(mass_value, squared(u))));
        if (up) {
            kinetic.push_back(times(weight, x));
        }
    }
    c.stored = Expr::sum(std::move(kinetic));
    return c;
}

auto anchor(std::string name, std::span<const std::string> axes, std::span<const double> position)
    -> Component {
    auto c = named(std::move(name));
    auto at = position.begin();
    for (const auto& axis : axes) {
        const auto x = port(c, axis, Domain::translational).first;
        c.equations.push_back(minus(x, parameter(c, axis + "0", *at++)));
    }
    return c;
}

// The distance squared between the ends and the forces tension (a - b) into a, against into b.
auto link(Component& c, std::span<const std::string> axes, const Expr& tension) -> Expr {
    const auto a = corner(c, "a", axes);
    const auto b = corner(c, "b", axes);
    std::vector<Expr> squares;
    auto other = b.begin();
    for (const auto& [x, f] : a) {
        const auto apart = minus(x, other->first);
        c.equations.push_back(minus(f, times(tension, apart)));
        c.equations.push_back(f.add(other->second));
        squares.push_back(squared(apart));
        ++other;
    }
    return Expr::sum(std::move(squares));
}

const std::array<std::string, 2> plane{"x", "y"};
const std::array<std::string, 3> space{"x", "y", "z"};

auto rod(std::string name, double length, std::span<const std::string> axes) -> Component {
    auto c = named(std::move(name));
    const auto tension = variable(c, "tension");
    const auto l = parameter(c, "length", length);
    const auto apart = link(c, axes, tension);
    c.equations.push_back(minus(apart, squared(l)));
    return c;
}

}  // namespace

auto point_mass_2d(std::string name, double m, double x0, double y0, double u0, double w0,
                   double gravity) -> Component {
    const std::array<double, 2> at{x0, y0};
    const std::array<double, 2> speed{u0, w0};
    return point_mass(std::move(name), m, plane, at, speed, gravity);
}

auto point_mass_3d(std::string name, double m, std::array<double, 3> position,
                   std::array<double, 3> velocity, double gravity) -> Component {
    return point_mass(std::move(name), m, space, position, velocity, gravity);
}

auto anchor_2d(std::string name, double x, double y) -> Component {
    const std::array<double, 2> at{x, y};
    return anchor(std::move(name), plane, at);
}

auto anchor_3d(std::string name, std::array<double, 3> position) -> Component {
    return anchor(std::move(name), space, position);
}

auto rod_2d(std::string name, double length) -> Component {
    return rod(std::move(name), length, plane);
}

auto rod_3d(std::string name, double length) -> Component {
    return rod(std::move(name), length, space);
}

auto spring_2d(std::string name, double stiffness, double length) -> Component {
    auto c = named(std::move(name));
    const auto k = parameter(c, "k", stiffness);
    const auto l = parameter(c, "length", length);
    const auto distance = variable(c, "distance");
    const auto pull = variable(c, "pull");  // force per unit of distance
    c.equations.push_back(minus(times(pull, distance), times(k, minus(distance, l))));
    const auto apart = link(c, plane, pull);
    c.equations.push_back(minus(distance, root(apart)));
    c.guesses = {{"distance", length > 0.0 ? length : 1.0}};
    c.stored = half(times(k, squared(minus(distance, l))));
    return c;
}

auto rigid_body_2d(std::string name, double m, double inertia, double rx, double ry, double x0,
                   double y0, double angle0, double gravity) -> Component {
    auto c = named(std::move(name));
    const auto [px, fx] = port(c, "px", Domain::translational);
    const auto [py, fy] = port(c, "py", Domain::translational);
    const auto mass_value = parameter(c, "m", m);
    const auto j = parameter(c, "j", inertia);
    const auto ax = parameter(c, "rx", rx);
    const auto ay = parameter(c, "ry", ry);
    const auto g = parameter(c, "g", gravity);
    const auto x = variable(c, "x");
    const auto y = variable(c, "y");
    const auto angle = variable(c, "angle");
    const auto u = variable(c, "u");
    const auto w = variable(c, "w");
    const auto omega = variable(c, "omega");
    const auto cosine = Expr::apply("cos", {angle});
    const auto sine = Expr::apply("sin", {angle});
    const auto arm_x = minus(times(cosine, ax), times(sine, ay));
    const auto arm_y = times(sine, ax).add(times(cosine, ay));
    c.equations.push_back(minus(px, x.add(arm_x)));
    c.equations.push_back(minus(py, y.add(arm_y)));
    c.equations.push_back(minus(u, der(x)));
    c.equations.push_back(minus(w, der(y)));
    c.equations.push_back(minus(omega, der(angle)));
    c.equations.push_back(minus(times(mass_value, der(u)), fx));
    c.equations.push_back(minus(times(mass_value, der(w)), minus(fy, times(mass_value, g))));
    c.equations.push_back(minus(times(j, der(omega)), minus(times(arm_x, fy), times(arm_y, fx))));
    c.initial = {{"x", x0}, {"y", y0}, {"angle", angle0}, {"u", 0.0}, {"w", 0.0}, {"omega", 0.0}};
    c.stored = half(times(mass_value, squared(u).add(squared(w))))
                   .add(half(times(j, squared(omega))))
                   .add(times(times(mass_value, g), y));
    return c;
}

}  // namespace nimblecas::sim
