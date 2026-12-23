// @author Olumuyiwa Oluwasanmi

module nimblecas.fields;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.eigensolve;
import nimblecas.collocation;

namespace nimblecas::sim {

namespace {

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto num(double v) -> Expr { return Expr::real(v); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto half(const Expr& a) -> Expr { return num(0.5).mul(a); }

auto positive(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return v > 0.0 && std::isfinite(v); });
}

auto parameter(Component& c, const std::string& name, double value) -> Expr {
    c.parameters.emplace_back(name, value);
    return s(name);
}

auto variable(Component& c, const std::string& name) -> Expr {
    c.variables.push_back(name);
    return s(name);
}

auto port(Component& c, const std::string& pin, Domain domain) -> std::pair<Expr, Expr> {
    const auto across = variable(c, pin + "_x");
    const auto through = variable(c, pin + "_f");
    c.pins.push_back({pin, domain, pin + "_x", pin + "_f"});
    return {across, through};
}

// The nodes of a rod: names, and the sum of the terms of each node's balance.
struct Nodes {
    std::vector<Expr> value;
    std::vector<std::vector<Expr>> balance;
};

auto nodes(Component& c, const std::string& prefix, std::size_t elements,
           const std::function<double(std::size_t)>& initial) -> Nodes {
    Nodes out;
    for (std::size_t i = 0; i <= elements; ++i) {
        const auto name = prefix + std::to_string(i);
        out.value.push_back(variable(c, name));
        out.balance.emplace_back();
        c.initial.emplace_back(name, initial(i));
    }
    return out;
}

// The pins hold the end values, and what flows in through them enters the end balances.
auto ends(Component& c, Nodes& n, Domain domain) -> void {
    const auto [a, qa] = port(c, "a", domain);
    const auto [b, qb] = port(c, "b", domain);
    c.equations.push_back(minus(a, n.value.front()));
    c.equations.push_back(minus(b, n.value.back()));
    n.balance.front().push_back(Expr::integer(-1).mul(qa));
    n.balance.back().push_back(Expr::integer(-1).mul(qb));
}

auto close(Component& c, Nodes& n) -> void {
    for (auto& terms : n.balance) {
        c.equations.push_back(Expr::sum(std::move(terms)));
    }
}

auto rod_ok(const Rod& rod) -> bool {
    return rod.elements >= 1 && rod.elements <= max_elements &&
           positive({rod.length, rod.area, rod.conductivity, rod.capacity}) &&
           std::isfinite(rod.temperature);
}

struct Heated {
    Component component;
    Nodes node;
};

// The conduction and storage terms, without the balances closed.
auto conduction(std::string name, const Rod& rod) -> Heated {
    Heated out;
    Component& c = out.component;
    c.name = std::move(name);
    const double h = rod.length / static_cast<double>(rod.elements);
    const auto k = parameter(c, "k", rod.conductivity * rod.area / h);  // conductance
    const auto m = parameter(c, "m", rod.capacity * rod.area * h);      // capacity of an element
    out.node = nodes(c, "T", rod.elements, [&](std::size_t) { return rod.temperature; });
    ends(c, out.node, Domain::thermal);
    std::vector<Expr> stored;
    for (std::size_t e = 0; e < rod.elements; ++e) {
        const auto& left = out.node.value.at(e);
        const auto& right = out.node.value.at(e + 1);
        const auto flow = k.mul(minus(left, right));
        const auto sixth = m.mul(Expr::rational(1, 6).value_or(num(1.0 / 6.0)));
        out.node.balance.at(e).push_back(flow);
        out.node.balance.at(e).push_back(sixth.mul(Expr::integer(2).mul(der(left)).add(der(right))));
        out.node.balance.at(e + 1).push_back(Expr::integer(-1).mul(flow));
        out.node.balance.at(e + 1).push_back(
            sixth.mul(der(left).add(Expr::integer(2).mul(der(right)))));
        stored.push_back(half(m.mul(left.add(right))));
    }
    c.stored = Expr::sum(std::move(stored));
    return out;
}

}  // namespace

auto heat_rod(std::string name, const Rod& rod) -> Result<Component> {
    if (!rod_ok(rod)) {
        return make_error<Component>(MathError::domain_error);
    }
    auto h = conduction(std::move(name), rod);
    close(h.component, h.node);
    return std::move(h.component);
}

auto electrothermal_rod(std::string name, const Rod& rod, double resistivity, double coefficient,
                        double reference) -> Result<Component> {
    if (!rod_ok(rod) || !positive({resistivity}) || !std::isfinite(coefficient + reference)) {
        return make_error<Component>(MathError::domain_error);
    }
    auto h = conduction(std::move(name), rod);
    Component& c = h.component;
    const auto [vp, ip] = port(c, "p", Domain::electrical);
    const auto [vn, in] = port(c, "n", Domain::electrical);
    const double step = rod.length / static_cast<double>(rod.elements);
    const auto r = parameter(c, "r", resistivity * step / rod.area);  // of an element
    const auto alpha = parameter(c, "alpha", coefficient);
    const auto base = parameter(c, "reference", reference);
    c.equations.push_back(ip.add(in));
    std::vector<Expr> drops{minus(vn, vp)};
    for (std::size_t e = 0; e < rod.elements; ++e) {
        const auto mean = half(h.node.value.at(e).add(h.node.value.at(e + 1)));
        const auto resistance = r.mul(Expr::integer(1).add(alpha.mul(minus(mean, base))));
        drops.push_back(resistance.mul(ip));
        const auto heat = half(resistance.mul(ip).mul(ip));
        h.node.balance.at(e).push_back(Expr::integer(-1).mul(heat));
        h.node.balance.at(e + 1).push_back(Expr::integer(-1).mul(heat));
    }
    c.equations.push_back(Expr::sum(std::move(drops)));
    close(c, h.node);
    return std::move(c);
}

auto thermoelastic_bar(std::string name, const Rod& rod, double expansion, double young)
    -> Result<Component> {
    if (!rod_ok(rod) || !positive({young}) || !std::isfinite(expansion)) {
        return make_error<Component>(MathError::domain_error);
    }
    auto h = conduction(std::move(name), rod);
    Component& c = h.component;
    const auto [left, fl] = port(c, "left", Domain::translational);
    const auto [right, fr] = port(c, "right", Domain::translational);
    const double step = rod.length / static_cast<double>(rod.elements);
    const auto a = parameter(c, "expansion", expansion * step);  // per degree of an element
    const auto compliance = parameter(c, "compliance", rod.length / (young * rod.area));
    const auto base = parameter(c, "start", rod.temperature);
    const auto growth = variable(c, "growth");
    std::vector<Expr> sum{growth};
    // The rate of growth from the node rates, which the simulation knows.
    std::vector<Expr> rate;
    for (std::size_t e = 0; e < rod.elements; ++e) {
        const auto mean = half(h.node.value.at(e).add(h.node.value.at(e + 1)));
        sum.push_back(Expr::integer(-1).mul(a.mul(minus(mean, base))));
        rate.push_back(a.mul(half(der(h.node.value.at(e)).add(der(h.node.value.at(e + 1))))));
    }
    c.equations.push_back(Expr::sum(std::move(sum)));
    c.equations.push_back(fl.add(fr));
    c.equations.push_back(minus(minus(right, left), growth.add(compliance.mul(fr))));
    close(c, h.node);
    c.stored = c.stored.add(half(compliance.mul(fr).mul(fr)));
    c.supply = Expr::integer(-1).mul(fr).mul(Expr::sum(std::move(rate)));
    return std::move(c);
}

auto cantilever(std::string name, const Beam& beam) -> Result<Component> {
    if (beam.elements < 1 || beam.elements > 20 ||
        !positive({beam.length, beam.rigidity, beam.line_density})) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const double h = beam.length / static_cast<double>(beam.elements);
    const auto [tip, force] = port(c, "tip", Domain::translational);
    // Element matrices for (w_left, slope_left, w_right, slope_right).
    const std::array<std::array<double, 4>, 4> stiff{{{12, 6 * h, -12, 6 * h},
                                                      {6 * h, 4 * h * h, -6 * h, 2 * h * h},
                                                      {-12, -6 * h, 12, -6 * h},
                                                      {6 * h, 2 * h * h, -6 * h, 4 * h * h}}};
    const std::array<std::array<double, 4>, 4> mass{{{156, 22 * h, 54, -13 * h},
                                                     {22 * h, 4 * h * h, 13 * h, -3 * h * h},
                                                     {54, 13 * h, 156, -22 * h},
                                                     {-13 * h, -3 * h * h, -22 * h, 4 * h * h}}};
    const double k = beam.rigidity / (h * h * h);
    const double m = beam.line_density * h / 420.0;
    // Displacements and speeds by node; the clamped node holds zero.
    std::vector<Expr> q{Expr::integer(0), Expr::integer(0)};
    std::vector<Expr> v{Expr::integer(0), Expr::integer(0)};
    for (std::size_t i = 1; i <= beam.elements; ++i) {
        for (const std::string& kind : {std::string{"w"}, std::string{"s"}}) {
            const auto at = kind + std::to_string(i);
            q.push_back(variable(c, at));
            v.push_back(variable(c, "d" + at));
            c.equations.push_back(minus(v.back(), der(q.back())));
            c.initial.emplace_back(at, 0.0);
            c.initial.emplace_back("d" + at, 0.0);
        }
    }
    std::vector<std::vector<Expr>> balance(q.size());
    std::vector<Expr> energy;
    for (std::size_t e = 0; e < beam.elements; ++e) {
        auto matrix_k = stiff.begin();
        auto matrix_m = mass.begin();
        for (std::size_t i = 0; i < 4; ++i, ++matrix_k, ++matrix_m) {
            const std::size_t row = 2 * e + i;
            auto kv = matrix_k->begin();
            auto mv = matrix_m->begin();
            for (std::size_t j = 0; j < 4; ++j) {
                const std::size_t col = 2 * e + j;
                const auto stiffness = num(k * *kv++);
                const auto inertia = num(m * *mv++);
                if (col < 2) {
                    continue;  // clamped
                }
                balance.at(row).push_back(stiffness.mul(q.at(col)));
                balance.at(row).push_back(inertia.mul(der(v.at(col))));
                if (row >= 2) {
                    energy.push_back(half(stiffness.mul(q.at(row)).mul(q.at(col))));
                    energy.push_back(half(inertia.mul(v.at(row)).mul(v.at(col))));
                }
            }
        }
    }
    const std::size_t tip_row = 2 * beam.elements;
    balance.at(tip_row).push_back(Expr::integer(-1).mul(force));
    c.equations.push_back(minus(tip, q.at(tip_row)));
    for (auto& terms : balance | std::views::drop(2)) {
        c.equations.push_back(Expr::sum(std::move(terms)));
    }
    c.stored = Expr::sum(std::move(energy));
    return c;
}

auto reaction_diffusion(std::string name, std::size_t elements, double length, double area,
                        double diffusivity, const Expr& reaction,
                        const std::function<double(double)>& initial) -> Result<Component> {
    if (elements < 1 || elements > max_elements || !positive({length, area, diffusivity}) ||
        !initial) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const double h = length / static_cast<double>(elements);
    const auto k = parameter(c, "k", diffusivity * area / h);
    const auto volume = parameter(c, "volume", area * h);
    auto n = nodes(c, "u", elements,
                   [&](std::size_t i) { return initial(static_cast<double>(i) * h); });
    ends(c, n, Domain::chemical);
    for (std::size_t e = 0; e < elements; ++e) {
        const auto flow = k.mul(minus(n.value.at(e), n.value.at(e + 1)));
        n.balance.at(e).push_back(flow);
        n.balance.at(e + 1).push_back(Expr::integer(-1).mul(flow));
    }
    std::size_t i = 0;
    for (const auto& u : n.value) {
        const bool end = i == 0 || i == elements;
        const auto cell = end ? half(volume) : volume;
        n.balance.at(i).push_back(cell.mul(minus(der(u), substitute(reaction, s("u"), u))));
        ++i;
    }
    close(c, n);
    return c;
}

auto spectral_rod(std::string name, std::size_t degree, double length, double diffusivity,
                  double conductance, const std::function<double(double)>& initial)
    -> Result<Component> {
    if (degree < 2 || degree > 40 || !positive({length, diffusivity, conductance}) || !initial) {
        return make_error<Component>(MathError::domain_error);
    }
    std::vector<double> x;
    for (std::size_t j = 0; j <= degree; ++j) {
        x.push_back(0.5 * length *
                    (1.0 - std::cos(std::numbers::pi * static_cast<double>(j) /
                                    static_cast<double>(degree))));
    }
    return differentiation_matrix(x, 1).and_then([&](const DenseMatrix& first) {
        return differentiation_matrix(x, 2).transform([&](const DenseMatrix& second) {
            Component c;
            c.name = std::move(name);
            const auto d = parameter(c, "d", diffusivity);
            const auto g = parameter(c, "g", conductance);
            std::vector<Expr> u;
            for (std::size_t j = 0; j <= degree; ++j) {
                const auto at = "u" + std::to_string(j);
                u.push_back(variable(c, at));
                if (j > 0 && j < degree) {
                    c.initial.emplace_back(at, initial(x.at(j)));
                }
            }
            const auto [a, qa] = port(c, "a", Domain::thermal);
            const auto [b, qb] = port(c, "b", Domain::thermal);
            c.equations.push_back(minus(a, u.front()));
            c.equations.push_back(minus(b, u.back()));
            const auto applied = [&](const DenseMatrix& matrix, std::size_t row) {
                std::vector<Expr> terms;
                std::size_t col = 0;
                for (const auto& entry : matrix.row(row)) {
                    terms.push_back(num(entry.real()).mul(u.at(col++)));
                }
                return Expr::sum(std::move(terms));
            };
            for (std::size_t j = 1; j < degree; ++j) {
                c.equations.push_back(minus(der(u.at(j)), d.mul(applied(second, j))));
            }
            // Into the component: against the gradient at x = 0, along it at x = length.
            c.equations.push_back(qa.add(g.mul(applied(first, 0))));
            c.equations.push_back(minus(qb, g.mul(applied(first, degree))));
            return c;
        });
    });
}

auto fluid_line(std::string name, const Line& line) -> Result<Component> {
    if (line.sections < 1 || line.sections > max_elements ||
        !positive({line.length, line.area, line.density, line.bulk_modulus}) ||
        !(line.resistance >= 0.0) || !std::isfinite(line.resistance + line.pressure)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const double h = line.length / static_cast<double>(line.sections);
    const auto inertance = parameter(c, "inertance", line.density * h / line.area);
    const auto compliance = parameter(c, "compliance", line.area * h / line.bulk_modulus);
    const auto r = parameter(c, "r", line.resistance * h);
    auto n = nodes(c, "p", line.sections, [&](std::size_t) { return line.pressure; });
    ends(c, n, Domain::fluid);
    std::vector<Expr> energy;
    for (std::size_t i = 0; i < line.sections; ++i) {
        const auto name_q = "q" + std::to_string(i);
        const auto q = variable(c, name_q);
        c.initial.emplace_back(name_q, 0.0);
        c.equations.push_back(
            minus(inertance.mul(der(q)),
                  minus(minus(n.value.at(i), n.value.at(i + 1)), r.mul(q))));
        n.balance.at(i).push_back(q);
        n.balance.at(i + 1).push_back(Expr::integer(-1).mul(q));
        energy.push_back(half(inertance.mul(q).mul(q)));
    }
    std::size_t i = 0;
    std::vector<Expr> losses;
    for (const auto& p : n.value) {
        const bool end = i == 0 || i == line.sections;
        const auto cell = end ? half(compliance) : compliance;
        n.balance.at(i++).push_back(cell.mul(der(p)));
        energy.push_back(half(cell.mul(p).mul(p)));
    }
    for (std::size_t k = 0; k < line.sections; ++k) {
        const auto q = s("q" + std::to_string(k));
        losses.push_back(r.mul(q).mul(q));
    }
    close(c, n);
    c.stored = Expr::sum(std::move(energy));
    c.loss = Expr::sum(std::move(losses));
    return c;
}

}  // namespace nimblecas::sim
