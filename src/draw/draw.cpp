// The implementation of nimblecas.draw.
// @author Olumuyiwa Oluwasanmi

module nimblecas.draw;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.space_plot;
import nimblecas.diagram;

namespace nimblecas::draw {

namespace {

// pi and e may appear without being variables.
auto constant(const std::string& name) -> std::optional<double> {
    if (name == "pi") {
        return std::numbers::pi;
    }
    if (name == "e") {
        return std::numbers::e;
    }
    return std::nullopt;
}

auto parts_of(const Expr& e) -> std::vector<Expr> {
    if (const auto a = get_ref<AddNode>(e.node().value)) {
        return a->get().terms;
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return m->get().factors;
    }
    if (const auto p = get_ref<PowerNode>(e.node().value)) {
        return {p->get().base, p->get().exponent};
    }
    if (const auto f = get_ref<FunctionNode>(e.node().value)) {
        return f->get().args;
    }
    return {};
}

// Whether every symbol is one of the variables or a constant.
auto closed(const Expr& e, std::span<const std::string_view> variables) -> bool {
    if (const auto s = get_ref<SymbolNode>(e.node().value)) {
        return std::ranges::contains(variables, std::string_view{s->get().name}) || constant(s->get().name).has_value();
    }
    return std::ranges::all_of(parts_of(e), [&](const Expr& part) { return closed(part, variables); });
}

auto check(std::initializer_list<std::reference_wrapper<const Expr>> expressions,
           std::initializer_list<std::string_view> variables) -> std::optional<MathError> {
    const std::vector<std::string_view> names{variables};
    for (const std::string_view v : names) {
        if (v.empty() || std::ranges::count(names, v) != 1) {
            return MathError::domain_error;
        }
    }
    for (const Expr& e : expressions) {
        if (e.size() > 2000) {
            return MathError::not_implemented;
        }
        if (!closed(e, names)) {
            return MathError::domain_error;
        }
    }
    return std::nullopt;
}

auto value_or_gap(const Expr& e, const std::unordered_map<std::string, double>& at) -> double {
    return eval_double(e, at).value_or(std::numeric_limits<double>::quiet_NaN());
}

auto bindings_of(std::initializer_list<std::string_view> variables) -> std::unordered_map<std::string, double> {
    std::unordered_map<std::string, double> out{{"pi", std::numbers::pi}, {"e", std::numbers::e}};
    for (const std::string_view v : variables) {
        out.insert_or_assign(std::string{v}, 0.0);
    }
    return out;
}

auto one_variable(const Expr& f, std::string_view x) -> plot::Function {
    return [f, name = std::string{x}, at = bindings_of({x})](double v) mutable {
        at[name] = v;
        return value_or_gap(f, at);
    };
}

auto two_variables(const Expr& f, std::string_view x, std::string_view y) -> plot::Field {
    return [f, first = std::string{x}, second = std::string{y}, at = bindings_of({x, y})](double u, double v) mutable {
        at[first] = u;
        at[second] = v;
        return value_or_gap(f, at);
    };
}

// The options with the names of the variables where they name no axis.
auto labelled(plot::Options o, std::string_view x, std::string_view y) -> plot::Options {
    o.x_label = o.x_label.empty() ? std::string{x} : o.x_label;
    o.y_label = o.y_label.empty() ? std::string{y} : o.y_label;
    return o;
}
// In space the axes have the names x and y from the start.
auto space_labels(space_plot::Options3 o, std::string_view x, std::string_view y) -> space_plot::Options3 {
    o.x_label = o.x_label == "x" ? std::string{x} : o.x_label;
    o.y_label = o.y_label == "y" ? std::string{y} : o.y_label;
    return o;
}

auto functions_plot(const std::vector<Expr>& fs, std::string_view x, double a, double b, plot::Options o)
    -> Result<Scene> {
    if (fs.empty() || fs.size() > 16) {
        return make_error<Scene>(MathError::domain_error);
    }
    o = labelled(std::move(o), x, "");
    for (const Expr& f : fs) {
        if (const auto bad = check({f}, {x})) {
            return make_error<Scene>(*bad);
        }
    }
    plot::Plot p(std::move(o));
    for (const Expr& f : fs) {
        p.function(one_variable(f, x), a, b, fs.size() > 1 ? f.to_string() : std::string{});
    }
    return p.render();
}

enum class Field2 : std::uint8_t { contour, filled, density, implicit };

auto field_plot(Field2 kind, const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0,
                double y1, const plot::Options& options) -> Result<Scene> {
    if (const auto bad = check({f}, {x, y})) {
        return make_error<Scene>(*bad);
    }
    const plot::Field field = two_variables(f, x, y);
    if (kind == Field2::implicit) {
        return plot::Plot(labelled(options, x, y)).implicit(field, x0, x1, y0, y1).render();
    }
    const std::size_t points = kind == Field2::density ? 201 : 101;
    const auto grid = plot::sample_grid(field, x0, x1, y0, y1, points, points);
    if (!grid) {
        return make_error<Scene>(grid.error());
    }
    switch (kind) {
        case Field2::contour: return plot::Plot(labelled(options, x, y)).contour(*grid).render();
        case Field2::filled: return plot::Plot(labelled(options, x, y)).filled_contour(*grid).render();
        default: return plot::Plot(labelled(options, x, y)).heat_map(*grid).render();
    }
}

auto flow_plot(bool stream, const Expr& u, const Expr& v, std::string_view x, double x0, double x1,
               std::string_view y, double y0, double y1, const plot::Options& options) -> Result<Scene> {
    if (const auto bad = check({u, v}, {x, y})) {
        return make_error<Scene>(*bad);
    }
    plot::Plot p(labelled(options, x, y));
    if (stream) {
        p.streamlines(two_variables(u, x, y), two_variables(v, x, y), x0, x1, y0, y1);
    } else {
        p.vector_field(two_variables(u, x, y), two_variables(v, x, y), x0, x1, y0, y1);
    }
    return p.render();
}

// --- Complex values --------------------------------------------------------------

using Complex = std::complex<double>;

auto apply(const std::string& name, Complex a) -> std::optional<Complex> {
    if (name == "sin") return std::sin(a);
    if (name == "cos") return std::cos(a);
    if (name == "tan") return std::tan(a);
    if (name == "sinh") return std::sinh(a);
    if (name == "cosh") return std::cosh(a);
    if (name == "tanh") return std::tanh(a);
    if (name == "exp") return std::exp(a);
    if (name == "log" || name == "ln") return std::log(a);
    if (name == "sqrt") return std::sqrt(a);
    if (name == "abs") return Complex{std::abs(a), 0.0};
    return std::nullopt;
}

auto evaluate(const Expr& e, std::string_view z, Complex at) -> std::optional<Complex> {
    return std::visit(
        [&]<class T>(const T& node) -> std::optional<Complex> {
            if constexpr (std::same_as<T, SymbolNode>) {
                if (node.name == z) {
                    return at;
                }
                if (node.name == "i") {
                    return Complex{0.0, 1.0};
                }
                const auto c = constant(node.name);
                return c ? std::optional{Complex{*c, 0.0}} : std::nullopt;
            } else if constexpr (std::same_as<T, ConstantNode>) {
                const auto v = eval_double(e, std::unordered_map<std::string, double>{});
                return v ? std::optional{Complex{*v, 0.0}} : std::nullopt;
            } else if constexpr (std::same_as<T, AddNode> || std::same_as<T, MulNode>) {
                constexpr bool sum = std::same_as<T, AddNode>;
                Complex total{sum ? 0.0 : 1.0, 0.0};
                for (const Expr& part : parts_of(e)) {
                    const auto v = evaluate(part, z, at);
                    if (!v) {
                        return std::nullopt;
                    }
                    total = sum ? total + *v : total * *v;
                }
                return total;
            } else if constexpr (std::same_as<T, PowerNode>) {
                const auto base = evaluate(node.base, z, at);
                const auto exponent = evaluate(node.exponent, z, at);
                if (!base || !exponent) {
                    return std::nullopt;
                }
                const double k = exponent->real();
                if (exponent->imag() == 0.0 && k == std::floor(k) && std::abs(k) <= 64.0) {
                    // Whole powers by repeated products, without the branch cut of a logarithm.
                    Complex out{1.0, 0.0};
                    for (int i = 0; i < static_cast<int>(std::abs(k)); ++i) {
                        out *= *base;
                    }
                    return k < 0 ? Complex{1.0, 0.0} / out : out;
                }
                return std::pow(*base, *exponent);
            } else {
                if (node.args.size() != 1) {
                    return std::nullopt;
                }
                const auto a = evaluate(node.args.front(), z, at);
                return a ? apply(node.name, *a) : std::nullopt;
            }
        },
        e.node().value);
}

}  // namespace

auto plot(const Expr& f, std::string_view x, double a, double b, const plot::Options& options)
    -> Result<Scene> {
    return functions_plot({f}, x, a, b, options);
}
auto plot(const std::vector<Expr>& fs, std::string_view x, double a, double b, const plot::Options& options)
    -> Result<Scene> {
    return functions_plot(fs, x, a, b, options);
}
auto log_log_plot(const Expr& f, std::string_view x, double a, double b, const plot::Options& options)
    -> Result<Scene> {
    plot::Options o = options;
    o.x_scale = plot::ScaleKind::logarithmic;
    o.y_scale = plot::ScaleKind::logarithmic;
    return functions_plot({f}, x, a, b, std::move(o));
}

auto parametric_plot(const Expr& fx, const Expr& fy, std::string_view t, double a, double b, const plot::Options& options)
    -> Result<Scene> {
    if (const auto bad = check({fx, fy}, {t})) {
        return make_error<Scene>(*bad);
    }
    return plot::Plot(options).parametric(one_variable(fx, t), one_variable(fy, t), a, b).render();
}

auto polar_curve_plot(const Expr& r, std::string_view t, double a, double b, const plot::Options& options)
    -> Result<Scene> {
    if (const auto bad = check({r}, {t})) {
        return make_error<Scene>(*bad);
    }
    return plot::polar_plot(one_variable(r, t), a, b, options);
}

auto contour_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return field_plot(Field2::contour, f, x, x0, x1, y, y0, y1, options);
}
auto filled_contour_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return field_plot(Field2::filled, f, x, x0, x1, y, y0, y1, options);
}
auto density_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return field_plot(Field2::density, f, x, x0, x1, y, y0, y1, options);
}
auto implicit_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return field_plot(Field2::implicit, f, x, x0, x1, y, y0, y1, options);
}
auto surface_graph(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const space_plot::Options3& options)
    -> Result<Scene> {
    if (const auto bad = check({f}, {x, y})) {
        return make_error<Scene>(*bad);
    }
    return plot::sample_grid(two_variables(f, x, y), x0, x1, y0, y1, 41, 41).and_then([&](const plot::Grid& grid) {
        return space_plot::Plot3(space_labels(options, x, y)).surface(grid).render();
    });
}
auto vector_field_plot(const Expr& u, const Expr& v, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return flow_plot(false, u, v, x, x0, x1, y, y0, y1, options);
}
auto phase_portrait(const Expr& u, const Expr& v, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options)
    -> Result<Scene> {
    return flow_plot(true, u, v, x, x0, x1, y, y0, y1, options);
}

auto domain_plot(const Expr& f, std::string_view z, double re0, double re1, double im0, double im1, const plot::Options& options)
    -> Result<Scene> {
    if (const auto bad = check({f}, {z, "i"})) {
        return make_error<Scene>(*bad);
    }
    // Whether every part of f is understood does not depend on the point.
    if (!evaluate(f, z, Complex{0.3, 0.7})) {
        return make_error<Scene>(MathError::not_implemented);
    }
    const plot::ComplexFunction function = [f, name = std::string{z}](Complex at) {
        constexpr double none = std::numeric_limits<double>::quiet_NaN();
        return evaluate(f, name, at).value_or(Complex{none, none});
    };
    return plot::Plot(labelled(options, "Re " + std::string{z}, "Im " + std::string{z}))
        .domain_colouring(function, re0, re1, im0, im1)
        .render();
}

auto line_plot(const std::vector<double>& xs, const std::vector<double>& ys, const plot::Options& options)
    -> Result<Scene> {
    return plot::Plot(options).line(xs, ys).render();
}
auto scatter_plot(const std::vector<double>& xs, const std::vector<double>& ys, const plot::Options& options)
    -> Result<Scene> {
    return plot::Plot(options).scatter(xs, ys).render();
}
auto bar_chart(const std::vector<double>& values, const plot::Options& options)
    -> Result<Scene> { return plot::Plot(options).bars(values).render(); }
auto bar_chart(const std::vector<double>& values, const std::vector<std::string>& names, const plot::Options& options)
    -> Result<Scene> {
    return plot::Plot(options).bars(values, names).render();
}
auto histogram_plot(const std::vector<double>& values, const plot::Options& options)
    -> Result<Scene> {
    return plot::Plot(options).histogram(values).render();
}
auto box_plot(const std::vector<std::vector<double>>& groups, const plot::Options& options)
    -> Result<Scene> {
    return plot::Plot(options).box(groups).render();
}
auto pie_plot(const std::vector<double>& values, const std::vector<std::string>& names, const plot::Options& options)
    -> Result<Scene> {
    return plot::pie_chart(values, names, options);
}
auto treemap_plot(const std::vector<double>& values, const std::vector<std::string>& names, const diagram::Options& options)
    -> Result<Scene> {
    return diagram::treemap(values, names, options);
}

auto graph_plot(const Matrix& adjacency, const diagram::Options& options)
    -> Result<Scene> {
    const std::size_t n = adjacency.rows();
    if (n != adjacency.cols()) {
        return make_error<Scene>(MathError::domain_error);
    }
    if (n > 200) {
        return make_error<Scene>(MathError::not_implemented);
    }
    std::vector<std::vector<std::string>> entry(n, std::vector<std::string>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            entry[i][j] = adjacency.at(i, j).to_string();
        }
    }
    bool symmetric = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            symmetric = symmetric && entry[i][j] == entry[j][i];
        }
    }
    diagram::Network network{.nodes = {}, .edges = {}, .directed = !symmetric};
    for (std::size_t i = 0; i < n; ++i) {
        network.nodes.push_back({std::format("{}", i), diagram::Shape::circle});
        for (std::size_t j = symmetric ? i : 0; j < n; ++j) {
            if (entry[i][j] != "0") {
                network.edges.push_back({i, j, entry[i][j] == "1" ? std::string{} : entry[i][j]});
            }
        }
        if (network.edges.size() > diagram::kMaxEdges) {
            return make_error<Scene>(MathError::not_implemented);
        }
    }
    return diagram::draw(network, symmetric && n <= 100 ? diagram::Layout::force : diagram::Layout::layered, options);
}

auto graph_plot(const Graph& g, const diagram::Options& options) -> Result<Scene> {
    if (g.vertex_count() > 200) {
        return make_error<Scene>(MathError::not_implemented);
    }
    return diagram::network_of(g).and_then([&](const diagram::Network& network) {
        return diagram::draw(network, !network.directed && g.vertex_count() <= 100 ? diagram::Layout::force : diagram::Layout::layered, options);
    });
}

auto tree_plot(const Expr& e, const diagram::Options& options)
    -> Result<Scene> {
    return diagram::expression_tree(e).and_then([&](const diagram::Network& network) {
        return diagram::draw(network, diagram::Layout::tree, options);
    });
}

}  // namespace nimblecas::draw
