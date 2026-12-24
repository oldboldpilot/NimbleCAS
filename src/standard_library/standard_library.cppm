// Every function of NimbleCAS that text can call, as one Library.
// @author Olumuyiwa Oluwasanmi
//
// scripts/bindings.py generates the registrations from the module interfaces, and a test fails when
// they are out of date. `python scripts/bindings.py missing` lists what is not bound, and why.
//
// Functions as arguments are expressions. The names pi and e stand for the constants. One variable may have any name; two
// are x and y, u and v, theta and phi, or s and t, in this order; three are x, y and z; a complex one is z, with i the
// imaginary unit. A point in space that depends on them is a list of three expressions. A condition is text such as
// "x^2 + y^2 < 1 and x > 0", or an expression that is positive where it holds. Where an expression has no value the function
// returns a NaN, and a condition does not hold. A function of two variables can also be the record that plot.sample_grid gives, one
// of three that of space_plot.sample_volume, and a field in space {box: [[-1, -1, -1], [1, 1, 1]], counts: [2, 2, 2], vectors: [...]}: values
// between the points of a table, and none outside.

export module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.library;
import nimblecas.graphics;
import nimblecas.space_plot;
import nimblecas.charts;
import nimblecas.graph;
import nimblecas.statbase;
import nimblecas.linear_systems;
import nimblecas.units;
import nimblecas.finance;
import nimblecas.tensor_algebra;
import nimblecas.root_sums;
import nimblecas.polyhedra;

export namespace nimblecas {

// Built at the first call, then shared. Safe to use from several threads.
[[nodiscard]] auto standard_library() -> const Library&;

// A function of one real variable, given as an expression with at most one symbol besides pi and e. Where the
// expression has no value, the function returns a NaN.
template <>
struct Conversion<std::function<double(double)>> {
    static constexpr std::string_view name = "an expression with at most one symbol";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<double(double)>>;
};
template <>
struct Conversion<std::function<double(double, double)>> {
    static constexpr std::string_view name = "an expression in x and y (or u and v, theta and phi, s and t)";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<double(double, double)>>;
};
template <>
struct Conversion<space_plot::Scalar3> {
    static constexpr std::string_view name = "an expression in x, y and z";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Scalar3>;
};
template <>
struct Conversion<space_plot::VectorField3> {
    static constexpr std::string_view name = "a list of three expressions in x, y and z";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::VectorField3>;
};
template <>
struct Conversion<space_plot::Curve3> {
    static constexpr std::string_view name = "a list of three expressions with at most one symbol";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Curve3>;
};
template <>
struct Conversion<space_plot::Patch3> {
    static constexpr std::string_view name = "a list of three expressions in u and v (or x and y, theta and phi, s and t)";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Patch3>;
};
template <>
struct Conversion<std::function<std::complex<double>(std::complex<double>)>> {
    static constexpr std::string_view name = "an expression in z, with i the imaginary unit";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<std::complex<double>(std::complex<double>)>>;
};
template <>
struct Conversion<std::function<std::complex<double>(double)>> {
    static constexpr std::string_view name = "an expression with at most one symbol, with i the imaginary unit";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<std::complex<double>(double)>>;
};
template <>
struct Conversion<std::function<bool(double, double)>> {
    static constexpr std::string_view name = "a condition on x and y, such as \"x^2 + y^2 < 1\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(double, double)>>;
};
template <>
struct Conversion<std::function<bool(space_plot::Vec3)>> {
    static constexpr std::string_view name = "a condition on x, y and z, such as \"x + y < z\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(space_plot::Vec3)>>;
};
template <>
struct Conversion<std::function<bool(std::complex<double>)>> {
    static constexpr std::string_view name = "a condition on z, such as \"abs(z) < 1\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(std::complex<double>)>>;
};

// A name such as red, "#1f77b4", or [red, green, blue] with an optional fourth number, the opacity, each 0 to 255.
template <>
struct Conversion<graphics::Color> {
    static constexpr std::string_view name = "a colour: a name, \"#rrggbb\" or [red, green, blue]";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<graphics::Color>;
    [[nodiscard]] static auto to(const graphics::Color& x) -> Value;
};
// The text that Graph::to_string gives; a square list of rows, the matrix of the weights with 0 for no edge, directed unless it is
// symmetric; or a record {edges: [[from, to], [from, to, weight], ...], vertices: n, directed: true}, where vertices is one more than the
// largest number used unless it is given.
template <>
struct Conversion<Graph> {
    static constexpr std::string_view name = "a graph: a record of edges, vertices and directed, or a matrix of weights";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Graph>;
    [[nodiscard]] static auto to(const Graph& x) -> Value;
};
// Text such as "12.5 km/h", in the units of units::UnitTable::standard(), or a number.
template <>
struct Conversion<units::Quantity> {
    static constexpr std::string_view name = "a quantity, such as \"12.5 km/h\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<units::Quantity>;
    [[nodiscard]] static auto to(const units::Quantity& x) -> Value;
};
template <>
struct Conversion<units::Unit> {
    static constexpr std::string_view name = "a unit, such as \"km/h\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<units::Unit>;
    [[nodiscard]] static auto to(const units::Unit& x) -> Value;
};
template <>
struct Conversion<RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RealMatrix>;
    [[nodiscard]] static auto to(const RealMatrix& x) -> Value;
};
template <>
struct Conversion<lti::RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<lti::RealMatrix>;
    [[nodiscard]] static auto to(const lti::RealMatrix& x) -> Value;
};
// A quotient of polynomials in s, or in z for discrete time, as an expression; or a record {num: [1], den: [1, 2, 1], dt: 0, delay: 0} with
// the constant terms first.
template <>
struct Conversion<lti::TransferFunction> {
    static constexpr std::string_view name = "a transfer function, such as 1/(s^2 + 2*s + 1), or a record of num, den, dt and delay";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<lti::TransferFunction>;
    [[nodiscard]] static auto to(const lti::TransferFunction& x) -> Value;
};
// Text "2026-12-23", or [2026, 12, 23].
template <>
struct Conversion<finance::Date> {
    static constexpr std::string_view name = "a date, such as \"2026-12-23\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<finance::Date>;
    [[nodiscard]] static auto to(const finance::Date& x) -> Value;
};
// A record {coordinates: [t, x], positions: [up, down], components: [[a, b], [c, d]]}, the components nested as deep as there are
// positions, or in one list.
template <>
struct Conversion<Tensor> {
    static constexpr std::string_view name = "a tensor: a record of coordinates, positions and components";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Tensor>;
    [[nodiscard]] static auto to(const Tensor& x) -> Value;
};
// [low, high], [low, high, with_low, with_high] or a record of these, where infinity and -infinity stand for no end.
template <>
struct Conversion<charts::Interval> {
    static constexpr std::string_view name = "an interval, such as [0, infinity]";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<charts::Interval>;
    [[nodiscard]] static auto to(const charts::Interval& x) -> Value;
};
// A rational number, or a sum of square roots such as 1/2 + sqrt(5)/2; written as text unless it is rational.
template <>
struct Conversion<RootSum> {
    static constexpr std::string_view name = "a sum of square roots, such as 1/2 + sqrt(5)/2";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RootSum>;
    [[nodiscard]] static auto to(const RootSum& x) -> Value;
};
// The name of a uniform solid, such as icosahedron, or a record of corners, with exact numbers, and faces.
template <>
struct Conversion<geometry::Polyhedron> {
    static constexpr std::string_view name = "a solid: a name such as icosahedron, or a record of corners and faces";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<geometry::Polyhedron>;
    [[nodiscard]] static auto to(const geometry::Polyhedron& x) -> Value;
};

}  // namespace nimblecas

namespace nimblecas {

auto bind_all(Library& library) -> void;       // generated
auto bind_overlay(Library& library) -> void;  // draw.overlay

// An enumeration as the names of its values.
template <class Table>
[[nodiscard]] auto enumerator_from(const Value& v, const Table& table) {
    using E = typename Table::value_type::second_type;
    const auto name = Conversion<std::string>::from(v);
    const auto found = std::ranges::find(table, name.value_or(""), &Table::value_type::first);
    return found == table.end() ? std::optional<E>{} : std::optional<E>{found->second};
}
template <class E, class Table>
[[nodiscard]] auto enumerator_to(E x, const Table& table) -> Value {
    const auto found = std::ranges::find(table, x, &Table::value_type::second);
    return found == table.end() ? Value{} : Value{std::string{found->first}};
}

// One line of LibraryFunction::options.
template <class T>
auto describe_option(std::vector<std::string>& out, std::string_view name) -> void {
    out.push_back(std::format("{}: {}", name, Conversion<T>::name));
}
template <class R>
[[nodiscard]] auto to_result(const R& result) -> CallResult<Value> {
    return ResultConversion<R>::to(result);
}

// --- Figures made of layers ----------------------------------------------------------------------------------------
//
// plot.line, space_plot.surface and the like are member functions of a builder that add a layer. Called from text each gives a figure of its
// own, and keeps in its recipe what it was called with. draw.overlay calls them again on one builder.

template <class Builder>
struct LayerForm {
    std::vector<std::string_view> parameters;
    std::size_t needed{0};
    // Reads the arguments, and adds the layer when they fit.
    std::function<void(Builder&, CallReader&)> add;
};
// The forms by name. Filled while the library is built.
template <class Builder>
[[nodiscard]] auto layer_forms() -> std::multimap<std::string, LayerForm<Builder>, std::less<>>& {
    static std::multimap<std::string, LayerForm<Builder>, std::less<>> forms;
    return forms;
}

struct Recipe {
    std::string family;  // the module
    std::vector<std::pair<std::string, List>> layers;
    Record page;
};
[[nodiscard]] auto to_value(const Recipe& recipe) -> Value;
[[nodiscard]] auto recipe_of(const Value& figure) -> std::optional<Recipe>;
// The arguments without the names in `taken`.
[[nodiscard]] auto without(std::span<const Value> arguments, const Record& taken) -> List;
[[nodiscard]] auto figure_of(Result<graphics::Scene> scene, const Recipe& recipe) -> CallResult<Value>;

// How the figures of a module are drawn again from a recipe, by the name of the module.
[[nodiscard]] auto drawing_again() -> std::map<std::string, std::function<CallResult<Value>(const Recipe&)>, std::less<>>&;

template <class Builder, class Page>
[[nodiscard]] auto draw_again(const Recipe& recipe) -> CallResult<Value> {
    const std::vector<Value> page{Value{NamedArguments{recipe.page}}};
    CallReader options(page, {}, 0);
    Builder builder(options.template members_by_name<Page>());
    if (auto bad = options.problem()) {
        return std::unexpected(*std::move(bad));
    }
    for (const auto& [name, arguments] : recipe.layers) {
        // The first form that the arguments fit, as it was when the layer was a figure of its own.
        const auto forms = layer_forms<Builder>().equal_range(name);
        const bool added = std::any_of(forms.first, forms.second, [&](const auto& entry) {
            CallReader in(arguments, entry.second.parameters, entry.second.needed);
            entry.second.add(builder, in);
            return !in.problem();
        });
        if (!added) {
            return std::unexpected(CallError{MathError::domain_error, std::format("the layer {} cannot be drawn again", name), true});
        }
    }
    return figure_of(builder.render(), recipe);
}

template <class Builder, class Page>
auto add_layer(Library& library, std::string module_name, std::string class_name, const std::string& name, LayerForm<Builder> form,
               std::vector<std::string_view> kinds, std::vector<std::string> options) -> void {
    layer_forms<Builder>().emplace(name, form);
    drawing_again().try_emplace(module_name, draw_again<Builder, Page>);
    auto invoke = [form = std::move(form), module_name, name](std::span<const Value> given) -> CallResult<Value> {
        CallReader in(given, form.parameters, form.needed);
        // The page comes first: a width is that of the page, not of a line.
        Builder builder(in.template members_by_name<Page>());
        const Record page = in.spread_names();
        form.add(builder, in);
        if (auto bad = in.problem()) {
            return std::unexpected(*std::move(bad));
        }
        return figure_of(builder.render(), {module_name, {{name, without(given, page)}}, page});
    };
    library.add(LibraryFunction{.module_name = module_name,
                                .name = name,
                                .parameters = std::move(kinds),
                                .invoke = std::move(invoke),
                                .options = std::move(options),
                                .class_name = std::move(class_name)});
}

}  // namespace nimblecas
