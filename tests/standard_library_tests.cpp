// Tests for nimblecas.standard_library: known values through the text interface, one or more for
// each kind of argument and result that the generated bindings use.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.library.graphics;
import nimblecas.standard_library;
import nimblecas.standard_library.figures;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

// A builder of its own, with the options of its page: each layer is a disc.
struct StampPage {
    double width{100.0};
    double height{100.0};
};
class Stamps {
public:
    explicit Stamps(StampPage page) { scene_.width = page.width, scene_.height = page.height; }
    auto disc(double x, double radius) -> Stamps& {
        scene_.add(graphics::Circle{.centre = {x, 50.0}, .radius = radius, .style = {}});
        return *this;
    }
    [[nodiscard]] auto render() const -> Result<graphics::Scene> { return scene_; }

private:
    graphics::Scene scene_;
};
namespace nimblecas {
template <>
struct Conversion<StampPage> {
    static constexpr std::string_view name = "a record of width, height";
    static constexpr auto members = std::to_array<std::string_view>({"width", "height"});
    static constexpr bool flat = true;
    static auto visit(auto& x, auto& f) -> void {
        f("width", x.width, false);
        f("height", x.height, false);
    }
    static auto from(const Value& v) -> std::optional<StampPage> { return read_struct<StampPage>(v); }
};
}  // namespace nimblecas

namespace {

auto stamps() -> Library {
    Library out;
    add_layer<Stamps, StampPage>(out, "stamps", "Stamps", "disc",
                                 {.parameters = {"x", "radius"},
                                  .needed = 1,
                                  .add = [](Stamps& builder, CallReader& in) {
                                      const double x = in.take<double>(0);
                                      const double radius = in.take<double>(1, 5.0);
                                      if (!in.problem()) {
                                          builder.disc(x, radius);
                                      }
                                  }},
                                 {"a real number"}, {"radius: a real number"});
    bind_overlay(out);
    return out;
}
// The circles of a figure as (place, radius), and the width of its page.
auto discs(const Library& library, std::string_view text) -> std::optional<std::pair<std::vector<std::pair<double, double>>, double>> {
    const auto figure = library.evaluate(text).transform([](const Value& v) { return v.get<Graphic>(); }).value_or(std::nullopt);
    if (!figure || !figure->scene) {
        return std::nullopt;
    }
    std::vector<std::pair<double, double>> out;
    for (const auto& e : figure->scene->elements) {
        if (const auto c = get_ref<graphics::Circle>(e.shape)) {
            out.emplace_back(c->get().centre.x, c->get().radius);
        }
    }
    return std::pair{out, figure->scene->width};
}

auto shows(TestContext& t, std::string_view text, std::string_view expected) -> void {
    const auto value = standard_library().evaluate(text);
    const std::string got = value ? value->to_string() : "error: " + value.error().message;
    t.expect(got == expected, std::format("{} is {}, expected {}", text, got, expected));
}
auto near(TestContext& t, std::string_view text, double expected) -> void {
    const auto value = standard_library().evaluate(text);
    const auto x = value ? as_double(*value) : std::nullopt;
    t.expect(x && std::abs(*x - expected) <= 1e-9 * std::abs(expected),
             std::format("{} is {}, expected {}", text, value ? value->to_string() : value.error().message, expected));
}

auto exact(TestContext& t) -> void {
    shows(t, "stats.mean([1, 2, 4])", "7/3");
    shows(t, "stats.variance([1, 2, 3, 4], true)", "5/3");
    shows(t, "stats.variance([1, 2, 3, 4], false)", "5/4");
    shows(t, "bigcombinatorics.binomial(100, 50)", "100891344545564193334812497256");
    shows(t, "bigcombinatorics.partition_count(100)", "190569292");
}
auto numeric(TestContext& t) -> void {
    near(t, "special.digamma(1)", -std::numbers::egamma);
    near(t, "special.riemann_zeta(2)", std::numbers::pi * std::numbers::pi / 6);
    shows(t, "special.digamma(\"a\")", "error: special.digamma: argument 1 must be a real number, not text");
}
auto symbolic(TestContext& t) -> void {
    shows(t, "diff.differentiate(x^3, x)", "(3 * x^2)");
    shows(t, "diff.differentiate(x^3, \"x\")", "(3 * x^2)");
}
// The arguments that are no numbers, one or more of each kind.
auto objects(TestContext& t) -> void {
    shows(t, "graph.chromatic_polynomial([[0, 1, 1], [1, 0, 1], [1, 1, 0]])", "[0, 2, -3, 1]");  // q (q - 1) (q - 2)
    shows(t, "graph.minimum_spanning_forest({edges: [[0, 1, 4], [1, 2, 3], [0, 2, 5]]})", "{edges: [0, 1], weight: 7}");
    shows(t, "path_graph(3)", "\"undirected n=3 {0-1:1, 1-2:1}\"");
    shows(t, "graph.connected_components(path_graph(3))", "{label: [0, 0, 0], count: 1}");
    shows(t, "graph.topological_order({edges: [[1, 0]], directed: true, vertices: 3})", "{order: [1, 0, 2], cycle: []}");
    shows(t, "quantities.product_of(\"3 kg\", \"2 m/s^2\")", "\"6 kg m s^-2\"");
    shows(t, "quantities.evaluate_quantities(m*a, {m: \"2 kg\", a: \"3 m/s^2\"})", "\"6 kg m s^-2\"");
    shows(t, "finance.year_fraction(\"2026-01-01\", \"2026-07-01\", actual_360)", "181/360");  // 31 + 28 + 31 + 30 + 31 + 30 days
    shows(t, "tensor_algebra.contract({coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}, 0, 1)",
          "{coordinates: [\"t\", \"x\"], positions: [], components: 5}");
    shows(t, "tensor_algebra.scale({coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, x]]}, 2)",
          "{coordinates: [\"t\", \"x\"], positions: [\"up\", \"down\"], components: [[2, 4], [6, (2 * x)]]}");
    shows(t, "polyhedra.polyhedron_volume(cube)", "8");
    shows(t, "polyhedra.polyhedron_volume({corners: [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], faces: [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]})", "1/6");
    // Put and call of one contract differ by S - K e^(-r T).
    near(t, "pricing.black_scholes_price({spot: 100, strike: 105, rate: 0.02, volatility: 0.25, time_to_expiry: 0.5, type: call})",
         as_double(standard_library().evaluate("pricing.black_scholes_price({spot: 100, strike: 105, rate: 0.02, volatility: 0.25, time_to_expiry: 0.5, type: put})").value_or(Value{})).value_or(0.0) +
             100.0 - 105.0 * std::exp(-0.01));
    shows(t, "linear_systems.make_transfer([1], [2, 1])", "{num: [1], den: [2, 1], dt: 0, delay: 0}");
    shows(t, "linear_systems.poles((s + 1)/((s - 9/4)*(s + 1)))", "[2.25 + 0i]");  // in lowest terms
    // The payoff of a call from 90 to 110 with the strike 100: 0 up to the middle, then up to 10.
    t.expect(standard_library().evaluate("pricing.payoff_diagram_svg({spot: 100, strike: 100, rate: 0, volatility: 0.2, time_to_expiry: 1, type: call}, 90, 110, 3, {width: 120, height: 120, margin: 10})")
                 .transform([](const Value& v) { return v.to_string().contains("10.000,110.000 60.000,110.000 110.000,10.000"); })
                 .value_or(false),
             "a payoff as SVG");
    shows(t, "plot.day_numbers([\"1970-01-02\", \"1969-12-31\"])", "[1, -1]");
}
// Functions as arguments: which variable is which, and what has no value.
auto functions(TestContext& t) -> void {
    shows(t, "plot.sample_grid(x - y, 0, 1, 0, 2, columns = 2, rows = 2)", "{x0: 0, x1: 1, y0: 0, y1: 2, columns: 2, rows: 2, values: [0, 1, -2, -1]}");
    shows(t, "plot.sample_grid(v, 0, 1, 0, 2, columns = 2, rows = 2)", "{x0: 0, x1: 1, y0: 0, y1: 2, columns: 2, rows: 2, values: [0, 0, 2, 2]}");
    shows(t, "plot.sample_grid(log(x), 0, 1, 0, 1, columns = 2, rows = 2)", "{x0: 0, x1: 1, y0: 0, y1: 1, columns: 2, rows: 2, values: [nan, 0, nan, 0]}");
    shows(t, "plot.sample_grid(plot.sample_grid(x + 10*y, 0, 1, 0, 1, columns = 2, rows = 2), 0, 1, 0, 1, columns = 3, rows = 2)",
          "{x0: 0, x1: 1, y0: 0, y1: 1, columns: 3, rows: 2, values: [0, 0.5, 1, 10, 10.5, 11]}");
    const auto refused = [&](std::string_view text, std::string_view part) {
        const auto value = standard_library().evaluate(text);
        t.expect(!value && value.error().message.contains(part), std::format("{}: {}", text, value ? "no error" : value.error().message));
    };
    refused("plot.sample_grid(x + v, 0, 1, 0, 1)", "an expression in x and y");
    refused("plot.region(\"x + y\", 0, 1, 0, 1)", "a condition on x and y");
    refused("plot.region(\"x < 1 and\", 0, 1, 0, 1)", "a condition on x and y");
}
// A layer is a figure of its own, and draw.overlay draws the layers of several on one page.
auto layers(TestContext& t) -> void {
    using Discs = std::vector<std::pair<double, double>>;
    const Library library = stamps();
    t.expect(discs(library, "disc(20)") == std::pair{Discs{{20.0, 5.0}}, 100.0}, "one layer");
    t.expect(discs(library, "disc(20, radius = 7, width = 300)") == std::pair{Discs{{20.0, 7.0}}, 300.0}, "options by name");
    t.expect(discs(library, "draw.overlay([disc(20, width = 300), disc(40, 9)])") == std::pair{Discs{{20.0, 5.0}, {40.0, 9.0}}, 300.0}, "two layers in their order");
    t.expect(discs(library, "draw.overlay([disc(20, width = 300)], width = 50)") == std::pair{Discs{{20.0, 5.0}}, 50.0}, "what overlay says counts first");
    t.expect(!library.evaluate("draw.overlay([1])") && !library.evaluate("disc(20, breadth = 3)"), "no figure, and no such option");
}
// draw.animate draws its figure for many values of a name.
auto animations(TestContext& t) -> void {
    const auto text_of = [](std::string_view text, const Library::Names& names = {}) {
        const auto value = standard_library().evaluate(text, names);
        return value ? value->to_string() : value.error().message;
    };
    const std::string figure = "plot.function(sin(x + t), 0, 6, y_range = [-1, 1])";
    t.expect(text_of("draw.animate(" + figure + ", t, 0, 2*pi)") == "animation(640x480, 24 frames)", "24 frames");
    t.expect(text_of("draw.animate(" + figure + ", t, 0, 1, frames = 5, periodic = true, seconds = 1)") == "animation(640x480, 5 frames)", "options by name");
    t.expect(text_of("draw.animate(plot.function(a*x + t, 0, 1), t, 0, 1, 3)", {{"a", Value{2.0}}, {"t", Value{std::string{"other"}}}}) == "animation(640x480, 3 frames)", "with a bound name");
    t.expect(text_of("draw.animate(t^2, t, 1, 2)").contains("the figure at t = 1: "), text_of("draw.animate(t^2, t, 1, 2)"));
    t.expect(text_of("draw.animate(plot.function(q*x + t, 0, 1), t, 1, 2)").contains("the figure at t = 1: plot.function: "), "the error of the figure");
    t.expect(text_of("animation.sheet(draw.animate(" + figure + ", t, 0, 1, 4), 4)") == "graphic(1280x960)", "a sheet of the frames");
    t.expect(text_of("animation.of_frames([plot.function(x, 0, 1), plot.function(x^2, 0, 1)], seconds = 1)") == "animation(640x480, 2 frames)", "from a list");
}
// A function for each kind of argument that has a conversion. The generator leaves out what it cannot convert without a word, so
// a change of a type can take all its functions away.
auto each_kind(TestContext& t) -> void {
    for (const std::string_view name : {"statbase.spd_solve", "eigensolve.schur_decomposition", "linear_systems.lyapunov", "linear_systems.make_state_space",
                                        "linear_systems.root_distribution", "bigmatrix.to_bigmatrix", "multivariate.k_means"}) {
        t.expect(standard_library().contains(name), std::format("{} can be called", name));
    }
}
auto complete(TestContext& t) -> void {
    const auto functions = standard_library().functions();
    t.expect(functions.size() > 3490, std::format("{} forms are bound", functions.size()));
    t.expect(std::ranges::all_of(functions, [](const auto& f) {
                 return standard_library().contains(f.module_name + "." + f.name);
             }),
             "every one is found by its full name");
    t.expect(std::addressof(standard_library()) == std::addressof(standard_library()), "one library");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.standard_library")
        .test("exact", exact)
        .test("numeric", numeric)
        .test("symbolic", symbolic)
        .test("objects", objects)
        .test("functions", functions)
        .test("layers", layers)
        .test("animations", animations)
        .test("each kind of argument", each_kind)
        .test("complete", complete)
        .run();
}
