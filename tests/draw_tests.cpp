// Tests for nimblecas.draw.
// @author Olumuyiwa Oluwasanmi
//
// The pictures themselves are those of nimblecas.plot and nimblecas.diagram, which have golden
// files; here: what is accepted, what is refused, and what the drawing shows.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.graphics;
import nimblecas.draw;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::graphics::Scene;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto read(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unreadable")); }

auto sound(const Result<Scene>& s) -> bool {
    if (!s) {
        return false;
    }
    const auto svg = graphics::to_svg(*s);
    const auto png = graphics::to_png(*s);
    return svg && !checks::xml_problem(*svg) && png && !checks::png_problem(*png);
}

auto shows(const Result<Scene>& s, std::string_view what) -> bool {
    const auto svg = s ? graphics::to_svg(*s) : make_error<std::string>(MathError::domain_error);
    return svg && svg->contains(what);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.draw")
        .test("every_drawing_is_made",
              [](TestContext& t) {
                  const Expr x = read("x");
                  const std::vector<double> data{1, 2, 3, 5, 8};
                  const std::vector<std::string> names{"a", "b", "c", "d", "e"};
                  t.expect(sound(draw::plot(read("sin(x)/x"), "x", -10, 10)), "plot");
                  t.expect(shows(draw::plot(std::vector<Expr>{read("sin(t)"), read("cos(t)")}, "t", 0, 7), "cos(t)"),
                           "two functions are named");
                  t.expect(sound(draw::log_log_plot(read("x^3"), "x", 1, 100)), "log-log");
                  t.expect(sound(draw::parametric_plot(read("cos(t)"), read("sin(t)"), "t", 0, 6.2)), "parametric");
                  t.expect(sound(draw::polar_curve_plot(read("1+cos(t)"), "t", 0, 6.2)), "polar");
                  const Expr f = read("x^2 - y^2");
                  t.expect(sound(draw::contour_plot(f, "x", -2, 2, "y", -2, 2)), "contour");
                  t.expect(sound(draw::filled_contour_plot(f, "x", -2, 2, "y", -2, 2)), "filled contour");
                  t.expect(sound(draw::density_plot(f, "x", -2, 2, "y", -2, 2)), "density");
                  t.expect(sound(draw::implicit_plot(read("x^2 + y^2 - 1"), "x", -2, 2, "y", -2, 2)), "implicit");
                  t.expect(sound(draw::surface_graph(f, "x", -2, 2, "y", -2, 2)), "surface");
                  t.expect(sound(draw::vector_field_plot(read("y"), read("-x"), "x", -2, 2, "y", -2, 2)), "field");
                  t.expect(sound(draw::phase_portrait(read("y"), read("-x"), "x", -2, 2, "y", -2, 2)), "phase");
                  t.expect(sound(draw::domain_plot(read("(z^2 - 1)/(z^2 + i)"), "z", -2, 2, -2, 2)), "domain");
                  t.expect(sound(draw::line_plot(data, data)), "line");
                  t.expect(sound(draw::scatter_plot(data, data)), "scatter");
                  t.expect(shows(draw::bar_chart(data, names), ">c<"), "bars with names");
                  t.expect(sound(draw::bar_chart(data)), "bars");
                  t.expect(sound(draw::histogram_plot(data)), "histogram");
                  t.expect(sound(draw::box_plot({data, data})), "box");
                  t.expect(sound(draw::pie_plot(data, names)), "pie");
                  t.expect(sound(draw::treemap_plot(data, names)), "tree map");
                  const auto matrix = Matrix::from_rows({{Rational{}, Rational::from_int(1)},
                                                         {Rational::from_int(1), Rational{}}});
                  t.expect(matrix && sound(draw::graph_plot(*matrix)), "graph");
                  t.expect(shows(draw::tree_plot(read("a*b + sin(c)")), ">sin<"), "tree");
              })
        .test("unknown_symbols_and_functions_are_refused",
              [](TestContext& t) {
                  const auto domain = [](const Result<Scene>& s) { return !s && s == std::unexpected(MathError::domain_error); };
                  t.expect(domain(draw::plot(read("a*x"), "x", 0, 1)), "a has no value");
                  t.expect(domain(draw::contour_plot(read("x+y"), "x", 0, 1, "x", 0, 1)), "one name twice");
                  t.expect(domain(draw::plot(read("x"), "x", 1, 1)), "empty interval");
                  t.expect(sound(draw::plot(read("pi*x + e"), "x", 0, 1)), "the constants");
                  const auto noise = draw::plot(read("sin((x^pi)^(2*x))"), "x", 6, 14);
                  t.expect(!noise && noise == std::unexpected(MathError::not_implemented), "too fast to draw");
                  t.expect(sound(draw::plot(read("tan(x)"), "x", -300, 300)), "many poles are drawn");
                  const auto unknown = draw::domain_plot(read("gamma(z)"), "z", -1, 1, -1, 1);
                  t.expect(!unknown && unknown == std::unexpected(MathError::not_implemented), "no complex gamma");
              })
        .run();
}
