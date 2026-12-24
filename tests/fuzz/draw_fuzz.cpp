// Fuzz tests for nimblecas.draw (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Random expressions, ranges and data: each call is refused, or gives a scene that both writers
// accept, the same one every time.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.graphics;
import nimblecas.draw;
import nimblecas.render_checks;

using namespace nimblecas;
using nimblecas::graphics::Scene;

namespace {

auto judge(const Result<Scene>& made) -> fuzz::Verdict {
    if (!made) {
        return made == std::unexpected(MathError::domain_error) || made == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused with {}", to_string_view(made.error()))};
    }
    const auto svg = graphics::to_svg(*made);
    if (!svg) {
        return "no SVG";
    }
    if (const auto bad = checks::xml_problem(*svg)) {
        return "SVG: " + *bad;
    }
    // Rasterising a drawing this large takes seconds; large rasters are fuzzed with nimblecas.graphics.
    if (svg->size() > 1'000'000) {
        return fuzz::pass();
    }
    return graphics::to_png(*made) ? fuzz::pass() : fuzz::Verdict{"no PNG"};
}

auto expression(fuzz::Source& s, std::span<const std::string_view> names, int depth) -> Expr {
    if (depth > 2 || s.chance(0.35)) {
        if (s.chance(0.6)) {
            return Expr::symbol(std::string{names[s.below(names.size())]});
        }
        return s.chance(0.1) ? Expr::real(s.chance(0.5) ? 1e308 : 0.0)
                             : Expr::integer(static_cast<std::int64_t>(s.below(7)) - 3);
    }
    Expr a = expression(s, names, depth + 1);
    Expr b = expression(s, names, depth + 1);
    constexpr std::array<std::string_view, 7> functions{"sin", "exp", "log", "sqrt", "tan", "abs", "unknown"};
    switch (s.below(4)) {
        case 0: return Expr::sum({a, b});
        case 1: return Expr::product({a, b});
        case 2: return Expr::power(a, b);
        default: return Expr::apply(std::string{functions.at(s.below(7))}, {a});
    }
}

auto range(fuzz::Source& s) -> std::pair<double, double> {
    if (s.chance(0.1)) {
        const double a = s.chance(0.5) ? std::numeric_limits<double>::quiet_NaN() : 1e300;
        return {a, s.chance(0.5) ? a : -a};
    }
    const double a = (s.unit() - 0.5) * 20.0;
    return {a, a + s.unit() * 10.0};
}

auto of_expressions(std::int64_t seed) -> fuzz::Verdict {
    const auto make = [seed]() -> Result<Scene> {
        fuzz::Source s(static_cast<std::uint64_t>(seed));
        // Now and then a symbol that is none of the variables.
        const std::vector<std::string_view> one = s.chance(0.05) ? std::vector<std::string_view>{"x", "q"}
                                                                 : std::vector<std::string_view>{"x", "pi"};
        const std::vector<std::string_view> two{"x", "y"};
        const std::vector<std::string_view> complex{"x", "i"};
        const auto [a, b] = range(s);
        const auto [c, d] = range(s);
        switch (s.below(13)) {
            case 0: return draw::plot(expression(s, one, 0), "x", a, b);
            case 1: return draw::plot(std::vector{expression(s, one, 0), expression(s, one, 0)}, "x", a, b);
            case 2: return draw::log_log_plot(expression(s, one, 0), "x", std::abs(a) + 0.1, std::abs(a) + b - a);
            case 3: {
                const Expr f = expression(s, one, 0);
                return draw::parametric_plot(f, expression(s, one, 0), "x", a, b);
            }
            case 4: return draw::polar_curve_plot(expression(s, one, 0), "x", a, b);
            case 5: return draw::contour_plot(expression(s, two, 0), "x", a, b, "y", c, d);
            case 6: return draw::filled_contour_plot(expression(s, two, 0), "x", a, b, "y", c, d);
            case 7: return draw::density_plot(expression(s, two, 0), "x", a, b, "y", c, d);
            case 8: return draw::implicit_plot(expression(s, two, 0), "x", a, b, "y", c, d);
            case 9: return draw::surface_graph(expression(s, two, 0), "x", a, b, "y", c, d);
            case 10: {
                const Expr u = expression(s, two, 0);
                const Expr v = expression(s, two, 0);
                return s.chance(0.5) ? draw::vector_field_plot(u, v, "x", a, b, "y", c, d)
                                     : draw::phase_portrait(u, v, "x", a, b, "y", c, d);
            }
            case 11: return draw::domain_plot(expression(s, complex, 0), "x", a, b, c, d);
            default: return draw::tree_plot(expression(s, two, 0));
        }
    };
    const auto first = make();
    const auto second = make();
    if (first.has_value() != second.has_value() || (first && !(*first == *second))) {
        return "the same input gave two scenes";
    }
    return judge(first);
}

auto of_data(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const auto series = [&](std::size_t n) {
        std::vector<double> out(n);
        std::ranges::generate(out, [&] {
            return s.chance(0.05) ? std::numeric_limits<double>::infinity() : (s.unit() - 0.3) * 100.0;
        });
        return out;
    };
    const std::size_t n = s.below(12);
    std::vector<std::string> names(s.chance(0.8) ? n : n + 1, "<a&b>");
    switch (s.below(8)) {
        case 0: return judge(draw::line_plot(series(n), series(n)));
        case 1: return judge(draw::scatter_plot(series(n), series(s.chance(0.9) ? n : n + 1)));
        case 2: return judge(s.chance(0.5) ? draw::bar_chart(series(n)) : draw::bar_chart(series(n), names));
        case 3: return judge(draw::histogram_plot(series(n)));
        case 4: return judge(draw::box_plot({series(n), series(1 + n)}));
        case 5: return judge(draw::pie_plot(series(n), names));
        case 6: return judge(draw::treemap_plot(series(n), names));
        default: {
            const std::size_t size = 1 + s.below(7);
            std::vector<std::vector<Rational>> rows(size, std::vector<Rational>(size));
            for (auto& row : rows) {
                std::ranges::generate(row, [&] {
                    return Rational::from_int(s.chance(0.6) ? 0 : static_cast<std::int64_t>(s.below(4)));
                });
            }
            const auto m = Matrix::from_rows(rows);
            return m ? judge(draw::graph_plot(*m)) : fuzz::skip();
        }
    }
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const auto size = [](const Result<Scene>& s) { return s.transform([](const Scene& v) { return v.elements.size(); }); };
    const auto numbers = fuzz::vectors_of(fuzz::any_real(), 0, 8);
    const auto reals = fuzz::any_real();
    auto suite = fuzz::Suite("fuzz: nimblecas.draw", 100)
                     .law("drawings_of_expressions_are_sound", of_expressions, seeds)
                     .law("drawings_of_data_are_sound", of_data, seeds);
    suite.function("plot", [=](double a, double b) { return size(draw::plot(x, "x", a, b)); }, reals, reals)
        .function("log_log_plot", [=](double a, double b) { return size(draw::log_log_plot(x, "x", a, b)); }, reals,
                  reals)
        .function("parametric_plot",
                  [=](double a, double b) { return size(draw::parametric_plot(x, x, "x", a, b)); }, reals, reals)
        .function("polar_curve_plot", [=](double a, double b) { return size(draw::polar_curve_plot(x, "x", a, b)); },
                  reals, reals)
        .function("contour_plot",
                  [=](double a, double b) { return size(draw::contour_plot(x, "x", a, b, "y", 0, 1)); }, reals, reals)
        .function("filled_contour_plot",
                  [=](double a, double b) { return size(draw::filled_contour_plot(x, "x", a, b, "y", 0, 1)); }, reals,
                  reals)
        .function("density_plot",
                  [=](double a, double b) { return size(draw::density_plot(x, "x", a, b, "y", 0, 1)); }, reals, reals)
        .function("implicit_plot",
                  [=](double a, double b) { return size(draw::implicit_plot(x, "x", a, b, "y", 0, 1)); }, reals, reals)
        .function("surface_graph",
                  [=](double a, double b) { return size(draw::surface_graph(x, "x", a, b, "y", 0, 1)); }, reals, reals)
        .function("vector_field_plot",
                  [=](double a, double b) { return size(draw::vector_field_plot(x, y, "x", a, b, "y", 0, 1)); }, reals,
                  reals)
        .function("phase_portrait",
                  [=](double a, double b) { return size(draw::phase_portrait(x, y, "x", a, b, "y", 0, 1)); }, reals,
                  reals)
        .function("domain_plot", [=](double a, double b) { return size(draw::domain_plot(x, "x", a, b, 0, 1)); },
                  reals, reals)
        .function("line_plot", [=](const std::vector<double>& v) { return size(draw::line_plot(v, v)); }, numbers)
        .function("scatter_plot", [=](const std::vector<double>& v) { return size(draw::scatter_plot(v, v)); },
                  numbers)
        .function("bar_chart", [=](const std::vector<double>& v) { return size(draw::bar_chart(v)); }, numbers)
        .function("histogram_plot", [=](const std::vector<double>& v) { return size(draw::histogram_plot(v)); },
                  numbers)
        .function("box_plot", [=](const std::vector<double>& v) { return size(draw::box_plot({v})); }, numbers)
        .function("pie_plot", [=](const std::vector<double>& v) { return size(draw::pie_plot(v, {})); }, numbers)
        .function("treemap_plot", [=](const std::vector<double>& v) { return size(draw::treemap_plot(v, {})); },
                  numbers)
        .function("graph_plot",
                  [=](std::int64_t n) {
                      return size(draw::graph_plot(Matrix::identity(static_cast<std::size_t>(n))));
                  },
                  fuzz::integers(1, 12))
        .function("tree_plot", [=](std::int64_t n) { return size(draw::tree_plot(Expr::integer(n))); },
                  fuzz::integers(-9, 9));
    return suite.run();
}
