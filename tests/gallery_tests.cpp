// Every figure function, called from an executable document.
// @author Olumuyiwa Oluwasanmi
//
// Runs docs/guides/gallery.md with the standard library. Each cell must succeed, each function that gives a figure must be
// called in it, and the figures must be those of the golden sheets, which were looked at before they were committed.

import std;
import nimblecas.core;
import nimblecas.execdoc;
import nimblecas.animation;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.library.graphics;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.standard_library;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::graphics::Scene;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_tests = std::filesystem::path{std::source_location::current().file_name()}.parent_path();

auto document() -> std::string {
    std::ifstream in(g_tests.parent_path() / "docs" / "guides" / "gallery.md", std::ios::binary);
    std::string text{std::istreambuf_iterator<char>{in}, std::istreambuf_iterator<char>{}};
    std::erase(text, '\r');
    return text;
}

auto cells() -> const std::vector<execdoc::CellResult>& {
    static const std::vector<execdoc::CellResult> results =
        execdoc::run_cells(document(), standard_library()).value_or(std::vector<execdoc::CellResult>{});
    return results;
}

// Whether text calls module.name.
auto calls(std::string_view text, const std::string& name) -> bool { return text.contains(name + "("); }

auto figure(const execdoc::CellResult& cell) -> std::optional<Scene> {
    const auto graphic = cell.output ? cell.output->get<Graphic>() : std::nullopt;
    return graphic && graphic->scene ? std::optional{*graphic->scene} : std::nullopt;
}

auto every_cell_runs(TestContext& t) -> void {
    t.expect(cells().size() > 120, std::format("{} cells", cells().size()));
    for (const auto& cell : cells()) {
        t.expect(!cell.error, cell.source.substr(0, 90) + ": " + cell.message);
        if (const auto scene = figure(cell)) {
            t.expect_that(graphics::to_svg(*scene), [](const std::string& svg) { return !checks::xml_problem(svg); }, "a sound SVG");
        }
        if (const auto graphic = cell.output ? cell.output->get<Graphic>() : std::nullopt; graphic && graphic->animation) {
            t.expect_that(animation::to_svg(*graphic->animation), [](const std::string& svg) { return !checks::xml_problem(svg) && svg.contains("<animate "); }, "a moving SVG");
        }
    }
}

// The functions of the modules that draw which take the options of a page: those give figures.
auto every_figure_function_is_called(TestContext& t) -> void {
    std::string text;
    for (const auto& cell : cells()) {
        text += cell.source + "\n";
    }
    constexpr std::array<std::string_view, 10> modules{"plot", "charts", "field_plots", "space_plot", "diagram", "draw", "control_plots", "knot_diagrams", "phase_diagrams", "model_diagrams"};
    constexpr std::array<std::string_view, 2> pages{"plot.blank_page", "plot.polar_page"};  // to draw on, by other code
    std::size_t count = 0;
    for (const auto& f : standard_library().functions()) {
        const std::string name = f.module_name + "." + f.name;
        const bool draws = std::ranges::contains(modules, f.module_name) &&
                           (!f.class_name.empty() || std::ranges::any_of(f.options, [](const std::string& o) { return o.starts_with("title: "); }));
        if (draws && !std::ranges::contains(pages, name)) {
            ++count;
            t.expect(calls(text, name), name + " is not in the gallery");
        }
    }
    t.expect(count > 140, std::format("{} figure functions", count));
}

auto figures_are_golden(TestContext& t) -> void {
    std::vector<std::vector<Scene>> sheets(1);
    for (const auto& cell : cells()) {
        if (auto scene = figure(cell); scene && scene->width <= 640.0) {  // not a page of several
            if (sheets.back().size() == 24) {
                sheets.emplace_back();
            }
            sheets.back().push_back(std::move(*scene));
        }
    }
    int number = 0;
    for (const auto& sheet : sheets) {
        t.with(plot::plot_grid(sheet, 4).and_then([](const Scene& s) { return graphics::to_png(s, 0.5); }), "a sheet", [&](const std::string& png) {
            const auto problem = checks::golden_problem((g_tests / "golden").string(), std::format("gallery_{}.png", number), png);
            t.expect(!problem, problem.value_or(""));
        });
        ++number;
    }
}

auto shows(TestContext& t, std::string_view text, std::string_view expected) -> void {
    const auto value = standard_library().evaluate(text);
    const std::string got = value ? value->to_string() : "error: " + value.error().message;
    t.expect(got == expected, std::format("{} is {}, expected {}", text, got, expected));
}

// A wrong call says what is wrong.
auto errors_name_the_argument(TestContext& t) -> void {
    shows(t, "plot.function(sin(x), 0, 1, titel = \"a\", dark = maybe)",
          "error: plot.function: dark must be true or false, not an expression");
    const auto message = [](std::string_view text) {
        const auto value = standard_library().evaluate(text);
        return value ? std::string{"no error"} : value.error().message;
    };
    t.expect(message("plot.function(sin(x), 0, 1, titel = \"a\")").starts_with("plot.function: there is no argument titel; the names are f, a, b, label"), "a wrong name");
    t.expect(message("plot.function(sin(x), 0)") == "plot.function: needs argument 3, b", message("plot.function(sin(x), 0)"));
    t.expect(message("plot.function(x*y, 0, 1)") == "plot.function: argument 1 (f) must be an expression with at most one symbol, not an expression", message("plot.function(x*y, 0, 1)"));
    t.expect(message("space_plot.curve([t, t, t], 0, 1, camera = {azimut: 3})").contains("camera must be a record of azimuth, elevation"), message("space_plot.curve([t, t, t], 0, 1, camera = {azimut: 3})"));
    t.expect(message("draw.overlay([plot.function(x, 0, 1), space_plot.label([0, 0, 0], \"a\")])").contains("of the plane and of space"), "two kinds of figures");
    t.expect(message("draw.overlay([1])").contains("needs figures of plot or space_plot"), "no figure");
}

// Layers of an overlay, in one figure, are the layers of the builder itself.
auto overlays_are_one_plot(TestContext& t) -> void {
    const auto value = standard_library().evaluate("draw.overlay([plot.line([0, 1], [0, 1], label = \"a\", title = \"no\"), plot.scatter([0, 1], [1, 0], x_max = 3)], title = \"t\", x_range = [-1, 2])");
    plot::Options o;
    o.title = "t";
    o.x_min = -1;
    o.x_max = 2;
    const auto direct = plot::Plot(o).line({0, 1}, {0, 1}, "a").scatter({0, 1}, {1, 0}).render();
    t.expect_that(value, [&](const Value& v) { return v.get<Graphic>().has_value() && direct == *v.get<Graphic>()->scene; }, "the same scene");
}

}  // namespace

auto main() -> int {
    return TestSuite("gallery")
        .test("every_cell_runs", every_cell_runs)
        .test("every_figure_function_is_called", every_figure_function_is_called)
        .test("errors_name_the_argument", errors_name_the_argument)
        .test("overlays_are_one_plot", overlays_are_one_plot)
        .test("figures_are_golden", figures_are_golden)
        .run();
}
