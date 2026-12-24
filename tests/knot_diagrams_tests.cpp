// Tests for nimblecas.knot_diagrams and nimblecas.link_arguments. The invariants of the named links are those of the Knot Atlas (determinants 1,
// 2, 3, 5, 4, 5, 8 and 16); the golden sheet was looked at.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graphics;
import nimblecas.knots;
import nimblecas.knot_diagrams;
import nimblecas.library;
import nimblecas.link_arguments;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::knot_diagrams;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using topology::Link;

namespace {

const std::filesystem::path g_golden = std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto link_of(std::string_view text) -> Result<Link> {
    const auto read = Library{}.evaluate(text).transform([](const Value& v) { return Conversion<Link>::from(v); }).value_or(std::nullopt);
    return read ? Result<Link>{*read} : make_error<Link>(MathError::domain_error);
}

auto names(TestContext& t) -> void {
    struct Known {
        std::string_view name;
        std::size_t crossings;
        std::size_t components;
        std::int64_t determinant;
    };
    for (const auto& [name, crossings, components, determinant] :
         {Known{"unknot", 0, 1, 1}, Known{"hopf_link", 2, 2, 2}, Known{"trefoil", 3, 1, 3}, Known{"figure_eight", 4, 1, 5}, Known{"solomon_link", 4, 2, 4},
          Known{"cinquefoil", 5, 1, 5}, Known{"whitehead_link", 5, 2, 8}, Known{"borromean_rings", 6, 3, 16}}) {
        t.with(link_of(name), std::string{name}, [&](const Link& link) {
            t.expect(link.crossings() == crossings && link.components() == components, std::format("{}: crossings and components", name));
            t.expect(topology::determinant(link) == BigInt::from_i64(determinant), std::format("{}: determinant", name));
        });
    }
    t.expect_that(link_of("whitehead_link").and_then([](const Link& l) { return l.linking_number(0, 1); }), [](std::int64_t n) { return n == 0; }, "the Whitehead link is not linked in number");
    t.expect(!link_of("no_knot") && !link_of("[[1, 2, 3, 4]]") && !link_of("{braid: [3], strands: 2}"), "what is no link");
    t.expect_that(link_of("{crossings: [], free_loops: 2}"), [](const Link& l) { return l.components() == 2; }, "two loops");
}

auto places(TestContext& t) -> void {
    t.with(link_of("trefoil").and_then(place_link), "the trefoil", [&](const LinkDrawing& d) {
        t.expect(d.components.size() == 1 && d.crossings.size() == 3 && d.arcs.size() == 3, "three arcs of one line");
        // Its picture has a symmetry of three turns, so the crossings are at the corners of an equilateral triangle.
        const auto side = [&](std::size_t i, std::size_t j) { return std::hypot(d.crossings.at(i).x - d.crossings.at(j).x, d.crossings.at(i).y - d.crossings.at(j).y); };
        t.expect(std::abs(side(0, 1) - side(1, 2)) < 1e-3 && std::abs(side(0, 1) - side(0, 2)) < 1e-3, "three equal sides");
    });
    t.with(link_of("{crossings: [[1, 5, 2, 4], [3, 1, 4, 6], [5, 3, 6, 2]], free_loops: 1}").and_then(place_link), "with a free loop", [&](const LinkDrawing& d) {
        t.expect(d.components.size() == 2 && d.arcs.size() == 4, "a loop beside it");
    });
    // Curls within curls: circles alone would need thousands of pixels.
    for (const std::string_view curls : {"{braid: [1, 2, -3]}", "{braid: [1, 2, 3, 4, 5, 6]}"}) {
        t.with(link_of(curls).and_then(place_link), std::string{curls}, [&](const LinkDrawing& d) {
            t.expect(d.width < 1200.0 && d.height < 1200.0, std::format("{} takes {} x {}", curls, d.width, d.height));
        });
    }
    t.expect_error(Link::from_braid(std::vector<int>(61, 1), 2).and_then(place_link), MathError::not_implemented, "61 crossings");
}

auto golden(TestContext& t) -> void {
    const std::vector<std::pair<std::string, std::string_view>> all{
        {"unknot", "unknot"}, {"trefoil", "trefoil"}, {"figure eight", "figure_eight"}, {"Hopf link", "hopf_link"}, {"Whitehead link", "whitehead_link"},
        {"Borromean rings", "borromean_rings"}, {"cinquefoil", "cinquefoil"}, {"a curl", "{braid: [1, 2, -3]}"}, {"six curls", "{braid: [1, 2, 3, 4, 5, 6]}"}};
    std::vector<graphics::Scene> scenes;
    bool dark = false;
    for (const auto& [title, text] : all) {
        t.with(link_of(text).and_then([&](const Link& link) { return knot_diagram(link, {.title = title, .dark = dark, .crossings = title == "figure eight"}); }), title, [&](const graphics::Scene& s) {
            t.expect_that(graphics::to_svg(s), [](const std::string& svg) { return !checks::xml_problem(svg); }, title + " as SVG");
            scenes.push_back(s);
        });
        dark = title == "Borromean rings";
    }
    constexpr double kCell = 360.0;
    graphics::Scene sheet;
    sheet.width = 3.0 * kCell;
    sheet.height = 3.0 * kCell;
    sheet.background = graphics::kWhite;
    for (std::size_t i = 0; i < scenes.size(); ++i) {
        const auto column = static_cast<double>(i % 3);
        const auto row = static_cast<double>(i / 3);
        const double scale = std::min(1.0, kCell / std::max(scenes[i].width, scenes[i].height));
        sheet.add(graphics::Group{.elements = scenes[i].elements,
                                  .transform = graphics::Affine::translate(column * kCell + (kCell - scale * scenes[i].width) / 2.0, row * kCell).after(graphics::Affine::scale(scale, scale)),
                                  .clip = {}});
    }
    t.with(graphics::to_png(sheet), "a sheet", [&](const std::string& png) {
        const auto problem = checks::golden_problem(g_golden.string(), "knot_diagrams.png", png);
        t.expect(!problem, problem.value_or(""));
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.knot_diagrams").test("names", names).test("places", places).test("golden", golden).run();
}
