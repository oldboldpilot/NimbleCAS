// Tests for nimblecas.model_diagrams. The networks are known from the models; the golden sheet was looked at.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.diagram;
import nimblecas.graphics;
import nimblecas.model_diagrams;
import nimblecas.render_checks;
import nimblecas.simulation;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::model_diagrams;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden = std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

// A feedback loop: y' = k (r - y).
auto loop() -> sim::Model {
    return {.components = {sim::source("r", sim::time_symbol()), sim::sum_block("difference", 1.0, -1.0), sim::gain("k", 4.0), sim::integrator("y")},
            .connections = {{"r.y", "difference.u1"}, {"difference.y", "k.u"}, {"k.y", "y.u"}, {"y.y", "difference.u2"}},
            .open = {}};
}
// A resistor, a coil and a capacitor in a ring with a source and its ground.
constexpr std::string_view kRing = R"(voltage_source s 5*sin(time)
resistor r 100
inductor l 0.1
capacitor c 1e-6
ground g
connect s.p r.p
connect r.n l.p
connect l.n c.p
connect c.n s.n
connect s.n g.p
)";

auto networks(TestContext& t) -> void {
    t.with(model_network(loop()), "the loop", [&](const diagram::Network& n) {
        t.expect(n.nodes.size() == 4 && n.nodes[1].label == "difference" && n.nodes[1].shape == diagram::Shape::box, "four blocks");
        const std::vector<diagram::Edge> expected{{0, 1, "u1"}, {1, 2}, {2, 3}, {3, 1, "u2"}};
        t.expect(std::ranges::is_permutation(n.edges, expected), "the way of the signal");
    });
    // An output that reaches a second input through the first one.
    sim::Model chained = loop();
    chained.components.push_back(sim::gain("copy", 1.0));
    chained.connections.emplace_back("copy.u", "k.u");
    t.expect_that(model_network(chained), [](const diagram::Network& n) { return std::ranges::contains(n.edges, diagram::Edge{1, 4}) && !std::ranges::contains(n.edges, diagram::Edge{4, 2}); }, "a signal goes from outputs to inputs");
    t.expect_that(model_network({.components = {sim::resistor("a", 100.0), sim::resistor("b", 2.5)}, .connections = {{"b.p", "a.n"}}, .open = {}}, true),
                  [](const diagram::Network& n) { return n.nodes[0].label == "a (R = 100)" && n.edges == std::vector<diagram::Edge>{{.from = 1, .to = 0, .arrow = false}}; }, "numbers, and a line without an arrow");
}

auto refused(TestContext& t) -> void {
    t.expect_error(model_network({.components = {sim::ground("a"), sim::ground("a")}, .connections = {}, .open = {}}), MathError::domain_error, "one name twice");
    t.expect_error(model_network({.components = {sim::ground("a")}, .connections = {{"a.p", "b.p"}}, .open = {}}), MathError::domain_error, "no such component");
    t.expect_error(model_network({.components = {sim::ground("a"), sim::gain("k", 1.0)}, .connections = {{"a.p", "k.u"}}, .open = {}}), MathError::domain_error, "a signal on a wire");
    t.expect(!model_diagram("resistor r\n"), "a line without its number");
}

auto golden(TestContext& t) -> void {
    // A motor on a source that is set by a controller: signals and wires in one picture.
    const sim::Model drive{.components = {sim::source("speed", sim::time_symbol()), sim::gain("controller", 0.5), sim::signal_voltage_source("driver"), sim::dc_motor("motor", 1.0, 0.01, 0.1),
                                          sim::inertia("wheel", 0.02), sim::ground("earth")},
                           .connections = {{"speed.y", "controller.u"}, {"controller.y", "driver.u"}, {"driver.p", "motor.p"}, {"motor.n", "driver.n"}, {"driver.n", "earth.p"}, {"motor.shaft", "wheel.flange"}},
                           .open = {}};
    const std::vector<std::pair<std::string, Result<graphics::Scene>>> all{
        {"loop", model_diagram(loop(), {.title = "a feedback loop"})},
        {"ring", model_diagram(kRing, {.title = "a resonant circuit", .parameters = true})},
        {"drive", model_diagram(drive, {.title = "a drive", .dark = true})}};
    graphics::Scene sheet;
    sheet.background = graphics::kWhite;
    double left = 0.0;
    for (const auto& [name, scene] : all) {
        t.with(scene, name, [&](const graphics::Scene& s) {
            if (s.background) {
                sheet.add(graphics::Polygon{.points = {{left, 0.0}, {left + s.width, 0.0}, {left + s.width, s.height}, {left, s.height}}, .style = graphics::Style::filled(*s.background)});
            }
            sheet.add(graphics::Group{.elements = s.elements, .transform = graphics::Affine::translate(left, 0.0), .clip = {}});
            left += s.width;
            sheet.height = std::max(sheet.height, s.height);
        });
    }
    sheet.width = std::max(left, 1.0);
    t.with(graphics::to_png(sheet), "a sheet", [&](const std::string& png) {
        const auto problem = checks::golden_problem(g_golden.string(), "model_diagrams.png", png);
        t.expect(!problem, problem.value_or(""));
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.model_diagrams").test("networks", networks).test("refused", refused).test("golden", golden).run();
}
