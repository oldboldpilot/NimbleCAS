// Tests for nimblecas.diagram.
// @author Olumuyiwa Oluwasanmi
//
// Expected values are by hand: the layers of small graphs, the centring of a tree, the DOT and
// Mermaid text of a two-node graph. The golden pictures were looked at, light and dark, before
// they were committed.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.diagram;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::diagram;
using nimblecas::graphics::Scene;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden =
    std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto flowchart() -> Network {
    return {.nodes = {{"start", Shape::ellipse}, {"read a line", Shape::box}, {"end of file?", Shape::diamond},
                      {"count it", Shape::rounded}, {"print the count", Shape::box}, {"stop", Shape::ellipse}},
            .edges = {{0, 1}, {1, 2}, {2, 3, "no"}, {3, 1}, {2, 4, "yes"}, {4, 5}, {0, 5, "quit", Dash::dashed}}};
}

auto gallery(bool dark) -> std::vector<std::pair<std::string, Result<Scene>>> {
    const auto titled = [dark](std::string title) { return Options{std::move(title), dark}; };
    std::vector<std::pair<std::string, Result<Scene>>> out;
    out.emplace_back("layered", draw(flowchart(), Layout::layered, titled("layered")));
    const auto petersen = network_of(*petersen_graph());
    out.emplace_back("force", draw(*petersen, Layout::force, titled("force: the Petersen graph")));
    out.emplace_back("circular", draw(*network_of(*complete_graph(7)), Layout::circular, titled("circular: K7")));
    // The graph of the dodecahedron: two rings of five, and one of ten between them.
    Network solid{.nodes = {}, .edges = {}, .directed = false};
    for (std::size_t i = 0; i < 20; ++i) {
        solid.nodes.push_back({std::format("{}", i), Shape::circle});
    }
    for (std::size_t i = 0; i < 5; ++i) {
        solid.edges.append_range(std::vector<diagram::Edge>{{i, (i + 1) % 5}, {i, 5 + 2 * i}, {15 + i, 15 + (i + 1) % 5}, {15 + i, 6 + 2 * i}});
    }
    for (std::size_t i = 0; i < 10; ++i) {
        solid.edges.push_back({5 + i, 5 + (i + 1) % 10});
    }
    out.emplace_back("planar", draw(solid, Layout::planar, titled("planar: the dodecahedron")));
    out.emplace_back("grid", draw(*network_of(*grid_graph(3, 4)), Layout::grid, titled("grid")));
    const Expr x = Expr::symbol("x");
    const Expr e = Expr::sum({Expr::power(x, Expr::integer(2)), Expr::product({Expr::integer(3), Expr::apply("sin", {x})}),
                              Expr::symbol("y")});
    out.emplace_back("tree", draw(*expression_tree(e), Layout::tree, titled("expression tree")));
    const std::vector<std::string> states{"idle", "run", "done"};
    const std::vector<Transition> moves{{0, 1, "go"}, {1, 1, "tick"}, {1, 2, "finish"}, {2, 0, "reset"}, {1, 0, "stop"}};
    const std::vector<std::size_t> accepting{2};
    out.emplace_back("states", state_machine(states, moves, 0, accepting, titled("state machine")));
    const std::vector<Object> objects{{"A \xc3\x97 B", 0, 1}, {"A", 1, 0}, {"B", 1, 2}, {"X", 2, 1}};
    const std::vector<diagram::Edge> arrows{{0, 1, "\xcf\x80\xe2\x82\x81"}, {0, 2, "\xcf\x80\xe2\x82\x82"}, {3, 1, "f"},
                                   {3, 2, "g"}, {3, 0, "u", Dash::dashed}};
    out.emplace_back("commutative", commutative_diagram(objects, arrows, titled("the product")));
    const std::vector<Block> blocks{{"reference", 0, 1}, {"sum", 2, 1}, {"controller", 1, 1}, {"plant", 1, 1},
                                    {"scope", 1, 0}};
    const std::vector<Wire> wires{{0, 0, 1, 0}, {1, 0, 2, 0}, {2, 0, 3, 0}, {3, 0, 4, 0}, {3, 0, 1, 1}};
    out.emplace_back("blocks", block_diagram(blocks, wires, titled("a feedback loop")));
    const std::vector<graphics::Point> vertices{{0, 2}, {0, 0}, {1, 1}, {3, 1}, {4, 2}, {4, 0}, {2, -0.4}};
    const std::vector<Line> lines{{0, 2, Propagator::fermion, "e-"}, {2, 1, Propagator::fermion, "e+"},
                                  {2, 3, Propagator::photon, "photon"}, {3, 4, Propagator::fermion, "q"},
                                  {5, 3, Propagator::fermion, "q bar"}, {1, 6, Propagator::gluon, "g"},
                                  {6, 5, Propagator::scalar, "H"}, {0, 4, Propagator::ghost, "c", -0.3}};
    out.emplace_back("feynman", feynman_diagram(vertices, lines, titled("Feynman lines")));
    const std::vector<Part> parts{
        {Component::voltage_source, {0, 0}, {0, 2}, "V"},     {Component::toggle, {0, 2}, {1.3, 2}, "S"},
        {Component::resistor, {1.3, 2}, {3, 2}, "R"},         {Component::inductor, {3, 2}, {3, 0}, "L"},
        {Component::capacitor, {3, 2}, {4.5, 2}, "C"},        {Component::diode, {4.5, 2}, {4.5, 0}, "D"},
        {Component::current_source, {4.5, 0}, {3, 0}, "I"},   {Component::wire, {3, 0}, {0, 0}},
        {Component::ground, {1.5, 0}, {}, "0 V"}};
    out.emplace_back("circuit", circuit_diagram(parts, titled("circuit")));
    const std::vector<std::string> sets{"even", "prime", "square"};
    const std::vector<std::string> counts{"3", "3", "1", "2", "1", "0", "0"};
    out.emplace_back("venn", venn(sets, counts, titled("Venn: up to 10")));
    const std::vector<Task> tasks{{"design", 0, 3}, {"build", 2, 5}, {"test the whole thing", 5, 4}, {"ship", 9, 0}};
    out.emplace_back("gantt", gantt(tasks, titled("Gantt")));
    const std::vector<double> sizes{40, 25, 12, 10, 8, 3, 1, 1};
    const std::vector<std::string> names{"core", "solvers", "plots", "finance", "docs", "tools", "misc", "other"};
    out.emplace_back("treemap", treemap(sizes, names, titled("tree map")));
    const std::vector<std::string> nodes{"coal", "gas", "power", "heat", "homes", "industry", "losses"};
    const std::vector<Flow> flows{{0, 2, 30}, {1, 2, 20}, {1, 3, 25}, {2, 4, 15}, {2, 5, 20}, {2, 6, 15},
                                  {3, 4, 20}, {3, 6, 5}};
    out.emplace_back("sankey", sankey(nodes, flows, titled("Sankey")));
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.diagram")
        .test("layers_follow_the_arrows",
              [](TestContext& t) {
                  const Network chain{.nodes = std::vector<Node>(3), .edges = {{2, 1}, {1, 0}}};
                  const auto p = place(chain, Layout::layered);
                  t.expect(p && p->centres[2].y < p->centres[1].y && p->centres[1].y < p->centres[0].y, "downwards");
                  const Network loop{.nodes = std::vector<Node>(2), .edges = {{0, 1}, {1, 0}, {1, 1}}};
                  const auto q = place(loop, Layout::layered);
                  t.expect(q && q->centres[0].y < q->centres[1].y && q->routes.size() == 3, "a cycle is broken");
              })
        .test("a_parent_stands_over_its_children",
              [](TestContext& t) {
                  const Network n{.nodes = std::vector<Node>(4), .edges = {{0, 1}, {0, 2}, {0, 3}}};
                  const auto p = place(n, Layout::tree);
                  t.expect(p && std::abs(p->centres[0].x - p->centres[2].x) < 1e-9 &&
                               p->centres[1].x < p->centres[2].x && p->centres[2].x < p->centres[3].x,
                           "in order, centred");
                  const Network cycle{.nodes = std::vector<Node>(2), .edges = {{0, 1}, {1, 0}}};
                  t.expect(!place(cycle, Layout::tree), "not a forest");
              })
        .test("planar_graphs_are_drawn_flat",
              [](TestContext& t) {
                  const auto planar = [](const Result<Graph>& g) { return g.and_then(network_of).and_then([](const Network& n) { return place(n, Layout::planar); }); };
                  t.expect_error(planar(complete_graph(5)), MathError::domain_error, "K5 is not planar");
                  t.expect(planar(complete_graph(4)).has_value() && planar(grid_graph(12, 12)).has_value(), "K4 and a grid are");
                  const Network n{.nodes = std::vector<Node>(3), .edges = {{0, 1}, {0, 1}, {1, 0}, {1, 1}, {1, 2}}};
                  t.with(place(n, Layout::planar), "parallel edges and a loop", [&](const Placement& p) {
                      t.expect(p.routes[0].size() == 3 && p.routes[1].size() == 3 && p.routes[2].size() == 3 && p.routes[3].size() == 5 && p.routes[4].size() == 2, "have bends");
                  });
              })
        .test("text_forms",
              [](TestContext& t) {
                  const Network n{.nodes = {{"a\"b", Shape::box}, {"c", Shape::diamond}}, .edges = {{0, 1, "x|y"}}};
                  t.expect_eq(to_dot(n).value_or(""),
                              std::string{"digraph {\n  n0 [label=\"a\\\"b\", shape=box];\n"
                                          "  n1 [label=\"c\", shape=diamond];\n  n0 -> n1 [label=\"x|y\"];\n}\n"},
                              "DOT");
                  t.expect_eq(to_mermaid(n).value_or(""),
                              std::string{"flowchart TD\n  n0[\"a#34;b\"]\n  n1{\"c\"}\n  n0 -->|\"x#124;y\"| n1\n"},
                              "Mermaid");
                  const Network line{.nodes = {{"a", Shape::box}, {"b", Shape::box}}, .edges = {{.from = 0, .to = 1, .arrow = false}}};
                  t.expect(to_dot(line).value_or("").contains("n0 -> n1 [dir=none];") && to_mermaid(line).value_or("").contains("n0 --- n1"), "a line without an arrow");
              })
        .test("what_cannot_be_drawn_is_refused",
              [](TestContext& t) {
                  t.expect(!place({.nodes = {}, .edges = {{0, 0}}}, Layout::grid), "missing node");
                  const std::vector<std::string> two{"a", "b"};
                  const std::vector<Flow> round{{0, 1, 1}, {1, 0, 1}};
                  t.expect(!sankey(two, round), "a cycle of flows");
                  const std::vector<double> none{0, 0};
                  t.expect(!treemap(none, {}), "nothing to map");
                  t.expect(!venn(two, two), "regions");
                  const std::vector<Part> flat{{Component::resistor, {1, 1}, {1, 1}}};
                  t.expect(!circuit_diagram(flat), "a part of no length");
              })
        .test("golden_pictures_light_and_dark",
              [](TestContext& t) {
                  for (const bool dark : {false, true}) {
                      for (const auto& [name, scene] : gallery(dark)) {
                          t.expect(scene.has_value(), name + " draws");
                          if (!scene) {
                              continue;
                          }
                          const auto svg = graphics::to_svg(*scene);
                          t.expect(svg && !checks::xml_problem(*svg), name + " is well formed");
                          const auto png = graphics::to_png(*scene);
                          t.expect(png && !checks::png_problem(*png), name + " is a sound PNG");
                          if (png) {
                              const auto problem = checks::golden_problem(
                                  g_golden.string(), std::format("diagram_{}_{}.png", name, dark ? "dark" : "light"), *png);
                              t.expect(!problem, problem.value_or(""));
                          }
                      }
                  }
              })
        .run();
}
