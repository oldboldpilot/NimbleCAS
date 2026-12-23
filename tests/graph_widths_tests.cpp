// Tests for nimblecas.graph_widths. Known values: a grid has the treewidth and the pathwidth of its shorter side, a complete
// graph n - 1, a tree 1, a cycle 2; Petersen's graph 4 and the pathwidth 5, the dodecahedron and the icosahedron 6 (H. L.
// Bodlaender, "A partial k-arboretum"), the cube of dimension 4 has 6; a complete binary tree of height h has the
// pathwidth h / 2, rounded up. The clique width of an n x n grid is n + 1 (Golumbic and Rotics), that of a long cycle 4.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_widths;
import nimblecas.named_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_widths;
using named_graphs::NamedGraph;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto named(NamedGraph which) -> Graph { return built(named_graphs::named_graph(which)); }

auto is_width(const Result<WidthBounds>& found, const Graph& g, std::size_t width) -> bool {
    return found.transform([&](const WidthBounds& w) {
        return w.exact() == width && w.decomposition.width() == width && is_tree_decomposition(g, w.decomposition) == true;
    }).value_or(false);
}

auto trees(TestContext& t) -> void {
    for (const auto& [g, width, name] : {std::tuple{built(grid_graph(5, 5)), 5, "5 x 5"}, {built(grid_graph(3, 30)), 3, "3 x 30"}, {built(complete_graph(9)), 8, "K9"}, {built(cycle_graph(50)), 2, "a cycle"},
                                         {built(named_graphs::complete_tree(3, 4)), 1, "a tree"}, {built(petersen_graph()), 4, "Petersen"}, {named(NamedGraph::dodecahedron), 6, "the dodecahedron"},
                                         {named(NamedGraph::icosahedron), 6, "the icosahedron"}, {built(named_graphs::hamming_graph(4, 2)), 6, "the cube of dimension 4"}, {built(named_graphs::complete_bipartite_graph(3, 7)), 3, "K(3, 7)"},
                                         {graph(4, {}), 0, "no edges"}, {graph(3, {{0, 1}, {0, 1}, {2, 2}}), 1, "loops and parallel edges"}, {Graph{}, 0, "nothing"}}) {
        t.expect(is_width(treewidth(g), g, static_cast<std::size_t>(width)), name);
    }
    t.expect_that(treewidth(built(grid_graph(7, 7)), 10), [](const WidthBounds& w) { return !w.exact() && w.lower <= 7 && w.upper >= 7 && w.lower >= 2; }, "true bounds when the budget is spent");
    t.expect(treewidth(built(Graph::make(2, {{0, 1}}, Directedness::directed))) == kDomain && treewidth(graph(3000, {})) == std::unexpected(MathError::not_implemented), "refused");
}

auto paths(TestContext& t) -> void {
    for (const auto& [g, width, name] : {std::tuple{built(grid_graph(4, 9)), 4, "4 x 9"}, {built(petersen_graph()), 5, "Petersen"}, {built(named_graphs::complete_tree(2, 2)), 1, "height 2"}, {built(named_graphs::complete_tree(2, 4)), 2, "height 4"},
                                         {built(named_graphs::complete_tree(2, 5)), 3, "height 5"}, {built(path_graph(40)), 1, "a path"}, {built(complete_graph(6)), 5, "K6"}, {built(cycle_graph(12)), 2, "a cycle"}, {graph(2, {}), 0, "no edges"}, {Graph{}, 0, "nothing"}}) {
        t.expect(is_width(pathwidth(g), g, static_cast<std::size_t>(width)), name);
    }
}

auto decompositions(TestContext& t) -> void {
    const Graph square = built(cycle_graph(4));
    t.expect(decomposition_of(square, std::vector<Vertex>{0, 1, 2, 3}) == TreeDecomposition{.bags = {{0, 1, 3}, {1, 2, 3}, {2, 3}, {3}}, .links = {{0, 1}, {1, 2}, {2, 3}}}, "a square");
    t.expect(decomposition_of(square, std::vector<Vertex>{0, 1, 2}) == kDomain && decomposition_of(square, std::vector<Vertex>{0, 1, 2, 2}) == kDomain, "not an order");
    const auto is = [&](TreeDecomposition d) { return is_tree_decomposition(square, d); };
    t.expect(is({.bags = {{0, 1, 3}, {1, 2, 3}}, .links = {{0, 1}}}) == true && is({.bags = {{0, 1, 3}, {1, 2}}, .links = {{0, 1}}}) == false && is({.bags = {{0, 1, 3}, {1, 2, 3}}, .links = {}}) == false, "an edge is missing, or a link");
    t.expect(is({.bags = {{0, 1, 3}, {1, 3}, {0, 1, 2, 3}}, .links = {{0, 1}, {1, 2}}}) == false && is({.bags = {{0, 1, 2, 3, 4}}, .links = {}}) == false && is({}) == false && is_tree_decomposition(Graph{}, {}) == true, "0 is in two separate bags");
}

auto cliques(TestContext& t) -> void {
    const auto between = [](std::size_t width) { return [width](const CliqueWidthBounds& b) { return b.lower <= width && width <= b.upper; }; };
    t.expect(clique_width_bounds(built(complete_graph(7))) == CliqueWidthBounds{2, 2} && clique_width_bounds(built(named_graphs::complete_bipartite_graph(4, 9))) == CliqueWidthBounds{2, 2} && clique_width_bounds(graph(3, {})) == CliqueWidthBounds{1, 1} && clique_width_bounds(Graph{}) == CliqueWidthBounds{0, 0}, "cographs");
    t.expect(clique_width_bounds(built(path_graph(4))) == CliqueWidthBounds{3, 3} && clique_width_bounds(built(path_graph(60))) == CliqueWidthBounds{3, 3}, "paths");
    t.expect_that(clique_width_bounds(built(cycle_graph(20))), between(4), "a cycle");
    t.expect_that(clique_width_bounds(built(grid_graph(5, 5))), between(6), "a grid");
    using Path = std::optional<std::array<Vertex, 4>>;
    t.expect_that(induced_path_of_four(built(cycle_graph(4))), [](const Path& p) { return !p.has_value(); }, "a square has none");
    t.expect_that(induced_path_of_four(built(path_graph(4))), [](const Path& p) { return p == std::array<Vertex, 4>{0, 1, 2, 3}; }, "a path of four");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_widths")
        .test("trees", trees)
        .test("paths", paths)
        .test("decompositions", decompositions)
        .test("cliques", cliques)
        .run();
}
