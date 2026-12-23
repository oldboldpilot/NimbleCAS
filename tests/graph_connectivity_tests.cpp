// Tests for nimblecas.graph_connectivity. The connectivity of a complete graph is n - 1, of a cube its dimension, of Petersen's
// graph 3, of Meredith's graph 4, of the Harary graph H(k, n) k (F. Harary, "Graph Theory"). Small cases are written out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_connectivity;
import nimblecas.named_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_connectivity;
using named_graphs::NamedGraph;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);

using Vertices = std::vector<Vertex>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
auto value_of(const Result<VertexConnectivity>& c) -> Result<std::size_t> { return c.transform([](const VertexConnectivity& v) { return v.value; }); }
auto weight_of(const Result<GlobalCut>& c) -> Result<std::int64_t> { return c.transform([](const GlobalCut& v) { return v.weight; }); }

auto routes(TestContext& t) -> void {
    // Two squares with a common corner 2.
    const Graph g = graph(7, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {2, 4}, {4, 5}, {5, 6}, {6, 2}});
    t.expect_that(disjoint_routes(g, 0, 5), [](const DisjointRoutes& r) { return r.routes.size() == 2 && r.edge_cut.size() == 2 && r.vertex_cut.empty(); }, "two without a common edge");
    t.expect(disjoint_routes(g, 0, 5, SharedParts::nothing) == DisjointRoutes{.routes = {{.vertices = {0, 1, 2, 4, 5}, .edges = {0, 1, 4, 5}}}, .vertex_cut = {2}, .edge_cut = {}}, "all through the corner");
    t.expect_that(disjoint_routes(built(complete_graph(6)), 1, 4, SharedParts::nothing), [](const DisjointRoutes& r) { return r.routes.size() == 5 && r.vertex_cut == Vertices{0, 2, 3, 5} && r.edge_cut.size() == 1; }, "K6: four vertices and an edge");
    t.expect_that(disjoint_routes(graph(2, {{0, 1}, {0, 1}, {1, 0}}), 0, 1, SharedParts::nothing), [](const DisjointRoutes& r) { return r.routes.size() == 3 && r.edge_cut == std::vector<EdgeId>{0, 1, 2}; }, "parallel edges");
    t.expect(disjoint_routes(arrows(2, {{1, 0}}), 0, 1) == DisjointRoutes{} && disjoint_routes(g, 0, 0) == kDomain && disjoint_routes(g, 0, 7) == kDomain, "none, and refused");
}

auto connectivity(TestContext& t) -> void {
    t.expect(vertex_connectivity(built(complete_graph(5))) == VertexConnectivity{.value = 4, .separator = std::nullopt} && vertex_connectivity(graph(1, {})) == VertexConnectivity{.value = 0, .separator = std::nullopt} && vertex_connectivity(Graph{}) == kDomain, "complete graphs");
    t.expect(vertex_connectivity(graph(3, {{0, 1}})) == VertexConnectivity{.value = 0, .separator = Vertices{}} && vertex_connectivity(built(path_graph(3))) == VertexConnectivity{.value = 1, .separator = Vertices{1}}, "none and one");
    t.expect(value_of(vertex_connectivity(built(petersen_graph()))) == std::size_t{3} && value_of(vertex_connectivity(built(hypercube_graph(5)))) == std::size_t{5} && value_of(vertex_connectivity(built(named_graphs::named_graph(NamedGraph::meredith)))) == std::size_t{4}, "named graphs");
    for (std::size_t k = 2; k < 8; ++k) {
        const Graph h = built(named_graphs::harary_graph(k, 11));
        t.expect(value_of(vertex_connectivity(h)) == k && weight_of(edge_connectivity(h)) == static_cast<std::int64_t>(k), std::format("H({}, 11)", k));
    }
    // A directed cycle, and with a shortcut that does not help on the way back.
    t.expect(value_of(vertex_connectivity(arrows(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}))) == std::size_t{1} && weight_of(edge_connectivity(arrows(3, {{0, 1}, {1, 2}, {0, 2}}))) == std::int64_t{0}, "directed");
    t.expect(edge_connectivity(graph(2, {{0, 1, 9}, {0, 1, -4}})) == GlobalCut{.weight = 2, .side = {0, 1}, .edges = {0, 1}} || edge_connectivity(graph(2, {{0, 1, 9}, {0, 1, -4}})) == GlobalCut{.weight = 2, .side = {1, 0}, .edges = {0, 1}}, "weights are not read");
    // Two triangles joined by two edges.
    const Graph pair = graph(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}});
    t.expect(edge_connected_components(pair, 2) == Components{.label = {0, 0, 0, 0, 0, 0}, .count = 1} && edge_connected_components(pair, 3) == Components{.label = {0, 0, 1, 2, 2, 3}, .count = 4}, "three ways from 0 to 1 and from 3 to 4, two between them");
    t.expect(edge_connected_components(pair, 0) == kDomain && vertex_connectivity(graph(600, {})) == kLarge && edge_connectivity(graph(1, {})) == kDomain, "refused");
}

auto blocks(TestContext& t) -> void {
    // A triangle, a bridge, a double edge with a loop, and a lonely vertex.
    const Graph g = graph(6, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 3}, {4, 4}});
    t.expect(block_forest(g) == BlockForest{.blocks = {{{0, 1, 2}, {0, 1, 2}}, {{2, 3}, {3}}, {{3, 4}, {4, 5, 6}}, {{5}, {}}}, .cut_vertices = {2, 3}, .links = {{0, 0}, {1, 0}, {1, 1}, {2, 1}}}, "four blocks");
    t.expect(block_forest(graph(1, {{0, 0}})) == BlockForest{.blocks = {{{0}, {0}}}, .cut_vertices = {}, .links = {}} && block_forest(Graph{}) == BlockForest{} && block_forest(arrows(1, {})) == kDomain, "small");
    t.expect_that(block_forest(built(path_graph(100'000))), [](const BlockForest& b) { return b.blocks.size() == 99'999 && b.cut_vertices.size() == 99'998; }, "a long path, without recursion");
}

auto ears(TestContext& t) -> void {
    const auto open = [](bool expected) { return [expected](const std::optional<EarDecomposition>& e) { return e.transform([&](const EarDecomposition& d) { return d.open == expected; }).value_or(false); }; };
    const auto none = [](const auto& e) { return !e.has_value(); };
    t.expect_that(ear_decomposition(built(petersen_graph())), [&](const std::optional<EarDecomposition>& e) { return open(true)(e) && e->ears.size() == 6; }, "Petersen: 15 - 10 + 1 ears");
    t.expect_that(ear_decomposition(graph(5, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 2}})), open(false), "two triangles with a common vertex");
    t.expect_that(ear_decomposition(built(path_graph(2))), none, "a bridge");
    t.expect_that(ear_decomposition(graph(2, {})), none, "not connected");
    t.expect_that(strong_orientation(built(cycle_graph(3))), [](const std::optional<Graph>& h) { return h.transform([](const Graph& x) { return x.is_directed() && strongly_connected_components(x).transform([](const Components& c) { return c.count; }) == std::size_t{1}; }).value_or(false); }, "a triangle");
    t.expect_that(strong_orientation(built(path_graph(3))), none, "a path has none");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_connectivity")
        .test("routes", routes)
        .test("connectivity", connectivity)
        .test("blocks", blocks)
        .test("ears", ears)
        .run();
}
