// Tests for nimblecas.graph_covers. Petersen's graph has a greatest cut of 12 edges and needs five cliques; a cover by edges has
// n less the size of a greatest matching (Gallai); the divisors of 30 need three chains (Dilworth). Others are worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_covers;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_covers;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);

using Routes = std::vector<std::vector<Vertex>>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }

auto edges_and_cliques(TestContext& t) -> void {
    const auto size = [](std::size_t k) { return [k](const std::optional<std::vector<EdgeId>>& e) { return e.transform([k](const auto& list) { return list.size() == k; }).value_or(false); }; };
    t.expect_that(minimum_edge_cover(built(petersen_graph())), size(5), "a perfect matching");
    t.expect_that(minimum_edge_cover(graph(4, {{0, 1}, {0, 2}, {0, 3}})), size(3), "a star");
    t.expect_that(minimum_edge_cover(graph(1, {{0, 0}})), size(1), "a loop touches its vertex");
    t.expect_that(minimum_edge_cover(graph(3, {{0, 1}})), [](const auto& e) { return !e.has_value(); }, "a vertex without edges");
    t.expect(minimum_clique_cover(built(petersen_graph())).transform([](const Colouring& c) { return c.colours; }) == std::size_t{5} && minimum_clique_cover(built(complete_graph(6))).transform([](const Colouring& c) { return c.colours; }) == std::size_t{1} && minimum_clique_cover(arrows(1, {})) == kDomain, "cliques");
}

auto routes(TestContext& t) -> void {
    // A cross: 0 and 1 to 2, 2 to 3 and 4.
    const Graph cross = arrows(5, {{0, 2}, {1, 2}, {2, 3}, {2, 4}});
    t.expect(minimum_route_cover(cross).transform([](const RouteCover& c) { return c.routes.size(); }) == std::size_t{3}, "the middle is used once");
    t.expect_that(minimum_route_cover(cross, SharedParts::vertices), [](const RouteCover& c) { return c.routes.size() == 2 && c.routes.front().size() == 3 && c.apart.size() == 2; }, "or twice");
    // Divisors of 30, by divisibility with one prime more: 1, 2, 3, 5, 6, 10, 15, 30.
    const Graph divisors = arrows(8, {{0, 1}, {0, 2}, {0, 3}, {1, 4}, {1, 5}, {2, 4}, {2, 6}, {3, 5}, {3, 6}, {4, 7}, {5, 7}, {6, 7}});
    t.expect_that(minimum_route_cover(divisors, SharedParts::vertices), [](const RouteCover& c) { return c.routes.size() == 3 && c.apart.size() == 3; }, "the divisors of 30");
    t.expect(minimum_route_cover(arrows(2, {})) == RouteCover{.routes = Routes{{0}, {1}}, .apart = {}} && minimum_route_cover(arrows(2, {{0, 1}, {1, 0}})) == kDomain && minimum_route_cover(graph(1, {})) == kDomain && minimum_route_cover(arrows(3000, {})) == kLarge, "small and refused");
}

auto feedback_and_cuts(TestContext& t) -> void {
    t.expect(minimum_feedback_edges(arrows(3, {{0, 1, 5}, {1, 2, 3}, {2, 0, 4}, {1, 1, 7}})) == EdgeChoice{.edges = {1, 3}, .weight = 10}, "a triangle and a loop");
    t.expect(minimum_feedback_edges(graph(3, {{0, 1, 5}, {1, 2, 3}, {2, 0, 4}})) == EdgeChoice{.edges = {1}, .weight = 3} && minimum_feedback_edges(graph(2, {{0, 1, -1}})) == kDomain, "undirected");
    std::vector<Edge> round;
    for (std::size_t v = 0; v < 19; ++v) {
        round.push_back({v, (v + 1) % 19});
    }
    t.expect(minimum_feedback_edges(arrows(19, round)) == kLarge, "too many that reach each other");
    t.expect(maximum_cut(built(petersen_graph())).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{12} && maximum_cut(built(complete_graph(7))).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{12} && maximum_cut(built(grid_graph(4, 6))).transform([](const GlobalCut& c) { return c.weight; }) == std::int64_t{38}, "cuts");
    t.expect(maximum_cut(graph(4, {{0, 1, -2}, {2, 3, 5}})) == GlobalCut{.weight = 5, .side = {0, 0, 0, 1}, .edges = {1}} && maximum_cut(Graph{}) == GlobalCut{} && maximum_cut(built(path_graph(25))) == kLarge && maximum_cut(graph(2, {{0, 1, std::numeric_limits<std::int64_t>::min()}})) == std::unexpected(MathError::overflow), "signs and limits");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_covers")
        .test("edges and cliques", edges_and_cliques)
        .test("routes", routes)
        .test("feedback and cuts", feedback_and_cuts)
        .run();
}
