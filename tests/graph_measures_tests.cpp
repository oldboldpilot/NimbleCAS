// Tests for nimblecas.graph_measures. The graph with six vertices for cliques, clans and clubs of distance 2 is that of R. J. Mokken
// and of S. Wasserman and K. Faust, "Social Network Analysis" (1994), section 7.3. The other numbers are worked out by hand on paths, stars
// and triangles.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_measures;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_measures;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);

using Groups = std::vector<std::vector<Vertex>>;
using Whole = std::vector<std::optional<std::int64_t>>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
auto star() -> Graph { return graph(4, {{0, 1}, {0, 2}, {0, 3}}); }
auto two_triangles() -> Graph { return graph(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {2, 3}}); }
auto near(double a, double b) -> bool { return std::abs(a - b) < 1e-13; }
auto are_near(const Result<std::vector<double>>& r, const std::vector<double>& expected) -> bool {
    return r.transform([&](const std::vector<double>& v) { return std::ranges::equal(v, expected, near); }).value_or(false);
}
auto is_near(const Result<std::optional<double>>& r, double expected) -> bool {
    return r.transform([&](const std::optional<double>& v) { return near(v.value_or(1e9), expected); }).value_or(false);
}
auto is_absent(const Result<std::optional<double>>& r) -> bool {
    return r.transform([](const std::optional<double>& v) { return !v.has_value(); }).value_or(false);
}

auto distances(TestContext& t) -> void {
    const Graph path = built(path_graph(3));
    t.expect_that(distance_summary(path), [](const DistanceSummary& s) {
        return s.eccentricity == Whole{2, 1, 2} && s.status == Whole{3, 2, 3} && s.radius == 1 && s.diameter == 2 && s.centre == std::vector<Vertex>{1} && s.periphery == std::vector<Vertex>{0, 2} && s.total == BigInt::from_i64(8) && s.pairs == 6 && near(s.mean, 4.0 / 3);
    }, "a path of three");
    t.expect_that(distance_summary(arrows(3, {{0, 1, 4}, {1, 2, 5}, {0, 2, 20}}), RouteLength::weights), [](const DistanceSummary& s) {
        return s.eccentricity == Whole{9, std::nullopt, std::nullopt} && s.radius == 9 && !s.diameter && s.centre == std::vector<Vertex>{0} && s.periphery.empty() && s.pairs == 3 && s.total == BigInt::from_i64(18);
    }, "directed, with lengths");
    t.expect(distance_summary(Graph{}) == DistanceSummary{} && distance_summary(graph(2, {{0, 1, 0}}), RouteLength::weights) == kDomain && distance_summary(graph(5000, {})) == kLarge, "none, and refused");
    t.expect(are_near(harmonic_centrality(path), {0.75, 1.0, 0.75}) && are_near(harmonic_centrality(graph(3, {{0, 1}})), {0.5, 0.5, 0.0}), "harmonic");
    t.expect(are_near(radiality_centrality(path), {1.5, 2.0, 1.5}) && radiality_centrality(graph(2, {})) == kDomain, "radiality");
    t.expect_that(efficiency(path), [](const Efficiency& e) { return near(e.global, 5.0 / 6) && e.local == 0.0; }, "a path is not efficient around a vertex");
    t.expect_that(efficiency(built(complete_graph(4))), [](const Efficiency& e) { return near(e.global, 1.0) && near(e.local, 1.0); }, "a complete graph is");
}

auto edges(TestContext& t) -> void {
    t.expect(are_near(edge_betweenness(built(path_graph(3))), {2, 2}) && are_near(edge_betweenness(built(cycle_graph(4))), {2, 2, 2, 2}) && are_near(edge_betweenness(two_triangles()), {1, 4, 4, 4, 1, 4, 9}), "between");
    t.expect(are_near(edge_betweenness(graph(2, {{0, 1}, {0, 1}, {1, 1}})), {0.5, 0.5, 0.0}), "parallel edges and a loop");
    std::vector<Edge> chain;
    for (Vertex v = 0; v < 1100; ++v) {
        chain.push_back({v, v + 1});
        chain.push_back({v, v + 1});
    }
    t.expect_error(edge_betweenness(graph(1101, chain)), MathError::overflow, "2^1100 routes");
    // A directed cycle: every vertex has a third of the time.
    t.expect_that(link_rank(arrows(3, {{0, 1}, {1, 2}, {2, 0}}), 0.9), [](const std::vector<double>& r) { return std::ranges::all_of(r, [](double x) { return std::abs(x - 0.3) < 1e-10; }); }, "the links of a cycle");
}

auto mixing(TestContext& t) -> void {
    t.expect(is_near(degree_assortativity(star()), -1.0) && is_near(degree_assortativity(built(path_graph(4))), -0.5) && is_absent(degree_assortativity(built(cycle_graph(5)))), "degrees");
    t.expect(is_near(assortativity(graph(4, {{0, 1}, {2, 3}}), std::vector<double>{1, 1, 7, 7}), 1.0) && is_near(assortativity(graph(4, {{0, 1}, {2, 3}}), std::vector<double>{1e300, 1e300, -1e300, -1e300}), 1.0) && !assortativity(star(), std::vector<double>{1}) && !assortativity(graph(1, {}), std::vector<double>{std::numeric_limits<double>::quiet_NaN()}), "numbers");
    t.expect(is_near(reciprocity(arrows(3, {{0, 1}, {1, 0}, {1, 2}, {2, 2}})), 2.0 / 3) && is_absent(reciprocity(arrows(1, {{0, 0}}))) && reciprocity(star()) == kDomain, "both ways");
    t.expect(are_near(mean_neighbour_degrees(star()), {1, 3, 3, 3}) && degree_connectivity(star()) == std::map<std::size_t, double>{{1, 3.0}, {3, 1.0}}, "degrees of neighbours");
}

auto similar(TestContext& t) -> void {
    const Graph path = built(path_graph(3));
    const auto between = [&](NeighbourSimilarity kind, double expected) {
        return vertex_similarity(path, kind).transform([&](const auto& s) { return near(s[0][2], expected) && s[2][0] == s[0][2] && s[0][1] <= 0.0; }).value_or(false);
    };
    t.expect(between(NeighbourSimilarity::common_neighbours, 1) && between(NeighbourSimilarity::jaccard, 1) && between(NeighbourSimilarity::dice, 1) && between(NeighbourSimilarity::cosine, 1) && between(NeighbourSimilarity::correlation, 1) && between(NeighbourSimilarity::adamic_adar, 1 / std::numbers::ln2), "the ends of a path");
    t.expect_that(vertex_similarity(star()), [](const auto& s) { return s[1][2] == 1.0 && s[0][1] == 0.0 && s[0][0] == 1.0; }, "Jaccard");
    t.expect_that(vertex_similarity(graph(1, {})), [](const auto& s) { return s[0][0] == 0.0; }, "no neighbours");
}

auto groups(TestContext& t) -> void {
    t.expect_that(divisive_communities(two_triangles()), [](const Communities& c) { return c.parts == Components{.label = {0, 0, 0, 1, 1, 1}, .count = 2} && near(c.modularity, 5.0 / 14); }, "two triangles");
    t.expect_error(divisive_communities(graph(2, {})).transform([](const Communities& c) { return c.parts; }), MathError::domain_error, "no edges");
    t.expect(percolation_communities(graph(6, {{0, 1}, {1, 2}, {2, 0}, {1, 3}, {2, 3}, {3, 4}, {4, 5}, {5, 3}}), 3) == Groups{{0, 1, 2, 3}, {3, 4, 5}} && percolation_communities(star(), 1) == kDomain, "a common edge and a common vertex");
    const Graph mokken = graph(6, {{0, 1}, {0, 2}, {1, 2}, {1, 3}, {2, 4}, {3, 5}, {4, 5}});
    t.expect(cohesive_groups(mokken, 2, CohesiveGroup::distance_clique) == Groups{{0, 1, 2, 3, 4}, {1, 2, 3, 4, 5}} && cohesive_groups(mokken, 2, CohesiveGroup::clan) == Groups{{1, 2, 3, 4, 5}} && cohesive_groups(mokken, 2, CohesiveGroup::club) == Groups{{0, 1, 2, 3}, {0, 1, 2, 4}, {1, 2, 3, 4, 5}}, "cliques, clans and clubs");
    t.expect(cohesive_groups(built(cycle_graph(4)), 2, CohesiveGroup::plex) == Groups{{0, 1, 2, 3}} && cohesive_groups(built(cycle_graph(4)), 1, CohesiveGroup::plex) == Groups{{0, 1}, {0, 3}, {1, 2}, {2, 3}}, "plexes; with k = 1 cliques");
    t.expect(cohesive_groups(star(), 0, CohesiveGroup::club) == kDomain && cohesive_groups(graph(21, {}), 1, CohesiveGroup::club) == kLarge && cohesive_groups(graph(5, {}), 1, CohesiveGroup::plex, 4) == std::unexpected(MathError::not_converged), "refused");
    t.expect(closed_groups(two_triangles()) == Groups{{0, 1, 2}, {3, 4, 5}} && closed_groups(built(cycle_graph(5))) == Groups{} && closed_groups(Graph{}) == Groups{}, "closed groups");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_measures")
        .test("distances", distances)
        .test("edges", edges)
        .test("mixing", mixing)
        .test("similar", similar)
        .test("groups", groups)
        .run();
}
