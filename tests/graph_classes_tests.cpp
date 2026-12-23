// Tests for nimblecas.graph_classes. Known cases from M. C. Golumbic, "Algorithmic Graph Theory and Perfect Graphs": an odd cycle of
// five or more has no transitive orientation, is not perfect and neither is its complement; bipartite graphs have an orientation; a
// cycle of four is a permutation graph and no interval graph; three paths of two edges from one vertex are a chordal graph that is neither.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_classes;
import nimblecas.named_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_classes;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Vertices = std::vector<Vertex>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrow() -> Graph { return built(Graph::make(2, {{0, 1}}, Directedness::directed)); }
auto spider() -> Graph { return built(named_graphs::spider_graph(std::vector<std::size_t>{2, 2, 2})); }
template <class T>
auto exists(const Result<std::optional<T>>& r) -> Result<bool> {
    return r.transform([](const std::optional<T>& x) { return x.has_value(); });
}

auto orientations(TestContext& t) -> void {
    t.expect(exists(transitive_orientation(built(cycle_graph(6)))) == true && exists(transitive_orientation(built(cycle_graph(5)))) == false && exists(transitive_orientation(built(petersen_graph()))) == false && exists(transitive_orientation(built(grid_graph(20, 20)))) == true, "cycles and grids");
    t.expect_that(transitive_orientation(built(complete_graph(4))), [](const std::optional<Graph>& h) { return h.transform([](const Graph& x) { return x.is_directed() && x.edge_count() == 6; }).value_or(false); }, "a row of four");
    t.expect(exists(transitive_orientation(arrow())) == std::unexpected(MathError::domain_error) && exists(transitive_orientation(graph(600, {}))) == std::unexpected(MathError::not_implemented) && exists(transitive_orientation(Graph{})) == true, "refused, and nothing");
}

auto models(TestContext& t) -> void {
    t.expect(exists(permutation_model(built(cycle_graph(4)))) == true && exists(permutation_model(built(cycle_graph(6)))) == false && exists(permutation_model(spider())) == false && exists(permutation_model(built(complete_graph(5)))) == true, "permutation graphs");
    t.expect(exists(interval_model(built(cycle_graph(4)))) == false && exists(interval_model(spider())) == false && exists(interval_model(built(named_graphs::star_graph(5)))) == true, "interval graphs");
    using Intervals = std::vector<std::pair<std::int64_t, std::int64_t>>;
    t.expect_that(interval_model(built(path_graph(4))), [](const std::optional<Intervals>& m) { return m == Intervals{{0, 0}, {0, 1}, {1, 2}, {2, 2}} || m == Intervals{{2, 2}, {1, 2}, {0, 1}, {0, 0}}; }, "a path in three cliques");
    t.expect_that(split_model(graph(5, {{0, 1}, {1, 2}, {0, 2}, {2, 3}, {1, 4}})), [](const auto& m) { return m == SplitModel{.clique = {0, 1, 2}, .independent = {3, 4}}; }, "a triangle with two leaves");
    t.expect(exists(split_model(built(cycle_graph(4)))) == false && exists(split_model(built(cycle_graph(5)))) == false && exists(split_model(Graph{})) == true, "cycles are not split");
    t.expect_that(threshold_model(built(named_graphs::star_graph(2))), [](const auto& m) { return m.transform([](const ThresholdModel& x) { return x.joined == std::vector<bool>{false, false, true} && x.order.back() == 0; }).value_or(false); }, "the centre of a star comes last");
    t.expect(exists(threshold_model(built(path_graph(4)))) == false && exists(threshold_model(built(complete_graph(6)))) == true, "a path of four is no threshold graph");
}

auto perfect(TestContext& t) -> void {
    t.expect_that(perfection(built(cycle_graph(7))), [](const Perfection& p) { return !p.perfect && !p.in_complement && p.hole.size() == 7; }, "an odd cycle");
    t.expect_that(perfection(built(complement_graph(built(cycle_graph(7))))), [](const Perfection& p) { return !p.perfect && p.in_complement && p.hole.size() == 7; }, "its complement");
    t.expect(perfection(built(grid_graph(5, 5))).transform([](const Perfection& p) { return p.perfect; }) == true && perfection(built(cycle_graph(8))).transform([](const Perfection& p) { return p.perfect; }) == true, "bipartite graphs");
    t.expect(perfection(built(line_graph(built(named_graphs::complete_bipartite_graph(3, 3))))).transform([](const Perfection& p) { return p.perfect; }) == true, "the line graph of a bipartite graph");
    t.expect(exists(odd_hole(built(petersen_graph()))) == true && exists(odd_hole(built(complete_graph(8)))) == false && exists(odd_hole(built(grid_graph(5, 5)), 10)) == std::unexpected(MathError::not_converged), "holes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_classes").test("orientations", orientations).test("models", models).test("perfect", perfect).run();
}
