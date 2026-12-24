// Tests for nimblecas.graph_realization. The Petersen graph needs four colours for its edges, a
// complete graph K_n needs n - 1 or, for odd n, n; there are n^(n-2) labelled trees (Cayley).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_realization;
import nimblecas.bigint;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_realization;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Numbers = std::vector<std::size_t>;

auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges)).transform([&](const auto& value) -> Graph { return value; }).value_or(Graph{}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_realization")
        .test("degrees",
              [](TestContext& t) {
                  t.expect(is_degree_sequence(Numbers{3, 3, 2, 2, 2}) == true && is_degree_sequence(Numbers{3, 3, 3, 1}) == false && is_degree_sequence(Numbers{1, 1, 1}) == false && is_degree_sequence({}) == true && is_degree_sequence(Numbers{4, 1, 1, 1}) == false, "which");
                  t.expect(graph_with_degrees(Numbers{1, 2, 1}) == graph(3, {{0, 1}, {1, 2}}) && graph_with_degrees(Numbers{3, 3, 3, 3}) == complete_graph(4) && graph_with_degrees(Numbers{1}) == std::unexpected(MathError::domain_error), "graphs");
                  t.expect_that(bipartite_with_degrees(Numbers{2, 1}, Numbers{1, 1, 1}), [&](const auto& value) {
                      return value.edge_count() == 3 && !bipartite_with_degrees(Numbers{2}, Numbers{2}) && !bipartite_with_degrees(Numbers{1}, Numbers{1, 1}) && !is_degree_sequence(Numbers(4097));
                  }, "bipartite");
              })
        .test("trees",
              [](TestContext& t) {
                  // A star at 3 with a path 3 - 4 - 5: the leaves 0, 1, 2, then 3.
                  const auto tree = graph(6, {{0, 3}, {1, 3}, {2, 3}, {3, 4}, {4, 5}});
                  t.expect(tree_code(tree) == std::vector<Vertex>{3, 3, 3, 4} && tree_from_code(std::vector<Vertex>{3, 3, 3, 4}) == tree, "a code");
                  t.expect_that(tree_code(graph(1, {})), [&](const auto& value) {
                      return value.empty() && tree_from_code({}) == graph(2, {{0, 1}}) && !tree_code(graph(4, {{0, 1}, {1, 2}, {2, 0}})) && !tree_code(graph(2, {{0, 0}})) && !tree_code(Graph{}) && !tree_from_code(std::vector<Vertex>{3});
                  }, "small and wrong");
                  std::set<std::vector<Vertex>> codes;
                  for (std::size_t i = 0; i < 125; ++i) {
                      t.with(tree_from_code(std::vector<Vertex>{i % 5, i / 5 % 5, i / 25}).and_then([&](const auto& value) { return tree_code(value); }), "tree_from_code gives a value", [&](const auto& got) {
                          codes.insert(got);
                      });
                  }
                  t.expect(codes.size() == 125, "125 trees with 5 vertices");
                  t.expect(count_trees_with_degrees(Numbers{3, 1, 2, 1, 1}) == BigInt::from_i64(3) && count_trees_with_degrees(Numbers{2, 2, 2}) == BigInt::from_i64(0) && count_trees_with_degrees(Numbers{0}) == BigInt::from_i64(1), "by degrees");
              })
        .test("colours for edges",
              [](TestContext& t) {
                  t.expect_that(petersen_graph().and_then([&](const auto& value) { return fewest_edge_colours(value); }), [&](const auto& got) {
                      return got.count == 4 && got.is_optimal;
                  }, "Petersen");
                  for (std::size_t n = 2; n < 9; ++n) {
                      t.with(complete_graph(n), "complete_graph gives a value", [&](const auto& value) {
                          t.with(fewest_edge_colours(value), "fewest_edge_colours gives a value", [&](const auto& c) {
                              t.expect(c.count == n - 1 + n % 2 && c.is_optimal, std::format("K{}: {}", n, c.count));
                          });
                      });
                  }
                  t.expect_that(zip_results(edge_colouring(graph(2, {{0, 1}, {0, 1}, {1, 0}})), grid_graph(4, 5).and_then([&](const auto& value) { return edge_colouring(value); }), cycle_graph(5).and_then([&](const auto& value) { return edge_colouring(value); }), edge_colouring(Graph{})), [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      return first.count == 3 && second.count == 4 && third.is_optimal && fourth.count == 0;
                  }, "bipartite and odd");
                  t.expect_that(Graph::make(2, {{0, 1}}, Directedness::directed), [&](const auto& value) {
                      return !edge_colouring(graph(1, {{0, 0}})) && !edge_colouring(graph(3, {{0, 1}, {1, 2}, {2, 0}, {0, 1}})) && !edge_colouring(value) && !fewest_edge_colours(Graph{}, std::uint64_t{1} << 33);
                  }, "refused");
              })
        .run();
}
