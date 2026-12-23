// Tests for nimblecas.subgraphs. Petersen's graph has 12, 10, 15 and 20 cycles of length 5, 6, 8 and 9, none of length
// 7 and no Hamilton cycle (Holton and Sheehan, "The Petersen Graph"), and 120 colourings with three colours; it
// has K5 and K3,3 as minors. Wagner's graph is not planar and has no K5 minor (Wagner 1937). The other
// numbers are counted by hand: falling factorials for complete graphs, traces of powers for closed walks.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.named_graphs;
import nimblecas.subgraphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::subgraphs;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);
constexpr auto kSpent = std::unexpected(MathError::not_converged);

using Map = std::vector<Vertex>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
template <class T>
auto exists(const Result<std::optional<T>>& answer) -> bool {
    return answer.transform([](const auto& found) { return found.has_value(); }).value_or(false);
}
template <class T>
auto is_absent(const Result<std::optional<T>>& answer) -> bool {
    return answer.transform([](const auto& found) { return !found.has_value(); }).value_or(false);
}

constexpr auto kInduced = EmbeddingKind::induced;
constexpr auto kHomomorphic = EmbeddingKind::homomorphic;

auto copies(TestContext& t) -> void {
    const Graph petersen = built(petersen_graph());
    for (const auto& [length, count] : {std::pair{5, 12}, {6, 10}, {7, 0}, {8, 15}, {9, 20}, {10, 0}}) {
        t.expect(copy_count(built(cycle_graph(static_cast<std::size_t>(length))), petersen) == number(count), std::format("cycles of length {}", length));
    }
    const Graph k6 = built(complete_graph(6));
    t.expect(embedding_count(built(cycle_graph(4)), k6) == number(360) && copy_count(built(cycle_graph(4)), k6) == number(45), "squares in K6");
    t.expect(copy_count(built(cycle_graph(4)), k6, {.kind = kInduced}) == number(0) && copy_count(built(complete_graph(3)), k6, {.kind = kInduced}) == number(20), "induced");
    t.expect(copy_count(built(path_graph(3)), petersen) == number(30) && copy_count(built(path_graph(3)), petersen, {.kind = kInduced}) == number(30), "no triangles, so all paths are induced");
    t.expect(embeddings(built(path_graph(2)), built(path_graph(3))) == Embeddings{.maps = {{0, 1}, {1, 0}, {1, 2}, {2, 1}}, .all = true}, "in order");
    t.expect(embeddings(built(path_graph(2)), built(path_graph(3)), {}, 3) == Embeddings{.maps = {{0, 1}, {1, 0}, {1, 2}}, .all = false}, "some of them");
    t.expect(embeddings(Graph{}, petersen) == Embeddings{.maps = {{}}, .all = true} && embedding_count(petersen, Graph{}) == number(0), "the empty pattern goes anywhere");
    t.expect(exists(find_embedding(built(cycle_graph(9)), petersen)) && is_absent(find_embedding(built(cycle_graph(7)), petersen)), "find");
    // A knight's tour of the 5 x 6 board is a cycle through 30 squares.
    t.expect(exists(find_embedding(built(path_graph(20)), built(named_graphs::chess_graph(named_graphs::ChessPiece::knight, 5, 5)))), "a long path");
}

auto kinds(TestContext& t) -> void {
    // Two edges from 0 to 1 and one from 1 to 2.
    const Graph g = arrows(3, {{0, 1, 5}, {0, 1, 7}, {1, 2, 5}});
    const Graph arrow = arrows(2, {{0, 1, 5}});
    const Graph both = arrows(2, {{0, 1, 5}, {0, 1, 5}});
    t.expect(embedding_count(arrow, g) == number(2) && embedding_count(arrow, g, {.kind = kInduced}) == number(1) && embedding_count(both, g) == number(1), "parallel edges");
    t.expect(embedding_count(both, g, {.weights = true}) == number(0) && embedding_count(both, g, {.kind = kHomomorphic, .weights = true}) == number(2), "weights");
    t.expect(embedding_count(arrow, g, {.pattern_colours = {1, 2}, .target_colours = {1, 1, 2}}) == number(1), "colours");
    const Graph loop = graph(2, {{0, 0}, {0, 1}});
    t.expect(embedding_count(graph(1, {}), loop) == number(2) && embedding_count(graph(1, {}), loop, {.kind = kInduced}) == number(1) && embedding_count(graph(1, {{0, 0}}), loop) == number(1), "loops");
    t.expect(embedding_count(built(path_graph(2)), loop, {.kind = kHomomorphic}) == number(3), "an edge can go to a loop");
    t.expect(embedding_count(arrow, graph(2, {{0, 1}})) == kDomain && embedding_count(arrow, g, {.pattern_colours = {1, 2}}) == kDomain && copy_count(arrow, g, {.kind = kHomomorphic}) == kDomain, "refused");
    t.expect(embedding_count(graph(513, {}), graph(600, {})) == kLarge && embedding_count(built(cycle_graph(9)), built(petersen_graph()), {.node_budget = 50}) == kSpent, "too large");
}

auto homomorphisms(TestContext& t) -> void {
    const EmbeddingOptions maps{.kind = kHomomorphic};
    const Graph petersen = built(petersen_graph());
    t.expect(embedding_count(petersen, built(complete_graph(3)), maps) == number(120) && embedding_count(petersen, built(complete_graph(2)), maps) == number(0), "colourings");
    // Closed walks of length 5 in C5: 10 around, and 0 others.
    t.expect(embedding_count(built(cycle_graph(5)), built(cycle_graph(5)), maps) == number(10) && embedding_count(built(cycle_graph(4)), built(cycle_graph(5)), maps) == number(30), "closed walks");
    t.expect_that(graph_core(built(grid_graph(3, 4))), [](const GraphCore& c) { return c.vertices.size() == 2; }, "a graph with two colours");
    t.expect_that(graph_core(petersen), [](const GraphCore& c) { return c.vertices.size() == 10 && c.image == c.vertices; }, "Petersen's graph is a core");
    t.expect_that(graph_core(built(complete_graph(4)).vertex_count() == 4 ? built(named_graphs::wheel_graph(6)) : Graph{}), [](const GraphCore& c) { return c.vertices.size() == 3; }, "an even wheel has three colours and a triangle");
    t.expect_that(graph_core(graph(3, {{0, 1}, {1, 2}, {2, 2}})), [](const GraphCore& c) { return c.vertices == Map{2} && c.image == Map{2, 2, 2}; }, "all goes to a loop");
    // A directed cycle of six goes around one of three.
    t.expect_that(graph_core(arrows(9, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {6, 7}, {7, 8}, {8, 6}})), [](const GraphCore& c) { return c.vertices == Map{6, 7, 8}; }, "directed cycles");
    t.expect_that(graph_core(Graph{}), [](const GraphCore& c) { return c.vertices.empty(); }, "nothing");
}

auto minors(TestContext& t) -> void {
    const Graph petersen = built(petersen_graph());
    const Graph k5 = built(complete_graph(5));
    const Graph k33 = built(named_graphs::complete_bipartite_graph(3, 3));
    const Graph wagner = built(named_graphs::named_graph(named_graphs::NamedGraph::wagner));
    t.expect(exists(find_minor(k5, petersen)) && exists(find_minor(k33, petersen)) && is_absent(find_minor(built(complete_graph(6)), petersen)), "Petersen's graph");
    t.expect(is_absent(find_minor(k5, wagner)) && exists(find_minor(k33, wagner)), "Wagner's graph");
    t.expect(is_absent(find_minor(k5, built(grid_graph(3, 3)))) && is_absent(find_minor(k33, built(grid_graph(3, 3)))) && exists(find_minor(built(complete_graph(4)), built(grid_graph(3, 3)))), "a planar graph");
    t.expect(is_absent(find_minor(built(cycle_graph(3)), built(path_graph(30)))) && exists(find_minor(built(cycle_graph(3)), built(cycle_graph(30)))), "a forest has no cycle");
    t.expect(is_absent(find_minor(built(complete_graph(4)), built(named_graphs::fan_graph(12)))), "a fan has treewidth 2");
    t.expect_that(find_minor(built(cycle_graph(3)), built(cycle_graph(5))), [](const auto& parts) { return parts.transform([](const auto& p) { return p.size() == 3; }).value_or(false); }, "three parts");
    t.expect(find_minor(k5, wagner, 2) == kSpent && find_minor(arrows(1, {}), arrows(1, {})) == kDomain && find_minor(graph(17, {}), graph(20, {})) == kLarge, "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.subgraphs")
        .test("copies", copies)
        .test("kinds", kinds)
        .test("homomorphisms", homomorphisms)
        .test("minors", minors)
        .run();
}
