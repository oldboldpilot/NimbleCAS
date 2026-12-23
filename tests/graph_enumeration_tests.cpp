// Tests for nimblecas.graph_enumeration. A complete graph with n vertices has sum of (n choose k) (k - 1)! / 2 cycles (OEIS A002807: 1,
// 7, 37, 197) and sum of (n - 2)! / k! routes between two vertices (A000522: 2, 5, 16, 65); n^(n-2) spanning trees (Cayley). The de
// Bruijn graph for words of length k over two letters has 2^(2^k - k - 1) Euler circuits (de Bruijn). K_n with a direction in both
// ways has n^(n-2) trees from each root. The shortest basis of a cube has 4-cycles only.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_enumeration;
import nimblecas.graph_operations;
import nimblecas.named_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_enumeration;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
template <class T>
auto count(const Result<Listing<T>>& list) -> Result<std::size_t> {
    return list.and_then([](const Listing<T>& l) -> Result<std::size_t> { return l.all ? Result<std::size_t>{l.items.size()} : std::unexpected(MathError::not_converged); });
}

auto routes_and_cycles(TestContext& t) -> void {
    for (const auto& [n, routes, cycles] : {std::tuple{3, 2, 1}, {4, 5, 7}, {5, 16, 37}, {6, 65, 197}}) {
        const Graph k = built(complete_graph(static_cast<std::size_t>(n)));
        t.expect(count(simple_routes(k, 0, 1)) == static_cast<std::size_t>(routes) && count(simple_cycles(k)) == static_cast<std::size_t>(cycles), std::format("K{}", n));
    }
    const Graph g = graph(3, {{0, 1}, {1, 2}, {0, 1}, {1, 1}});
    t.expect(simple_routes(g, 0, 2) == Listing<GraphPath>{.items = {{{0, 1, 2}, {0, 1}}, {{0, 1, 2}, {2, 1}}}, .all = true}, "parallel edges");
    t.expect(simple_cycles(g) == Listing<GraphPath>{.items = {{{0, 1, 0}, {0, 2}}, {{1, 1}, {3}}}, .all = true}, "two edges and a loop");
    t.expect(simple_cycles(arrows(3, {{0, 1}, {1, 0}, {1, 2}, {2, 0}})) == Listing<GraphPath>{.items = {{{0, 1, 0}, {0, 1}}, {{0, 1, 2, 0}, {0, 2, 3}}}, .all = true}, "directed");
    t.expect(simple_routes(g, 1, 1) == Listing<GraphPath>{.items = {{{1}, {}}}, .all = true} && count(simple_routes(graph(2, {}), 0, 1)) == std::size_t{0} && simple_routes(g, 0, 3) == kDomain, "nowhere to go");
    t.expect(count(simple_cycles(built(complete_graph(9)), 50)) == std::unexpected(MathError::not_converged) && count(simple_cycles(built(path_graph(5000)))) == std::size_t{0}, "a limit, and a long path");
    // Petersen's graph: 12, 10, 15 and 20 cycles of length 5, 6, 8 and 9.
    t.expect(count(simple_cycles(built(petersen_graph()))) == std::size_t{57}, "Petersen");
}

auto forests(TestContext& t) -> void {
    const Graph square = graph(4, {{0, 1, 1}, {1, 2, 2}, {2, 3, 2}, {3, 0, 4}});
    t.expect(ranked_spanning_forests(square, 9) == Listing<SpanningForest>{.items = {{{0, 1, 2}, 5}, {{0, 1, 3}, 7}, {{0, 2, 3}, 7}, {{1, 2, 3}, 8}}, .all = true}, "a square");
    t.expect(count(ranked_spanning_forests(built(complete_graph(5)), 1000)) == std::size_t{125} && count(ranked_spanning_forests(graph(2, {}), 5)) == std::size_t{1}, "125 trees, and one without edges");
    t.expect_that(ranked_spanning_forests(built(petersen_graph()), 10), [](const auto& l) { return l.items.size() == 10 && !l.all; }, "the first ten");
    t.expect(ranked_spanning_forests(arrows(1, {}), 1) == kDomain && ranked_spanning_forests(graph(2, {{0, 1, std::numeric_limits<std::int64_t>::min()}}), 1) == std::unexpected(MathError::overflow), "refused");
}

auto basis(TestContext& t) -> void {
    const auto lengths = [](const Result<std::vector<WeightedCycle>>& b) { return b.transform([](const auto& all) { return all | std::views::transform([](const WeightedCycle& c) { return c.cycle.edges.size(); }) | std::ranges::to<std::vector<std::size_t>>(); }); };
    t.expect(lengths(minimum_cycle_basis(built(hypercube_graph(3)))) == std::vector<std::size_t>(5, 4) && lengths(minimum_cycle_basis(built(petersen_graph()))) == std::vector<std::size_t>(6, 5) && lengths(minimum_cycle_basis(built(grid_graph(4, 5)))) == std::vector<std::size_t>(12, 4), "squares and pentagons");
    // Two triangles with a common edge that is dear: one of them and the way around both.
    t.expect_that(minimum_cycle_basis(graph(4, {{0, 1, 10}, {1, 2, 1}, {2, 0, 1}, {1, 3, 2}, {3, 0, 2}})), [](const auto& b) { return b.size() == 2 && b.front().weight == 6 && b.back().weight == 12; }, "weights");
    t.expect(lengths(minimum_cycle_basis(graph(2, {{0, 0, 3}, {0, 1}, {1, 0}}))) == std::vector<std::size_t>{2, 1} && minimum_cycle_basis(graph(2, {{0, 1, -1}})) == kDomain, "a loop, and a negative weight");
}

auto counts(TestContext& t) -> void {
    const auto number = [](std::int64_t v) { return BigInt::from_i64(v); };
    const Graph both_ways = built(complete_graph(5).and_then([](const Graph& g) { return graph_operations::directed_graph(g); }));
    t.expect(arborescence_count(both_ways, 3) == number(125) && arborescence_count(arrows(3, {{0, 1}, {0, 1}, {1, 2}}), 0) == number(2) && arborescence_count(arrows(3, {{0, 1}, {0, 1}, {1, 2}}), 1) == number(0) && arborescence_count(arrows(1, {}), 0) == number(1), "trees");
    for (const auto& [k, power] : {std::pair{1, 0}, {2, 1}, {3, 4}, {4, 11}}) {
        t.expect(named_graphs::de_bruijn_graph(2, static_cast<std::size_t>(k)).and_then(euler_circuit_count) == number(std::int64_t{1} << power), std::format("words of length {}", k));
    }
    t.expect(euler_circuit_count(arrows(3, {{0, 1}})) == number(0) && euler_circuit_count(arrows(4, {{0, 1}, {1, 0}, {2, 3}, {3, 2}})) == number(0) && euler_circuit_count(arrows(2, {})) == number(1), "none, and the empty one");
    t.expect(euler_circuit_count(graph(1, {})) == kDomain && arborescence_count(arrows(200, {}), 0) == kLarge && arborescence_count(arrows(2, {}), 2) == kDomain, "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_enumeration")
        .test("routes and cycles", routes_and_cycles)
        .test("forests", forests)
        .test("basis", basis)
        .test("counts", counts)
        .run();
}
