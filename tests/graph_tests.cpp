// Known answers for nimblecas.graph. The sources are Cormen, Leiserson, Rivest and Stein,
// Introduction to Algorithms, 3rd edition (CLRS); OEIS A007341 (spanning trees of the n x n
// grid); Cayley's formula; MathWorld "Petersen Graph" (chromatic polynomial); and hand
// derivations small enough to read off.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Vertices = std::vector<Vertex>;
using Ids = std::vector<EdgeId>;
using Longs = std::vector<std::int64_t>;

auto undirected(std::size_t n, std::vector<Edge> edges) -> Graph {
    return Graph::make(n, std::move(edges)).value();
}
auto directed(std::size_t n, std::vector<Edge> edges) -> Graph {
    return Graph::make(n, std::move(edges), Directedness::directed).value();
}
template <class T>
auto refused(const Result<T>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

auto values(TestContext& t) -> void {
    t.expect(refused(Graph::make(2, {{0, 2}}), MathError::domain_error), "endpoint out of range");
    t.expect(refused(Graph::make(Graph::kMaxVertices + 1, {}), MathError::not_implemented),
             "too many vertices");
    t.expect_eq(directed(3, {{0, 1, 5}, {1, 2}}).to_string(),
                std::string{"directed n=3 {0-1:5, 1-2:1}"}, "to_string");
    t.expect_eq(complete_graph(5)->edge_count(), 10U, "K5");
    t.expect_eq(grid_graph(3, 4)->edge_count(), 17U, "3 x 4 grid");
    t.expect_eq(path_graph(0)->vertex_count(), 0U, "empty path");
    t.expect(refused(cycle_graph(2), MathError::domain_error), "C2 is not generated");
    t.expect(refused(complete_graph(std::size_t{1} << 40), MathError::not_implemented), "huge K_n");
    t.expect(refused(grid_graph(std::size_t{1} << 40, std::size_t{1} << 40),
                     MathError::not_implemented),
             "huge grid");
}

auto structure(TestContext& t) -> void {
    // Two triangles 0-1-2 and 3-4-5 joined by the edge 2-3, and an isolated vertex 6.
    const Graph g = undirected(7, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 3}});
    t.expect_eq(connected_components(g)->label, std::vector<std::size_t>{0, 0, 0, 0, 0, 0, 1},
                "components");
    t.expect_eq(cut_structure(g)->bridges, Ids{3}, "bridge");
    t.expect_eq(cut_structure(g)->articulation_points, Vertices{2, 3}, "articulation points");
    t.expect(cut_structure(undirected(2, {{0, 1}, {0, 1}}))->bridges.empty(),
             "parallel edges are not bridges");
    t.expect_eq(bipartition(g)->odd_cycle.size(), 3U, "a triangle");
    t.expect_eq(bipartition(cycle_graph(4).value())->side, std::vector<std::uint8_t>{0, 1, 0, 1},
                "C4 sides");
    t.expect_eq(bipartition(undirected(1, {{0, 0}}))->odd_cycle, Ids{0}, "a loop is odd");

    // CLRS figure 22.9 has four strongly connected components: {a,b,e}, {c,d}, {f,g}, {h}.
    const Graph d = directed(8, {{0, 1}, {1, 2}, {1, 4}, {1, 5}, {2, 3}, {2, 6}, {3, 2}, {3, 7},
                                 {4, 0}, {4, 5}, {5, 6}, {6, 5}, {6, 7}, {7, 7}});
    const auto scc = strongly_connected_components(d).value();
    t.expect_eq(scc.label, std::vector<std::size_t>{0, 0, 1, 1, 0, 2, 2, 3}, "CLRS 22.9");

    const Graph dag = directed(4, {{3, 1}, {2, 1}, {1, 0}});
    t.expect_eq(topological_order(dag)->order, Vertices{2, 3, 1, 0}, "smallest order");
    const auto cyclic = topological_order(directed(4, {{0, 1}, {1, 2}, {2, 1}, {2, 3}})).value();
    t.expect(cyclic.order.empty() && cyclic.cycle.size() == 2, "the cycle 1 2 1");
    t.expect(refused(topological_order(g), MathError::domain_error), "undirected order");
    t.expect(refused(cut_structure(d), MathError::domain_error), "directed bridges");
}

auto euler(TestContext& t) -> void {
    // The seven bridges of Koenigsberg: four land masses of odd degree.
    const Graph bridges =
        undirected(4, {{0, 1}, {0, 1}, {0, 2}, {0, 2}, {0, 3}, {1, 3}, {2, 3}});
    t.expect(!euler_walk(bridges)->has_value(), "Koenigsberg");
    const auto path = euler_walk(path_graph(4).value()).value();
    t.expect(path && path->vertices == Vertices{0, 1, 2, 3}, "a path walks itself");
    const auto circuit = euler_walk(directed(3, {{2, 0}, {0, 1}, {1, 2}})).value();
    t.expect(circuit && circuit->vertices == Vertices{0, 1, 2, 0} &&
                 circuit->edges == Ids{1, 2, 0},
             "directed circuit");
    t.expect(!euler_walk(undirected(4, {{0, 1}, {1, 0}, {2, 3}, {3, 2}}))->has_value(),
             "two separate circuits");
    t.expect(euler_walk(undirected(3, {}))->value().vertices.empty(), "no edges");
}

auto trees_and_paths(TestContext& t) -> void {
    // CLRS figure 23.4: total weight 37.
    const Graph mst = undirected(9, {{0, 1, 4}, {0, 7, 8}, {1, 2, 8}, {1, 7, 11}, {2, 3, 7},
                                     {2, 8, 2}, {2, 5, 4}, {3, 4, 9}, {3, 5, 14}, {4, 5, 10},
                                     {5, 6, 2}, {6, 7, 1}, {6, 8, 6}, {7, 8, 7}});
    t.expect_eq(minimum_spanning_forest(mst)->weight, 37, "CLRS 23.4");
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
    t.expect(refused(minimum_spanning_forest(undirected(3, {{0, 1, kMax}, {1, 2, 1}})),
                     MathError::overflow),
             "weight overflows");
    t.expect_eq(minimum_spanning_forest(
                    undirected(5, {{0, 1, kMin}, {1, 2, kMin}, {2, 3, kMax}, {3, 4, kMax}}))
                    ->weight,
                -2, "a total that fits after partial sums that do not");

    // CLRS figure 24.4: s t x y z.
    const Graph sp = directed(5, {{0, 1, 6}, {0, 3, 7}, {1, 2, 5}, {1, 3, 8}, {1, 4, -4},
                                  {2, 1, -2}, {3, 2, -3}, {3, 4, 9}, {4, 2, 7}, {4, 0, 2}});
    const auto from_s = bellman_ford(sp, 0).value();
    const std::vector<std::optional<std::int64_t>> expected{0, 2, 4, 7, -2};
    t.expect_eq(from_s.distance, expected, "CLRS 24.4");
    t.expect_eq(floyd_warshall(sp)->distance.front(), expected, "Floyd-Warshall agrees");

    const auto negative = bellman_ford(directed(3, {{0, 1, kMax}, {1, 2, -1}, {2, 1, 0}}), 0);
    t.expect_eq(negative->negative_cycle.size(), 2U, "a -1 cycle behind a huge edge");
    t.expect_eq(floyd_warshall(undirected(2, {{0, 1, -1}}))->negative_cycle, Ids{0, 0},
                "a negative undirected edge");
    t.expect(refused(bellman_ford(directed(3, {{0, 1, kMax}, {1, 2, 1}}), 0), MathError::overflow),
             "distance overflows");
    t.expect(refused(bellman_ford(sp, 5), MathError::domain_error), "no such source");
}

auto flows(TestContext& t) -> void {
    // CLRS figure 26.1: maximum flow 23.
    const Graph g = directed(6, {{0, 1, 16}, {0, 2, 13}, {1, 3, 12}, {2, 1, 4}, {2, 4, 14},
                                 {3, 2, 9}, {3, 5, 20}, {4, 3, 7}, {4, 5, 4}});
    const auto f = max_flow(g, 0, 5).value();
    t.expect_eq(f.value, 23, "CLRS 26.1");
    t.expect_eq(f.cut, Ids{2, 7, 8}, "its minimum cut: 12 + 7 + 4");
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    t.expect(refused(max_flow(directed(2, {{0, 1, kMax}, {0, 1, 1}}), 0, 1), MathError::overflow),
             "flow overflows");
    t.expect_eq(max_flow(undirected(2, {{1, 0, kMax}}), 0, 1)->flow, Longs{-kMax},
                "flow against an undirected edge");
    t.expect(refused(max_flow(g, 0, 0), MathError::domain_error), "source is sink");
    t.expect(refused(max_flow(directed(2, {{0, 1, -1}}), 0, 1), MathError::domain_error),
             "negative capacity");

    // Two routes: 0-1-3 costs 2 and carries 2; 0-2-3 costs 5 and carries 3.
    const Graph r = directed(4, {{0, 1, 2}, {1, 3, 2}, {0, 2, 3}, {2, 3, 3}});
    const Longs price{1, 1, 2, 3};
    const auto all = min_cost_flow(r, price, 0, 3).value();
    t.expect(all.value == 5 && all.cost == 19, "all five units");
    const auto three = min_cost_flow(r, price, 0, 3, 3).value();
    t.expect(three.value == 3 && three.cost == 9 && three.flow == Longs{2, 2, 1, 1}, "three units");
    // 0-1-2-3 is cheapest (3), but the best two units undo its middle edge: 5 + 5 - 3 = 7
    // beats the direct edge at 8.
    const Graph cross =
        directed(4, {{0, 1, 1}, {0, 2, 1}, {1, 2, 1}, {1, 3, 1}, {2, 3, 1}, {0, 3, 1}});
    const auto two = min_cost_flow(cross, Longs{0, 5, 3, 5, 0, 8}, 0, 3, 2).value();
    t.expect(two.cost == 10 && two.flow == Longs{1, 1, 0, 1, 1, 0}, "an edge is undone");
    t.expect(refused(min_cost_flow(directed(3, {{0, 1}, {1, 2}, {2, 1}}), Longs{0, -1, 0}, 0, 2),
                     MathError::not_implemented),
             "negative cycle");
    t.expect(refused(min_cost_flow(directed(2, {{0, 1, kMax}}), Longs{2}, 0, 1),
                     MathError::overflow),
             "cost overflows");
}

auto matchings(TestContext& t) -> void {
    const Graph p = petersen_graph().value();
    t.expect_eq(maximum_matching(p)->edges.size(), 5U, "Petersen has a perfect matching");
    // A star: one edge, and removing the centre leaves three odd components.
    const Graph star = undirected(4, {{0, 1}, {0, 2}, {0, 3}});
    t.expect_eq(maximum_matching(star)->barrier, Vertices{0}, "Tutte-Berge barrier");
    t.expect_eq(bipartite_matching(star)->cover, Vertices{0}, "Koenig cover");
    t.expect(refused(bipartite_matching(p), MathError::domain_error), "Petersen is not bipartite");
    // Two triangles joined by a path need blossoms.
    const Graph flower = undirected(
        8, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 6}, {6, 7}, {7, 5}});
    t.expect_eq(maximum_matching(flower)->edges.size(), 4U, "blossoms");

    const std::vector<Longs> cost{{4, 1, 3}, {2, 0, 5}, {3, 2, 2}};
    const auto a = assignment(cost).value();
    t.expect(a.total == 5 && a.column == std::vector<std::size_t>{1, 0, 2}, "3 x 3 by hand");
    t.expect(refused(assignment(std::vector<Longs>{{1}, {2}}), MathError::domain_error),
             "more rows than columns");
    t.expect(refused(assignment(std::vector<Longs>{{1, 2}, {3}}), MathError::domain_error),
             "ragged");
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    t.expect(refused(assignment(std::vector<Longs>{{kMax, kMax}, {kMax, kMax}}),
                     MathError::overflow),
             "total overflows");
}

// The Groetzsch graph (Mycielskian of C5): no triangle, yet four colours.
auto groetzsch() -> Graph {
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 5; ++i) {
        const std::size_t j = (i + 1) % 5;
        edges.push_back({i, j});
        edges.push_back({i + 5, j});
        edges.push_back({j + 5, i});
        edges.push_back({i + 5, 10});
    }
    return undirected(11, std::move(edges));
}

auto exact_search(TestContext& t) -> void {
    const Graph p = petersen_graph().value();
    t.expect_eq(optimal_colouring(p)->chromatic_number(), std::optional<std::size_t>{3},
                "Petersen chromatic number");
    t.expect_eq(maximum_clique(p)->clique_number(), std::optional<std::size_t>{2},
                "Petersen clique number");
    const Graph m = groetzsch();
    t.expect_eq(optimal_colouring(m)->chromatic_number(), std::optional<std::size_t>{4},
                "Groetzsch");
    t.expect_eq(maximum_clique(m)->clique_number(), std::optional<std::size_t>{2}, "triangle-free");
    const auto unknown = optimal_colouring(m, 0).value();
    t.expect(!unknown.chromatic_number() && unknown.lower_bound == 2 && unknown.colours >= 4,
             "no budget, no answer");
    const auto partial = maximum_clique(m, 0).value();
    t.expect(!partial.clique_number() && partial.upper_bound >= 2, "no budget, no clique number");
    t.expect_eq(optimal_colouring(undirected(0, {}))->chromatic_number(),
                std::optional<std::size_t>{0}, "no vertices");
    t.expect(refused(optimal_colouring(undirected(1, {{0, 0}})), MathError::domain_error),
             "a loop has no colouring");
    t.expect_eq(maximum_clique(complete_graph(70).value())->vertices.size(), 70U, "K70");
}

auto counts(TestContext& t) -> void {
    const auto trees = [](const Graph& g) { return spanning_tree_count(g)->to_string(); };
    t.expect_eq(trees(petersen_graph().value()), std::string{"2000"}, "Petersen");
    t.expect_eq(trees(grid_graph(3, 3).value()), std::string{"192"}, "A007341(3)");
    t.expect_eq(trees(grid_graph(4, 4).value()), std::string{"100352"}, "A007341(4)");
    t.expect_eq(trees(grid_graph(5, 5).value()), std::string{"557568000"}, "A007341(5)");
    t.expect_eq(trees(complete_graph(30).value()), BigInt::from_i64(30).pow(28).to_string(),
                "Cayley 30^28");
    t.expect_eq(trees(undirected(2, {{0, 1}, {0, 1}, {1, 1}})), std::string{"2"}, "parallel edges");
    t.expect_eq(trees(undirected(3, {{0, 1}})), std::string{"0"}, "disconnected");
    t.expect_eq(trees(undirected(1, {})), std::string{"1"}, "one vertex");
    t.expect(refused(spanning_tree_count(undirected(0, {})), MathError::domain_error), "empty");
    t.expect(refused(spanning_tree_count(path_graph(129).value()), MathError::not_implemented),
             "too large");

    // t (t-1) (t-2) (t^7 - 12 t^6 + 67 t^5 - 230 t^4 + 529 t^3 - 814 t^2 + 775 t - 352).
    t.expect_eq(chromatic_polynomial(petersen_graph().value()).value(),
                Longs{0, -704, 2606, -4305, 4275, -2861, 1353, -455, 105, -15, 1},
                "Petersen chromatic polynomial");
    t.expect_eq(chromatic_polynomial(complete_graph(4).value()).value(), Longs{0, -6, 11, -6, 1},
                "K4: t (t-1) (t-2) (t-3)");
    t.expect_eq(chromatic_polynomial(cycle_graph(4).value()).value(), Longs{0, -3, 6, -4, 1},
                "C4: (t-1)^4 + (t-1)");
    t.expect_eq(chromatic_polynomial(undirected(1, {{0, 0}})).value(), Longs{0, 0}, "loop");
    t.expect_eq(chromatic_polynomial(undirected(0, {})).value(), Longs{1}, "no vertices");
    t.expect(refused(chromatic_polynomial(path_graph(11).value()), MathError::not_implemented),
             "too large");
}

auto isomorphism(TestContext& t) -> void {
    // The Petersen graph is the Kneser graph K(5,2): 2-subsets of 5, joined when disjoint.
    std::vector<unsigned> pairs;
    for (unsigned mask = 0; mask < 32; ++mask) {
        if (std::popcount(mask) == 2) {
            pairs.push_back(mask);
        }
    }
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        for (std::size_t j = i + 1; j < pairs.size(); ++j) {
            if ((pairs[i] & pairs[j]) == 0) {
                edges.push_back({i, j});
            }
        }
    }
    const Graph kneser = undirected(10, edges);
    const Graph p = petersen_graph().value();
    t.expect(find_isomorphism(p, kneser)->has_value(), "Petersen = K(5,2)");
    // The pentagonal prism is also 3-regular on 10 vertices, but has 4-cycles.
    std::vector<Edge> prism;
    for (std::size_t i = 0; i < 5; ++i) {
        prism.push_back({i, (i + 1) % 5});
        prism.push_back({i + 5, (i + 1) % 5 + 5});
        prism.push_back({i, i + 5});
    }
    t.expect(!find_isomorphism(p, undirected(10, prism))->has_value(), "not the prism");
    // Two arcs of a 2-regular digraph exchange their heads (0->3, 2->6 become 0->6, 2->3).
    // Trying all 5040 bijections finds none, though every degree still matches.
    std::vector<Edge> arcs{{0, 3}, {1, 2}, {2, 5}, {3, 6}, {4, 0}, {5, 4}, {6, 1},
                           {0, 2}, {1, 0}, {2, 6}, {3, 4}, {4, 1}, {5, 3}, {6, 5}};
    const Graph before = directed(7, arcs);
    std::swap(arcs[0].to, arcs[9].to);
    t.expect(!find_isomorphism(before, directed(7, arcs))->has_value(), "switched arcs");
    t.expect(refused(find_isomorphism(p, kneser, 1), MathError::not_converged), "no budget");
    t.expect(refused(find_isomorphism(p, directed(10, {})), MathError::domain_error), "mixed");
}

// Every traversal on a graph deep enough to overflow a recursive one.
auto long_paths(TestContext& t) -> void {
    constexpr std::size_t kLength = 300'000;
    const Graph g = path_graph(kLength).value();
    std::vector<Edge> arcs(g.edges().begin(), g.edges().end());
    const Graph d = directed(kLength, std::move(arcs));
    t.expect_eq(connected_components(g)->count, 1U, "components");
    t.expect_eq(strongly_connected_components(d)->count, kLength, "Tarjan");
    t.expect_eq(topological_order(d)->order.size(), kLength, "topological order");
    t.expect_eq(cut_structure(g)->bridges.size(), kLength - 1, "low-link");
    t.expect_eq(bipartition(g)->side.size(), kLength, "bipartition");
    t.expect_eq(euler_walk(g)->value().edges.size(), kLength - 1, "Euler path");
    t.expect_eq(bellman_ford(d, 0)->distance.back(),
                std::optional<std::int64_t>{kLength - 1}, "Bellman-Ford");
    t.expect_eq(max_flow(g, 0, kLength - 1)->value, 1, "Dinic");
    t.expect_eq(bipartite_matching(g)->edges.size(), kLength / 2, "bipartite matching");
    const Graph odd = path_graph(4095).value();
    t.expect_eq(maximum_matching(odd)->edges.size(), 2047U, "blossom");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph")
        .test("values", values)
        .test("structure", structure)
        .test("euler", euler)
        .test("trees_and_paths", trees_and_paths)
        .test("flows", flows)
        .test("matchings", matchings)
        .test("exact_search", exact_search)
        .test("counts", counts)
        .test("isomorphism", isomorphism)
        .test("long_paths", long_paths)
        .run();
}
