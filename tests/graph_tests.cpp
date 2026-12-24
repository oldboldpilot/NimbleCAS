// Known answers for nimblecas.graph. The sources are Cormen, Leiserson, Rivest and Stein,
// Introduction to Algorithms, 3rd edition (CLRS); OEIS A007341 (spanning trees of the n x n
// grid); Cayley's formula; MathWorld "Petersen Graph" (chromatic polynomial); and hand
// derivations small enough to read off.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.graph.spanning_trees;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? Result<Found>{*found} : make_error<Found>(MathError::undefined_value);
    });
}

using Vertices = std::vector<Vertex>;
using Ids = std::vector<EdgeId>;
using Longs = std::vector<std::int64_t>;

auto undirected(std::size_t n, std::vector<Edge> edges) -> Graph {
    return Graph::make(n, std::move(edges)).value_or(Graph{});
}
auto directed(std::size_t n, std::vector<Edge> edges) -> Graph {
    return Graph::make(n, std::move(edges), Directedness::directed).value_or(Graph{});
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
    t.with(complete_graph(5), "complete_graph gives a value", [&](const auto& value) {
        t.expect_eq(value.edge_count(), 10U, "K5");
    });
    t.with(grid_graph(3, 4), "grid_graph gives a value", [&](const auto& value) {
        t.expect_eq(value.edge_count(), 17U, "3 x 4 grid");
    });
    t.with(path_graph(0), "path_graph gives a value", [&](const auto& value) {
        t.expect_eq(value.vertex_count(), 0U, "empty path");
    });
    t.expect(refused(cycle_graph(2), MathError::domain_error), "C2 is not generated");
    t.expect(refused(complete_graph(std::size_t{1} << 40), MathError::not_implemented), "huge K_n");
    t.expect(refused(grid_graph(std::size_t{1} << 40, std::size_t{1} << 40),
                     MathError::not_implemented),
             "huge grid");
}

auto structure(TestContext& t) -> void {
    // Two triangles 0-1-2 and 3-4-5 joined by the edge 2-3, and an isolated vertex 6.
    const Graph g = undirected(7, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 3}});
    t.with(connected_components(g), "connected_components gives a value", [&](const auto& value) {
        t.expect_eq(value.label, std::vector<std::size_t>{0, 0, 0, 0, 0, 0, 1},
                    "components");
    });
    t.with(cut_structure(g), "cut_structure gives a value", [&](const auto& value) {
        t.expect_eq(value.bridges, Ids{3}, "bridge");
    });
    t.with(cut_structure(g), "cut_structure gives a value", [&](const auto& value) {
        t.expect_eq(value.articulation_points, Vertices{2, 3}, "articulation points");
    });
    t.expect_that(cut_structure(undirected(2, {{0, 1}, {0, 1}})), [&](const auto& value) { return value.bridges.empty(); }, "parallel edges are not bridges");
    t.with(bipartition(g), "bipartition gives a value", [&](const auto& value) {
        t.expect_eq(value.odd_cycle.size(), 3U, "a triangle");
    });
    t.with(cycle_graph(4).and_then([&](const auto& value) { return bipartition(value); }), "cycle_graph gives a value", [&](const auto& got) {
        t.expect_eq(got.side, std::vector<std::uint8_t>{0, 1, 0, 1},
                    "C4 sides");
    });
    t.with(bipartition(undirected(1, {{0, 0}})), "bipartition gives a value", [&](const auto& value) {
        t.expect_eq(value.odd_cycle, Ids{0}, "a loop is odd");
    });

    // CLRS figure 22.9 has four strongly connected components: {a,b,e}, {c,d}, {f,g}, {h}.
    const Graph d = directed(8, {{0, 1}, {1, 2}, {1, 4}, {1, 5}, {2, 3}, {2, 6}, {3, 2}, {3, 7},
                                 {4, 0}, {4, 5}, {5, 6}, {6, 5}, {6, 7}, {7, 7}});
    t.with(strongly_connected_components(d), "strongly_connected_components gives a value", [&](const auto& scc) {
        t.expect_eq(scc.label, std::vector<std::size_t>{0, 0, 1, 1, 0, 2, 2, 3}, "CLRS 22.9");
    });

    const Graph dag = directed(4, {{3, 1}, {2, 1}, {1, 0}});
    t.with(topological_order(dag), "topological_order gives a value", [&](const auto& value) {
        t.expect_eq(value.order, Vertices{2, 3, 1, 0}, "smallest order");
    });
    t.with(topological_order(directed(4, {{0, 1}, {1, 2}, {2, 1}, {2, 3}})), "topological_order gives a value", [&](const auto& cyclic) {
        t.expect(cyclic.order.empty() && cyclic.cycle.size() == 2, "the cycle 1 2 1");
    });
    t.expect(refused(topological_order(g), MathError::domain_error), "undirected order");
    t.expect(refused(cut_structure(d), MathError::domain_error), "directed bridges");
}

auto euler(TestContext& t) -> void {
    // The seven bridges of Koenigsberg: four land masses of odd degree.
    const Graph bridges =
        undirected(4, {{0, 1}, {0, 1}, {0, 2}, {0, 2}, {0, 3}, {1, 3}, {2, 3}});
    t.expect_that(euler_walk(bridges), [&](const auto& value) { return !value.has_value(); }, "Koenigsberg");
    t.with(path_graph(4).and_then([&](const auto& value) { return euler_walk(value); }), "path_graph gives a value", [&](const auto& path) {
        t.expect(path && path->vertices == Vertices{0, 1, 2, 3}, "a path walks itself");
    });
    t.with(euler_walk(directed(3, {{2, 0}, {0, 1}, {1, 2}})), "euler_walk gives a value", [&](const auto& circuit) {
        t.expect(circuit && circuit->vertices == Vertices{0, 1, 2, 0} &&
                     circuit->edges == Ids{1, 2, 0},
                 "directed circuit");
    });
    t.expect_that(euler_walk(undirected(4, {{0, 1}, {1, 0}, {2, 3}, {3, 2}})), [&](const auto& value) { return !value.has_value(); }, "two separate circuits");
    t.expect_that(present(euler_walk(undirected(3, {}))), [&](const auto& value) { return value.vertices.empty(); }, "no edges");
}

auto trees_and_paths(TestContext& t) -> void {
    // CLRS figure 23.4: total weight 37.
    const Graph mst = undirected(9, {{0, 1, 4}, {0, 7, 8}, {1, 2, 8}, {1, 7, 11}, {2, 3, 7},
                                     {2, 8, 2}, {2, 5, 4}, {3, 4, 9}, {3, 5, 14}, {4, 5, 10},
                                     {5, 6, 2}, {6, 7, 1}, {6, 8, 6}, {7, 8, 7}});
    t.with(minimum_spanning_forest(mst), "minimum_spanning_forest gives a value", [&](const auto& value) {
        t.expect_eq(value.weight, 37, "CLRS 23.4");
    });
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
    t.expect(refused(minimum_spanning_forest(undirected(3, {{0, 1, kMax}, {1, 2, 1}})),
                     MathError::overflow),
             "weight overflows");
    t.with(minimum_spanning_forest(
                    undirected(5, {{0, 1, kMin}, {1, 2, kMin}, {2, 3, kMax}, {3, 4, kMax}})), "minimum_spanning_forest gives a value", [&](const auto& value) {
        t.expect_eq(value.weight,
                    -2, "a total that fits after partial sums that do not");
    });

    // CLRS figure 24.4: s t x y z.
    const Graph sp = directed(5, {{0, 1, 6}, {0, 3, 7}, {1, 2, 5}, {1, 3, 8}, {1, 4, -4},
                                  {2, 1, -2}, {3, 2, -3}, {3, 4, 9}, {4, 2, 7}, {4, 0, 2}});
    t.with(bellman_ford(sp, 0), "bellman_ford gives a value", [&](const auto& from_s) {
        const std::vector<std::optional<std::int64_t>> expected{0, 2, 4, 7, -2};
        t.expect_eq(from_s.distance, expected, "CLRS 24.4");
        t.with(floyd_warshall(sp), "floyd_warshall gives a value", [&](const auto& value) {
            t.expect_eq(value.distance.front(), expected, "Floyd-Warshall agrees");
        });
    });

    const auto negative = bellman_ford(directed(3, {{0, 1, kMax}, {1, 2, -1}, {2, 1, 0}}), 0);
    t.expect_eq(negative->negative_cycle.size(), 2U, "a -1 cycle behind a huge edge");
    t.with(floyd_warshall(undirected(2, {{0, 1, -1}})), "floyd_warshall gives a value", [&](const auto& value) {
        t.expect_eq(value.negative_cycle, Ids{0, 0},
                    "a negative undirected edge");
    });
    t.expect(refused(bellman_ford(directed(3, {{0, 1, kMax}, {1, 2, 1}}), 0), MathError::overflow),
             "distance overflows");
    t.expect(refused(bellman_ford(sp, 5), MathError::domain_error), "no such source");
}

auto flows(TestContext& t) -> void {
    // CLRS figure 26.1: maximum flow 23.
    const Graph g = directed(6, {{0, 1, 16}, {0, 2, 13}, {1, 3, 12}, {2, 1, 4}, {2, 4, 14},
                                 {3, 2, 9}, {3, 5, 20}, {4, 3, 7}, {4, 5, 4}});
    t.with(max_flow(g, 0, 5), "max_flow gives a value", [&](const auto& f) {
        t.expect_eq(f.value, 23, "CLRS 26.1");
        t.expect_eq(f.cut, Ids{2, 7, 8}, "its minimum cut: 12 + 7 + 4");
    });
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    t.expect(refused(max_flow(directed(2, {{0, 1, kMax}, {0, 1, 1}}), 0, 1), MathError::overflow),
             "flow overflows");
    t.with(max_flow(undirected(2, {{1, 0, kMax}}), 0, 1), "max_flow gives a value", [&](const auto& value) {
        t.expect_eq(value.flow, Longs{-kMax},
                    "flow against an undirected edge");
    });
    t.expect(refused(max_flow(g, 0, 0), MathError::domain_error), "source is sink");
    t.expect(refused(max_flow(directed(2, {{0, 1, -1}}), 0, 1), MathError::domain_error),
             "negative capacity");

    // Two routes: 0-1-3 costs 2 and carries 2; 0-2-3 costs 5 and carries 3.
    const Graph r = directed(4, {{0, 1, 2}, {1, 3, 2}, {0, 2, 3}, {2, 3, 3}});
    const Longs price{1, 1, 2, 3};
    t.with(min_cost_flow(r, price, 0, 3), "min_cost_flow gives a value", [&](const auto& all) {
        t.expect(all.value == 5 && all.cost == 19, "all five units");
    });
    t.with(min_cost_flow(r, price, 0, 3, 3), "min_cost_flow gives a value", [&](const auto& three) {
        t.expect(three.value == 3 && three.cost == 9 && three.flow == Longs{2, 2, 1, 1}, "three units");
    });
    // 0-1-2-3 is cheapest (3), but the best two units undo its middle edge: 5 + 5 - 3 = 7
    // beats the direct edge at 8.
    const Graph cross =
        directed(4, {{0, 1, 1}, {0, 2, 1}, {1, 2, 1}, {1, 3, 1}, {2, 3, 1}, {0, 3, 1}});
    t.with(min_cost_flow(cross, Longs{0, 5, 3, 5, 0, 8}, 0, 3, 2), "min_cost_flow gives a value", [&](const auto& two) {
        t.expect(two.cost == 10 && two.flow == Longs{1, 1, 0, 1, 1, 0}, "an edge is undone");
    });
    t.expect(refused(min_cost_flow(directed(3, {{0, 1}, {1, 2}, {2, 1}}), Longs{0, -1, 0}, 0, 2),
                     MathError::not_implemented),
             "negative cycle");
    t.expect(refused(min_cost_flow(directed(2, {{0, 1, kMax}}), Longs{2}, 0, 1),
                     MathError::overflow),
             "cost overflows");
}

auto matchings(TestContext& t) -> void {
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const Graph& p) {
        t.with(maximum_matching(p), "maximum_matching gives a value", [&](const auto& value) {
            t.expect_eq(value.edges.size(), 5U, "Petersen has a perfect matching");
        });
        // A star: one edge, and removing the centre leaves three odd components.
        const Graph star = undirected(4, {{0, 1}, {0, 2}, {0, 3}});
        t.with(maximum_matching(star), "maximum_matching gives a value", [&](const auto& value) {
            t.expect_eq(value.barrier, Vertices{0}, "Tutte-Berge barrier");
        });
        t.with(bipartite_matching(star), "bipartite_matching gives a value", [&](const auto& value) {
            t.expect_eq(value.cover, Vertices{0}, "Koenig cover");
        });
        t.expect(refused(bipartite_matching(p), MathError::domain_error), "Petersen is not bipartite");
    });
    // Two triangles joined by a path need blossoms.
    const Graph flower = undirected(
        8, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 6}, {6, 7}, {7, 5}});
    t.with(maximum_matching(flower), "maximum_matching gives a value", [&](const auto& value) {
        t.expect_eq(value.edges.size(), 4U, "blossoms");
    });

    const std::vector<Longs> cost{{4, 1, 3}, {2, 0, 5}, {3, 2, 2}};
    t.with(assignment(cost), "assignment gives a value", [&](const auto& a) {
        t.expect(a.total == 5 && a.column == std::vector<std::size_t>{1, 0, 2}, "3 x 3 by hand");
    });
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
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const Graph& p) {
        t.with(optimal_colouring(p), "optimal_colouring gives a value", [&](const auto& value) {
            t.expect_eq(value.chromatic_number(), std::optional<std::size_t>{3},
                        "Petersen chromatic number");
        });
        t.with(maximum_clique(p), "maximum_clique gives a value", [&](const auto& value) {
            t.expect_eq(value.clique_number(), std::optional<std::size_t>{2},
                        "Petersen clique number");
        });
    });
    const Graph m = groetzsch();
    t.with(optimal_colouring(m), "optimal_colouring gives a value", [&](const auto& value) {
        t.expect_eq(value.chromatic_number(), std::optional<std::size_t>{4},
                    "Groetzsch");
    });
    t.with(maximum_clique(m), "maximum_clique gives a value", [&](const auto& value) {
        t.expect_eq(value.clique_number(), std::optional<std::size_t>{2}, "triangle-free");
    });
    t.with(optimal_colouring(m, 0), "optimal_colouring gives a value", [&](const auto& unknown) {
        t.expect(!unknown.chromatic_number() && unknown.lower_bound == 2 && unknown.colours >= 4,
                 "no budget, no answer");
    });
    t.with(maximum_clique(m, 0), "maximum_clique gives a value", [&](const auto& partial) {
        t.expect(!partial.clique_number() && partial.upper_bound >= 2, "no budget, no clique number");
    });
    t.with(optimal_colouring(undirected(0, {})), "optimal_colouring gives a value", [&](const auto& value) {
        t.expect_eq(value.chromatic_number(),
                    std::optional<std::size_t>{0}, "no vertices");
    });
    t.expect(refused(optimal_colouring(undirected(1, {{0, 0}})), MathError::domain_error),
             "a loop has no colouring");
    t.with(complete_graph(70).and_then([&](const auto& value) { return maximum_clique(value); }), "complete_graph gives a value", [&](const auto& got) {
        t.expect_eq(got.vertices.size(), 70U, "K70");
    });
}

auto counts(TestContext& t) -> void {
    const auto trees = [](const Graph& g) { return spanning_tree_count(g).value_or(BigInt::from_i64(-987654321)).to_string(); };
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const auto& value) {
        t.expect_eq(trees(value), std::string{"2000"}, "Petersen");
    });
    t.with(grid_graph(3, 3), "grid_graph gives a value", [&](const auto& value) {
        t.expect_eq(trees(value), std::string{"192"}, "A007341(3)");
    });
    t.with(grid_graph(4, 4), "grid_graph gives a value", [&](const auto& value) {
        t.expect_eq(trees(value), std::string{"100352"}, "A007341(4)");
    });
    t.with(grid_graph(5, 5), "grid_graph gives a value", [&](const auto& value) {
        t.expect_eq(trees(value), std::string{"557568000"}, "A007341(5)");
    });
    t.with(complete_graph(30), "complete_graph gives a value", [&](const auto& value) {
        t.expect_eq(trees(value), BigInt::from_i64(30).pow(28).to_string(),
                    "Cayley 30^28");
    });
    t.expect_eq(trees(undirected(2, {{0, 1}, {0, 1}, {1, 1}})), std::string{"2"}, "parallel edges");
    t.expect_eq(trees(undirected(3, {{0, 1}})), std::string{"0"}, "disconnected");
    t.expect_eq(trees(undirected(1, {})), std::string{"1"}, "one vertex");
    t.expect(refused(spanning_tree_count(undirected(0, {})), MathError::domain_error), "empty");
    t.expect_that(path_graph(129), [&](const auto& value) { return refused(spanning_tree_count(value), MathError::not_implemented); }, "too large");

    // t (t-1) (t-2) (t^7 - 12 t^6 + 67 t^5 - 230 t^4 + 529 t^3 - 814 t^2 + 775 t - 352).
    t.with(petersen_graph().and_then([&](const auto& value) { return chromatic_polynomial(value); }), "petersen_graph gives a value", [&](const auto& got) {
        t.expect_eq(got,
                    Longs{0, -704, 2606, -4305, 4275, -2861, 1353, -455, 105, -15, 1},
                    "Petersen chromatic polynomial");
    });
    t.with(complete_graph(4).and_then([&](const auto& value) { return chromatic_polynomial(value); }), "complete_graph gives a value", [&](const auto& got) {
        t.expect_eq(got, Longs{0, -6, 11, -6, 1},
                    "K4: t (t-1) (t-2) (t-3)");
    });
    t.with(cycle_graph(4).and_then([&](const auto& value) { return chromatic_polynomial(value); }), "cycle_graph gives a value", [&](const auto& got) {
        t.expect_eq(got, Longs{0, -3, 6, -4, 1},
                    "C4: (t-1)^4 + (t-1)");
    });
    t.with(chromatic_polynomial(undirected(1, {{0, 0}})), "chromatic_polynomial gives a value", [&](const auto& value) {
        t.expect_eq(value, Longs{0, 0}, "loop");
    });
    t.with(chromatic_polynomial(undirected(0, {})), "chromatic_polynomial gives a value", [&](const auto& value) {
        t.expect_eq(value, Longs{1}, "no vertices");
    });
    t.expect_that(path_graph(11), [&](const auto& value) { return refused(chromatic_polynomial(value), MathError::not_implemented); }, "too large");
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
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const Graph& p) {
        t.expect_that(find_isomorphism(p, kneser), [&](const auto& value) { return value.has_value(); }, "Petersen = K(5,2)");
        // The pentagonal prism is also 3-regular on 10 vertices, but has 4-cycles.
        std::vector<Edge> prism;
        for (std::size_t i = 0; i < 5; ++i) {
            prism.push_back({i, (i + 1) % 5});
            prism.push_back({i + 5, (i + 1) % 5 + 5});
            prism.push_back({i, i + 5});
        }
        t.expect_that(find_isomorphism(p, undirected(10, prism)), [&](const auto& value) { return !value.has_value(); }, "not the prism");
        // Two arcs of a 2-regular digraph exchange their heads (0->3, 2->6 become 0->6, 2->3).
        // Trying all 5040 bijections finds none, though every degree still matches.
        std::vector<Edge> arcs{{0, 3}, {1, 2}, {2, 5}, {3, 6}, {4, 0}, {5, 4}, {6, 1},
                               {0, 2}, {1, 0}, {2, 6}, {3, 4}, {4, 1}, {5, 3}, {6, 5}};
        const Graph before = directed(7, arcs);
        std::swap(arcs[0].to, arcs[9].to);
        t.expect_that(find_isomorphism(before, directed(7, arcs)), [&](const auto& value) { return !value.has_value(); }, "switched arcs");
        t.expect(refused(find_isomorphism(p, kneser, 1), MathError::not_converged), "no budget");
        t.expect(refused(find_isomorphism(p, directed(10, {})), MathError::domain_error), "mixed");
    });
}

// Every traversal on a graph deep enough to overflow a recursive one.
auto long_paths(TestContext& t) -> void {
    constexpr std::size_t kLength = 300'000;
    t.with(path_graph(kLength), "path_graph gives a value", [&](const Graph& g) {
        std::vector<Edge> arcs(g.edges().begin(), g.edges().end());
        const Graph d = directed(kLength, std::move(arcs));
        t.with(connected_components(g), "connected_components gives a value", [&](const auto& value) {
            t.expect_eq(value.count, 1U, "components");
        });
        t.with(strongly_connected_components(d), "strongly_connected_components gives a value", [&](const auto& value) {
            t.expect_eq(value.count, kLength, "Tarjan");
        });
        t.with(topological_order(d), "topological_order gives a value", [&](const auto& value) {
            t.expect_eq(value.order.size(), kLength, "topological order");
        });
        t.with(cut_structure(g), "cut_structure gives a value", [&](const auto& value) {
            t.expect_eq(value.bridges.size(), kLength - 1, "low-link");
        });
        t.with(bipartition(g), "bipartition gives a value", [&](const auto& value) {
            t.expect_eq(value.side.size(), kLength, "bipartition");
        });
        t.with(present(euler_walk(g)), "euler_walk gives a value", [&](const auto& value) {
            t.expect_eq(value.edges.size(), kLength - 1, "Euler path");
        });
        t.with(bellman_ford(d, 0), "bellman_ford gives a value", [&](const auto& value) {
            t.expect_eq(value.distance.back(),
                        std::optional<std::int64_t>{kLength - 1}, "Bellman-Ford");
        });
        t.with(max_flow(g, 0, kLength - 1), "max_flow gives a value", [&](const auto& value) {
            t.expect_eq(value.value, 1, "Dinic");
        });
        t.with(bipartite_matching(g), "bipartite_matching gives a value", [&](const auto& value) {
            t.expect_eq(value.edges.size(), kLength / 2, "bipartite matching");
        });
    });
    t.with(path_graph(4095), "path_graph gives a value", [&](const Graph& odd) {
        t.with(maximum_matching(odd), "maximum_matching gives a value", [&](const auto& value) {
            t.expect_eq(value.edges.size(), 2047U, "blossom");
        });
    });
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
