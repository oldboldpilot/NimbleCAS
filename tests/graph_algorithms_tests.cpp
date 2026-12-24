// Known answers for nimblecas.graph_algorithms. Values marked "networkx" were computed with
// networkx 3.5 on Zachary's karate club; the others are small enough to check by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graph_algorithms;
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

using Longs = std::vector<std::int64_t>;
using Vertices = std::vector<Vertex>;
using EdgeIds = std::vector<EdgeId>;
constexpr auto kDirected = Directedness::directed;

template <class T>
auto refused(const Result<T>& r, MathError error) -> bool {
    return !r && r.error() == error;
}
auto graph(std::size_t n, std::vector<Edge> edges, Directedness d = Directedness::undirected) -> Graph {
    return Graph::make(n, std::move(edges), d).value_or(Graph{});
}

// 34 members and 78 friendships (Zachary, 1977), numbered from 0.
const std::vector<std::pair<Vertex, Vertex>> kFriends{
    {0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}, {0, 6}, {0, 7}, {0, 8}, {0, 10}, {0, 11}, {0, 12},
    {0, 13}, {0, 17}, {0, 19}, {0, 21}, {0, 31}, {1, 2}, {1, 3}, {1, 7}, {1, 13}, {1, 17}, {1, 19},
    {1, 21}, {1, 30}, {2, 3}, {2, 7}, {2, 8}, {2, 9}, {2, 13}, {2, 27}, {2, 28}, {2, 32}, {3, 7},
    {3, 12}, {3, 13}, {4, 6}, {4, 10}, {5, 6}, {5, 10}, {5, 16}, {6, 16}, {8, 30}, {8, 32}, {8, 33},
    {9, 33}, {13, 33}, {14, 32}, {14, 33}, {15, 32}, {15, 33}, {18, 32}, {18, 33}, {19, 33},
    {20, 32}, {20, 33}, {22, 32}, {22, 33}, {23, 25}, {23, 27}, {23, 29}, {23, 32}, {23, 33},
    {24, 25}, {24, 27}, {24, 31}, {25, 31}, {26, 29}, {26, 33}, {27, 33}, {28, 31}, {28, 33},
    {29, 32}, {29, 33}, {30, 32}, {30, 33}, {31, 32}, {31, 33}, {32, 33}};
auto karate() -> Graph {
    std::vector<Edge> edges;
    for (const auto& [a, b] : kFriends) {
        edges.push_back({a, b});
    }
    return graph(34, edges);
}
// The same with weight (7 a + 3 b) mod 11 + 1.
auto weighted_karate() -> Graph {
    std::vector<Edge> edges;
    for (const auto& [a, b] : kFriends) {
        edges.push_back({a, b, static_cast<std::int64_t>((7 * a + 3 * b) % 11 + 1)});
    }
    return graph(34, edges);
}

auto routes(TestContext& t) -> void {
    const Graph g = weighted_karate();
    t.with(k_shortest_routes(g, 16, 26, 6), "k_shortest_routes gives a value", [&](const auto& ranked) {
        t.expect(std::ranges::equal(ranked, Longs{20, 20, 23, 23, 24, 24}, {}, &GraphRoute::length),
                 "six shortest routes (networkx)");
    });
    t.with(shortest_route(g, 16, 26), "shortest_route gives a value", [&](const auto& value) {
        t.expect_eq(value->length, 20, "the shortest (networkx)");
    });
    std::int64_t sum = 0;
    t.with(johnson_all_pairs(g), "johnson_all_pairs gives a value", [&](const auto& value) {
        for (const auto& row : value.distance) {
            for (const auto& d : row) {
                sum += *d;
            }
        }
    });
    t.expect_eq(sum, 12082, "the sum of all distances (networkx)");

    const Graph apart = graph(3, {{0, 1}});
    t.expect_that(shortest_route(apart, 0, 2), [&](const auto& value) { return !value.has_value(); }, "no route is not an error");
    t.expect_that(k_shortest_routes(apart, 0, 2, 3), [&](const auto& value) { return value.empty(); }, "nor for the ranking");
    t.expect(refused(shortest_route(apart, 0, 3), MathError::domain_error), "no such vertex");
    t.expect(refused(shortest_route(graph(2, {{0, 1, -1}}), 0, 1), MathError::domain_error), "negative");
    t.expect_that(k_shortest_routes(graph(2, {{0, 1, 5}, {0, 1, 3}}), 0, 1, 9), [&](const auto& value) { return value.size() == 2; }, "parallel edges");
    // 0 -> 1 -> 2 -> 0 weighs -1.
    const Graph bad = graph(3, {{0, 1, 2}, {1, 2, -4}, {2, 0, 1}}, kDirected);
    t.expect_that(johnson_all_pairs(bad), [&](const auto& value) { return value.negative_cycle.size() == 3; }, "a negative cycle");
    t.expect(refused(johnson_all_pairs(graph(2, {{0, 1, kMaxTotalWeight}, {0, 1, 1}})), MathError::overflow),
             "too heavy");
}

auto schedules(TestContext& t) -> void {
    // Durations 3 2 4 1 2; 0 before 1 and 2, both before 3; 4 alone.
    const Graph g = graph(5, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, kDirected);
    const CriticalPath expected{
        .earliest = {0, 3, 3, 7, 0}, .latest = {0, 5, 3, 7, 6}, .length = 8, .path = {0, 2, 3}};
    t.expect(critical_path(g, Longs{3, 2, 4, 1, 2}) == expected, "a project");
    t.expect(refused(critical_path(g, Longs{3, 2, 4, 1}), MathError::domain_error), "a duration short");
    const Graph round = graph(2, {{0, 1}, {1, 0}}, kDirected);
    t.expect(refused(critical_path(round, Longs{1, 1}), MathError::domain_error), "a circular project");

    const Graph dag = graph(4, {{0, 1, 5}, {1, 2, -9}, {1, 3, 2}, {2, 3, 10}}, kDirected);
    t.expect(longest_route_in_dag(dag) == GraphRoute{{2, 3}, {3}, 10}, "it may start anywhere");
    t.expect(refused(longest_route_in_dag(round), MathError::domain_error), "a cycle has no longest route");
}

auto cycles(TestContext& t) -> void {
    t.with(petersen_graph().and_then([&](const auto& value) { return shortest_cycle(value); }), "petersen_graph gives a value", [&](const auto& got) {
        t.expect_eq(got.size(), std::size_t{5}, "girth of Petersen's graph");
    });
    t.expect_that(path_graph(5).and_then([&](const auto& value) { return shortest_cycle(value); }), [&](const auto& got) { return got.empty(); }, "a tree has no cycle");
    t.with(shortest_cycle(graph(2, {{0, 1}, {0, 1}})), "shortest_cycle gives a value", [&](const auto& value) {
        t.expect_eq(value.size(), std::size_t{2}, "two parallel edges");
    });
    t.expect_that(diameter(karate()), [&](const auto& value) { return value == Diameter{5, 14, 16}; }, "diameter (networkx: 5)");
    t.expect_that(diameter(graph(2, {})), [&](const auto& value) { return !value.has_value(); }, "not connected");
    // Cycles 0 1 2 of mean 3 and 2 3 of mean 5/2.
    const Graph g = graph(4, {{0, 1, 1}, {1, 2, 2}, {2, 0, 6}, {2, 3, 4}, {3, 2, 1}}, kDirected);
    t.with(present(minimum_mean_cycle(g)), "minimum_mean_cycle gives a value", [&](const auto& best) {
        t.expect(best.weight == 5 && best.edges.size() == 2, "the lighter on average");
    });
    t.expect_that(minimum_mean_cycle(graph(2, {{0, 1}}, kDirected)), [&](const auto& value) { return !value.has_value(); }, "acyclic");
    t.expect_that(path_graph(2), [&](const auto& value) { return refused(minimum_mean_cycle(value), MathError::domain_error); }, "undirected");
}

auto cuts(TestContext& t) -> void {
    // The example of Stoer and Wagner (1997): the minimum cut 4 separates {3, 4, 7, 8}.
    const Graph g = graph(8, {{0, 1, 2}, {0, 4, 3}, {1, 2, 3}, {1, 4, 2}, {1, 5, 2}, {2, 3, 4}, {2, 6, 2},
                              {3, 6, 2}, {3, 7, 2}, {4, 5, 3}, {5, 6, 1}, {6, 7, 3}});
    t.with(global_minimum_cut(g), "global_minimum_cut gives a value", [&](const GlobalCut& cut) {
        t.expect(cut.weight == 4 && cut.side[2] == cut.side[7] && cut.side[2] != cut.side[0], "Stoer and Wagner");
    });
    std::int64_t sum = 0;
    t.with(gomory_hu_tree(weighted_karate()), "gomory_hu_tree gives a value", [&](const auto& value) {
        for (const Edge& e : value.edges()) {
            sum += e.weight;
        }
    });
    t.expect_eq(sum, 768, "the weights of the cut tree (networkx)");
    t.expect(refused(global_minimum_cut(graph(1, {})), MathError::domain_error), "one vertex has no cut");
    t.with(global_minimum_cut(graph(2, {})), "global_minimum_cut gives a value", [&](const auto& value) {
        t.expect_eq(value.weight, 0, "not connected");
    });
    t.with(gomory_hu_tree(graph(0, {})), "gomory_hu_tree gives a value", [&](const auto& value) {
        t.expect_eq(value.vertex_count(), std::size_t{0}, "nothing");
    });
}

auto orders(TestContext& t) -> void {
    // The flow graph of Lengauer and Tarjan (1979), R A B C D E F G H I J K L as 0 .. 12.
    const Graph g = graph(13, {{0, 1}, {0, 2}, {0, 3}, {1, 4}, {2, 1}, {2, 4}, {2, 5}, {3, 6}, {3, 7}, {4, 12},
                               {5, 8}, {6, 9}, {7, 9}, {7, 10}, {8, 5}, {8, 11}, {9, 11}, {10, 9}, {11, 9},
                               {11, 0}, {12, 8}}, kDirected);
    const Vertices expected{0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 7, 0, 4};
    t.with(immediate_dominators(g, 0), "immediate_dominators gives a value", [&](const auto& above) {
        t.expect(std::ranges::equal(above, expected, [](const auto& a, Vertex b) { return a == b; }),
                 "dominators (Lengauer and Tarjan)");
        t.expect_that(immediate_dominators(g, 12), [&](const auto& value) { return !value[2].has_value() || above[2] == 0; }, "from another root");
    });

    const Graph dag = graph(4, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {0, 3}, {1, 2}}, kDirected);
    t.expect(transitive_reduction(dag) == EdgeIds{0, 2, 3}, "a chain is enough");
    t.expect_that(transitive_closure(dag), [&](const auto& value) { return value[1] == std::vector<std::uint8_t>{0, 1, 1, 1}; }, "what 1 reaches");
    t.expect(refused(transitive_reduction(graph(1, {{0, 0}}, kDirected)), MathError::domain_error), "a loop");
}

auto trees(TestContext& t) -> void {
    std::vector<Edge> both;
    for (const auto& [a, b] : kFriends) {
        both.push_back({a, b, static_cast<std::int64_t>((7 * a + 3 * b) % 11 + 1)});
        both.push_back({b, a, static_cast<std::int64_t>((5 * a + b) % 7 + 2)});
    }
    t.with(minimum_arborescence(graph(34, both, kDirected), 0), "minimum_arborescence gives a value", [&](const auto& value) {
        t.expect_eq(value->weight, 99,
                    "arborescence (networkx)");
    });
    // The lightest arc into each of 1 and 2 forms a cycle that has to be opened.
    const Graph loop = graph(3, {{0, 1, 10}, {0, 2, 9}, {1, 2, 1}, {2, 1, 2}}, kDirected);
    t.expect_that(minimum_arborescence(loop, 0), [](const auto& tree) { return tree == SpanningForest{{0, 2}, 11} || tree == SpanningForest{{1, 3}, 11}; },
                  "a cycle is opened");
    t.expect_that(minimum_arborescence(loop, 1), [&](const auto& value) { return !value.has_value(); }, "0 is out of reach");

    // Three terminals 5 apart, and a hub at distance 3 from each.
    const Graph hub = graph(4, {{0, 1, 5}, {1, 2, 5}, {0, 2, 5}, {0, 3, 3}, {1, 3, 3}, {2, 3, 3}});
    t.expect_that(steiner_tree(hub, Vertices{0, 1, 2}), [&](const auto& value) { return value == SpanningForest{{3, 4, 5}, 9}; }, "through the hub");
    t.with(approximate_steiner_tree(hub, Vertices{0, 1, 2}), "approximate_steiner_tree gives a value", [&](const auto& value) {
        t.expect_eq(value->weight, 10, "the hub is missed");
    });
    // The ways 0 -> 1 and 1 -> 2 cross the square 3 5 4 6 on different sides; the branch that is left
    // over when it is opened has to go.
    const Graph square = graph(7, {{0, 3, 10}, {1, 4, 1}, {2, 3, 8}, {3, 5, 1}, {5, 4, 3}, {4, 6, 1}, {6, 3, 3}});
    t.expect_that(approximate_steiner_tree(square, Vertices{0, 1, 2}), [&](const auto& value) { return value == SpanningForest{{0, 1, 2, 3, 4}, 23}; }, "no loose ends");
    const Vertices ends{16, 26, 11, 14, 24, 9};
    t.with(steiner_tree(weighted_karate(), ends), "steiner_tree gives a value", [&](const auto& value) {
        const auto exact = value->weight;
        t.expect(exact <= 61 && 2 * exact > 61, "at most the approximation of networkx, 61");
    });
    t.expect(refused(steiner_tree(hub, Vertices{}), MathError::domain_error), "no terminals");
    t.expect_that(steiner_tree(graph(2, {}), Vertices{0, 1}), [&](const auto& value) { return !value.has_value(); }, "not connected");
    Vertices many(13);
    std::iota(many.begin(), many.end(), Vertex{0});
    t.expect(refused(steiner_tree(karate(), many), MathError::not_implemented), "thirteen terminals");
}

auto close(const Result<double>& a, double b) -> bool { return a.transform([&](double value) { return std::abs(value - b) < 1e-9; }).value_or(false); }

// All values in this test are from networkx.
auto networks(TestContext& t) -> void {
    const Graph g = karate();
    t.with(closeness_centrality(g), "closeness_centrality gives a value", [&](const auto& near) {
        t.expect(close(near[0], 0.568965517241) && close(near[16], 0.284482758621), "closeness");
    });
    t.with(betweenness_centrality(g), "betweenness_centrality gives a value", [&](const auto& between) {
        t.expect(close(between[0], 231.071428571429) && between[16] == 0.0 && close(between[32], 76.690476190476),
                 "betweenness");
    });
    t.with(eigenvector_centrality(g), "eigenvector_centrality gives a value", [&](const auto& eigen) {
        t.expect(close(eigen[0], 0.071412728808) && close(eigen[16], 0.004748031847), "eigenvector");
    });
    t.with(katz_centrality(g, 0.1), "katz_centrality gives a value", [&](const auto& katz) {
        t.expect(close(katz[0], 4.982993566539) && close(katz[33], 5.139338796430), "Katz");
    });
    t.expect(refused(katz_centrality(g, 0.2), MathError::not_converged), "beyond the largest eigenvalue");
    const Graph directed = graph(34, std::vector<Edge>(g.edges().begin(), g.edges().end()), kDirected);
    t.with(page_rank(directed), "page_rank gives a value", [&](const auto& rank) {
        t.expect(close(rank[0], 0.015060494763) && close(rank[33], 0.259047101151), "PageRank with dead ends");
    });
    t.expect_that(page_rank(g), [&](const auto& value) { return close(value[33], 0.100919182333); }, "PageRank, undirected");
    t.with(hubs_and_authorities(directed), "hubs_and_authorities gives a value", [&](const auto& hits) {
        t.expect(close(hits.hub[0], 0.069002496453) && close(hits.authority[33], 0.208831412136), "HITS");
    });

    t.with(core_numbers(g), "core_numbers gives a value", [&](const auto& core) {
        t.expect(std::ranges::count(core, std::size_t{4}) == 10 && core[11] == 1, "cores");
    });
    t.with(triangle_counts(g), "triangle_counts gives a value", [&](const auto& triangles) {
        t.expect_eq(std::ranges::fold_left(triangles, std::uint64_t{0}, std::plus<>{}), std::uint64_t{3 * 45},
                    "45 triangles");
    });
    t.with(clustering(g), "clustering gives a value", [&](const Clustering& c) {
        t.expect(close(c.average, 0.570638478208) && close(c.global, 0.255681818182), "clustering");
    });
    t.expect(vertex_degrees(graph(2, {{0, 0}, {0, 1}})) == VertexDegrees{{3, 1}, {3, 1}}, "a loop counts twice");
}

auto communities(TestContext& t) -> void {
    const Graph g = karate();
    // How the club split: 1 for those who left with the officers.
    const std::vector<std::size_t> split{0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0,
                                         0, 1, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    t.expect(close(modularity(g, split), 0.358234714004), "modularity of the split (networkx)");
    t.with(louvain_communities(g), "louvain_communities gives a value", [&](const auto& found) {
        // The best partition known has modularity 0.4198.
        t.with(modularity(g, found.label), "modularity gives a value", [&](double q) {
            t.expect(q > 0.41 && q < 0.41979, "Louvain comes close");
        });
    });
    // Two complete graphs of 5 and a bridge.
    std::vector<Edge> edges{{0, 5}};
    for (Vertex a = 0; a < 5; ++a) {
        for (Vertex b = a + 1; b < 5; ++b) {
            edges.push_back({a, b});
            edges.push_back({a + 5, b + 5});
        }
    }
    const Components halves{{0, 0, 0, 0, 0, 1, 1, 1, 1, 1}, 2};
    t.expect_that(louvain_communities(graph(10, edges)), [&](const auto& value) { return value == halves; }, "Louvain, two cliques");
    t.expect_that(label_propagation(graph(10, edges)), [&](const auto& value) { return value == halves; }, "labels, two cliques");
    t.expect(refused(modularity(graph(2, {}), std::vector<std::size_t>{0, 1}), MathError::domain_error), "no edges");
}

auto drawings(TestContext& t) -> void {
    t.with(complete_graph(5).and_then([&](const auto& value) { return planarity(value); }), "complete_graph gives a value", [&](const auto& k5) {
        t.expect(!k5.planar && k5.kuratowski.size() == 10, "K5 is its own obstruction");
    });
    t.expect_that(complete_graph(4).and_then([&](const auto& value) { return planarity(value); }), [&](const auto& got) { return got.planar; }, "K4");
    t.with(petersen_graph().and_then([&](const auto& value) { return planarity(value); }), "petersen_graph gives a value", [&](const auto& petersen) {
        t.expect(!petersen.planar && petersen.kuratowski.size() >= 9, "Petersen's graph");
    });
    t.with(grid_graph(200, 200).and_then([&](const auto& value) { return planarity(value); }), "grid_graph gives a value", [&](const auto& grid) {
        t.expect(grid.planar && grid.rotation[201].size() == 4, "a large grid, without recursion");
    });
    t.expect_that(planarity(karate()), [&](const auto& value) { return !value.planar; }, "the karate club (networkx)");
    // K3,3 with one edge taken away, and with it.
    std::vector<Edge> edges;
    for (Vertex a = 0; a < 3; ++a) {
        for (Vertex b = 3; b < 6; ++b) {
            edges.push_back({a, b});
        }
    }
    t.expect_that(planarity(graph(6, edges)), [&](const auto& value) { return !value.planar; }, "K3,3");
    edges.pop_back();
    t.expect_that(planarity(graph(6, edges)), [&](const auto& value) { return value.planar; }, "K3,3 less an edge");
}

auto vertex_sets(TestContext& t) -> void {
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const Graph& petersen) {
        t.with(maximum_independent_set(petersen), "maximum_independent_set gives a value", [&](const auto& value) {
            t.expect_eq(value.vertices.size(), std::size_t{4}, "independence number 4");
        });
        t.with(minimum_vertex_cover(petersen), "minimum_vertex_cover gives a value", [&](const auto& value) {
            t.expect_eq(value.vertices.size(), std::size_t{6}, "cover number 6");
        });
        t.with(minimum_dominating_set(petersen), "minimum_dominating_set gives a value", [&](const auto& value) {
            t.expect_eq(value.vertices.size(), std::size_t{3}, "domination number 3");
        });
        t.with(minimum_feedback_vertex_set(petersen), "minimum_feedback_vertex_set gives a value", [&](const auto& value) {
            t.expect_eq(value.vertices.size(), std::size_t{3}, "decycling number 3");
        });
        t.expect_that(maximal_cliques(petersen), [&](const auto& value) { return value.size() == 15; }, "the edges");
    });
    t.expect_that(maximal_cliques(karate()), [&](const auto& value) { return value.size() == 36; }, "36 maximal cliques (networkx)");
    t.with(maximum_independent_set(karate()), "maximum_independent_set gives a value", [&](const auto& value) {
        t.expect_eq(value.vertices.size(), std::size_t{20}, "karate (networkx)");
    });
    t.expect_that(maximum_independent_set(graph(1, {{0, 0}})), [&](const auto& value) { return value.vertices.empty(); }, "a loop");
    t.expect_that(cycle_graph(5).and_then([&](const auto& value) { return chordality(value); }), [&](const auto& got) {
        return got.hole.size() == 5;
    }, "a pentagon is not chordal");
    t.expect_that(complete_graph(5).and_then([&](const auto& value) { return chordality(value); }), [&](const auto& got) {
        return got.elimination.size() == 5;
    }, "a complete graph is");
}

auto edge_walks(TestContext& t) -> void {
    const Graph path = graph(4, {{0, 1, 2}, {1, 2, 3}, {2, 3, 2}});
    t.expect(maximum_weight_matching(path) == WeightedMatching{{0, 2}, 4}, "the two ends");
    const Graph heavy = graph(4, {{0, 1, 2}, {1, 2, 9}, {2, 3, 2}});
    t.expect(maximum_weight_matching(heavy) == WeightedMatching{{1}, 9}, "the middle is heavier");
    t.expect(maximum_weight_matching(heavy, true) == WeightedMatching{{0, 2}, 4}, "but not largest");
    t.expect_that(cycle_graph(21), [&](const auto& value) { return refused(maximum_weight_matching(value), MathError::not_implemented); }, "21 at once");

    t.with(cycle_graph(6).and_then([&](const auto& value) { return chinese_postman(value); }), "cycle_graph gives a value", [&](const auto& got) {
        t.expect_eq(got.length, 6, "a round");
    });
    t.with(chinese_postman(path), "chinese_postman gives a value", [&](const auto& value) {
        t.expect_eq(value.length, 14, "there and back");
    });
    const Graph streets = graph(4, {{0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {3, 0, 1}, {0, 2, 5}});
    t.with(chinese_postman(streets), "chinese_postman gives a value", [&](const auto& value) {
        t.expect_eq(value.length, 11, "the diagonal once, two sides twice");
    });
    const Graph crossing = graph(4, {{0, 1, 1}, {2, 3, 1}, {0, 2, 10}, {0, 3, 10}, {1, 2, 10}, {1, 3, 10}});
    t.with(chinese_postman(crossing), "chinese_postman gives a value", [&](const auto& value) {
        t.expect_eq(value.length, 44, "the two short edges twice");
    });
    const Graph one_way = graph(3, {{0, 1, 1}, {1, 2, 1}, {2, 0, 1}, {0, 2, 4}}, kDirected);
    t.with(chinese_postman(one_way), "chinese_postman gives a value", [&](const auto& value) {
        t.expect_eq(value.length, 8, "2 to 0 twice");
    });
    t.expect(refused(chinese_postman(graph(4, {{0, 1}, {2, 3}})), MathError::domain_error), "two towns");
    t.expect(refused(chinese_postman(graph(2, {{0, 1}}, kDirected)), MathError::domain_error), "no way back");
}

auto families(TestContext& t) -> void {
    t.with(petersen_graph(), "petersen_graph gives a value", [&](const Graph& petersen) {
        const auto same = [](const Graph& g, const Graph& h) { return find_isomorphism(g, h).transform([&](const auto& value) { return value.has_value(); }); };
        t.expect_that(kneser_graph(5, 2).and_then([&](const auto& value) { return same(value, petersen); }), [&](const auto& got) {
            return got;
        }, "the Kneser graph K(5, 2) is Petersen's");
        t.expect_that(complete_graph(5).and_then([&](const auto& value) { return line_graph(value); }).and_then([&](const auto& got) { return complement_graph(got); }).and_then([&](const auto& value_part) { return same(value_part, petersen); }), [&](const auto& value_x) {
            return value_x;
        }, "and so is the complement of the line graph of K5");
        t.expect_that(zip_results(zip_results(path_graph(3), path_graph(4)).and_then(unpacked([&](const auto& first, const auto& second) { return graph_product(first, second, GraphProduct::cartesian); })), grid_graph(3, 4)).and_then(unpacked([&](const auto& first_value, const auto& second_value) { return same(first_value, second_value); })), [&](const auto& value) {
            return value;
        }, "a grid is a product of paths");
        t.expect_that(zip_results(hypercube_graph(2), cycle_graph(4)).and_then(unpacked([&](const auto& first, const auto& second) { return same(first, second); })), [&](const auto& value) {
            return value;
        }, "a square");
        t.expect_that(zip_results(circulant_graph(7, std::vector<std::size_t>{1, 2, 3}), complete_graph(7)).and_then(unpacked([&](const auto& first, const auto& second) { return same(first, second); })), [&](const auto& value) {
            return value;
        }, "K7");
    });
    // The example of Pruefer codes in Wikipedia: 4445 (counting from 1) for a tree on six vertices.
    t.with(tree_from_pruefer_code(Vertices{3, 3, 3, 4}), "tree_from_pruefer_code gives a value", [&](const Graph& tree) {
        t.expect(tree == graph(6, {{0, 3}, {1, 3}, {2, 3}, {3, 4}, {4, 5}}), "a tree from its code");
        t.expect(pruefer_code(tree) == Vertices{3, 3, 3, 4}, "and back");
    });
    t.expect_that(cycle_graph(4), [&](const auto& value) { return refused(pruefer_code(value), MathError::domain_error); }, "not a tree");
    t.expect(refused(hypercube_graph(17), MathError::not_implemented), "too many edges");
    t.expect(refused(random_regular_graph(5, 3, 1), MathError::domain_error), "an odd sum of degrees");
}

auto models(TestContext& t) -> void {
    t.with(erdos_renyi_graph(200, 0.3, 7), "erdos_renyi_graph gives a value", [&](const auto& value) {
        const auto edges = value.edge_count();
        // 19900 pairs: 5970 expected, standard deviation 65.
        t.expect(edges > 5970 - 325 && edges < 5970 + 325, "about 0.3 of the pairs");
    });
    // Four ends are paired in three ways, equally often; the standard deviation is 26.
    std::map<Vertex, int> partner;
    for (std::uint64_t seed = 0; seed < 3000; ++seed) {
        t.with(configuration_model(std::vector<std::size_t>{1, 1, 1, 1}, seed), "configuration_model gives a value", [&](const Graph& g) {
            for (const Edge& e : g.edges()) {
                if (std::min(e.from, e.to) == 0) {
                    ++partner[std::max(e.from, e.to)];
                }
            }
        });
    }
    t.expect(partner.size() == 3 && std::ranges::all_of(partner | std::views::values,
                                                        [](int c) { return c > 870 && c < 1130; }),
             "a uniform pairing");
    // With m = 1 the fourth vertex is joined to the middle of a path of three half of the time, and
    // the fifth then to the same vertex, which has three of six edge ends, again half of the time.
    int middle = 0;
    for (std::uint64_t seed = 0; seed < 3000; ++seed) {
        t.with(barabasi_albert_graph(5, 1, seed), "barabasi_albert_graph gives a value", [&](const auto& value) {
            const auto degree = vertex_degrees(value).out;
            middle += std::ranges::max(degree) == 4 ? 1 : 0;
        });
    }
    t.expect(middle > 750 - 119 && middle < 750 + 119, "in proportion to the degree");
    std::size_t kept = 0;
    t.with(watts_strogatz_graph(1000, 4, 0.2, 3), "watts_strogatz_graph gives a value", [&](const Graph& ring) {
        for (const Edge& e : ring.edges()) {
            const std::size_t apart = std::max(e.from, e.to) - std::min(e.from, e.to);
            kept += std::min(apart, 1000 - apart) <= 2 ? 1 : 0;
        }
    });
    t.expect(kept > 1600 - 90 && kept < 1600 + 100, "a fifth of the edges moved");
    // Of the graphs with every degree 2 on six vertices, 60 are hexagons and 10 pairs of triangles.
    int apart = 0;
    for (std::uint64_t seed = 0; seed < 1000; ++seed) {
        t.with(random_regular_graph(6, 2, seed), "random_regular_graph gives a value", [&](const auto& value) {
            t.with(connected_components(value), "connected_components gives a value", [&](const auto& got) {
                apart += got.count == 2 ? 1 : 0;
            });
        });
    }
    t.expect(apart > 143 - 55 && apart < 143 + 55, "two triangles one time in seven");
}

auto moving(TestContext& t) -> void {
    t.with(grid_graph(30, 30), "grid_graph gives a value", [&](const Graph& grid) {
        const auto apart = [](Vertex a, Vertex b) {
            const auto by = [](Vertex x, Vertex y) { return static_cast<std::int64_t>(std::max(x, y) - std::min(x, y)); };
            return by(a / 30, b / 30) + by(a % 30, b % 30);
        };
        t.with(RoutePlanner::make(grid, 0, 899, apart), "make gives a value", [&](auto planner) {
            t.with(planner.route(), "route gives a value", [&](const auto& first) {
                t.expect_eq(first.length, 58, "corner to corner");
                const auto before = planner.expansions();
                t.expect(planner.set_weight(first.edges.at(5), std::nullopt).has_value(), "an edge is closed");
                t.with(planner.route(), "route gives a value", [&](const auto& value) {
                    t.expect_eq(value.length, 58, "there is another way");
                });
                t.expect(planner.expansions() - before < 100, "found with little work");
            });
            t.expect(refused(planner.set_weight(0, 0), MathError::domain_error), "a weight of 0");
        });
    });
    t.with(RoutePlanner::make(graph(2, {{0, 1}}), 0, 1), "make gives a value", [&](auto cut) {
        t.expect(cut.set_weight(0, std::nullopt).has_value() && !cut.route(), "no way left");
        t.expect(cut.set_weight(0, 7).has_value(), "open again");
        t.expect_that(cut.route(), [](const auto& route) { return route.length == 7; }, "open again");
    });

    // To and fro over a long edge: what the moves add up to must not overflow.
    constexpr std::int64_t kLong = std::int64_t{1} << 60;
    t.with(RoutePlanner::make(graph(4, {{0, 1, kLong}, {1, 2, 5}, {2, 3, 1}}), 0, 3, [](Vertex a, Vertex b) {
                   return (a == 0) != (b == 0) ? kLong : std::int64_t{0};
               }), "make gives a value", [&](auto far) {
        bool right = true;
        for (std::int64_t i = 1; i < 40; ++i) {
            right = right && far.set_weight(1, i).has_value() && far.move_to(static_cast<Vertex>(i % 2)).has_value() &&
                    far.route()->length == (i % 2 == 0 ? kLong : 0) + i + 1;
        }
        t.expect(right, "forty long moves");
    });

    // A wall with a gap at the bottom.
    const std::vector<std::vector<std::uint8_t>> wall{{0, 0, 1, 0}, {0, 0, 1, 0}, {0, 0, 0, 0}};
    t.with(present(jump_point_search(wall, {0, 0}, {0, 3})), "jump_point_search gives a value", [&](const auto& around) {
        t.expect(around.length == 14 + 14 + 14 + 10 && around.cells.size() == 5, "around the wall");
    });
    const std::vector<std::vector<std::uint8_t>> shut{{0, 1, 0}, {0, 1, 0}};
    t.expect_that(jump_point_search(shut, {0, 0}, {0, 2}), [&](const auto& value) { return !value.has_value(); }, "no way");
    t.expect(refused(jump_point_search(shut, {0, 1}, {0, 2}), MathError::domain_error), "inside the wall");
}

}  // namespace

auto main() -> int {
    return TestSuite("graph_algorithms")
        .test("routes", routes)
        .test("schedules", schedules)
        .test("cycles", cycles)
        .test("cuts", cuts)
        .test("orders", orders)
        .test("trees", trees)
        .test("networks", networks)
        .test("communities", communities)
        .test("drawings", drawings)
        .test("vertex_sets", vertex_sets)
        .test("edge_walks", edge_walks)
        .test("families", families)
        .test("models", models)
        .test("moving", moving)
        .run();
}
