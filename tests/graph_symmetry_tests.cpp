// Tests for nimblecas.graph_symmetry. Numbers of graphs up to isomorphism from OEIS A000088 (graphs),
// A000273 (directed graphs) and A002724 (0-1 matrices up to the order of rows and columns); orders of
// groups from the standard theory: n! for K_n, 2^d d! for a cube, n! for the Kneser graph K(n, k), 1152 and
// 192 for the two strongly regular graphs with parameters (16, 6, 2, 2).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;
import nimblecas.permutation_group;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_symmetry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
// Whether there is a value and it has the property.
template <class T, class F>
auto holds(const Result<T>& result, F property) -> bool { return result.transform(property).value_or(false); }
auto order(const Graph& g, const SymmetryOptions& options = {}) -> Result<std::string> {
    return automorphisms(g, options).transform([](const Symmetries& s) { return s.order.to_string(); });
}
using Map = std::vector<Vertex>;
// An answer was found, and it is no or yes.
auto are_different(const Result<std::optional<Map>>& answer) -> bool {
    return holds(answer, [](const std::optional<Map>& map) { return !map.has_value(); });
}
auto are_alike(const Result<std::optional<Map>>& answer) -> bool {
    return holds(answer, [](const std::optional<Map>& map) { return map.has_value(); });
}
using EdgePairs = std::vector<std::pair<Vertex, Vertex>>;
// The edges of the canonical form.
auto canonical_pairs(const Result<Graph>& g, const SymmetryOptions& options = {}) -> Result<EdgePairs> {
    return g.and_then([&](const Graph& h) { return canonical_form(h, options); }).transform([](const CanonicalForm& form) {
        return form.graph.edges() | std::views::transform([](const Edge& e) { return std::pair{e.from, e.to}; }) | std::ranges::to<EdgePairs>();
    });
}
auto factorial(std::int64_t n) -> std::string {
    BigInt out = BigInt::from_i64(1);
    for (std::int64_t i = 2; i <= n; ++i) {
        out = out.multiply(BigInt::from_i64(i));
    }
    return out.to_string();
}

// The edges to a new last vertex, in every way, from each graph with one vertex less.
auto grow(const std::set<EdgePairs>& smaller, std::size_t n, Directedness d) -> std::set<EdgePairs> {
    std::set<EdgePairs> out;
    const std::size_t old = n - 1;
    const std::size_t slots = d == Directedness::directed ? 2 * old : old;
    for (const auto& pairs : smaller) {
        for (std::size_t mask = 0; mask < std::size_t{1} << slots; ++mask) {
            std::vector<Edge> edges;
            for (const auto& [u, v] : pairs) {
                edges.push_back({u, v});
            }
            for (std::size_t i = 0; i < slots; ++i) {
                if ((mask >> i & 1U) != 0) {
                    edges.push_back(i < old ? Edge{i, old} : Edge{old, i - old});
                }
            }
            // A form that is missing is one graph less in the count.
            std::ignore = canonical_pairs(Graph::make(n, std::move(edges), d)).transform([&](EdgePairs form) { return out.insert(std::move(form)).second; });
        }
    }
    return out;
}

auto numbers(TestContext& t) -> void {
    std::set<EdgePairs> graphs{{}};
    for (const auto& [n, count] : {std::pair{2, 2}, {3, 4}, {4, 11}, {5, 34}, {6, 156}, {7, 1044}}) {
        graphs = grow(graphs, static_cast<std::size_t>(n), Directedness::undirected);
        t.expect(std::cmp_equal(graphs.size(), count), std::format("{} graphs with {} vertices", graphs.size(), n));
    }
    std::set<EdgePairs> digraphs{{}};
    for (const auto& [n, count] : {std::pair{2, 3}, {3, 16}, {4, 218}}) {
        digraphs = grow(digraphs, static_cast<std::size_t>(n), Directedness::directed);
        t.expect(std::cmp_equal(digraphs.size(), count), std::format("{} directed graphs with {} vertices", digraphs.size(), n));
    }
    // 4 x 4 matrices of 0 and 1: rows and columns are vertices of two colours.
    std::set<EdgePairs> matrices;
    for (std::size_t mask = 0; mask < 65536; ++mask) {
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < 16; ++i) {
            if ((mask >> i & 1U) != 0) {
                edges.push_back({i / 4, 4 + i % 4});
            }
        }
        std::ignore = canonical_pairs(graph(8, std::move(edges)), {.colours = {0, 0, 0, 0, 1, 1, 1, 1}}).transform([&](EdgePairs form) { return matrices.insert(std::move(form)).second; });
    }
    t.expect(matrices.size() == 317, std::format("{} matrices", matrices.size()));
}

auto groups(TestContext& t) -> void {
    t.expect(order(built(complete_graph(40))) == factorial(40) && order(graph(3000, {})) == factorial(3000), "everything can be exchanged");
    t.expect(order(built(petersen_graph())) == "120" && order(built(hypercube_graph(6))) == "46080" && order(built(kneser_graph(7, 3))) == "5040", "Petersen, a cube, Kneser");
    t.expect(order(built(cycle_graph(500))) == "1000" && order(built(grid_graph(30, 30))) == "8" && order(built(grid_graph(5, 6))) == "4" && order(built(path_graph(2))) == "2", "cycles and grids");
    const Graph k4 = built(complete_graph(4));
    const Graph rook = built(graph_product(k4, k4, GraphProduct::cartesian));
    // Z4 x Z4 with the steps (1, 0), (0, 1), (1, 1) and their inverses.
    std::vector<Edge> edges;
    for (std::size_t v = 0; v < 16; ++v) {
        const std::size_t a = v / 4;
        const std::size_t b = v % 4;
        for (const auto& [x, y] : {std::pair{1, 0}, {0, 1}, {1, 1}}) {
            edges.push_back({v, (a + static_cast<std::size_t>(x)) % 4 * 4 + (b + static_cast<std::size_t>(y)) % 4});
        }
    }
    const Graph shrikhande = graph(16, edges);
    t.expect(order(rook) == "1152" && order(shrikhande) == "192" && are_different(isomorphism(rook, shrikhande)), "two graphs with the same parameters");
    t.expect(order(Graph{}) == "1" && order(graph(1, {{0, 0}})) == "1", "almost nothing");
    // Directed: a cycle can be turned but not reflected.
    std::vector<Edge> round;
    for (std::size_t v = 0; v < 12; ++v) {
        round.push_back({v, (v + 1) % 12});
    }
    t.expect(order(arrows(12, round)) == "12", "a directed cycle");
    const Graph weighted = graph(4, {{0, 1, 5}, {1, 2, 7}, {2, 3, 5}, {3, 0, 7}});
    t.expect(order(weighted) == "8" && order(weighted, {.weights = true}) == "4" && order(weighted, {.weights = false, .colours = {1, 0, 0, 0}}) == "2", "with weights or colours");
    t.expect(order(graph(3, {{0, 1}, {0, 1}, {1, 2}})) == "1" && order(graph(2, {{0, 1}, {1, 1}})) == "1", "parallel edges and loops");
    t.expect_that(automorphisms(graph(5, {{0, 3}, {3, 4}})), [](const Symmetries& s) { return s.orbit == Map{0, 1, 1, 3, 0} && s.generators.size() == 2 && s.order == BigInt::from_i64(4); }, "orbits");
    t.expect_that(automorphism_group(built(petersen_graph())), [](const permgroup::Group& group) { return group.order() == BigInt::from_i64(120) && group.is_transitive() && group.is_simple() == false && group.derived_subgroup().order() == BigInt::from_i64(60); }, "S5 on the Petersen graph");
    t.expect_that(automorphism_group(built(cycle_graph(128))), [](const permgroup::Group& group) { return group.order() == BigInt::from_i64(256); }, "the most points");
    // A group has no comparison, so only its order is asked for.
    t.expect_error(automorphism_group(built(cycle_graph(129))).transform([](const permgroup::Group& group) { return group.order(); }), MathError::overflow, "too many points");
    t.expect_error(automorphisms(graph(3, {}), {.colours = {1}}), MathError::domain_error, "colours for some vertices");
    t.expect_error(canonical_form(graph(5000, {})), MathError::not_implemented, "too many vertices");
    t.expect_error(canonical_form(built(petersen_graph()), {.node_budget = 2}), MathError::not_converged, "a small budget");
}

// The triangular graph T(8) and the three graphs of Chang have the parameters (28, 12, 6, 4); these come from T(8) by switching with
// respect to four edges, a cycle of eight, or cycles of three and five of K8. Orders from A. E. Brouwer's page "Chang graphs".
auto chang(TestContext& t) -> void {
    const Graph k8 = built(complete_graph(8));
    const Graph triangular = built(line_graph(k8));
    const auto switched = [&](const auto& chosen) {
        std::vector<Vertex> some;
        for (EdgeId id = 0; id < k8.edge_count(); ++id) {
            if (chosen(k8.edges()[id].from, k8.edges()[id].to - k8.edges()[id].from)) {
                some.push_back(id);
            }
        }
        return built(graph_operations::switched_graph(triangular, some));
    };
    const Graph pairs = switched([](Vertex u, std::size_t step) { return step == 1 && u % 2 == 0; });
    const Graph ring = switched([](Vertex, std::size_t step) { return step == 1 || step == 7; });
    const Graph rings = switched([](Vertex u, std::size_t step) { return u + step < 3 || (u >= 3 && (step == 1 || step == 4)); });
    t.expect(order(triangular) == "40320" && order(pairs) == "384" && order(ring) == "96" && order(rings) == "360", "orders");
    t.expect(are_different(isomorphism(triangular, pairs)) && are_different(isomorphism(pairs, ring)) && are_different(isomorphism(ring, rings)), "four different graphs");
    const Graph k4 = built(complete_graph(4));
    const Graph rook = built(graph_product(k4, k4, GraphProduct::cartesian));
    t.expect(order(built(graph_operations::switched_graph(rook, std::vector<Vertex>{0, 5, 10, 15}))) == "192", "the rook's graph switched along a diagonal is Shrikhande's");
}

auto maps(TestContext& t) -> void {
    const Graph k5 = built(complete_graph(5));
    const Graph other = built(line_graph(k5).and_then(complement_graph));
    const Graph petersen = built(petersen_graph());
    const auto keeps_edges = [&](const Map& map) {
        const auto joined = [&](Vertex u, Vertex v) { return std::ranges::any_of(other.edges(), [&](const Edge& f) { return std::minmax(f.from, f.to) == std::minmax(u, v); }); };
        return std::ranges::all_of(petersen.edges(), [&](const Edge& e) { return joined(map[e.from], map[e.to]); });
    };
    t.expect_that(isomorphism(petersen, other), [&](const std::optional<Map>& map) { return map.transform(keeps_edges).value_or(false); }, "Petersen twice");
    const Graph g = graph(2, {{0, 1, 3}});
    const Graph h = graph(2, {{0, 1, 4}});
    t.expect(are_alike(isomorphism(g, h)) && are_different(isomorphism(g, h, {.weights = true})), "weights");
    t.expect_that(isomorphism(g, g, {.colours = {1, 2}}, std::vector<std::size_t>{2, 1}), [](const std::optional<Map>& map) { return map == Map{1, 0}; }, "colours");
    t.expect(isomorphism(g, h, {.colours = {1, 2}}) == kDomain && isomorphism(g, arrows(2, {{0, 1}})) == kDomain, "refused");
    t.expect_that(canonical_form(graph(3, {{2, 0, 7}}), {.weights = true}), [](const CanonicalForm& form) { return form.graph.edges().front().weight == 7; }, "weights stay");
}

auto transitive(TestContext& t) -> void {
    t.expect(transitivity(built(petersen_graph())) == Transitivity{true, true, true, true}, "Petersen");
    t.expect(transitivity(built(path_graph(3))) == Transitivity{false, true, false, false}, "a path of three");
    // A prism has edges of two kinds.
    const Graph prism = built(graph_product(built(cycle_graph(3)), built(complete_graph(2)), GraphProduct::cartesian));
    t.expect(transitivity(prism) == Transitivity{true, false, false, false}, "a prism");
    t.expect(edge_orbits(graph(4, {{0, 1}, {1, 2}, {2, 3}, {1, 2}})) == std::vector<EdgeId>{0, 1, 0, 1}, "edges");
    // K(2, 3) is edge-transitive only.
    t.expect(transitivity(graph(5, {{0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}})) == Transitivity{false, true, false, false}, "K2,3");
    // Holt's graph: every vertex and every edge, but no edge can be turned around.
    std::vector<Edge> edges;
    for (std::size_t x = 0; x < 9; ++x) {
        for (std::size_t y = 0; y < 3; ++y) {
            edges.push_back({x * 3 + y, (4 * x + 1) % 9 * 3 + (y + 2) % 3});
            edges.push_back({x * 3 + y, (4 * x + 8) % 9 * 3 + (y + 2) % 3});
        }
    }
    const Graph holt = graph(27, edges);
    t.expect(transitivity(holt) == Transitivity{true, true, false, false} && order(holt) == "54", "Holt's graph");
}

auto cayley(TestContext& t) -> void {
    using permgroup::Group;
    using permgroup::Permutation;
    const auto moved = [](std::vector<permgroup::Point> images) { return Permutation::make(std::move(images)).value_or(Permutation{}); };
    // Neighbouring transpositions of four points: the edges of the permutohedron.
    const std::vector swaps{moved({1, 0, 2, 3}), moved({0, 2, 1, 3}), moved({0, 1, 3, 2})};
    const auto permutohedron = permgroup::symmetric_group(4).and_then([&](const Group& s4) { return cayley_graph(s4, swaps); });
    t.expect_that(permutohedron, [](const Graph& g) { return g.vertex_count() == 24 && g.edge_count() == 36 && !g.is_directed() && order(g) == "48"; }, "the truncated octahedron");
    t.expect_that(permutohedron.and_then(planarity), [](const Planarity& p) { return p.planar; }, "it is planar");
    t.with(permgroup::cyclic_group(5), "the cyclic group", [&](const Group& c5) {
        const Permutation turn = c5.generators().front();
        t.expect_that(cayley_graph(c5, std::vector{turn}), [](const Graph& g) { return g.is_directed() && g.edge_count() == 5; }, "a directed cycle");
        t.expect(are_alike(cayley_graph(c5, std::vector{turn, turn.inverse()}).and_then([](const Graph& g) { return isomorphism(g, built(cycle_graph(5))); })), "a cycle");
        t.expect(cayley_graph(c5, std::vector{turn.power(5)}) == kDomain && cayley_graph(c5, std::vector{turn, turn}) == kDomain && cayley_graph(c5, std::vector{moved({1, 0, 2, 3, 4})}) == kDomain, "refused");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_symmetry")
        .test("numbers", numbers)
        .test("groups", groups)
        .test("Chang", chang)
        .test("maps", maps)
        .test("transitive", transitive)
        .test("cayley", cayley)
        .run();
}
