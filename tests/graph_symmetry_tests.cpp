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

auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges)).value(); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges), Directedness::directed).value(); }
auto order(const Graph& g, const SymmetryOptions& options = {}) -> std::string { return automorphisms(g, options)->order.to_string(); }
auto factorial(std::int64_t n) -> std::string {
    BigInt out = BigInt::from_i64(1);
    for (std::int64_t i = 2; i <= n; ++i) {
        out = out.multiply(BigInt::from_i64(i));
    }
    return out.to_string();
}

// The edges to a new last vertex, in every way, from each graph with one vertex less.
auto grow(const std::set<std::vector<std::pair<Vertex, Vertex>>>& smaller, std::size_t n, Directedness d) -> std::set<std::vector<std::pair<Vertex, Vertex>>> {
    std::set<std::vector<std::pair<Vertex, Vertex>>> out;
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
            const auto form = canonical_form(Graph::make(n, std::move(edges), d).value()).value();
            out.insert(form.graph.edges() | std::views::transform([](const Edge& e) { return std::pair{e.from, e.to}; }) | std::ranges::to<std::vector>());
        }
    }
    return out;
}

auto numbers(TestContext& t) -> void {
    std::set<std::vector<std::pair<Vertex, Vertex>>> graphs{{}};
    for (const auto& [n, count] : {std::pair{2, 2}, {3, 4}, {4, 11}, {5, 34}, {6, 156}, {7, 1044}}) {
        graphs = grow(graphs, static_cast<std::size_t>(n), Directedness::undirected);
        t.expect(std::cmp_equal(graphs.size(), count), std::format("{} graphs with {} vertices", graphs.size(), n));
    }
    std::set<std::vector<std::pair<Vertex, Vertex>>> digraphs{{}};
    for (const auto& [n, count] : {std::pair{2, 3}, {3, 16}, {4, 218}}) {
        digraphs = grow(digraphs, static_cast<std::size_t>(n), Directedness::directed);
        t.expect(std::cmp_equal(digraphs.size(), count), std::format("{} directed graphs with {} vertices", digraphs.size(), n));
    }
    // 4 x 4 matrices of 0 and 1: rows and columns are vertices of two colours.
    std::set<std::vector<std::pair<Vertex, Vertex>>> matrices;
    for (std::size_t mask = 0; mask < 65536; ++mask) {
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < 16; ++i) {
            if ((mask >> i & 1U) != 0) {
                edges.push_back({i / 4, 4 + i % 4});
            }
        }
        const auto form = canonical_form(graph(8, std::move(edges)), {.colours = {0, 0, 0, 0, 1, 1, 1, 1}}).value();
        matrices.insert(form.graph.edges() | std::views::transform([](const Edge& e) { return std::pair{e.from, e.to}; }) | std::ranges::to<std::vector>());
    }
    t.expect(matrices.size() == 317, std::format("{} matrices", matrices.size()));
}

auto groups(TestContext& t) -> void {
    t.expect(order(complete_graph(40).value()) == factorial(40) && order(graph(3000, {})) == factorial(3000), "everything can be exchanged");
    t.expect(order(petersen_graph().value()) == "120" && order(hypercube_graph(6).value()) == "46080" && order(kneser_graph(7, 3).value()) == "5040", "Petersen, a cube, Kneser");
    t.expect(order(cycle_graph(500).value()) == "1000" && order(grid_graph(30, 30).value()) == "8" && order(grid_graph(5, 6).value()) == "4" && order(path_graph(2).value()) == "2", "cycles and grids");
    const Graph k4 = complete_graph(4).value();
    const Graph rook = graph_product(k4, k4, GraphProduct::cartesian).value();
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
    t.expect(order(rook) == "1152" && order(shrikhande) == "192" && isomorphism(rook, shrikhande).value() == std::nullopt, "two graphs with the same parameters");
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
    const auto s = automorphisms(graph(5, {{0, 3}, {3, 4}})).value();
    t.expect(s.orbit == std::vector<Vertex>{0, 1, 1, 3, 0} && s.generators.size() == 2 && s.order == BigInt::from_i64(4), "orbits");
    const auto group = automorphism_group(petersen_graph().value()).value();
    t.expect(group.order() == BigInt::from_i64(120) && group.is_transitive() && group.is_simple() == false && group.derived_subgroup().order() == BigInt::from_i64(60), "S5 on the Petersen graph");
    t.expect(automorphism_group(cycle_graph(129).value()).error_or(MathError::domain_error) == MathError::overflow, "too many points");
    t.expect(!automorphisms(graph(3, {}), {.colours = {1}}) && !canonical_form(graph(5000, {})) && canonical_form(petersen_graph().value(), {.node_budget = 2}) == std::unexpected(MathError::not_converged), "refused");
}

auto maps(TestContext& t) -> void {
    const Graph k5 = complete_graph(5).value();
    const Graph other = line_graph(k5).and_then(complement_graph).value();
    const Graph petersen = petersen_graph().value();
    const auto map = isomorphism(petersen, other).value().value();
    t.expect(std::ranges::all_of(petersen.edges(), [&](const Edge& e) { return std::ranges::any_of(other.edges(), [&](const Edge& f) { return (f.from == map[e.from] && f.to == map[e.to]) || (f.to == map[e.from] && f.from == map[e.to]); }); }), "Petersen twice");
    const Graph g = graph(2, {{0, 1, 3}});
    const Graph h = graph(2, {{0, 1, 4}});
    using Map = std::optional<std::vector<Vertex>>;
    t.expect(isomorphism(g, h).value().has_value() && isomorphism(g, h, {.weights = true}).value() == Map{} && isomorphism(g, g, {.colours = {1, 2}}, std::vector<std::size_t>{2, 1}).value() == Map{{1, 0}}, "weights and colours");
    t.expect(isomorphism(g, h, {.colours = {1, 2}}) == kDomain && isomorphism(g, arrows(2, {{0, 1}})) == kDomain, "refused");
    t.expect(canonical_form(graph(3, {{2, 0, 7}}), {.weights = true})->graph.edges().front().weight == 7, "weights stay");
}

auto transitive(TestContext& t) -> void {
    t.expect(transitivity(petersen_graph().value()) == Transitivity{true, true, true, true}, "Petersen");
    t.expect(transitivity(path_graph(3).value()) == Transitivity{false, true, false, false}, "a path of three");
    // A prism has edges of two kinds.
    const Graph prism = graph_product(cycle_graph(3).value(), complete_graph(2).value(), GraphProduct::cartesian).value();
    t.expect(transitivity(prism) == Transitivity{true, false, false, false}, "a prism");
    const auto orbits = edge_orbits(graph(4, {{0, 1}, {1, 2}, {2, 3}, {1, 2}})).value();
    t.expect(orbits == std::vector<EdgeId>{0, 1, 0, 1}, "edges");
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
    const auto s4 = permgroup::symmetric_group(4).value();
    const auto swap = [](std::vector<permgroup::Point> images) { return permgroup::Permutation::make(std::move(images)).value(); };
    // Neighbouring transpositions of four points: the edges of the permutohedron.
    const auto permutohedron = cayley_graph(s4, std::vector{swap({1, 0, 2, 3}), swap({0, 2, 1, 3}), swap({0, 1, 3, 2})}).value();
    t.expect(permutohedron.vertex_count() == 24 && permutohedron.edge_count() == 36 && !permutohedron.is_directed() && order(permutohedron) == "48" && planarity(permutohedron)->planar, "the truncated octahedron");
    const auto c5 = permgroup::cyclic_group(5).value();
    const auto turn = c5.generators().front();
    t.expect(cayley_graph(c5, std::vector{turn})->is_directed() && isomorphism(cayley_graph(c5, std::vector{turn, turn.inverse()}).value(), cycle_graph(5).value()).value().has_value(), "a cycle");
    t.expect(cayley_graph(c5, std::vector{turn.power(5)}) == kDomain && cayley_graph(c5, std::vector{turn, turn}) == kDomain && cayley_graph(c5, std::vector{swap({1, 0, 2, 3, 4})}) == kDomain, "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_symmetry")
        .test("numbers", numbers)
        .test("groups", groups)
        .test("maps", maps)
        .test("transitive", transitive)
        .test("cayley", cayley)
        .run();
}
