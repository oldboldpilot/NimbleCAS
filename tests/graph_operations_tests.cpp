// Tests for nimblecas.graph_operations. The complement of the line graph of K5 is Petersen's graph; the
// Mycielskian of the 5-cycle is Groetzsch's graph, with 11 vertices, 20 edges, no triangle and
// chromatic number 4; the total graph of K_n is the line graph of K_(n+1) (Behzad); a wheel is a cycle
// joined with a vertex. Smaller cases are written out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_operations;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);
constexpr auto kMost = std::numeric_limits<std::int64_t>::max();

using Vertices = std::vector<Vertex>;

auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges)).value(); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges), Directedness::directed).value(); }
auto alike(const Graph& g, const Graph& h) -> bool { return find_isomorphism(g, h).value().has_value(); }

auto parts(TestContext& t) -> void {
    const Graph g = graph(4, {{0, 1, 5}, {1, 2}, {2, 2}, {2, 3}, {1, 2, 7}});
    t.expect(induced_subgraph(g, Vertices{2, 1}) == GraphPart{.graph = graph(2, {{1, 0}, {0, 0}, {1, 0, 7}}), .vertices = {2, 1}, .edges = {1, 2, 4}}, "between two vertices");
    t.expect(edge_subgraph(g, std::vector<EdgeId>{3, 0}) == GraphPart{.graph = graph(4, {{2, 3}, {0, 1, 5}}), .vertices = {0, 1, 2, 3}, .edges = {3, 0}}, "two edges");
    t.expect(without_vertices(g, Vertices{2})->graph == graph(3, {{0, 1, 5}}) && without_edges(g, std::vector<EdgeId>{0, 1, 2, 4})->graph == graph(4, {{2, 3}}), "less");
    t.expect(neighbourhood_graph(g, 0)->vertices == Vertices{0, 1} && neighbourhood_graph(g, 0, 2)->edges.size() == 4 && neighbourhood_graph(g, 3, 0)->vertices == Vertices{3}, "around a vertex");
    t.expect(neighbourhood_graph(arrows(3, {{0, 1}, {2, 0}}), 0, 9)->vertices == Vertices{0, 1}, "along the directions");
    t.expect(extended_graph(g, 1, std::vector<Edge>{{4, 0}})->edges().back() == Edge{4, 0} && extended_graph(g, 1, std::vector<Edge>{{5, 0}}) == kDomain, "more");
    t.expect(induced_subgraph(g, Vertices{1, 1}) == kDomain && induced_subgraph(g, Vertices{4}) == kDomain && edge_subgraph(g, std::vector<EdgeId>{5}) == kDomain && neighbourhood_graph(g, 4) == kDomain, "refused");
}

auto forms(TestContext& t) -> void {
    const Graph g = arrows(3, {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}, {2, 2}});
    t.expect(renamed_graph(g, Vertices{2, 0, 1}) == arrows(3, {{2, 0, 2}, {0, 2, 3}, {2, 0, 4}, {1, 1}}) && renamed_graph(g, Vertices{2, 0, 0}) == kDomain, "names");
    t.expect(reversed_graph(g) == arrows(3, {{1, 0, 2}, {0, 1, 3}, {1, 0, 4}, {2, 2}}) && undirected_graph(g) == graph(3, {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}, {2, 2}}), "directions");
    t.expect(directed_graph(graph(2, {{0, 1, 5}, {1, 1}})) == arrows(2, {{0, 1, 5}, {1, 0, 5}, {1, 1}}), "both ways");
    t.expect(simple_graph(g) == arrows(3, {{0, 1, 2}, {1, 0, 3}}) && simple_graph(undirected_graph(g).value(), MergedWeight::sum) == graph(3, {{0, 1, 9}}) && simple_graph(undirected_graph(g).value(), MergedWeight::greatest) == graph(3, {{0, 1, 4}}) && simple_graph(undirected_graph(g).value(), MergedWeight::least) == graph(3, {{0, 1, 2}}), "one edge for several");
    t.expect(simple_graph(graph(2, {{0, 1, kMost}, {0, 1, 1}}), MergedWeight::sum) == std::unexpected(MathError::overflow), "too much weight");
    t.expect(oriented_graph(cycle_graph(3).value(), Vertices{2, 0, 1}) == arrows(3, {{0, 1}, {2, 1}, {2, 0}}) && oriented_graph(graph(1, {{0, 0}}), Vertices{0}) == kDomain, "along an order");
}

auto unions(TestContext& t) -> void {
    const Graph g = graph(3, {{0, 1, 5}, {1, 2}});
    const Graph h = graph(4, {{2, 1, 7}, {2, 3}});
    t.expect(graph_union(g, h) == graph(4, {{0, 1, 5}, {1, 2}, {2, 3}}) && graph_intersection(h, g) == graph(3, {{1, 2, 7}}) && graph_difference(h, g) == graph(4, {{2, 3}}) && graph_symmetric_difference(g, h) == graph(4, {{0, 1, 5}, {2, 3}}), "sets of edges");
    t.expect(disjoint_union(std::vector<Graph>{g, h, g})->vertex_count() == 10 && disjoint_union(std::vector<Graph>{g, h})->edges()[2] == Edge{5, 4, 7} && disjoint_union({}) == Graph{}, "side by side");
    t.expect(alike(graph_join(cycle_graph(4).value(), graph(1, {})).value(), graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 0}, {4, 1}, {4, 2}, {4, 3}})), "a wheel");
    t.expect(graph_join(arrows(1, {}), arrows(1, {})) == arrows(2, {{0, 1}, {1, 0}}), "both ways");
    t.expect(graph_union(g, arrows(3, {})) == kDomain && graph_join(graph(2000, {}), graph(2000, {})) == kLarge, "refused");
    // A path of two vertices, each with a triangle on it: 2 + 6 vertices, 1 + 6 + 6 edges.
    const auto corona = corona_product(path_graph(2).value(), cycle_graph(3).value()).value();
    t.expect(corona.vertex_count() == 8 && corona.edge_count() == 13, "corona");
    t.expect(rooted_product(path_graph(2).value(), path_graph(3).value(), 0) == graph(6, {{0, 3}, {0, 1}, {1, 2}, {3, 4}, {4, 5}}) && rooted_product(g, h, 4) == kDomain, "rooted");
}

auto contraction(TestContext& t) -> void {
    const Graph g = graph(4, {{0, 1, 3}, {1, 2}, {2, 0}, {2, 3}, {0, 1, 4}});
    t.expect(contracted_graph(g, std::vector<EdgeId>{0}) == Contraction{.graph = graph(3, {{0, 1}, {1, 0}, {1, 2}, {0, 0, 4}}), .image = {0, 0, 1, 2}, .edges = {1, 2, 3, 4}}, "one edge");
    t.expect(quotient_graph(g, std::vector<std::size_t>{7, 7, 5, 7}) == Contraction{.graph = graph(2, {{0, 1}, {1, 0}, {1, 0}}), .image = {0, 0, 1, 0}, .edges = {1, 2, 3}}, "two parts");
    t.expect(quotient_graph(g, std::vector<std::size_t>{1}) == kDomain, "refused");
    t.expect(subdivided_graph(graph(2, {{0, 1, 5}, {1, 1}}), std::vector<std::size_t>{2, 0}) == graph(4, {{0, 2, 5}, {2, 3, 5}, {3, 1, 5}, {1, 1}}) && subdivided_graph(g, kMost) == kLarge && subdivided_graph(g, std::vector<std::size_t>{1}) == kDomain, "subdivided");
}

auto derived(TestContext& t) -> void {
    const Graph k5 = complete_graph(5).value();
    t.expect(alike(line_graph(k5).and_then(complement_graph).value(), petersen_graph().value()), "Petersen");
    t.expect(alike(graph_power(petersen_graph().value(), 2).value(), complete_graph(10).value()) && graph_power(path_graph(4).value(), 2) == graph(4, {{0, 1}, {0, 2}, {1, 2}, {1, 3}, {2, 3}}) && graph_power(k5, 0) == kDomain, "powers");
    const auto groetzsch = mycielskian(cycle_graph(5).value()).value();
    t.expect(groetzsch.vertex_count() == 11 && groetzsch.edge_count() == 20 && maximum_clique(groetzsch)->vertices.size() == 2 && optimal_colouring(groetzsch)->chromatic_number() == std::size_t{4}, "Groetzsch's graph");
    t.expect(alike(mycielskian(complete_graph(2).value(), 3).value(), cycle_graph(9).value()), "layers over an edge are an odd cycle");
    for (std::size_t n = 2; n < 6; ++n) {
        t.expect(alike(total_graph(complete_graph(n).value()).value(), line_graph(complete_graph(n + 1).value()).value()), std::format("the total graph of K{}", n));
    }
    t.expect(total_graph(graph(2, {{0, 1}, {0, 1}})) == kDomain, "parallel edges");
    t.expect(clique_graph(graph(5, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}})) == path_graph(3), "a triangle and two edges");
    t.expect(intersection_graph(std::vector<std::vector<std::size_t>>{{1, 2}, {2, 3}, {3, 4}, {9}}) == graph(4, {{0, 1}, {1, 2}}), "sets");
    t.expect(relation_graph(6, [](Vertex u, Vertex v) { return (v + 1) % (u + 1) == 0; }) == graph(6, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 3}, {1, 5}, {2, 5}}) && relation_graph(3, {}) == kDomain && relation_graph(5000, [](Vertex, Vertex) { return false; }) == kLarge, "divisors");
    // Switching one vertex of the 5-cycle: it leaves its neighbours for the other two.
    t.expect(switched_graph(cycle_graph(5).value(), Vertices{0}) == graph(5, {{0, 2}, {0, 3}, {1, 2}, {2, 3}, {3, 4}}), "switched");
    t.expect(locally_complemented_graph(graph(4, {{0, 1}, {0, 2}, {0, 3}}), 0) == complete_graph(4), "a star becomes complete");
    // Two paths of three vertices have an isomorphism of all: a clique of 3 in the modular product. The
    // disjunctive one has 2 * 9 + 9 * 2 - 2 * 2 * 2 edges.
    const Graph p3 = path_graph(3).value();
    t.expect(maximum_clique(further_product(p3, p3, FurtherProduct::modular).value())->vertices.size() == 3 && further_product(p3, p3, FurtherProduct::disjunctive)->edge_count() == 28, "products");
}

auto matrices(TestContext& t) -> void {
    const Graph g = graph(3, {{0, 1, 2}, {1, 0, 3}, {2, 2, 4}, {1, 2}});
    const Graph d = arrows(3, {{0, 1, 2}, {1, 0, 3}, {2, 2, 4}, {1, 2}});
    t.expect(adjacency_matrix(g) == IntegerRows{{0, 2, 0}, {2, 0, 1}, {0, 1, 1}} && adjacency_matrix(g, EdgeValue::weight) == IntegerRows{{0, 5, 0}, {5, 0, 1}, {0, 1, 4}} && adjacency_matrix(d, EdgeValue::weight) == IntegerRows{{0, 2, 0}, {3, 0, 1}, {0, 0, 4}}, "adjacency");
    t.expect(laplacian_matrix(g) == IntegerRows{{2, -2, 0}, {-2, 3, -1}, {0, -1, 1}} && laplacian_matrix(d, EdgeValue::weight) == IntegerRows{{2, -2, 0}, {-3, 4, -1}, {0, 0, 0}} && laplacian_matrix(g, EdgeValue::count, true) == IntegerRows{{2, 2, 0}, {2, 3, 1}, {0, 1, 1}}, "Laplace");
    t.expect(incidence_matrix(g) == IntegerRows{{1, 1, 0, 0}, {1, 1, 0, 1}, {0, 0, 2, 1}} && incidence_matrix(d) == IntegerRows{{-1, 1, 0, 0}, {1, -1, 0, -1}, {0, 0, 0, 1}}, "incidence");
    t.expect(graph_from_adjacency(IntegerRows{{0, 5}, {5, 2}}) == graph(2, {{0, 1, 5}, {1, 1, 2}}) && graph_from_adjacency(IntegerRows{{0, 5}, {4, 2}}) == kDomain && graph_from_adjacency(IntegerRows{{0, 5}, {4, 2}}, Directedness::directed) == arrows(2, {{0, 1, 5}, {1, 0, 4}, {1, 1, 2}}) && graph_from_adjacency(IntegerRows{{0, 5}, {4}}) == kDomain, "back");
    t.expect(adjacency_matrix(graph(2, {{0, 1, kMost}, {0, 1}}), EdgeValue::weight) == std::unexpected(MathError::overflow) && adjacency_matrix(graph(5000, {})) == kLarge && laplacian_matrix(graph(2, {{0, 1, std::numeric_limits<std::int64_t>::min()}}), EdgeValue::weight) == std::unexpected(MathError::overflow), "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_operations")
        .test("parts", parts)
        .test("forms", forms)
        .test("unions", unions)
        .test("contraction", contraction)
        .test("derived", derived)
        .test("matrices", matrices)
        .run();
}
