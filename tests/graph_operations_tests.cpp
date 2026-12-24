// Tests for nimblecas.graph_operations. The complement of the line graph of K5 is Petersen's graph; the
// Mycielskian of the 5-cycle is Groetzsch's graph, with 11 vertices, 20 edges, no triangle and
// chromatic number 4; the total graph of K_n is the line graph of K_(n+1) (Behzad); a wheel is a cycle
// joined with a vertex. Smaller cases are written out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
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

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto arrows(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges), Directedness::directed)); }
// Whether there is a value and it has the property.
template <class T, class F>
auto holds(const Result<T>& result, F property) -> bool { return result.transform(property).value_or(false); }
auto alike(const Result<Graph>& g, const Result<Graph>& h) -> bool {
    return zip_results(g, h).and_then(unpacked([](const Graph& a, const Graph& b) { return find_isomorphism(a, b); })).transform([](const auto& map) { return map.has_value(); }).value_or(false);
}
auto sized(const Result<Graph>& g, std::size_t vertices, std::size_t edges) -> bool {
    return holds(g, [&](const Graph& h) { return h.vertex_count() == vertices && h.edge_count() == edges; });
}
auto graph_in(const Result<GraphPart>& part) -> Result<Graph> { return part.transform([](const GraphPart& p) { return p.graph; }); }
auto vertices_in(const Result<GraphPart>& part) -> Result<Vertices> { return part.transform([](const GraphPart& p) { return p.vertices; }); }

auto parts(TestContext& t) -> void {
    const Graph g = graph(4, {{0, 1, 5}, {1, 2}, {2, 2}, {2, 3}, {1, 2, 7}});
    t.expect(induced_subgraph(g, Vertices{2, 1}) == GraphPart{.graph = graph(2, {{1, 0}, {0, 0}, {1, 0, 7}}), .vertices = {2, 1}, .edges = {1, 2, 4}}, "between two vertices");
    t.expect(edge_subgraph(g, std::vector<EdgeId>{3, 0}) == GraphPart{.graph = graph(4, {{2, 3}, {0, 1, 5}}), .vertices = {0, 1, 2, 3}, .edges = {3, 0}}, "two edges");
    t.expect(graph_in(without_vertices(g, Vertices{2})) == graph(3, {{0, 1, 5}}) && graph_in(without_edges(g, std::vector<EdgeId>{0, 1, 2, 4})) == graph(4, {{2, 3}}), "less");
    t.expect(vertices_in(neighbourhood_graph(g, 0)) == Vertices{0, 1} && holds(neighbourhood_graph(g, 0, 2), [](const GraphPart& p) { return p.edges.size() == 4; }) && vertices_in(neighbourhood_graph(g, 3, 0)) == Vertices{3}, "around a vertex");
    t.expect(vertices_in(neighbourhood_graph(arrows(3, {{0, 1}, {2, 0}}), 0, 9)) == Vertices{0, 1}, "along the directions");
    t.expect(holds(extended_graph(g, 1, std::vector<Edge>{{4, 0}}), [](const Graph& h) { return h.edges().back() == Edge{4, 0}; }) && extended_graph(g, 1, std::vector<Edge>{{5, 0}}) == kDomain, "more");
    t.expect(induced_subgraph(g, Vertices{1, 1}) == kDomain && induced_subgraph(g, Vertices{4}) == kDomain && edge_subgraph(g, std::vector<EdgeId>{5}) == kDomain && neighbourhood_graph(g, 4) == kDomain, "refused");
}

auto forms(TestContext& t) -> void {
    const Graph g = arrows(3, {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}, {2, 2}});
    t.expect(renamed_graph(g, Vertices{2, 0, 1}) == arrows(3, {{2, 0, 2}, {0, 2, 3}, {2, 0, 4}, {1, 1}}) && renamed_graph(g, Vertices{2, 0, 0}) == kDomain, "names");
    t.expect(reversed_graph(g) == arrows(3, {{1, 0, 2}, {0, 1, 3}, {1, 0, 4}, {2, 2}}) && undirected_graph(g) == graph(3, {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}, {2, 2}}), "directions");
    t.expect(directed_graph(graph(2, {{0, 1, 5}, {1, 1}})) == arrows(2, {{0, 1, 5}, {1, 0, 5}, {1, 1}}), "both ways");
    t.expect(simple_graph(g) == arrows(3, {{0, 1, 2}, {1, 0, 3}}) && simple_graph(built(undirected_graph(g)), MergedWeight::sum) == graph(3, {{0, 1, 9}}) && simple_graph(built(undirected_graph(g)), MergedWeight::greatest) == graph(3, {{0, 1, 4}}) && simple_graph(built(undirected_graph(g)), MergedWeight::least) == graph(3, {{0, 1, 2}}), "one edge for several");
    t.expect(simple_graph(graph(2, {{0, 1, kMost}, {0, 1, 1}}), MergedWeight::sum) == std::unexpected(MathError::overflow), "too much weight");
    t.expect(oriented_graph(built(cycle_graph(3)), Vertices{2, 0, 1}) == arrows(3, {{0, 1}, {2, 1}, {2, 0}}) && oriented_graph(graph(1, {{0, 0}}), Vertices{0}) == kDomain, "along an order");
}

auto unions(TestContext& t) -> void {
    const Graph g = graph(3, {{0, 1, 5}, {1, 2}});
    const Graph h = graph(4, {{2, 1, 7}, {2, 3}});
    t.expect(graph_union(g, h) == graph(4, {{0, 1, 5}, {1, 2}, {2, 3}}) && graph_intersection(h, g) == graph(3, {{1, 2, 7}}) && graph_difference(h, g) == graph(4, {{2, 3}}) && graph_symmetric_difference(g, h) == graph(4, {{0, 1, 5}, {2, 3}}), "sets of edges");
    t.expect(sized(disjoint_union(std::vector<Graph>{g, h, g}), 10, 6) && holds(disjoint_union(std::vector<Graph>{g, h}), [](const Graph& u) { return u.edges()[2] == Edge{5, 4, 7}; }) && disjoint_union({}) == Graph{}, "side by side");
    t.expect(alike(graph_join(built(cycle_graph(4)), graph(1, {})), graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 0}, {4, 1}, {4, 2}, {4, 3}})), "a wheel");
    t.expect(graph_join(arrows(1, {}), arrows(1, {})) == arrows(2, {{0, 1}, {1, 0}}), "both ways");
    t.expect(graph_union(g, arrows(3, {})) == kDomain && graph_join(graph(2000, {}), graph(2000, {})) == kLarge, "refused");
    // A path of two vertices, each with a triangle on it: 2 + 6 vertices, 1 + 6 + 6 edges.
    t.expect(sized(corona_product(built(path_graph(2)), built(cycle_graph(3))), 8, 13), "corona");
    t.expect(rooted_product(built(path_graph(2)), built(path_graph(3)), 0) == graph(6, {{0, 3}, {0, 1}, {1, 2}, {3, 4}, {4, 5}}) && rooted_product(g, h, 4) == kDomain, "rooted");
}

auto contraction(TestContext& t) -> void {
    const Graph g = graph(4, {{0, 1, 3}, {1, 2}, {2, 0}, {2, 3}, {0, 1, 4}});
    t.expect(contracted_graph(g, std::vector<EdgeId>{0}) == Contraction{.graph = graph(3, {{0, 1}, {1, 0}, {1, 2}, {0, 0, 4}}), .image = {0, 0, 1, 2}, .edges = {1, 2, 3, 4}}, "one edge");
    t.expect(quotient_graph(g, std::vector<std::size_t>{7, 7, 5, 7}) == Contraction{.graph = graph(2, {{0, 1}, {1, 0}, {1, 0}}), .image = {0, 0, 1, 0}, .edges = {1, 2, 3}}, "two parts");
    t.expect(quotient_graph(g, std::vector<std::size_t>{1}) == kDomain, "refused");
    t.expect(subdivided_graph(graph(2, {{0, 1, 5}, {1, 1}}), std::vector<std::size_t>{2, 0}) == graph(4, {{0, 2, 5}, {2, 3, 5}, {3, 1, 5}, {1, 1}}) && subdivided_graph(g, kMost) == kLarge && subdivided_graph(g, std::vector<std::size_t>{1}) == kDomain, "subdivided");
}

auto clique_size(const Graph& g) -> Result<std::size_t> {
    return maximum_clique(g).transform([](const Clique& c) { return c.vertices.size(); });
}

auto derived(TestContext& t) -> void {
    const Graph k5 = built(complete_graph(5));
    t.expect(alike(line_graph(k5).and_then(complement_graph), petersen_graph()), "Petersen");
    t.expect(alike(graph_power(built(petersen_graph()), 2), complete_graph(10)) && graph_power(built(path_graph(4)), 2) == graph(4, {{0, 1}, {0, 2}, {1, 2}, {1, 3}, {2, 3}}) && graph_power(k5, 0) == kDomain, "powers");
    const auto groetzsch = built(mycielskian(built(cycle_graph(5))));
    t.expect(sized(groetzsch, 11, 20) && clique_size(groetzsch) == 2 && holds(optimal_colouring(groetzsch), [](const Colouring& c) { return c.chromatic_number() == std::size_t{4}; }), "Groetzsch's graph");
    t.expect(alike(mycielskian(built(complete_graph(2)), 3), cycle_graph(9)), "layers over an edge are an odd cycle");
    for (std::size_t n = 2; n < 6; ++n) {
        t.expect(alike(total_graph(built(complete_graph(n))), line_graph(built(complete_graph(n + 1)))), std::format("the total graph of K{}", n));
    }
    t.expect(total_graph(graph(2, {{0, 1}, {0, 1}})) == kDomain, "parallel edges");
    t.expect(clique_graph(graph(5, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}})) == path_graph(3), "a triangle and two edges");
    t.expect(intersection_graph(std::vector<std::vector<std::size_t>>{{1, 2}, {2, 3}, {3, 4}, {9}}) == graph(4, {{0, 1}, {1, 2}}), "sets");
    t.expect(relation_graph(6, [](Vertex u, Vertex v) { return (v + 1) % (u + 1) == 0; }) == graph(6, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 3}, {1, 5}, {2, 5}}) && relation_graph(3, {}) == kDomain && relation_graph(5000, [](Vertex, Vertex) { return false; }) == kLarge, "divisors");
    // Switching one vertex of the 5-cycle: it leaves its neighbours for the other two.
    t.expect(switched_graph(built(cycle_graph(5)), Vertices{0}) == graph(5, {{0, 2}, {0, 3}, {1, 2}, {2, 3}, {3, 4}}), "switched");
    t.expect(locally_complemented_graph(graph(4, {{0, 1}, {0, 2}, {0, 3}}), 0) == complete_graph(4), "a star becomes complete");
    // Two paths of three vertices have an isomorphism of all: a clique of 3 in the modular product. The
    // disjunctive one has 2 * 9 + 9 * 2 - 2 * 2 * 2 edges.
    const Graph p3 = built(path_graph(3));
    t.expect(clique_size(built(further_product(p3, p3, FurtherProduct::modular))) == 3 && sized(further_product(p3, p3, FurtherProduct::disjunctive), 9, 28), "products");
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
