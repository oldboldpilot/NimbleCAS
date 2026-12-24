// Tests for nimblecas.graph_green. References: matrices of paths, complete graphs and stars worked by hand from their eigenvectors; the ladder of Doyle and Snell,
// Random Walks and Electric Networks, section 1.2, by the rules for resistors.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_green;
import nimblecas.railway;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
using Whole = std::vector<std::vector<std::int64_t>>;

auto over(std::int64_t a, std::int64_t b = 1) -> BigRational { return BigRational::from_int(a).divide(BigRational::from_int(b)).value_or(BigRational{}); }
// The matrix of whole numbers divided by `denominator`.
auto rows(const Whole& m, std::int64_t denominator) -> ExactRows {
    ExactRows out;
    for (const auto& row : m) {
        out.push_back(row | std::views::transform([&](std::int64_t v) { return over(v, denominator); }) | std::ranges::to<std::vector>());
    }
    return out;
}
auto weighted(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges), Directedness::undirected).value_or(Graph{}); }
auto refused(const auto& r, MathError error = MathError::domain_error) -> bool { return r.transform([](const auto&) { return true; }) == std::unexpected(error); }

auto pseudo_inverses(TestContext& t) -> void {
    // The path of 3 vertices has the eigenvalues 1 and 3 with (1, 0, -1) and (1, -2, 1).
    t.expect(path_graph(3).and_then([](const Graph& g) { return laplacian_pseudo_inverse(g); }) == rows({{5, -1, -4}, {-1, 2, -1}, {-4, -1, 5}}, 9), "a path");
    // The complete graph has one eigenvalue n: (1 - 1/n) / n on the diagonal.
    t.expect(complete_graph(4).and_then([](const Graph& g) { return laplacian_pseudo_inverse(g); }) == rows({{3, -1, -1, -1}, {-1, 3, -1, -1}, {-1, -1, 3, -1}, {-1, -1, -1, 3}}, 16), "the complete graph");
    // An edge with the weight 3, and a vertex alone: 1 / 12 (1, -1; -1, 1), and 0.
    const Graph apart = weighted(3, {{.from = 0, .to = 2, .weight = 3}});
    t.expect(laplacian_pseudo_inverse(apart, EdgeValue::weight) == rows({{1, 0, -1}, {0, 0, 0}, {-1, 0, 1}}, 12), "two components");
    t.expect(path_graph(2).and_then([](const Graph& g) { return graph_resolvent(g, over(1)); }) == rows({{2, 1}, {1, 2}}, 3), "a resolvent");
    t.expect(path_graph(2).and_then([](const Graph& g) { return graph_resolvent(g, over(-2)); }) == kDomain && path_graph(2).and_then([](const Graph& g) { return graph_resolvent(g, over(0)); }) == kDomain, "eigenvalues");
}

auto dirichlet(TestContext& t) -> void {
    // The path 0 .. 4 with both ends held: G(x, y) = min (4 - max) / 4, the walk ends at 4 with the probability x / 4, and 4 resistors carry 1 / 4.
    t.with(path_graph(5).and_then([](const Graph& g) { return graph_dirichlet_green(g, {4, 0}); }), "a path", [&](const DirichletGreen& d) {
        t.expect(d.interior == std::vector<Vertex>{1, 2, 3} && d.boundary == std::vector<Vertex>{0, 4} && d.green == rows({{3, 2, 1}, {2, 4, 2}, {1, 2, 3}}, 4), "the Green function");
        t.expect(d.measure == rows({{3, 1}, {2, 2}, {1, 3}}, 4) && d.response == rows({{1, -1}, {-1, 1}}, 4), "measure and response");
    });
    // The ladder of two rungs: 0 - 1 - 2 with 1 - 3 and 2 - 3, all resistors 1. From 0 to 3: 1 + 2 / 3 = 5 / 3.
    const Graph ladder = weighted(4, {{0, 1}, {1, 2}, {1, 3}, {2, 3}});
    t.expect(graph_dirichlet_green(ladder, {0, 3}).transform([](const DirichletGreen& d) { return d.response == rows({{3, -3}, {-3, 3}}, 5) && d.measure == rows({{2, 3}, {1, 4}}, 5); }) == true, "resistors");
    t.expect(path_graph(2).and_then([](const Graph& g) { return graph_dirichlet_green(g, {0, 1}); }).transform([](const DirichletGreen& d) { return d.interior.empty() && d.green.empty() && d.response == rows({{1, -1}, {-1, 1}}, 1); }) == true, "no interior");
    const Graph apart = weighted(3, {{0, 1}});
    t.expect(refused(graph_dirichlet_green(apart, {0})) && refused(graph_dirichlet_green(ladder, {})) && refused(graph_dirichlet_green(ladder, {1, 1})) && refused(graph_dirichlet_green(ladder, {7})), "refused");
}

auto solutions(TestContext& t) -> void {
    const Graph path = path_graph(4).value_or(Graph{});
    // -second difference 1 at the inner vertices with 0 and 3 at the ends: u = x + x (3 - x) / 2.
    const std::vector<BigRational> ones(4, over(1));
    t.expect(solve_graph_dirichlet(path, {{0, over(0)}, {3, over(3)}}, ones) == std::vector{over(0), over(2), over(3), over(3)}, "a string with a load");
    // 1 in at 0 and out at 3: a fall of 1 for each edge, with the mean 0.
    t.expect(solve_graph_poisson(path, {over(1), over(0), over(0), over(-1)}) == std::vector{over(3, 2), over(1, 2), over(-1, 2), over(-3, 2)}, "a current");
    t.expect(solve_graph_poisson(path, ones) == kDomain && solve_graph_poisson(path, {over(1)}) == kDomain && solve_graph_dirichlet(path, {{0, over(1)}, {0, over(2)}}, ones) == kDomain, "refused");
}

auto limits(TestContext& t) -> void {
    const Graph arrow = Graph::make(2, {{0, 1}}, Directedness::directed).value_or(Graph{});
    t.expect(laplacian_pseudo_inverse(arrow) == kDomain && laplacian_pseudo_inverse(Graph{}) == kDomain && laplacian_pseudo_inverse(weighted(2, {{.from = 0, .to = 1, .weight = -1}}), EdgeValue::weight) == kDomain, "graphs");
    t.expect(path_graph(129).and_then([](const Graph& g) { return laplacian_pseudo_inverse(g); }) == std::unexpected(MathError::not_implemented), "too large");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.graph_green").test("pseudo-inverses", pseudo_inverses).test("dirichlet", dirichlet).test("solutions", solutions).test("limits", limits).run(); }
