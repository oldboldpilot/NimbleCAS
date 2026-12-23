// Tests for nimblecas.graph_polynomials. Petersen's graph has the chromatic polynomial
// q(q-1)(q-2)(q^7 - 12q^6 + 67q^5 - 230q^4 + 529q^3 - 814q^2 + 775q - 352) and the flow polynomial
// (q-1)(q-2)(q-3)(q-4)(q^2 - 5q + 10) (Biggs, "Algebraic Graph Theory"), and 2000 spanning trees. The square board has
// 12988816 tilings by dominoes (Kasteleyn; OEIS A004003) and 660647962955 independent sets (OEIS A006506).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_polynomials;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
namespace gp = nimblecas::graph_polynomials;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto list(std::initializer_list<std::int64_t> values) -> gp::Coefficients {
    return values | std::views::transform(number) | std::ranges::to<gp::Coefficients>();
}
auto at(const Result<gp::PlaneCoefficients>& p, std::int64_t x, std::int64_t y) -> Result<BigInt> {
    return p.transform([&](const gp::PlaneCoefficients& c) { return gp::value_at(c, number(x), number(y)); });
}

auto tutte(TestContext& t) -> void {
    const Graph k4 = built(complete_graph(4));
    // x^3 + 3x^2 + 2x + 4xy + 2y + 3y^2 + y^3
    t.expect(gp::tutte_polynomial(k4) == gp::PlaneCoefficients{list({0, 2, 3, 1}), list({2, 4, 0, 0}), list({3, 0, 0, 0}), list({1, 0, 0, 0})}, "K4");
    t.expect(gp::tutte_polynomial(graph(3, {{0, 1}, {0, 1}, {2, 2}})) == gp::PlaneCoefficients{list({0, 0, 1}), list({0, 1, 0})}, "a double edge and a loop: (x + y) y");
    const auto petersen = gp::tutte_polynomial(built(petersen_graph()));
    t.expect(at(petersen, 1, 1) == number(2000) && at(petersen, 2, 2) == number(32768), "Petersen: trees and all sets of edges");
    // Orientations without a cycle: |P(-1)|.
    t.expect(at(petersen, 2, 0) == number(16680), "orientations without a cycle");
    t.expect(gp::tutte_polynomial(Graph{}) == gp::PlaneCoefficients{list({1})} && gp::component_polynomial(graph(2, {{0, 1}})) == gp::PlaneCoefficients{list({0, 0}), list({0, 1}), list({1, 0})}, "small");
    t.expect(gp::component_polynomial(built(grid_graph(5, 5)), 100) == std::unexpected(MathError::not_converged) && gp::tutte_polynomial(built(Graph::make(1, {}, Directedness::directed))) == kDomain && gp::tutte_polynomial(graph(5000, {})) == std::unexpected(MathError::not_implemented), "refused");
}

auto colourings_and_flows(TestContext& t) -> void {
    const Graph petersen = built(petersen_graph());
    t.with(gp::chromatic_polynomial(petersen), "Petersen's chromatic polynomial", [&](const gp::Coefficients& p) {
        const auto factor = list({-352, 775, -814, 529, -230, 67, -12, 1});
        bool same = p.size() == 11;
        for (std::int64_t q = -5; q <= 5; ++q) {  // 11 values determine it
            same = same && gp::value_at(p, number(q)) == number(q * (q - 1) * (q - 2)).multiply(gp::value_at(factor, number(q)));
        }
        t.expect(same, "all its values");
    });
    t.with(gp::flow_polynomial(petersen), "Petersen's flow polynomial", [&](const gp::Coefficients& p) {
        bool same = p.size() == 7;
        for (std::int64_t q = -3; q <= 3; ++q) {
            same = same && gp::value_at(p, number(q)) == number((q - 1) * (q - 2) * (q - 3) * (q - 4) * (q * q - 5 * q + 10));
        }
        t.expect(same, "no flow with four values");
    });
    t.expect(gp::chromatic_polynomial(built(path_graph(3))) == list({0, 1, -2, 1}) && gp::chromatic_polynomial(graph(2, {})) == list({0, 0, 1}) && gp::chromatic_polynomial(graph(1, {{0, 0}})) == list({0, 0}), "q (q - 1)^2, q^2 and 0");
    t.expect(gp::flow_polynomial(built(cycle_graph(4))) == list({-1, 1}) && gp::flow_polynomial(built(path_graph(2))) == list({0}) && gp::flow_polynomial(graph(1, {{0, 0}, {0, 0}})) == list({1, -2, 1}), "q - 1, 0 and (q - 1)^2");
    // Far beyond the reach of an enumeration: a ring of 200 vertices has (q - 1)^200 + (q - 1) colourings.
    t.expect(gp::chromatic_polynomial(built(cycle_graph(200))).transform([](const gp::Coefficients& p) { return gp::value_at(p, number(2)); }) == number(2), "a long ring");
}

auto reliability(TestContext& t) -> void {
    // p^3 + 3 p^2 (1 - p)
    t.expect(gp::reliability_polynomial(built(cycle_graph(3))) == list({0, 0, 3, -2}) && gp::reliability_polynomial(graph(1, {})) == list({1}) && gp::reliability_polynomial(graph(2, {})) == list({0}) && gp::reliability_polynomial(Graph{}) == kDomain, "a triangle");
}

auto sets(TestContext& t) -> void {
    const Graph petersen = built(petersen_graph());
    t.expect(gp::matching_counts(petersen) == list({1, 15, 75, 145, 90, 6}) && gp::matching_polynomial(petersen) == list({-6, 0, 90, 0, -145, 0, 75, 0, -15, 0, 1}), "Petersen: matchings");
    t.expect(gp::independence_polynomial(petersen) == list({1, 10, 30, 30, 5, 0, 0, 0, 0, 0, 0}), "Petersen: independent sets");
    t.expect(gp::matching_counts(graph(3, {{0, 0}, {0, 1}, {0, 1}})) == list({1, 2}) && gp::independence_polynomial(graph(3, {{0, 0}, {0, 1}})) == list({1, 2, 1, 0}), "loops");
    const Graph board = built(grid_graph(8, 8));
    t.expect_that(gp::matching_counts(board), [](const gp::Coefficients& c) { return c.back() == number(12988816); }, "dominoes");
    t.expect(gp::independence_polynomial(board).transform([](const gp::Coefficients& p) { return gp::value_at(p, number(1)); }) == number(660647962955), "kings that do not see each other along rows and columns");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_polynomials")
        .test("tutte", tutte)
        .test("colourings and flows", colourings_and_flows)
        .test("reliability", reliability)
        .test("sets", sets)
        .run();
}
