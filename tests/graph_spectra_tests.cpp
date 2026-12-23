// Tests for nimblecas.graph_spectra. Spectra and intersection arrays from A. E. Brouwer and W. H. Haemers, "Spectra of
// Graphs": Petersen's graph has 3, 1 (five times) and -2 (four times); K_(1,4) and the 4-cycle with one more
// vertex are the least graphs with equal spectra. A cycle has the Kirchhoff index (n^3 - n) / 12, a complete graph n - 1.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_operations;
import nimblecas.graph_spectra;
import nimblecas.named_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graph_spectra;
using named_graphs::NamedGraph;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto named(NamedGraph which) -> Graph { return built(named_graphs::named_graph(which)); }
auto ratio(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

auto has_values(const Result<GraphSpectrum>& s, const std::vector<double>& expected) -> bool {
    return s.transform([&](const GraphSpectrum& found) { return std::ranges::equal(found.values, expected, [](double a, double b) { return std::abs(a - b) < 1e-12; }); }).value_or(false);
}

auto spectra(TestContext& t) -> void {
    const Graph petersen = built(petersen_graph());
    t.expect(has_values(graph_spectrum(petersen), {3, 1, 1, 1, 1, 1, -2, -2, -2, -2}), "Petersen");
    t.expect(has_values(graph_spectrum(petersen, GraphMatrix::laplacian), {5, 5, 5, 5, 2, 2, 2, 2, 2, 0}) && has_values(graph_spectrum(petersen, GraphMatrix::signless_laplacian), {6, 4, 4, 4, 4, 4, 1, 1, 1, 1}), "its Laplacians");
    const double root = std::numbers::sqrt2;
    t.expect(has_values(graph_spectrum(built(path_graph(3))), {root, 0, -root}) && has_values(graph_spectrum(built(path_graph(3)), GraphMatrix::normalized_laplacian), {2, 1, 0}), "a path");
    t.expect(has_values(graph_spectrum(graph(2, {{0, 1, 3}, {0, 1, 4}}), GraphMatrix::adjacency, EdgeValue::weight), {7, -7}) && has_values(graph_spectrum(graph(2, {{0, 0}})), {1, 0}), "weights and loops");
    t.expect(has_values(graph_spectrum(graph(2, {}), GraphMatrix::normalized_laplacian), {0, 0}) && has_values(graph_spectrum(Graph{}), {}), "no edges");
    // (x - 3)(x - 1)^5 (x + 2)^4
    const std::vector<std::int64_t> expected{-48, 160, -120, -120, 165, 24, -75, 0, 15, 0, -1};
    t.expect_that(graph_characteristic_polynomial(petersen), [&](const std::vector<BigInt>& p) {
        return std::ranges::equal(p, expected, {}, {}, [](std::int64_t c) { return BigInt::from_i64(-c); });
    }, "its polynomial");
    t.expect(are_cospectral(built(named_graphs::star_graph(4)), graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}})) == true && are_cospectral(built(named_graphs::star_graph(4)), graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}), GraphMatrix::laplacian) == false, "the least pair with one spectrum");
    t.expect(are_cospectral(named(NamedGraph::hoffman), built(named_graphs::hamming_graph(4, 2))) == true, "Hoffman's graph and the cube");
    t.expect_that(spectral_numbers(petersen), [](const SpectralNumbers& s) {
        return std::abs(s.radius - 3) < 1e-12 && std::abs(s.energy - 16) < 1e-12 && std::abs(s.estrada - (std::exp(3.0) + 5 * std::exp(1.0) + 4 * std::exp(-2.0))) < 1e-10;
    }, "its numbers");
    const Graph arrow = built(Graph::make(2, {{0, 1}}, Directedness::directed));
    t.expect(graph_characteristic_polynomial(arrow) == std::vector<BigInt>{BigInt{}, BigInt{}, BigInt::from_i64(1)}, "a directed edge: x^2");
    t.expect_error(graph_spectrum(arrow).transform([](const GraphSpectrum& s) { return s.values; }), MathError::domain_error, "directed");
    t.expect_error(graph_spectrum(graph(600, {})).transform([](const GraphSpectrum& s) { return s.values; }), MathError::not_implemented, "large");
    t.expect(graph_characteristic_polynomial(petersen, GraphMatrix::normalized_laplacian) == kDomain, "not a matrix of integers");
}

auto cuts_and_bounds(TestContext& t) -> void {
    // Two triangles joined by an edge.
    t.expect_that(fiedler_cut(graph(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {2, 3}})), [](const FiedlerCut& c) {
        const std::vector<std::uint8_t> one{1, 1, 1, 0, 0, 0};
        const std::vector<std::uint8_t> other{0, 0, 0, 1, 1, 1};
        return std::abs(c.connectivity - (5 - std::sqrt(17.0)) / 2) < 1e-12 && (c.side == one || c.side == other);
    }, "the edge between is cut");
    t.expect_that(fiedler_cut(graph(3, {{0, 2}})), [](const FiedlerCut& c) { return c.connectivity == 0.0 && c.side == std::vector<std::uint8_t>{1, 0, 1}; }, "not connected");
    t.expect(spectral_bounds(built(petersen_graph())) == SpectralBounds{.fewest_colours = 3, .most_independent = 4} && spectral_bounds(built(complete_graph(5))) == SpectralBounds{.fewest_colours = 5, .most_independent = 1}, "Hoffman's bounds");
    t.expect(spectral_bounds(built(path_graph(3))) == SpectralBounds{.fewest_colours = 2, .most_independent = std::nullopt} && spectral_bounds(graph(2, {})) == kDomain && spectral_bounds(graph(2, {{0, 1}, {0, 1}})) == kDomain, "others");
}

auto resistance(TestContext& t) -> void {
    t.expect(kirchhoff_index(built(cycle_graph(7))) == ratio(28, 1) && kirchhoff_index(built(complete_graph(6))) == ratio(5, 1) && kirchhoff_index(graph(2, {})) == kDomain, "Kirchhoff's index");
    t.expect_that(effective_resistances(built(cycle_graph(4))), [](const Resistances& r) { return r[0][1] == ratio(3, 4) && r[0][2] == ratio(1, 1) && r[1][1] == ratio(0, 1); }, "a square");
    // The cube: 7/12, 3/4 and 5/6 along an edge, across a face and through the middle.
    t.expect_that(effective_resistances(built(named_graphs::hamming_graph(3, 2))), [](const Resistances& r) { return r[0][1] == ratio(7, 12) && r[0][3] == ratio(3, 4) && r[0][7] == ratio(5, 6); }, "the cube");
    t.expect_that(effective_resistances(graph(3, {{0, 1, 2}, {0, 1, 3}}), EdgeValue::weight), [](const Resistances& r) { return r[0][1] == ratio(1, 5) && !r[0][2]; }, "conductances add");
}

auto regularity(TestContext& t) -> void {
    using List = std::vector<std::size_t>;
    const auto array = [](NamedGraph which) { return intersection_array(named(which)); };
    const auto is = [](List onward, List back) {
        return [=](const std::optional<IntersectionArray>& a) { return a == IntersectionArray{.onward = onward, .back = back}; };
    };
    t.expect_that(array(NamedGraph::petersen), is({3, 2, 0}, {0, 1, 1}), "Petersen");
    t.expect_that(array(NamedGraph::heawood), is({3, 2, 2, 0}, {0, 1, 1, 3}), "Heawood");
    t.expect_that(array(NamedGraph::dodecahedron), is({3, 2, 1, 1, 1, 0}, {0, 1, 1, 1, 2, 3}), "the dodecahedron");
    t.expect_that(array(NamedGraph::perkel), is({6, 5, 2, 0}, {0, 1, 1, 3}), "Perkel");
    t.expect_that(array(NamedGraph::frucht), [](const auto& a) { return !a.has_value(); }, "Frucht");
    const auto strong = [](std::size_t k, std::size_t joined, std::size_t apart) {
        return [=](const std::optional<StrongRegularity>& s) { return s == StrongRegularity{.degree = k, .joined = joined, .apart = apart}; };
    };
    t.expect_that(strong_regularity(named(NamedGraph::shrikhande)), strong(6, 2, 2), "Shrikhande");
    t.expect_that(strong_regularity(named(NamedGraph::hoffman_singleton)), strong(7, 0, 1), "Hoffman and Singleton");
    t.expect_that(strong_regularity(graph(4, {{0, 1}, {2, 3}})), strong(1, 0, 0), "two edges");
    for (const auto& g : {built(complete_graph(4)), graph(3, {}), built(cycle_graph(6)), Graph{}}) {
        t.expect_that(strong_regularity(g), [](const auto& s) { return !s.has_value(); }, "not: " + g.to_string());
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graph_spectra")
        .test("spectra", spectra)
        .test("cuts and bounds", cuts_and_bounds)
        .test("resistance", resistance)
        .test("regularity", regularity)
        .run();
}
