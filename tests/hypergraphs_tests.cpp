// Tests for nimblecas.hypergraphs. The plane with seven points has 168 symmetries, is its own dual, has its lines as minimal
// transversals and no colouring with two colours (C. Berge, "Hypergraphs"). There are 4, 12, 80 and 3984 lists of different
// subsets of 1, 2, 3 and 4 things up to their names (OEIS A003180). The examples of cycles are those of R. Fagin, "Degrees of
// acyclicity for hypergraphs and relational database schemes", J. ACM 30 (1983).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.hypergraphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::hypergraphs;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);

using Lists = std::vector<VertexList>;
using Colours = std::optional<std::vector<std::size_t>>;

// An absent hypergraph becomes the empty one, which fails the tests that use it.
auto built(const Result<Hypergraph>& h) -> Hypergraph { return h.value_or(Hypergraph{}); }
auto hyper(std::size_t n, Lists edges) -> Hypergraph { return built(Hypergraph::make(n, std::move(edges))); }
auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto plane() -> Hypergraph { return hyper(7, {{0, 1, 3}, {0, 2, 6}, {0, 4, 5}, {1, 2, 4}, {1, 5, 6}, {2, 3, 5}, {3, 4, 6}}); }
auto lists_of(const Result<Hypergraph>& h) -> Result<Lists> {
    return h.transform([](const Hypergraph& x) { return Lists(std::from_range, x.edges()); });
}

auto views(TestContext& t) -> void {
    const Hypergraph h = hyper(5, {{2, 0}, {1, 2, 3}, {}, {0, 2}});
    t.expect(h.to_string() == "n=5 {{0, 2}, {1, 2, 3}, {}, {0, 2}}" && Hypergraph{}.to_string() == "n=0 {}", "as text");
    t.expect(hypergraph_degrees(h) == std::vector<std::size_t>{2, 1, 3, 1, 0} && !uniform_size(h) && uniform_size(plane()) == std::size_t{3} && !uniform_size(Hypergraph{}), "degrees and sizes");
    t.expect(is_linear(plane()) && !is_linear(h) && is_linear(hyper(3, {{0, 1, 2}, {0}, {0}, {0, 1, 2}}) ) == false && is_linear(hyper(1, {{0}, {0}})), "linear");
    t.expect(lists_of(dual_hypergraph(h)) == Lists{{0, 3}, {1}, {0, 1, 3}, {1}, {}}, "the dual");
    t.expect(incidence_graph(hyper(2, {{0, 1}, {1}})) == Graph::make(4, {{0, 2}, {1, 2}, {1, 3}}) && section_graph(h) == Graph::make(5, {{0, 2}, {1, 2}, {1, 3}, {2, 3}}), "graphs");
    t.expect(edge_intersection_graph(h) == Graph::make(4, {{0, 1, 1}, {0, 3, 2}, {1, 3, 1}}), "edges that meet");
    t.expect(lists_of(trace_on(h, VertexList{3, 2})) == Lists{{1}, {0, 1}, {1}} && trace_on(h, VertexList{3, 3}) == kDomain && trace_on(h, VertexList{5}) == kDomain, "a trace");
    t.expect(lists_of(minimal_edges(hyper(4, {{0, 1, 2}, {1, 2}, {3}, {1, 2}}))) == Lists{{1, 2}, {3}}, "minimal edges");
    t.expect(hypergraph_components(h) == Components{.label = {0, 0, 0, 0, 1}, .count = 2} && hypergraph_components(Hypergraph{}) == Components{}, "components");
    t.expect(lists_of(complete_hypergraph(4, 2)) == Lists{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}} && lists_of(complete_hypergraph(3, 0)) == Lists{{}} && complete_hypergraph(2, 3) == kDomain && complete_hypergraph(60000, 30000) == kLarge, "all subsets");
    t.expect(lists_of(Graph::make(3, {{1, 0}, {2, 2}}).and_then(Hypergraph::of_graph)) == Lists{{0, 1}, {2}}, "from a graph");
    t.expect(Hypergraph::make(2, {{2}}) == kDomain && Hypergraph::make(2, {{1, 1}}) == kDomain && Hypergraph::make(70000, {}) == kLarge && Hypergraph::make(1, Lists(600000)) == kLarge, "refused");
}

auto transversals(TestContext& t) -> void {
    t.expect(lists_of(minimal_transversals(plane())) == Lists(std::from_range, plane().edges()), "the plane blocks itself");
    t.expect(minimal_transversals(built(complete_hypergraph(6, 3))) == complete_hypergraph(6, 4), "all four of six");
    t.expect(lists_of(minimal_transversals(hyper(3, {}))) == Lists{{}} && lists_of(minimal_transversals(hyper(3, {{}, {1}}))) == Lists{}, "nothing to meet, and nothing that meets");
    t.expect_error(minimal_transversals(hyper(1001, {})), MathError::overflow, "too many vertices");
    t.expect_that(minimum_transversal(plane()), [](const VertexSubset& s) { return s.vertices.size() == 3 && s.is_optimal(); }, "three points");
    t.expect(minimum_transversal(hyper(2, {{}})) == kDomain && minimum_transversal(hyper(2, {})) == VertexSubset{}, "no edges");
    t.expect_that(maximum_packing(built(complete_hypergraph(9, 3))), [](const VertexSubset& s) { return s.vertices.size() == 3 && s.is_optimal(); }, "three triples");
    t.expect(maximum_packing(plane()).transform([](const VertexSubset& s) { return s.vertices.size(); }) == std::size_t{1} && maximum_packing(hyper(1, Lists(1025))) == kLarge, "lines meet");
}

auto colours(TestContext& t) -> void {
    const auto none = [](const Colours& c) { return !c.has_value(); };
    const auto some = [](const Colours& c) { return c.has_value(); };
    t.expect_that(hypergraph_colouring(plane(), 2), none, "the plane has no Property B");
    t.expect_that(hypergraph_colouring(plane(), 3), some, "but three colours");
    t.expect_that(hypergraph_colouring(built(complete_hypergraph(4, 3)), 2), some, "two pairs");
    t.expect_that(hypergraph_colouring(built(complete_hypergraph(5, 3)), 2), none, "three of five have one colour");
    t.expect_that(hypergraph_colouring(hyper(3, {{1}}), 5), none, "an edge with one vertex");
    t.expect_that(hypergraph_colouring(Hypergraph{}, 0), some, "nothing to colour");
    t.expect_that(hypergraph_colouring(hyper(1, {}), 0), none, "no colours");
    t.expect_error(hypergraph_colouring(built(complete_hypergraph(9, 3)), 4, 5), MathError::not_converged, "a small budget");
}

auto cycles(TestContext& t) -> void {
    const auto kinds = [](const Result<Acyclicity>& a) { return a.transform([](const Acyclicity& x) { return std::array{x.berge, x.gamma, x.beta, x.alpha}; }); };
    t.expect(kinds(acyclicity(hyper(3, {{0, 1}, {1, 2}}))) == std::array{true, true, true, true}, "a path");
    t.expect(kinds(acyclicity(hyper(4, {{0, 1, 2}, {0, 1, 3}}))) == std::array{false, true, true, true}, "two common vertices");
    t.expect(kinds(acyclicity(hyper(3, {{0, 1}, {0, 1, 2}, {1, 2}}))) == std::array{false, false, true, true}, "beta only");
    t.expect(kinds(acyclicity(hyper(6, {{0, 1, 2}, {2, 3, 4}, {4, 5, 0}, {0, 2, 4}}))) == std::array{false, false, false, true}, "alpha only");
    t.expect(kinds(acyclicity(hyper(3, {{0, 1}, {1, 2}, {2, 0}}))) == std::array{false, false, false, false}, "a triangle");
    t.expect_that(acyclicity(hyper(6, {{0, 1, 2}, {2, 3, 4}, {4, 5, 0}, {0, 2, 4}})), [](const Acyclicity& a) {
        const std::set<std::pair<std::size_t, std::size_t>> links(std::from_range, a.join_tree);
        return links == std::set<std::pair<std::size_t, std::size_t>>{{0, 3}, {1, 3}, {2, 3}};
    }, "its join tree is a star");
    t.expect(acyclicity(hyper(513, {})) == kLarge, "refused");
}

auto symmetry(TestContext& t) -> void {
    t.expect(hypergraph_symmetry_order(plane()) == number(168) && hypergraph_symmetry_order(built(complete_hypergraph(7, 3))) == number(5040) && hypergraph_symmetry_order(hyper(3, {{0, 1}, {0, 1}, {0, 1}})) == number(2) && hypergraph_symmetry_order(Hypergraph{}) == number(1), "orders");
    t.expect(canonical_hypergraph(plane()) == dual_hypergraph(plane()).and_then([](const Hypergraph& d) { return canonical_hypergraph(d); }) && canonical_hypergraph(plane()).has_value(), "the plane is its own dual");
    for (const auto& [n, count] : {std::pair{1, 4}, {2, 12}, {3, 80}, {4, 3984}}) {
        std::set<Lists> forms;
        const std::size_t subsets = std::size_t{1} << n;
        for (std::size_t mask = 0; mask < std::size_t{1} << subsets; ++mask) {
            Lists edges;
            for (std::size_t s = 0; s < subsets; ++s) {
                if ((mask >> s & 1U) != 0) {
                    VertexList& e = edges.emplace_back();
                    for (std::size_t v = 0; v < static_cast<std::size_t>(n); ++v) {
                        if ((s >> v & 1U) != 0) {
                            e.push_back(v);
                        }
                    }
                }
            }
            // A form that is missing is one less in the count.
            std::ignore = lists_of(canonical_hypergraph(hyper(static_cast<std::size_t>(n), std::move(edges)))).transform([&](Lists form) { return forms.insert(std::move(form)).second; });
        }
        t.expect(std::cmp_equal(forms.size(), count), std::format("{} hypergraphs on {} vertices", forms.size(), n));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hypergraphs")
        .test("views", views)
        .test("transversals", transversals)
        .test("colours", colours)
        .test("cycles", cycles)
        .test("symmetry", symmetry)
        .run();
}
