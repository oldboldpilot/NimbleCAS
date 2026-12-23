// Fuzz tests for nimblecas.graph_polynomials (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are compared with the lists of all sets of edges or vertices, the Tutte polynomial also with the
// one of the matroid and that of the dual graph, colourings and flows with a count of all of them.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_polynomials;
import nimblecas.matroids;
import nimblecas.planar_graphs;

using namespace nimblecas;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;
namespace gp = nimblecas::graph_polynomials;

namespace {

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto number(std::size_t v) -> BigInt { return BigInt::from_u64(v); }

auto chosen(const Graph& g, std::size_t mask) -> std::vector<Edge> {
    std::vector<Edge> out;
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        if ((mask >> e & 1U) != 0) {
            out.push_back(g.edges()[e]);
        }
    }
    return out;
}

auto edge_sets(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    gp::PlaneCoefficients counts(n + 1, gp::Coefficients(g.edge_count() + 1));
    gp::Coefficients matchings(n / 2 + 1);
    for (std::size_t mask = 0; mask < std::size_t{1} << g.edge_count(); ++mask) {
        const auto edges = chosen(g, mask);
        const std::size_t parts = Graph::make(n, edges).and_then(connected_components).transform([](const Components& c) { return c.count; }).value_or(0);
        counts[parts][edges.size()] = counts[parts][edges.size()].add(number(1));
        std::set<Vertex> ends;
        for (const Edge& e : edges) {
            ends.insert({e.from, e.to});
        }
        if (ends.size() == 2 * edges.size()) {
            matchings[edges.size()] = matchings[edges.size()].add(number(1));
        }
    }
    return checked([&](const gp::PlaneCoefficients& p, const gp::Coefficients& m) {
        return verdict(p == counts && m == matchings, p == counts ? "matchings" : "components of sets of edges");
    }, gp::component_polynomial(g), gp::matching_counts(g));
}

auto vertex_sets(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    gp::Coefficients counts(n + 1);
    for (std::size_t mask = 0; mask < std::size_t{1} << n; ++mask) {
        const auto in = [mask](Vertex v) { return (mask >> v & 1U) != 0; };
        if (std::ranges::none_of(g.edges(), [&](const Edge& e) { return in(e.from) && in(e.to); })) {
            BigInt& entry = counts[static_cast<std::size_t>(std::popcount(mask))];
            entry = entry.add(number(1));
        }
    }
    return checked([&](const gp::Coefficients& p) { return verdict(p == counts, "independent sets"); }, gp::independence_polynomial(g));
}

auto trimmed(gp::PlaneCoefficients p, bool turned) -> std::map<std::pair<std::size_t, std::size_t>, std::string> {
    std::map<std::pair<std::size_t, std::size_t>, std::string> out;
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = 0; j < p[i].size(); ++j) {
            if (!p[i][j].is_zero()) {
                out[turned ? std::pair{j, i} : std::pair{i, j}] = p[i][j].to_string();
            }
        }
    }
    return out;
}
auto two_ways(const Graph& g) -> fuzz::Verdict {
    std::vector<std::pair<std::size_t, std::size_t>> ends;
    for (const Edge& e : g.edges()) {
        ends.emplace_back(e.from, e.to);
    }
    const auto matroid = matroids::graphic_matroid(g.vertex_count(), ends).and_then([](const matroids::Matroid& m) { return matroids::tutte_polynomial(m); });
    return checked([](const auto& a, const auto& b) { return verdict(trimmed(a, false) == trimmed(b, false), "not that of the matroid"); }, gp::tutte_polynomial(g), matroid);
}
auto dual(const Graph& g) -> fuzz::Verdict {
    return checked([&](const Planarity& p, const Components& c) -> fuzz::Verdict {
        if (!p.planar || c.count != 1) {
            return fuzz::skip();
        }
        const auto other = planar_graphs::dual_graph(g, p.rotation).and_then([](const planar_graphs::DualGraph& d) { return gp::tutte_polynomial(d.graph); });
        return checked([](const auto& a, const auto& b) { return verdict(trimmed(a, false) == trimmed(b, true), "x and y are not exchanged in the dual"); }, gp::tutte_polynomial(g), other);
    }, planarity(g), connected_components(g));
}

// All functions from k things to q values.
template <class F>
auto count_functions(std::size_t k, std::size_t q, F good) -> std::size_t {
    std::size_t total = 1;
    for (std::size_t i = 0; i < k; ++i) {
        total *= q;
    }
    std::size_t count = 0;
    std::vector<std::size_t> values(k, 0);
    for (std::size_t code = 0; code < total; ++code) {
        std::size_t rest = code;
        for (std::size_t& v : values) {
            v = rest % q;
            rest /= q;
        }
        count += good(values) ? 1 : 0;
    }
    return count;
}
auto colourings(const Graph& g, std::int64_t colours) -> fuzz::Verdict {
    const std::size_t q = index(colours);
    const std::size_t count = count_functions(g.vertex_count(), q, [&](const auto& colour) { return std::ranges::none_of(g.edges(), [&](const Edge& e) { return colour[e.from] == colour[e.to]; }); });
    return checked([&](const gp::Coefficients& p, const std::vector<std::int64_t>& small) {
        return verdict(gp::value_at(p, number(q)) == number(count) && std::ranges::equal(p, small, {}, {}, [](std::int64_t c) { return BigInt::from_i64(c); }), "colourings");
    }, gp::chromatic_polynomial(g), chromatic_polynomial(g));
}
auto flows(const Graph& g, std::int64_t order) -> fuzz::Verdict {
    const std::size_t q = index(order);
    const std::size_t count = count_functions(g.edge_count(), q, [&](const auto& flow) {
        std::vector<std::size_t> sum(g.vertex_count(), 0);
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            sum[g.edges()[e].from] += flow[e];
            sum[g.edges()[e].to] += q - flow[e];
        }
        return !std::ranges::contains(flow, std::size_t{0}) && std::ranges::all_of(sum, [q](std::size_t s) { return s % q == 0; });
    });
    return checked([&](const gp::Coefficients& p) { return verdict(gp::value_at(p, number(q)) == number(count), "flows"); }, gp::flow_polynomial(g));
}

// 2^|E| times the reliability at p = 1/2 is the number of connected sets, and it is 1 at p = 1.
auto reliable(const Graph& g) -> fuzz::Verdict {
    return checked([&](const gp::Coefficients& r, const gp::PlaneCoefficients& p, const Components& c) {
        BigInt scaled;
        for (std::size_t j = 0; j < r.size(); ++j) {
            scaled = scaled.add(r[j].multiply(number(std::size_t{1} << (g.edge_count() - j))));
        }
        const BigInt connected = std::ranges::fold_left(p[1], BigInt{}, [](const BigInt& a, const BigInt& b) { return a.add(b); });
        return verdict(scaled == connected && gp::value_at(r, number(1)) == number(c.count == 1 ? 1 : 0), "reliability");
    }, gp::reliability_polynomial(g), gp::component_polynomial(g), connected_components(g));
}

// Deletion and contraction for graphs too large for lists: P(g) = P(g - e) - P(g / e).
auto larger(const Graph& g) -> fuzz::Verdict {
    if (g.edge_count() == 0) {
        return fuzz::skip();
    }
    const Edge first = g.edges().front();
    std::vector<Edge> rest(std::from_range, g.edges() | std::views::drop(1));
    const auto less = Graph::make(g.vertex_count(), rest);
    for (Edge& e : rest) {
        e.from = e.from == first.to ? first.from : e.from;
        e.to = e.to == first.to ? first.from : e.to;
    }
    // The vertex that was contracted is left alone: a factor q.
    const auto tied = Graph::make(g.vertex_count(), std::move(rest));
    const auto polynomial = [](const Graph& h) { return gp::chromatic_polynomial(h); };
    return checked([&](const gp::Coefficients& p, const gp::Coefficients& a, const gp::Coefficients& b) {
        bool same = true;
        for (std::int64_t q = 1; q < 6; ++q) {
            const BigInt x = BigInt::from_i64(q);
            same = same && gp::value_at(p, x).multiply(x) == gp::value_at(a, x).multiply(x).subtract(gp::value_at(b, x));
        }
        return verdict(same, "deletion and contraction");
    }, gp::chromatic_polynomial(g), less.and_then(polynomial), tied.and_then(polynomial));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either, .fewest_vertices = 0});
    const auto small = fuzz::graphs({.most_vertices = 6, .most_edges = 9, .fewest_vertices = 0});
    const auto budget = fuzz::mapped(integers(0, 400), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto coefficients = fuzz::mapped(fuzz::vectors_of(fuzz::Arbitrary<std::int64_t>::make(), 0, 5), [](const std::vector<std::int64_t>& v) { return v | std::views::transform([](std::int64_t c) { return BigInt::from_i64(c); }) | std::ranges::to<gp::Coefficients>(); });
    const auto whole = fuzz::mapped(fuzz::Arbitrary<std::int64_t>::make(), [](std::int64_t v) { return BigInt::from_i64(v); });
    return fuzz::Suite("nimblecas.graph_polynomials", 200)
        .function("component_polynomial", gp::component_polynomial, any, budget)
        .function("tutte_polynomial", gp::tutte_polynomial, any, budget)
        .function("value_at", [](const gp::Coefficients& p, const BigInt& x) { return gp::value_at(p, x); }, coefficients, whole)
        .function("chromatic_polynomial", gp::chromatic_polynomial, any, budget)
        .function("flow_polynomial", gp::flow_polynomial, any, budget)
        .function("reliability_polynomial", gp::reliability_polynomial, any, budget)
        .function("matching_counts", gp::matching_counts, any, budget)
        .function("matching_polynomial", gp::matching_polynomial, any, budget)
        .function("independence_polynomial", gp::independence_polynomial, any, budget)
        .law("edge_sets", edge_sets, small)
        .law("vertex_sets", vertex_sets, small)
        .law("two_ways", two_ways, small)
        .law("dual", dual, fuzz::graphs({.most_vertices = 7, .most_edges = 13}))
        .law("colourings", colourings, small, integers(1, 4))
        .law("flows", flows, fuzz::graphs({.most_vertices = 4, .most_edges = 6}), integers(1, 5))
        .law("reliable", reliable, fuzz::graphs({.most_vertices = 7, .most_edges = 14}))
        .law("larger", larger, fuzz::graphs({.most_vertices = 14, .most_edges = 26, .simple = true}))
        .run();
}
