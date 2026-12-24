// Fuzz tests for nimblecas.graph_spectra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Eigenvectors are put into the matrix, eigenvalues into the exact polynomial's relations; bounds are compared
// with exact searches, resistances with numbers of spanning trees, and regularity with its definition.

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph.spanning_trees;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_spectra;

using namespace nimblecas;
using namespace nimblecas::graph_spectra;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

auto entries(const Graph& g, GraphMatrix m) -> Result<std::vector<std::vector<double>>> {
    const auto rows = m == GraphMatrix::adjacency ? graph_operations::adjacency_matrix(g) : graph_operations::laplacian_matrix(g, EdgeValue::count, m == GraphMatrix::signless_laplacian);
    return rows.transform([m](const graph_operations::IntegerRows& a) {
        std::vector<std::vector<double>> out;
        for (std::size_t i = 0; i < a.size(); ++i) {
            out.emplace_back(std::from_range, a[i] | std::views::transform([](std::int64_t v) { return static_cast<double>(v); }));
        }
        if (m == GraphMatrix::normalized_laplacian) {
            for (std::size_t i = 0; i < a.size(); ++i) {
                for (std::size_t j = 0; j < a.size(); ++j) {
                    out[i][j] = a[i][j] == 0 ? 0.0 : static_cast<double>(a[i][j]) / std::sqrt(static_cast<double>(a[i][i]) * static_cast<double>(a[j][j]));
                }
            }
        }
        return out;
    });
}
auto dot(const std::vector<double>& a, const std::vector<double>& b) -> double { return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0); }

auto vectors(const Graph& g, std::int64_t kind) -> fuzz::Verdict {
    const auto m = static_cast<GraphMatrix>(kind);
    return checked([&](const GraphSpectrum& s, const std::vector<std::vector<double>>& a, const Components& c) -> fuzz::Verdict {
        if (s.values.size() != a.size() || s.vectors.size() != a.size() || !std::ranges::is_sorted(s.values, std::greater{})) {
            return "sizes or order";
        }
        for (std::size_t k = 0; k < a.size(); ++k) {
            for (std::size_t i = 0; i < a.size(); ++i) {
                if (std::abs(dot(a[i], s.vectors[k]) - s.values[k] * s.vectors[k][i]) > 1e-11 * (1.0 + std::abs(s.values.front()))) {
                    return "not an eigenvector";
                }
                if (std::abs(dot(s.vectors[k], s.vectors[i]) - (i == k ? 1.0 : 0.0)) > 1e-11) {
                    return "not orthogonal unit vectors";
                }
            }
        }
        const auto zeros = std::ranges::count_if(s.values, [](double v) { return std::abs(v) < 1e-9; });
        const bool laplacian = m == GraphMatrix::laplacian || m == GraphMatrix::normalized_laplacian;
        return verdict(!laplacian || std::cmp_equal(zeros, c.count), "0 belongs to the components");
    }, graph_spectrum(g, m), entries(g, m), connected_components(g));
}

// The coefficients are the elementary symmetric functions of the eigenvalues.
auto polynomial(const Graph& g, std::int64_t kind) -> fuzz::Verdict {
    const auto m = static_cast<GraphMatrix>(kind);
    return checked([&](const std::vector<BigInt>& p, const GraphSpectrum& s) -> fuzz::Verdict {
        std::vector<double> q{1.0};
        for (const double l : s.values) {
            std::vector<double> next(q.size() + 1, 0.0);
            for (std::size_t i = 0; i < q.size(); ++i) {
                next[i] -= l * q[i];
                const std::size_t above = i + 1;
                next[above] += q[i];
            }
            q = std::move(next);
        }
        const double size = 1.0 + std::ranges::max(q | std::views::transform([](double x) { return std::abs(x); }));
        return verdict(std::ranges::equal(p, q, [size](const BigInt& a, double b) { return std::abs(BigRational::from_bigint(a).to_double() - b) < 1e-9 * size; }), "another polynomial");
    }, graph_characteristic_polynomial(g, m), graph_spectrum(g, m));
}
auto renamed(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    const Graph h = fuzz::shuffled(g, fuzz::permutation_of(g.vertex_count(), index(seed)), index(seed));
    return verdict(are_cospectral(g, h) == true && (g.is_directed() || are_cospectral(g, h, GraphMatrix::laplacian) == true), "the names change the spectrum");
}

auto fiedler(const Graph& g) -> fuzz::Verdict {
    return checked([&](const FiedlerCut& c, const std::vector<std::vector<double>>& l, const Components& parts) -> fuzz::Verdict {
        double sum = 0.0;
        double quotient = 0.0;
        for (std::size_t i = 0; i < l.size(); ++i) {
            sum += c.vector[i];
            quotient += c.vector[i] * dot(l[i], c.vector);
        }
        if (std::abs(sum) > 1e-10 || std::abs(quotient - c.connectivity) > 1e-10 || std::abs(dot(c.vector, c.vector) - 1.0) > 1e-10) {
            return "not a vector for it";
        }
        if ((c.connectivity < 1e-9) != (parts.count > 1)) {
            return "0 if and only if not connected";
        }
        // Any other vector with sum 0 has no smaller quotient.
        for (std::size_t i = 1; i < l.size(); ++i) {
            const std::size_t before = i - 1;
            if ((l[i][i] + l[before][before] - 2 * l[i][before]) / 2 < c.connectivity - 1e-10) {
                return "not the second smallest";
            }
        }
        return verdict(std::ranges::contains(c.side, std::uint8_t{0}) && std::ranges::contains(c.side, std::uint8_t{1}), "one side is empty");
    }, fiedler_cut(g), entries(g, GraphMatrix::laplacian), connected_components(g));
}

auto bounds(const Graph& g) -> fuzz::Verdict {
    if (g.edge_count() == 0) {
        return verdict(spectral_bounds(g) == std::unexpected(MathError::domain_error), "no edges");
    }
    return checked([](const SpectralBounds& b, const Colouring& c, const VertexSubset& s) {
        return verdict(b.fewest_colours >= 2 && b.fewest_colours <= c.colours && b.most_independent.value_or(s.vertices.size()) >= s.vertices.size(), "a bound is wrong");
    }, spectral_bounds(g), optimal_colouring(g), maximum_independent_set(g));
}

// r(u, v) is the number of spanning trees with u and v put together over that of all.
auto resistances(const Graph& g) -> fuzz::Verdict {
    return checked([&](const Resistances& r, const Components& c) -> fuzz::Verdict {
        BigRational along;
        for (const Edge& e : g.edges()) {
            along = along.add(r[e.from][e.to].value_or(BigRational{}));
        }
        if (along != BigRational::from_int(static_cast<std::int64_t>(g.vertex_count() - c.count))) {
            return "Foster's theorem";
        }
        for (Vertex u = 0; u < g.vertex_count(); ++u) {
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                if (r[u][v].has_value() != (c.label[u] == c.label[v])) {
                    return "between components";
                }
            }
        }
        if (c.count > 1) {
            return verdict(kirchhoff_index(g) == std::unexpected(MathError::domain_error), "an index");
        }
        std::vector<std::size_t> part(std::from_range, std::views::iota(std::size_t{0}, g.vertex_count()));
        const Vertex last = g.vertex_count() - 1;
        part[last] = 0;
        const auto tied = graph_operations::quotient_graph(g, part, true).and_then([](const graph_operations::Contraction& q) { return spanning_tree_count(q.graph); });
        return checked([&](const BigInt& together, const BigInt& all) {
            const auto expected = BigRational::make(last == 0 ? BigInt{} : together, all);
            return verdict(expected.transform([&](const BigRational& x) { return r[0][last] == x; }).value_or(false), "not a quotient of numbers of trees");
        }, tied, spanning_tree_count(g));
    }, effective_resistances(g), connected_components(g));
}

auto regular_by_definition(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    return checked([&](const graph_operations::IntegerRows& a, const std::optional<StrongRegularity>& s, const std::optional<IntersectionArray>& array, const AllPairsPaths& paths) -> fuzz::Verdict {
        std::set<std::int64_t> degrees;
        std::set<std::int64_t> joined;
        std::set<std::int64_t> apart;
        std::map<std::int64_t, std::set<std::pair<std::int64_t, std::int64_t>>> counts;
        bool connected = true;
        for (std::size_t u = 0; u < n; ++u) {
            for (std::size_t v = 0; v < n; ++v) {
                const std::int64_t common = std::transform_reduce(a[u].begin(), a[u].end(), a[v].begin(), std::int64_t{0});
                (u == v ? degrees : a[u][v] != 0 ? joined : apart).insert(common);
                const auto d = paths.distance[u][v];
                connected = connected && d.has_value();
                std::pair<std::int64_t, std::int64_t> pair{0, 0};
                for (std::size_t w = 0; w < n; ++w) {
                    if (a[v][w] != 0 && d) {
                        pair.first += paths.distance[u][w] == *d + 1 ? 1 : 0;
                        pair.second += paths.distance[u][w] == *d - 1 ? 1 : 0;
                    }
                }
                counts[d.value_or(-1)].insert(pair);
            }
        }
        const bool strongly = degrees.size() == 1 && joined.size() == 1 && apart.size() == 1;
        if (s.has_value() != strongly || (s && (std::cmp_not_equal(s->degree, *degrees.begin()) || std::cmp_not_equal(s->joined, *joined.begin()) || std::cmp_not_equal(s->apart, *apart.begin())))) {
            return "strongly regular";
        }
        const bool by_distance = n > 0 && connected && std::ranges::all_of(counts | std::views::values, [](const auto& c) { return c.size() == 1; });
        if (array.has_value() != by_distance) {
            return "distance-regular";
        }
        return verdict(!array || (array->onward.size() == counts.size() && std::ranges::equal(counts | std::views::values, std::views::zip(array->onward, array->back), [](const auto& c, const auto& p) {
            return std::cmp_equal(c.begin()->first, std::get<0>(p)) && std::cmp_equal(c.begin()->second, std::get<1>(p));
        })), "the array");
    }, graph_operations::adjacency_matrix(g), strong_regularity(g), intersection_array(g), floyd_warshall(g));
}
auto circulants() -> fuzz::Domain<Graph> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = 2 + s.below(9);
        std::vector<std::size_t> offsets{1 + s.below(n - 1)};
        offsets.push_back(1 + s.below(n - 1));
        offsets.push_back(1 + s.below(n - 1));
        return fuzz::built(circulant_graph(n, offsets));
    }, .simpler = fuzz::simpler_graphs};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::graphs({.most_vertices = 8, .most_edges = 14, .shape = GraphShape::either, .weights = fuzz::mixed(integers(-3, 9), fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::max(), std::numeric_limits<std::int64_t>::min()}), 0.05), .fewest_vertices = 0});
    const auto plain = fuzz::graphs({.most_vertices = 9, .most_edges = 18});
    const auto kinds = fuzz::mapped(integers(0, 3), [](std::int64_t v) { return static_cast<GraphMatrix>(v); });
    const auto values = fuzz::one_of(std::vector<EdgeValue>{EdgeValue::count, EdgeValue::weight});
    return fuzz::Suite("nimblecas.graph_spectra", 200)
        .function("graph_spectrum", [](const Graph& g, GraphMatrix m, EdgeValue v) { return graph_spectrum(g, m, v).transform([](const GraphSpectrum& s) { return std::pair{s.values, s.vectors}; }); }, any, kinds, values)
        .function("graph_characteristic_polynomial", graph_characteristic_polynomial, any, kinds, values)
        .function("are_cospectral", are_cospectral, any, any, kinds)
        .function("fiedler_cut", [](const Graph& g, EdgeValue v) { return fiedler_cut(g, v).transform([](const FiedlerCut& c) { return std::tuple{c.connectivity, c.vector, c.side}; }); }, any, values)
        .function("spectral_numbers", [](const Graph& g, EdgeValue v) { return spectral_numbers(g, v).transform([](const SpectralNumbers& s) { return std::tuple{s.radius, s.energy, s.estrada}; }); }, any, values)
        .function("spectral_bounds", spectral_bounds, any)
        .function("effective_resistances", effective_resistances, any, values)
        .function("kirchhoff_index", kirchhoff_index, fuzz::graphs({.most_vertices = 5, .most_edges = 9, .weights = integers(0, 5)}), values)
        .function("strong_regularity", strong_regularity, any)
        .function("intersection_array", intersection_array, any)
        .law("vectors", vectors, plain, integers(0, 3))
        .law("polynomial", polynomial, plain, integers(0, 2))
        .law("renamed", renamed, fuzz::graphs({.most_vertices = 8, .most_edges = 16, .shape = GraphShape::either}), integers(0, 999'999))
        .law("fiedler", fiedler, fuzz::graphs({.most_vertices = 9, .most_edges = 18, .fewest_vertices = 2}))
        .law("bounds", bounds, fuzz::graphs({.most_vertices = 9, .most_edges = 20, .simple = true}))
        .law("bounds_regular", bounds, circulants())
        .law("resistances", resistances, plain)
        .law("regular_by_definition", regular_by_definition, circulants())
        .law("irregular", regular_by_definition, fuzz::graphs({.most_vertices = 6, .most_edges = 10, .simple = true}))
        .run();
}
