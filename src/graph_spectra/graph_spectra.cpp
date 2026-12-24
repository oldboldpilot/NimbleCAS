// NimbleCAS spectra of graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_spectra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigeigen;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_operations;
import nimblecas.statbase;

namespace nimblecas::graph_spectra {
namespace {

using graph_operations::IntegerRows;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto undirected(const Graph& g, std::size_t most) -> Result<void> {
    return require(!g.is_directed()).and_then([&] { return require(g.vertex_count() <= most, MathError::not_implemented); });
}
auto is_simple(const Graph& g) -> Result<void> {
    return graph_operations::simple_graph(g).and_then([&](const Graph& s) { return require(s.edge_count() == g.edge_count()); });
}

auto integer_matrix(const Graph& g, GraphMatrix matrix, EdgeValue value) -> Result<IntegerRows> {
    switch (matrix) {
        case GraphMatrix::adjacency: return graph_operations::adjacency_matrix(g, value);
        case GraphMatrix::laplacian: return graph_operations::laplacian_matrix(g, value);
        case GraphMatrix::signless_laplacian: return graph_operations::laplacian_matrix(g, value, true);
        case GraphMatrix::normalized_laplacian: break;
    }
    return std::unexpected(MathError::domain_error);
}

auto real_matrix(const Graph& g, GraphMatrix matrix, EdgeValue value) -> Result<RealMatrix> {
    const bool normalized = matrix == GraphMatrix::normalized_laplacian;
    return integer_matrix(g, normalized ? GraphMatrix::laplacian : matrix, value).and_then([&](const IntegerRows& rows) -> Result<RealMatrix> {
        const std::size_t n = rows.size();
        std::vector<double> scale(n, 1.0);
        for (std::size_t i = 0; i < n && normalized; ++i) {
            if (rows[i][i] < 0) {
                return std::unexpected(MathError::domain_error);
            }
            scale[i] = rows[i][i] == 0 ? 0.0 : 1.0 / std::sqrt(static_cast<double>(rows[i][i]));
        }
        RealMatrix out(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                out.set(i, j, static_cast<double>(rows[i][j]) * scale[i] * scale[j]);
            }
            if (normalized && scale[i] != 0.0) {
                out.set(i, i, 1.0);
            }
        }
        return out;
    });
}

auto exact_matrix(const IntegerRows& rows) -> Result<BigMatrix> {
    std::vector<std::vector<BigRational>> out;
    for (const auto& row : rows) {
        out.push_back(row | std::views::transform([](std::int64_t v) { return BigRational::from_int(v); }) | std::ranges::to<std::vector<BigRational>>());
    }
    return BigMatrix::from_rows(std::move(out));
}

// Distances in edges from u; n for a vertex out of reach.
auto distances_from(const std::vector<std::vector<Vertex>>& at, Vertex u) -> std::vector<std::size_t> {
    std::vector<std::size_t> distance(at.size(), at.size());
    distance[u] = 0;
    std::vector<Vertex> reached{u};
    for (std::size_t i = 0; i < reached.size(); ++i) {
        const Vertex v = reached[i];
        for (const Vertex w : at[v]) {
            if (distance[w] == at.size()) {
                distance[w] = distance[v] + 1;
                reached.push_back(w);
            }
        }
    }
    return distance;
}
auto neighbours(const Graph& g) -> std::vector<std::vector<Vertex>> {
    std::vector<std::vector<Vertex>> at(g.vertex_count());
    for (const Edge& e : g.edges()) {
        at[e.from].push_back(e.to);
        at[e.to].push_back(e.from);
    }
    return at;
}

}  // namespace

auto graph_spectrum(const Graph& g, GraphMatrix matrix, EdgeValue value) -> Result<GraphSpectrum> {
    return undirected(g, 512).and_then([&] { return real_matrix(g, matrix, value); }).and_then([&](const RealMatrix& a) -> Result<GraphSpectrum> {
        if (a.rows() == 0) {
            return GraphSpectrum{};
        }
        return symmetric_eigen(a).transform([](const SymmetricEigen& e) {
            GraphSpectrum s{.values = e.values, .vectors = {}};
            for (std::size_t j = 0; j < e.values.size(); ++j) {
                s.vectors.push_back(e.vectors.column(j));
            }
            return s;
        });
    });
}

auto graph_characteristic_polynomial(const Graph& g, GraphMatrix matrix, EdgeValue value) -> Result<std::vector<BigInt>> {
    return require(!g.is_directed() || matrix != GraphMatrix::signless_laplacian)
        .and_then([&] { return require(g.vertex_count() <= 64, MathError::not_implemented); })
        .and_then([&] { return integer_matrix(g, matrix, value); })
        .and_then(exact_matrix)
        .and_then([](const BigMatrix& m) { return characteristic_polynomial(m); })
        .transform([](const std::vector<BigRational>& p) {
            // The matrix is one of integers, so the coefficients are integers.
            return p | std::views::transform([](const BigRational& c) { return c.numerator(); }) | std::ranges::to<std::vector<BigInt>>();
        });
}

auto are_cospectral(const Graph& g, const Graph& h, GraphMatrix matrix) -> Result<bool> {
    return zip_results(graph_characteristic_polynomial(g, matrix), graph_characteristic_polynomial(h, matrix)).transform(unpacked([](const auto& a, const auto& b) { return a == b; }));
}

auto fiedler_cut(const Graph& g, EdgeValue value) -> Result<FiedlerCut> {
    return require(g.vertex_count() >= 2 && (value == EdgeValue::count || std::ranges::none_of(g.edges(), [](const Edge& e) { return e.weight < 0; })))
        .and_then([&] {
            // Edges of weight 0 join nothing.
            std::vector<Edge> kept(std::from_range, g.edges());
            std::erase_if(kept, [&](const Edge& e) { return value == EdgeValue::weight && e.weight == 0; });
            return Graph::make(g.vertex_count(), std::move(kept));
        })
        .and_then([](const Graph& joined) { return connected_components(joined); })
        .and_then([&](const Components& c) -> Result<FiedlerCut> {
            if (c.count > 1) {
                FiedlerCut cut;
                // A vector of the eigenvalue 0 that is orthogonal to (1, ..., 1).
                const auto first = static_cast<double>(std::ranges::count(c.label, std::size_t{0}));
                const double rest = static_cast<double>(c.label.size()) - first;
                const double length = std::sqrt(first * rest * (first + rest));
                for (const std::size_t label : c.label) {
                    cut.vector.push_back((label == 0 ? -rest : first) / length);
                    cut.side.push_back(label == 0 ? 1 : 0);
                }
                return undirected(g, 512).transform([&] { return std::move(cut); });
            }
            return graph_spectrum(g, GraphMatrix::laplacian, value).transform([](const GraphSpectrum& s) {
                FiedlerCut cut;
                cut.connectivity = std::max(*std::next(s.values.rbegin()), 0.0);
                cut.vector = *std::next(s.vectors.rbegin());
                for (const double x : cut.vector) {
                    cut.side.push_back(x < 0.0 ? 1 : 0);
                }
                return cut;
            });
        });
}

auto spectral_numbers(const Graph& g, EdgeValue value) -> Result<SpectralNumbers> {
    return graph_spectrum(g, GraphMatrix::adjacency, value).and_then([](const GraphSpectrum& s) -> Result<SpectralNumbers> {
        SpectralNumbers out;
        for (const double l : s.values) {
            out.radius = std::max(out.radius, std::abs(l));
            out.energy += std::abs(l);
            out.estrada += std::exp(l);
        }
        return require(std::isfinite(out.estrada) && std::isfinite(out.energy), MathError::overflow).transform([&] { return out; });
    });
}

auto spectral_bounds(const Graph& g) -> Result<SpectralBounds> {
    return undirected(g, 512)
        .and_then([&] { return require(g.edge_count() > 0); })
        .and_then([&] { return is_simple(g); })
        .and_then([&] { return graph_spectrum(g); })
        .transform([&](const GraphSpectrum& s) {
            const double top = s.values.front();
            const double bottom = s.values.back();  // below 0, because the trace is 0
            SpectralBounds b;
            b.fewest_colours = static_cast<std::size_t>(std::ceil(1.0 - top / bottom - 1e-9));
            const auto at = neighbours(g);
            if (std::ranges::all_of(at, [&](const auto& list) { return list.size() == at.front().size(); })) {
                b.most_independent = static_cast<std::size_t>(std::floor(static_cast<double>(at.size()) * -bottom / (top - bottom) + 1e-9));
            }
            return b;
        });
}

auto effective_resistances(const Graph& g, EdgeValue value) -> Result<Resistances> {
    const std::size_t n = g.vertex_count();
    return undirected(g, 64)
        .and_then([&] { return require(value == EdgeValue::count || std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight > 0; })); })
        .and_then([&] { return zip_results(graph_operations::laplacian_matrix(g, value), connected_components(g)); })
        .and_then(unpacked([&](const IntegerRows& rows, const Components& c) {
            // With the first vertex of each component at the potential 0, the inverse G of the rest of the
            // Laplacian gives r(u, v) = G_uu + G_vv - 2 G_uv.
            std::vector<std::optional<std::size_t>> place(n);
            std::set<std::size_t> grounded;
            std::vector<Vertex> kept;
            for (Vertex v = 0; v < n; ++v) {
                if (!grounded.insert(c.label[v]).second) {
                    place[v] = kept.size();
                    kept.push_back(v);
                }
            }
            IntegerRows inner;
            for (const Vertex u : kept) {
                inner.push_back(kept | std::views::transform([&](Vertex v) { return rows[u][v]; }) | std::ranges::to<std::vector<std::int64_t>>());
            }
            const auto inverse = kept.empty() ? Result<BigMatrix>{BigMatrix{}} : exact_matrix(inner).and_then([&](const BigMatrix& m) { return m.solve(BigMatrix::identity(kept.size())); });
            return inverse.transform([&](const BigMatrix& green) {
                const auto entry = [&](Vertex u, Vertex v) { return place[u] && place[v] ? green.at(*place[u], *place[v]) : BigRational{}; };
                Resistances out(n, std::vector<std::optional<BigRational>>(n));
                for (Vertex u = 0; u < n; ++u) {
                    for (Vertex v = 0; v < n; ++v) {
                        if (c.label[u] == c.label[v]) {
                            const BigRational both = entry(u, v);
                            out[u][v] = entry(u, u).add(entry(v, v)).subtract(both).subtract(both);
                        }
                    }
                }
                return out;
            });
        }));
}

auto kirchhoff_index(const Graph& g, EdgeValue value) -> Result<BigRational> {
    return effective_resistances(g, value).and_then([](const Resistances& r) {
        BigRational sum;
        bool connected = !r.empty();
        for (std::size_t u = 0; u < r.size(); ++u) {
            for (std::size_t v = 0; v < u; ++v) {
                connected = connected && r[u][v].has_value();
                sum = sum.add(r[u][v].value_or(BigRational{}));
            }
        }
        return require(connected).transform([&] { return std::move(sum); });
    });
}

auto strong_regularity(const Graph& g) -> Result<std::optional<StrongRegularity>> {
    return intersection_array(g).transform([&](const std::optional<IntersectionArray>& a) -> std::optional<StrongRegularity> {
        const std::size_t n = g.vertex_count();
        if (a && a->onward.size() == 3) {
            const std::size_t degree = a->onward[0];
            return StrongRegularity{.degree = degree, .joined = degree - a->onward[1] - a->back[1], .apart = a->back[2]};
        }
        // Copies of one complete graph: not connected, and no common neighbours of vertices that are not joined.
        const auto at = neighbours(g);
        if (n == 0 || at.front().empty() || at.front().size() + 1 == n) {
            return std::nullopt;
        }
        const std::size_t degree = at.front().size();
        for (Vertex u = 0; u < n; ++u) {
            const auto distance = distances_from(at, u);
            const auto near = std::ranges::count_if(distance, [n](std::size_t d) { return d < n; });
            if (at[u].size() != degree || std::cmp_not_equal(near, degree + 1)) {
                return std::nullopt;
            }
        }
        return StrongRegularity{.degree = degree, .joined = degree - 1, .apart = 0};
    });
}

auto intersection_array(const Graph& g) -> Result<std::optional<IntersectionArray>> {
    using Answer = std::optional<IntersectionArray>;
    return undirected(g, 2048).and_then([&] { return is_simple(g); }).transform([&]() -> Answer {
        const auto at = neighbours(g);
        const std::size_t n = at.size();
        std::vector<std::optional<std::pair<std::size_t, std::size_t>>> known(n);
        for (Vertex u = 0; u < n; ++u) {
            const auto distance = distances_from(at, u);
            for (Vertex v = 0; v < n; ++v) {
                const std::size_t i = distance[v];
                if (i == n) {
                    return std::nullopt;
                }
                const auto count = [&](std::size_t wanted) { return static_cast<std::size_t>(std::ranges::count_if(at[v], [&](Vertex w) { return distance[w] == wanted; })); };
                const std::pair found{count(i + 1), i == 0 ? 0 : count(i - 1)};
                if (known[i].value_or(found) != found) {
                    return std::nullopt;
                }
                known[i] = found;
            }
        }
        IntersectionArray out;
        for (const auto& pair : known) {
            if (pair) {
                out.onward.push_back(pair->first);
                out.back.push_back(pair->second);
            }
        }
        return n == 0 ? Answer{} : Answer{std::move(out)};
    });
}

}  // namespace nimblecas::graph_spectra
