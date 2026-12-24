// NimbleCAS Green functions of graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_green;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.graph_operations;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

constexpr std::size_t kMostVertices = 128;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }

auto laplacian(const Graph& g, EdgeValue value) -> Result<ExactRows> {
    const bool positive = value == EdgeValue::count || std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight > 0; });
    return require(!g.is_directed() && g.vertex_count() >= 1 && positive)
        .and_then([&] { return require(g.vertex_count() <= kMostVertices, MathError::not_implemented); })
        .and_then([&] { return graph_operations::laplacian_matrix(g, value); })
        .transform([](const auto& rows) {
            ExactRows out;
            for (const auto& row : rows) {
                out.push_back(row | std::views::transform([](std::int64_t v) { return BigRational::from_int(v); }) | std::ranges::to<std::vector>());
            }
            return out;
        });
}
auto rows_of(const BigMatrix& m) -> ExactRows {
    ExactRows out;
    for (const std::size_t i : indices(m.rows())) {
        out.push_back(indices(m.cols()) | std::views::transform([&](std::size_t j) { return m.at(i, j); }) | std::ranges::to<std::vector>());
    }
    return out;
}
auto unit(std::size_t n) -> ExactRows { return rows_of(BigMatrix::identity(n)); }
// a^-1. A singular matrix is a domain_error here.
auto inverted(const ExactRows& a) -> Result<ExactRows> {
    if (a.empty()) {
        return a;
    }
    return BigMatrix::from_rows(a).and_then([&](const BigMatrix& m) { return m.solve(BigMatrix::identity(a.size())); }).transform(rows_of).transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
}
auto part(const ExactRows& m, const std::vector<Vertex>& rows, const std::vector<Vertex>& columns) -> ExactRows {
    ExactRows out;
    for (const Vertex u : rows) {
        out.push_back(columns | std::views::transform([&](Vertex v) { return m[u][v]; }) | std::ranges::to<std::vector>());
    }
    return out;
}
auto dot(const std::vector<BigRational>& a, const std::vector<BigRational>& b) -> BigRational {
    return std::ranges::fold_left(std::views::zip(a, b), BigRational{}, [](const BigRational& sum, const auto& p) { return sum.add(std::get<0>(p).multiply(std::get<1>(p))); });
}
auto column(const ExactRows& m, std::size_t j) -> std::vector<BigRational> {
    return m | std::views::transform([&](const auto& row) { return row[j]; }) | std::ranges::to<std::vector>();
}

}  // namespace

auto laplacian_pseudo_inverse(const Graph& g, EdgeValue value) -> Result<ExactRows> {
    return zip_results(laplacian(g, value), connected_components(g)).and_then(unpacked([](const ExactRows& l, const Components& c) {
        const std::size_t n = l.size();
        std::map<std::size_t, std::int64_t> sizes;
        for (const Vertex v : indices(n)) {
            ++sizes[c.label[v]];
        }
        return try_transform(indices(n), [&](Vertex u) { return BigRational::from_int(sizes.at(c.label[u])).reciprocal(); }).and_then([&](const std::vector<BigRational>& share) {
            // J is 1 / size inside of each component, and the pseudo-inverse is (L + J)^-1 - J.
            const auto with_share = [&](ExactRows m, bool added) {
                for (const Vertex u : indices(n)) {
                    for (const Vertex v : indices(n)) {
                        if (c.label[u] == c.label[v]) {
                            m[u][v] = added ? m[u][v].add(share[u]) : m[u][v].subtract(share[u]);
                        }
                    }
                }
                return m;
            };
            return inverted(with_share(l, true)).transform([&](ExactRows p) { return with_share(std::move(p), false); });
        });
    }));
}
auto graph_resolvent(const Graph& g, const BigRational& shift, EdgeValue value) -> Result<ExactRows> {
    return laplacian(g, value).and_then([&](ExactRows l) {
        for (auto&& [i, row] : std::views::enumerate(l)) {
            BigRational& entry = row[static_cast<std::size_t>(i)];
            entry = entry.add(shift);
        }
        return inverted(l);
    });
}

auto graph_dirichlet_green(const Graph& g, std::vector<Vertex> boundary, EdgeValue value) -> Result<DirichletGreen> {
    std::ranges::sort(boundary);
    const bool good = !boundary.empty() && std::ranges::adjacent_find(boundary) == boundary.end() && boundary.back() < g.vertex_count();
    return require(good).and_then([&] { return laplacian(g, value); }).and_then([&](const ExactRows& l) {
        DirichletGreen d{.interior = {}, .boundary = std::move(boundary), .green = {}, .measure = {}, .response = {}};
        std::ranges::copy_if(indices(l.size()), std::back_inserter(d.interior), [&](Vertex v) { return !std::ranges::binary_search(d.boundary, v); });
        // The inner part of L is singular when a component has no vertex of the boundary.
        return inverted(part(l, d.interior, d.interior)).transform([&](ExactRows green) {
            const ExactRows across = part(l, d.interior, d.boundary);
            const std::size_t edge = d.boundary.size();
            for (const auto& row : green) {
                d.measure.push_back(indices(edge) | std::views::transform([&](std::size_t b) { return dot(row, column(across, b)).negate(); }) | std::ranges::to<std::vector>());
            }
            // L on the boundary, and what comes through the interior.
            d.response = part(l, d.boundary, d.boundary);
            for (const std::size_t a : indices(edge)) {
                const auto inwards = column(across, a);
                for (const std::size_t b : indices(edge)) {
                    d.response[a][b] = d.response[a][b].add(dot(inwards, column(d.measure, b)));
                }
            }
            d.green = std::move(green);
            return std::move(d);
        });
    });
}

auto solve_graph_dirichlet(const Graph& g, const std::vector<std::pair<Vertex, BigRational>>& boundary, const std::vector<BigRational>& load, EdgeValue value) -> Result<std::vector<BigRational>> {
    return require(load.size() == g.vertex_count()).and_then([&] { return graph_dirichlet_green(g, boundary | std::views::keys | std::ranges::to<std::vector>(), value); }).transform([&](const DirichletGreen& d) {
        std::vector<BigRational> u(load.size());
        for (const auto& [v, given] : boundary) {
            u[v] = given;
        }
        const auto at = [](const std::vector<BigRational>& values, const std::vector<Vertex>& places) { return places | std::views::transform([&](Vertex v) { return values[v]; }) | std::ranges::to<std::vector>(); };
        const auto edge = at(u, d.boundary);
        const auto inner = at(load, d.interior);
        for (const auto& [v, green, measure] : std::views::zip(d.interior, d.green, d.measure)) {
            u[v] = dot(green, inner).add(dot(measure, edge));
        }
        return u;
    });
}
auto solve_graph_poisson(const Graph& g, const std::vector<BigRational>& load, EdgeValue value) -> Result<std::vector<BigRational>> {
    return require(load.size() == g.vertex_count()).and_then([&] { return zip_results(laplacian_pseudo_inverse(g, value), connected_components(g)); }).and_then(unpacked([&](const ExactRows& p, const Components& c) {
        std::map<std::size_t, BigRational> sums;
        for (const auto& [current, label] : std::views::zip(load, c.label)) {
            sums[label] = sums[label].add(current);
        }
        return require(std::ranges::all_of(sums | std::views::values, [](const BigRational& r) { return r.is_zero(); })).transform([&] { return p | std::views::transform([&](const auto& row) { return dot(row, load); }) | std::ranges::to<std::vector>(); });
    }));
}

}  // namespace nimblecas::green
