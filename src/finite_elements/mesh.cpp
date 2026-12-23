// Meshes of nimblecas.finite_elements: generation, checks and refinement.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_elements;

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.sparse_solvers;

namespace nimblecas {

namespace fe_detail {

auto minus(const FePoint& a, const FePoint& b) -> FePoint {
    const auto& [ax, ay, az] = a;
    const auto& [bx, by, bz] = b;
    return {ax - bx, ay - by, az - bz};
}
auto dot(const FePoint& a, const FePoint& b) -> double { return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0); }
auto cross(const FePoint& a, const FePoint& b) -> FePoint {
    const auto& [ax, ay, az] = a;
    const auto& [bx, by, bz] = b;
    return {ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx};
}
auto centroid(const SimplexMesh& mesh, const std::array<std::size_t, 4>& cell) -> FePoint {
    FePoint out{};
    for (const std::size_t v : cell | std::views::take(mesh.dimension + 1)) {
        for (const auto& [slot, x] : std::views::zip(out, mesh.vertices[v])) {
            slot += x / static_cast<double>(mesh.dimension + 1);
        }
    }
    return out;
}

// With a unit third edge in the plane both dimensions have the same formulas.
auto cell_shape(const SimplexMesh& mesh, const std::array<std::size_t, 4>& cell) -> CellShape {
    const auto& [v0, v1, v2, v3] = cell;
    const FePoint& origin = mesh.vertices[v0];
    const FePoint e1 = minus(mesh.vertices[v1], origin);
    const FePoint e2 = minus(mesh.vertices[v2], origin);
    const FePoint e3 = mesh.dimension == 3 ? minus(mesh.vertices[v3], origin) : FePoint{0, 0, 1};
    const double volume = dot(e1, cross(e2, e3));
    const auto scaled = [&](const FePoint& p) {
        const auto& [x, y, z] = p;
        return FePoint{x / volume, y / volume, z / volume};
    };
    const FePoint g1 = scaled(cross(e2, e3));
    const FePoint g2 = scaled(cross(e3, e1));
    const FePoint g3 = mesh.dimension == 3 ? scaled(cross(e1, e2)) : FePoint{};
    const FePoint g0 = minus(minus(minus(FePoint{}, g1), g2), g3);
    return {.measure = std::abs(volume) / (mesh.dimension == 3 ? 6 : 2), .slopes = {g0, g1, g2, g3}};
}

auto good_mesh(const SimplexMesh& mesh) -> bool {
    const std::size_t n = mesh.vertices.size();
    const auto ordinary = [&](const FePoint& p) {
        return std::ranges::all_of(p, [](double v) { return std::abs(v) <= 1e60; }) && (mesh.dimension == 3 || p.back() == 0);
    };
    return (mesh.dimension == 2 || mesh.dimension == 3) && !mesh.cells.empty() && mesh.cells.size() <= kMaxMeshCells && std::ranges::all_of(mesh.vertices, ordinary) &&
           std::ranges::all_of(mesh.cells, [&](const std::array<std::size_t, 4>& cell) {
               const auto used = cell | std::views::take(mesh.dimension + 1);
               if (std::ranges::any_of(used, [n](std::size_t v) { return v >= n; })) {
                   return false;
               }
               double longest = 0;
               for (const std::size_t a : used) {
                   for (const std::size_t b : used) {
                       const FePoint e = minus(mesh.vertices[a], mesh.vertices[b]);
                       longest = std::max(longest, std::sqrt(dot(e, e)));
                   }
               }
               return longest > 1e-60 && cell_shape(mesh, cell).measure > 1e-12 * std::pow(longest, static_cast<double>(mesh.dimension));
           });
}

auto facet_vertices(std::size_t dimension, const std::array<std::size_t, 4>& cell, std::size_t i) -> std::array<std::size_t, 3> {
    std::array<std::size_t, 3> out{};
    auto slot = out.begin();
    for (std::size_t k = 0; k <= dimension; ++k) {
        if (k != i) {
            *slot++ = cell.at(k);
        }
    }
    return out;
}
auto facet_measure(const SimplexMesh& mesh, const std::array<std::size_t, 3>& facet) -> double {
    const auto& [a, b, c] = facet;
    const FePoint side = minus(mesh.vertices[b], mesh.vertices[a]);
    if (mesh.dimension == 2) {
        return std::sqrt(dot(side, side));
    }
    const FePoint normal = cross(side, minus(mesh.vertices[c], mesh.vertices[a]));
    return std::sqrt(dot(normal, normal)) / 2;
}
auto facets_of(const SimplexMesh& mesh) -> FacetMap {
    FacetMap out;
    for (std::size_t c = 0; const auto& cell : mesh.cells) {
        for (std::size_t i = 0; i <= mesh.dimension; ++i) {
            auto key = facet_vertices(mesh.dimension, cell, i);
            std::ranges::sort(key | std::views::take(mesh.dimension));
            out[key].emplace_back(c, i);
        }
        ++c;
    }
    return out;
}

}  // namespace fe_detail

namespace {

using namespace fe_detail;
using Cell = std::array<std::size_t, 4>;
using Edge = std::pair<std::size_t, std::size_t>;

auto edge(std::size_t a, std::size_t b) -> Edge { return {std::min(a, b), std::max(a, b)}; }
auto middle(const FePoint& a, const FePoint& b) -> FePoint {
    FePoint out{};
    for (const auto& [slot, x, y] : std::views::zip(out, a, b)) {
        slot = std::midpoint(x, y);
    }
    return out;
}
auto positive(double v) -> bool { return v >= 1e-50 && v <= 1e50; }

// New vertices at the midpoints of edges, and the interpolation to them.
class Midpoints {
public:
    explicit Midpoints(const SimplexMesh& mesh) : mesh_{.dimension = mesh.dimension, .vertices = mesh.vertices, .cells = {}} {
        for (std::size_t i = 0; i < mesh.vertices.size(); ++i) {
            rows_.push_back({{i, 1.0}});
        }
    }
    auto operator()(std::size_t a, std::size_t b) -> std::size_t {
        const auto [at, fresh] = known_.try_emplace(edge(a, b), mesh_.vertices.size());
        if (fresh) {
            const FePoint between = middle(mesh_.vertices.at(a), mesh_.vertices.at(b));
            mesh_.vertices.push_back(between);
            // The ends may be new themselves after repeated bisection.
            std::map<std::size_t, double> row;
            for (const std::size_t end : {a, b}) {
                for (const auto& [column, value] : rows_.at(end)) {
                    row[column] += value / 2;
                }
            }
            rows_.emplace_back(row.begin(), row.end());
        }
        return at->second;
    }
    auto add(const Cell& cell) -> void { mesh_.cells.push_back(cell); }
    [[nodiscard]] auto finish(std::size_t columns) const -> RefinedMesh {
        RefinedMesh out{.mesh = mesh_, .prolongation = {.rows = {}, .columns = columns}};
        for (const auto& row : rows_) {
            auto& entries = out.prolongation.rows.rows.emplace_back();
            for (const auto& [column, value] : row) {
                entries.push_back({column, value});
            }
        }
        return out;
    }

private:
    SimplexMesh mesh_;
    std::map<Edge, std::size_t> known_;
    std::vector<std::vector<std::pair<std::size_t, double>>> rows_;
};

}  // namespace

auto rectangle_mesh(double width, double height, std::size_t nx, std::size_t ny) -> Result<SimplexMesh> {
    if (!positive(width) || !positive(height) || nx == 0 || ny == 0 || nx > kMaxMeshCells / 2 / ny) {
        return make_error<SimplexMesh>(MathError::domain_error);
    }
    SimplexMesh out;
    for (std::size_t j = 0; j <= ny; ++j) {
        for (std::size_t i = 0; i <= nx; ++i) {
            out.vertices.push_back({width * static_cast<double>(i) / static_cast<double>(nx), height * static_cast<double>(j) / static_cast<double>(ny), 0});
        }
    }
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t a = j * (nx + 1) + i;
            const std::size_t b = a + nx + 1;
            // Diagonals alternate, so the pattern has no direction.
            if ((i + j) % 2 == 0) {
                out.cells.push_back({a, a + 1, b + 1});
                out.cells.push_back({a, b + 1, b});
            } else {
                out.cells.push_back({a, a + 1, b});
                out.cells.push_back({a + 1, b + 1, b});
            }
        }
    }
    return good_mesh(out) ? Result<SimplexMesh>{std::move(out)} : make_error<SimplexMesh>(MathError::domain_error);
}

auto box_mesh(const FePoint& lengths, const std::array<std::size_t, 3>& counts) -> Result<SimplexMesh> {
    const auto [nx, ny, nz] = counts;
    if (!std::ranges::all_of(lengths, positive) || std::ranges::any_of(counts, [](std::size_t n) { return n == 0 || n > 10'000; }) || nx * ny * nz > kMaxMeshCells / 6) {
        return make_error<SimplexMesh>(MathError::domain_error);
    }
    SimplexMesh out{.dimension = 3};
    const auto at = [&](const std::array<std::size_t, 3>& corner) {
        const auto& [i, j, k] = corner;
        return (k * (ny + 1) + j) * (nx + 1) + i;
    };
    const auto& [lx, ly, lz] = lengths;
    const auto place = [](double length, std::size_t i, std::size_t n) { return length * static_cast<double>(i) / static_cast<double>(n); };
    for (std::size_t k = 0; k <= nz; ++k) {
        for (std::size_t j = 0; j <= ny; ++j) {
            for (std::size_t i = 0; i <= nx; ++i) {
                out.vertices.push_back({place(lx, i, nx), place(ly, j, ny), place(lz, k, nz)});
            }
        }
    }
    // One tetrahedron for each order in which the axes are walked from corner to corner.
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                std::array<std::size_t, 3> axes{0, 1, 2};
                do {
                    std::array<std::size_t, 3> corner{i, j, k};
                    Cell cell{at(corner)};
                    for (const auto& [slot, axis] : std::views::zip(cell | std::views::drop(1), axes)) {
                        ++corner.at(axis);
                        slot = at(corner);
                    }
                    out.cells.push_back(cell);
                } while (std::ranges::next_permutation(axes).found);
            }
        }
    }
    return good_mesh(out) ? Result<SimplexMesh>{std::move(out)} : make_error<SimplexMesh>(MathError::domain_error);
}

auto disk_mesh(double radius, std::size_t rings) -> Result<SimplexMesh> {
    if (!positive(radius) || rings == 0 || rings > 800) {
        return make_error<SimplexMesh>(MathError::domain_error);
    }
    SimplexMesh out;
    out.vertices.push_back({});
    // Ring r has 6 r vertices, the first at angle 0.
    const auto vertex = [](std::size_t r, std::size_t k) { return r == 0 ? std::size_t{0} : 1 + 3 * r * (r - 1) + k % (6 * r); };
    for (std::size_t r = 1; r <= rings; ++r) {
        const double at = radius * static_cast<double>(r) / static_cast<double>(rings);
        for (std::size_t k = 0; k < 6 * r; ++k) {
            const double angle = std::numbers::pi * static_cast<double>(k) / static_cast<double>(3 * r);
            out.vertices.push_back({at * std::cos(angle), at * std::sin(angle), 0});
        }
        for (std::size_t sector = 0; sector < 6; ++sector) {
            for (std::size_t k = 0; k < r; ++k) {
                const std::size_t outer = vertex(r, sector * r + k);
                const std::size_t next = vertex(r, sector * r + k + 1);
                const std::size_t inner = vertex(r - 1, sector * (r - 1) + k);
                out.cells.push_back({outer, next, inner});
                if (k + 1 < r) {
                    out.cells.push_back({next, vertex(r - 1, sector * (r - 1) + k + 1), inner});
                }
            }
        }
    }
    return out;
}

auto select_cells(const SimplexMesh& mesh, const std::function<bool(const FePoint&)>& keep) -> Result<SimplexMesh> {
    if (!good_mesh(mesh) || !keep) {
        return make_error<SimplexMesh>(MathError::domain_error);
    }
    SimplexMesh out{.dimension = mesh.dimension};
    std::map<std::size_t, std::size_t> renamed;
    for (Cell cell : mesh.cells) {
        if (!keep(centroid(mesh, cell))) {
            continue;
        }
        for (std::size_t& v : cell | std::views::take(mesh.dimension + 1)) {
            const auto [at, fresh] = renamed.try_emplace(v, out.vertices.size());
            if (fresh) {
                out.vertices.push_back(mesh.vertices[v]);
            }
            v = at->second;
        }
        out.cells.push_back(cell);
    }
    return out.cells.empty() ? make_error<SimplexMesh>(MathError::domain_error) : Result<SimplexMesh>{std::move(out)};
}

auto check_mesh(const SimplexMesh& mesh) -> Result<MeshSummary> {
    if (!good_mesh(mesh)) {
        return make_error<MeshSummary>(MathError::domain_error);
    }
    MeshSummary out{.shape = 1};
    const auto dimension = static_cast<double>(mesh.dimension);
    for (const Cell& cell : mesh.cells) {
        const double measure = cell_shape(mesh, cell).measure;
        double surface = 0;
        double longest = 0;
        for (std::size_t i = 0; i <= mesh.dimension; ++i) {
            surface += facet_measure(mesh, facet_vertices(mesh.dimension, cell, i));
            for (std::size_t j = 0; j < i; ++j) {
                const FePoint e = minus(mesh.vertices[cell.at(i)], mesh.vertices[cell.at(j)]);
                longest = std::max(longest, std::sqrt(dot(e, e)));
            }
        }
        out.measure += measure;
        out.diameter = std::max(out.diameter, longest);
        out.shape = std::min(out.shape, dimension * dimension * measure / surface / longest);  // the inscribed radius is dimension V / S
    }
    for (const auto& [key, cells] : facets_of(mesh)) {
        if (cells.size() > 2) {
            return make_error<MeshSummary>(MathError::domain_error);
        }
        out.boundary_facets += cells.size() == 1 ? 1 : 0;
    }
    return out;
}

auto refine_mesh(const SimplexMesh& mesh) -> Result<RefinedMesh> {
    if (!good_mesh(mesh) || mesh.cells.size() > kMaxMeshCells / 8) {
        return make_error<RefinedMesh>(MathError::domain_error);
    }
    Midpoints mid(mesh);
    for (const Cell& cell : mesh.cells) {
        const auto [a, b, c, d] = cell;
        const std::size_t ab = mid(a, b);
        const std::size_t ac = mid(a, c);
        const std::size_t bc = mid(b, c);
        if (mesh.dimension == 2) {
            for (const Cell& child : {Cell{a, ab, ac}, Cell{ab, b, bc}, Cell{ac, bc, c}, Cell{ab, bc, ac}}) {
                mid.add(child);
            }
            continue;
        }
        const std::size_t ad = mid(a, d);
        const std::size_t bd = mid(b, d);
        const std::size_t cd = mid(c, d);
        // Bey's order of the vertices keeps the number of shapes bounded over repeated refinement.
        for (const Cell& child : {Cell{a, ab, ac, ad}, Cell{ab, b, bc, bd}, Cell{ac, bc, c, cd}, Cell{ad, bd, cd, d}, Cell{ab, ac, ad, bd}, Cell{ab, ac, bc, bd},
                                  Cell{ac, ad, bd, cd}, Cell{ac, bc, bd, cd}}) {
            mid.add(child);
        }
    }
    return mid.finish(mesh.vertices.size());
}

auto bisect_cells(const SimplexMesh& mesh, std::span<const std::size_t> marked) -> Result<RefinedMesh> {
    if (!good_mesh(mesh) || std::ranges::any_of(marked, [&](std::size_t c) { return c >= mesh.cells.size(); })) {
        return make_error<RefinedMesh>(MathError::domain_error);
    }
    // Edges are ordered by length and then by their ends, which all cells around an edge agree on.
    const auto key = [&](const Edge& e) {
        const FePoint d = minus(mesh.vertices[e.first], mesh.vertices[e.second]);
        return std::pair{dot(d, d), e};
    };
    std::vector<std::vector<Edge>> cell_edges;
    std::map<Edge, std::vector<std::size_t>> around;
    for (std::size_t c = 0; const Cell& cell : mesh.cells) {
        auto& list = cell_edges.emplace_back();
        for (std::size_t i = 0; i <= mesh.dimension; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                list.push_back(edge(cell.at(i), cell.at(j)));
            }
        }
        std::ranges::sort(list, std::ranges::greater{}, key);
        for (const Edge& e : list) {
            around[e].push_back(c);
        }
        ++c;
    }
    // A cell with a split edge has its longest edge split.
    std::set<Edge> split;
    std::vector<std::size_t> pending(marked.begin(), marked.end());
    while (!pending.empty()) {
        const std::size_t c = pending.back();
        pending.pop_back();
        const Edge& longest = cell_edges.at(c).front();
        if (split.insert(longest).second) {
            pending.append_range(around.at(longest));
        }
    }
    Midpoints mid(mesh);
    const auto divide = [&](auto&& self, const Cell& cell, std::span<const Edge> todo) -> void {
        const auto has = [&](std::size_t v) { return std::ranges::contains(cell | std::views::take(mesh.dimension + 1), v); };
        // Edges of the parent that this part still has whole, longest first.
        const auto next = std::ranges::find_if(todo, [&](const Edge& e) { return has(e.first) && has(e.second); });
        if (next == todo.end()) {
            mid.add(cell);
            return;
        }
        const std::size_t m = mid(next->first, next->second);
        for (const std::size_t end : {next->first, next->second}) {
            Cell child = cell;
            std::ranges::replace(child | std::views::take(mesh.dimension + 1), end, m);
            self(self, child, todo.subspan(static_cast<std::size_t>(std::distance(todo.begin(), next)) + 1));
        }
    };
    for (const auto& [cell, list] : std::views::zip(mesh.cells, cell_edges)) {
        std::vector<Edge> todo;
        std::ranges::copy_if(list, std::back_inserter(todo), [&](const Edge& e) { return split.contains(e); });
        divide(divide, cell, todo);
    }
    return mid.finish(mesh.vertices.size());
}

}  // namespace nimblecas
