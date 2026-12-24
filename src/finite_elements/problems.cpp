// Spaces, assembly and solution of the problems of nimblecas.finite_elements.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_elements;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.stationary;
import nimblecas.krylov.iteration;
import nimblecas.sparse_solvers;

namespace nimblecas {
namespace {

using namespace fe_detail;
using Cell = std::array<std::size_t, 4>;
using Barycentric = std::array<double, 4>;
using Vector = std::vector<double>;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

auto finite(std::span<const double> x) -> bool { return std::ranges::all_of(x, [](double v) { return std::isfinite(v); }); }
auto add_scaled(FePoint& to, double factor, const FePoint& what) -> void {
    for (const auto& [slot, v] : std::views::zip(to, what)) {
        slot += factor * v;
    }
}
auto value_of(const FeScalar& f, const FePoint& x, double otherwise) -> double { return f ? f(x) : otherwise; }
auto value_of(const FeVector& f, const FePoint& x) -> FePoint { return f ? f(x) : FePoint{}; }

// --- Shape functions ---

// The pairs of vertices whose edges carry the nodes of degree 2, in their order.
auto edge_pairs(std::size_t dimension) -> std::span<const std::pair<std::size_t, std::size_t>> {
    static constexpr std::array<std::pair<std::size_t, std::size_t>, 3> plane{{{0, 1}, {0, 2}, {1, 2}}};
    static constexpr std::array<std::pair<std::size_t, std::size_t>, 6> space{{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
    return dimension == 2 ? std::span<const std::pair<std::size_t, std::size_t>>{plane} : std::span<const std::pair<std::size_t, std::size_t>>{space};
}
struct ShapeValues {
    Vector values;
    std::vector<FePoint> slopes;
};
auto shape_values(const FeSpace& space, const CellShape& cell, const Barycentric& at) -> ShapeValues {
    ShapeValues out;
    const std::size_t corners = space.mesh.dimension + 1;
    for (const auto& [l, slope] : std::views::zip(at, cell.slopes) | std::views::take(corners)) {
        out.values.push_back(space.degree == 1 ? l : l * (2 * l - 1));
        add_scaled(out.slopes.emplace_back(), space.degree == 1 ? 1 : 4 * l - 1, slope);
    }
    if (space.degree == 2) {
        for (const auto& [i, j] : edge_pairs(space.mesh.dimension)) {
            out.values.push_back(4 * at.at(i) * at.at(j));
            FePoint& slope = out.slopes.emplace_back();
            add_scaled(slope, 4 * at.at(j), cell.slopes.at(i));
            add_scaled(slope, 4 * at.at(i), cell.slopes.at(j));
        }
    }
    return out;
}
// The Laplacians of the shape functions, which are constant on a cell.
auto shape_laplacians(const FeSpace& space, const CellShape& cell) -> Vector {
    const std::size_t corners = space.mesh.dimension + 1;
    if (space.degree == 1) {
        return Vector(corners, 0.0);
    }
    Vector out;
    for (const FePoint& slope : cell.slopes | std::views::take(corners)) {
        out.push_back(4 * dot(slope, slope));
    }
    for (const auto& [i, j] : edge_pairs(space.mesh.dimension)) {
        out.push_back(8 * dot(cell.slopes.at(i), cell.slopes.at(j)));
    }
    return out;
}

// --- Quadrature on simplices, with weights that sum to 1 ---

struct SimplexPoint {
    Barycentric at{};
    double weight = 0.0;
};
// Conical products of Gauss-Jacobi rules: exact up to degree 2 n - 1.
auto simplex_rule(std::size_t dimension, std::size_t n) -> Result<std::vector<SimplexPoint>> {
    std::vector<SimplexPoint> out{{.at = {1, 0, 0, 0}, .weight = 1}};
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, dimension + 1)), [&](std::size_t k) -> Result<void> {
        return gauss_jacobi(n, static_cast<double>(dimension - k), 0).transform([&](auto rule) {
            const double total = std::ranges::fold_left(rule.weights, 0.0, std::plus{});
            std::vector<SimplexPoint> next;
            for (const SimplexPoint& p : out) {
                for (const auto& [x, w] : std::views::zip(rule.nodes, rule.weights)) {
                    SimplexPoint q = p;
                    q.at.at(k) = p.at.front() * (1 + x) / 2;  // a part of what is left
                    q.at.front() = p.at.front() * (1 - x) / 2;
                    q.weight *= w / total;
                    next.push_back(q);
                }
            }
            out = std::move(next);
        });
    }).and_then([&]() -> Result<std::vector<SimplexPoint>> { return std::move(out); });
}
auto place(const SimplexMesh& mesh, const Cell& cell, const Barycentric& at) -> FePoint {
    FePoint x{};
    for (const auto& [v, l] : std::views::zip(cell, at) | std::views::take(mesh.dimension + 1)) {
        add_scaled(x, l, mesh.vertices[v]);
    }
    return x;
}
// The points of a facet in the barycentric coordinates of a cell that has it.
auto lift(const SimplexMesh& mesh, const Cell& cell, const std::array<std::size_t, 3>& facet, const Barycentric& on_facet) -> Barycentric {
    Barycentric out{};
    for (const auto& [slot, v] : std::views::zip(out, cell) | std::views::take(mesh.dimension + 1)) {
        for (const auto& [w, l] : std::views::zip(facet, on_facet) | std::views::take(mesh.dimension)) {
            slot += w == v ? l : 0;
        }
    }
    return out;
}
// The nodes on a facet.
auto facet_nodes(const FeSpace& space, std::size_t c, const std::array<std::size_t, 3>& facet) -> std::vector<std::size_t> {
    const Cell& cell = space.mesh.cells[c];
    const auto on = [&](std::size_t local) { return std::ranges::contains(facet | std::views::take(space.mesh.dimension), cell.at(local)); };
    std::vector<std::size_t> out(facet.begin(), std::next(facet.begin(), static_cast<std::ptrdiff_t>(space.mesh.dimension)));
    if (space.degree == 2) {
        for (const auto& [pair, node] : std::views::zip(edge_pairs(space.mesh.dimension), space.cell_nodes[c] | std::views::drop(space.mesh.dimension + 1))) {
            if (on(pair.first) && on(pair.second)) {
                out.push_back(node);
            }
        }
    }
    return out;
}
auto longest_edge(const SimplexMesh& mesh, std::span<const std::size_t> vertices) -> double {
    double out = 0;
    for (const std::size_t a : vertices) {
        for (const std::size_t b : vertices) {
            const FePoint e = minus(mesh.vertices[a], mesh.vertices[b]);
            out = std::max(out, std::sqrt(dot(e, e)));
        }
    }
    return out;
}

auto good_space(const FeSpace& space) -> bool {
    const std::size_t local = space.mesh.dimension == 2 ? (space.degree == 1 ? 3 : 6) : (space.degree == 1 ? 4 : 10);
    const std::size_t n = space.nodes.size();
    const auto below = [n](std::size_t i) { return i < n; };
    return good_mesh(space.mesh) && (space.degree == 1 || space.degree == 2) && space.cell_nodes.size() == space.mesh.cells.size() &&
           std::ranges::all_of(space.cell_nodes, [&](const auto& list) { return list.size() == local && std::ranges::all_of(list, below); }) &&
           std::ranges::all_of(space.boundary_nodes, below) &&
           std::ranges::all_of(space.boundary, [&](const FeSpace::Facet& f) {
               return f.cell < space.mesh.cells.size() &&
                      std::ranges::all_of(f.vertices | std::views::take(space.mesh.dimension), [&](std::size_t v) { return v < space.mesh.vertices.size(); });
           });
}

// --- Linear systems ---

using Fixed = std::vector<std::optional<double>>;

// Puts the fixed values in, symmetrically.
auto eliminate(const SparseRows& a, Vector& load, const Fixed& fixed) -> SparseRows {
    SparseRows out;
    out.rows.reserve(a.rows.size());
    for (std::size_t i = 0; const auto& row : a.rows) {
        std::vector<SparseRows::Entry> kept;
        if (fixed[i]) {
            const auto diagonal = std::ranges::find(row, i, &SparseRows::Entry::column);
            const double scale = diagonal == row.end() || diagonal->value == 0 ? 1 : diagonal->value;
            kept.push_back({i, scale});
            load[i] = scale * *fixed[i];
        } else {
            for (const auto& e : row) {
                if (fixed[e.column]) {
                    load[i] -= e.value * *fixed[e.column];
                } else {
                    kept.push_back(e);
                }
            }
        }
        out.rows.push_back(std::move(kept));
        ++i;
    }
    return out;
}
auto solve_system(const SparseRows& a, const Vector& load, bool symmetric) -> Result<Vector> {
    if (!finite(load)) {
        return domain<Vector>();
    }
    // The direct method is faster for small systems and is the way out when an iteration fails.
    if (a.rows.size() > 400) {
        const auto preconditioner = symmetric ? Multigrid::algebraic(a).transform([](const Multigrid& m) { return m.preconditioner(); }) : ilu0_preconditioner(a);
        const auto x = preconditioner.and_then([&](const MatVec& m) {
            return symmetric ? preconditioned_cg(a, load, m, 1e-12, 200) : preconditioned_gmres(a, load, m, 1e-12, 400, 60);
        });
        const double size = std::sqrt(std::transform_reduce(load.begin(), load.end(), 0.0, std::plus{}, [](double v) { return v * v; }));
        if (x && x->residual <= 1e-10 * size) {
            return x->x;
        }
    }
    return solve_sparse(a, load);
}
auto fixed_values(const FeSpace& space, const std::function<std::optional<double>(const FePoint&)>& dirichlet) -> Result<Fixed> {
    Fixed out(space.nodes.size());
    if (dirichlet) {
        for (const std::size_t i : space.boundary_nodes) {
            out[i] = dirichlet(space.nodes[i]);
            if (out[i] && !std::isfinite(*out[i])) {
                return domain<Fixed>();
            }
        }
    }
    return out;
}
auto interpolate_nodes(const FeSpace& space, const FeScalar& f) -> Result<Vector> {
    Vector out;
    std::ranges::transform(space.nodes, std::back_inserter(out), [&](const FePoint& x) { return value_of(f, x, 0); });
    return finite(out) ? Result<Vector>{std::move(out)} : domain<Vector>();
}

// a u at a point of a cell.
struct FieldValue {
    double value = 0.0;
    FePoint slope{};
};
auto combine(const std::vector<std::size_t>& nodes, const ShapeValues& shape, std::span<const double> u) -> FieldValue {
    FieldValue out;
    for (const auto& [i, value, slope] : std::views::zip(nodes, shape.values, shape.slopes)) {
        out.value += u[i] * value;
        add_scaled(out.slope, u[i], slope);
    }
    return out;
}

}  // namespace

// --- Spaces ------------------------------------------------------------------------------

auto make_space(const SimplexMesh& mesh, std::size_t degree) -> Result<FeSpace> {
    if (!good_mesh(mesh) || (degree != 1 && degree != 2)) {
        return domain<FeSpace>();
    }
    FeSpace out{.mesh = mesh, .degree = degree, .nodes = mesh.vertices};
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> edges;
    for (const Cell& cell : mesh.cells) {
        auto& nodes = out.cell_nodes.emplace_back(cell.begin(), std::next(cell.begin(), static_cast<std::ptrdiff_t>(mesh.dimension) + 1));
        if (degree == 1) {
            continue;
        }
        for (const auto& [i, j] : edge_pairs(mesh.dimension)) {
            const auto [a, b] = std::minmax(cell.at(i), cell.at(j));
            const auto [at, fresh] = edges.try_emplace({a, b}, out.nodes.size());
            if (fresh) {
                FePoint middle{};
                add_scaled(middle, 0.5, mesh.vertices[a]);
                add_scaled(middle, 0.5, mesh.vertices[b]);
                out.nodes.push_back(middle);
            }
            nodes.push_back(at->second);
        }
    }
    std::set<std::size_t> boundary;
    for (const auto& [key, cells] : facets_of(mesh)) {
        if (cells.size() > 2) {
            return domain<FeSpace>();
        }
        if (cells.size() == 1) {
            const std::size_t c = cells.front().first;
            out.boundary.push_back({.vertices = key, .cell = c});
            boundary.insert_range(facet_nodes(out, c, key));
        }
    }
    out.boundary_nodes.assign(boundary.begin(), boundary.end());
    return out;
}

auto evaluate_fe(const FeSpace& space, std::span<const double> u, const FePoint& x) -> Result<double> {
    if (!good_space(space) || u.size() != space.nodes.size() || !finite(x) || (space.mesh.dimension == 2 && x.back() != 0)) {
        return domain<double>();
    }
    for (const auto& [cell, nodes] : std::views::zip(space.mesh.cells, space.cell_nodes)) {
        const CellShape shape = cell_shape(space.mesh, cell);
        const FePoint from = minus(x, space.mesh.vertices[cell.front()]);
        Barycentric at{};
        bool inside = true;
        for (std::size_t k = 0; k <= space.mesh.dimension; ++k) {
            at.at(k) = (k == 0 ? 1 : 0) + dot(shape.slopes.at(k), from);
            inside = inside && at.at(k) >= -1e-12;
        }
        if (inside) {
            const double value = combine(nodes, shape_values(space, shape, at), u).value;
            return std::isfinite(value) ? Result<double>{value} : domain<double>();
        }
    }
    return domain<double>();
}

auto cell_points(const FeSpace& space, std::size_t cell, std::size_t points) -> Result<std::vector<FePointValues>> {
    using Out = std::vector<FePointValues>;
    if (cell >= space.mesh.cells.size() || cell >= space.cell_nodes.size() || points == 0 || points > 20) {
        return domain<Out>();
    }
    return simplex_rule(space.mesh.dimension, points).transform([&](const std::vector<SimplexPoint>& rule) {
        const CellShape shape = cell_shape(space.mesh, space.mesh.cells[cell]);
        Out out;
        for (const auto& [at, part] : rule) {
            ShapeValues s = shape_values(space, shape, at);
            out.push_back({.weight = part * shape.measure, .place = place(space.mesh, space.mesh.cells[cell], at), .values = std::move(s.values), .slopes = std::move(s.slopes)});
        }
        return out;
    });
}
auto facet_points(const FeSpace& space, std::size_t facet, std::size_t points) -> Result<std::vector<FePointValues>> {
    using Out = std::vector<FePointValues>;
    if (facet >= space.boundary.size() || space.boundary[facet].cell >= space.mesh.cells.size() || points == 0 || points > 20) {
        return domain<Out>();
    }
    return simplex_rule(space.mesh.dimension - 1, points).transform([&](const std::vector<SimplexPoint>& rule) {
        const FeSpace::Facet& f = space.boundary[facet];
        const Cell& cell = space.mesh.cells[f.cell];
        const CellShape shape = cell_shape(space.mesh, cell);
        const double measure = facet_measure(space.mesh, f.vertices);
        Out out;
        for (const auto& [on_facet, part] : rule) {
            const Barycentric at = lift(space.mesh, cell, f.vertices, on_facet);
            ShapeValues s = shape_values(space, shape, at);
            out.push_back({.weight = part * measure, .place = place(space.mesh, cell, at), .values = std::move(s.values), .slopes = std::move(s.slopes)});
        }
        return out;
    });
}

auto fe_error(const FeSpace& space, std::span<const double> u, const FeScalar& exact, const FeVector& gradient) -> Result<FeError> {
    if (!good_space(space) || u.size() != space.nodes.size() || !exact || !gradient) {
        return domain<FeError>();
    }
    return simplex_rule(space.mesh.dimension, space.degree + 4).and_then([&](const std::vector<SimplexPoint>& rule) -> Result<FeError> {
        FeError sum;
        for (const auto& [cell, nodes] : std::views::zip(space.mesh.cells, space.cell_nodes)) {
            const CellShape shape = cell_shape(space.mesh, cell);
            for (const auto& [at, weight] : rule) {
                const FePoint x = place(space.mesh, cell, at);
                const FieldValue here = combine(nodes, shape_values(space, shape, at), u);
                const FePoint d = minus(here.slope, gradient(x));
                sum.l2 += weight * shape.measure * std::pow(here.value - exact(x), 2);
                sum.gradient += weight * shape.measure * dot(d, d);
            }
        }
        const FeError out{.l2 = std::sqrt(sum.l2), .gradient = std::sqrt(sum.gradient)};
        return std::isfinite(out.l2) && std::isfinite(out.gradient) ? Result<FeError>{out} : domain<FeError>();
    });
}

// --- Elliptic problems ---------------------------------------------------------------------

auto assemble_elliptic(const FeSpace& space, const EllipticProblem& problem) -> Result<FeSystem> {
    if (!good_space(space)) {
        return domain<FeSystem>();
    }
    const std::size_t n = space.nodes.size();
    const auto rule = simplex_rule(space.mesh.dimension, space.degree + 2);
    const auto facet_rule = simplex_rule(space.mesh.dimension - 1, space.degree + 2);
    const auto fixed = fixed_values(space, problem.dirichlet);
    if (!rule || !facet_rule || !fixed) {
        return domain<FeSystem>();
    }
    std::vector<MatrixEntry> entries;
    Vector load(n, 0.0);
    for (const auto& [cell, nodes] : std::views::zip(space.mesh.cells, space.cell_nodes)) {
        const CellShape shape = cell_shape(space.mesh, cell);
        const Vector laplacians = shape_laplacians(space, shape);
        std::vector<Vector> local(nodes.size(), Vector(nodes.size(), 0.0));
        for (const auto& [at, part] : *rule) {
            const FePoint x = place(space.mesh, cell, at);
            const double w = part * shape.measure;
            const double a = value_of(problem.diffusion, x, 1);
            const FePoint b = value_of(problem.velocity, x);
            const double c = value_of(problem.reaction, x, 0);
            const double f = value_of(problem.source, x, 0);
            if (!(a > 0) || !std::isfinite(a) || !finite(b) || !std::isfinite(c) || !std::isfinite(f)) {
                return domain<FeSystem>();
            }
            // tau = h / (2 |b|) (coth Pe - 1/Pe) with h the length of the cell along the flow.
            double tau = 0;
            const double speed = std::sqrt(dot(b, b));
            if (problem.streamline && speed > 0) {
                double across = 0;
                for (const FePoint& slope : shape.slopes) {
                    across += std::abs(dot(b, slope));
                }
                const double h = 2 * speed / across;
                const double peclet = speed * h / (2 * a * static_cast<double>(space.degree));
                tau = h / (2 * speed) * (peclet < 1e-3 ? peclet / 3 : 1 / std::tanh(peclet) - 1 / peclet);
            }
            const ShapeValues s = shape_values(space, shape, at);
            for (const auto& [i, line, vi, gi] : std::views::zip(nodes, local, s.values, s.slopes)) {
                const double upwind = tau * dot(b, gi);
                load[i] += w * f * (vi + upwind);
                for (const auto& [slot, vj, gj, dj] : std::views::zip(line, s.values, s.slopes, laplacians)) {
                    const double transport = dot(b, gj) + c * vj;
                    slot += w * (a * dot(gi, gj) + transport * vi + upwind * (transport - a * dj));
                }
            }
        }
        for (const auto& [i, line] : std::views::zip(nodes, local)) {
            for (const auto& [j, v] : std::views::zip(nodes, line)) {
                entries.push_back({i, j, v});
            }
        }
    }
    if (problem.robin || problem.flux) {
        for (const FeSpace::Facet& facet : space.boundary) {
            if (std::ranges::all_of(facet_nodes(space, facet.cell, facet.vertices), [&](std::size_t i) { return (*fixed)[i].has_value(); })) {
                continue;
            }
            const Cell& cell = space.mesh.cells[facet.cell];
            const auto& nodes = space.cell_nodes[facet.cell];
            const CellShape shape = cell_shape(space.mesh, cell);
            const double measure = facet_measure(space.mesh, facet.vertices);
            for (const auto& [on_facet, part] : *facet_rule) {
                const Barycentric at = lift(space.mesh, cell, facet.vertices, on_facet);
                const FePoint x = place(space.mesh, cell, at);
                const double r = value_of(problem.robin, x, 0);
                const double h = value_of(problem.flux, x, 0);
                if (!std::isfinite(r) || !std::isfinite(h)) {
                    return domain<FeSystem>();
                }
                const ShapeValues s = shape_values(space, shape, at);
                for (const auto& [i, vi] : std::views::zip(nodes, s.values)) {
                    load[i] += part * measure * h * vi;
                    for (const auto& [j, vj] : std::views::zip(nodes, s.values)) {
                        entries.push_back({i, j, part * measure * r * vi * vj});
                    }
                }
            }
        }
    }
    return assemble_rows(n, n, entries).and_then([&](const SparseRows& matrix) {
        return finite(load) ? Result<FeSystem>{{.matrix = matrix, .load = load}} : domain<FeSystem>();
    });
}

auto assemble_mass(const FeSpace& space, const FeScalar& density) -> Result<SparseRows> {
    if (!good_space(space)) {
        return domain<SparseRows>();
    }
    return simplex_rule(space.mesh.dimension, space.degree + 2).and_then([&](const std::vector<SimplexPoint>& rule) {
        std::vector<MatrixEntry> entries;
        for (const auto& [cell, nodes] : std::views::zip(space.mesh.cells, space.cell_nodes)) {
            const CellShape shape = cell_shape(space.mesh, cell);
            std::vector<Vector> local(nodes.size(), Vector(nodes.size(), 0.0));
            for (const auto& [at, part] : rule) {
                const double w = part * shape.measure * value_of(density, place(space.mesh, cell, at), 1);
                const ShapeValues s = shape_values(space, shape, at);
                for (const auto& [line, vi] : std::views::zip(local, s.values)) {
                    for (const auto& [slot, vj] : std::views::zip(line, s.values)) {
                        slot += w * vi * vj;
                    }
                }
            }
            for (const auto& [i, line] : std::views::zip(nodes, local)) {
                for (const auto& [j, v] : std::views::zip(nodes, line)) {
                    entries.push_back({i, j, v});
                }
            }
        }
        return assemble_rows(space.nodes.size(), space.nodes.size(), entries);
    });
}

auto solve_elliptic(const FeSpace& space, const EllipticProblem& problem) -> Result<Vector> {
    return assemble_elliptic(space, problem).and_then([&](const FeSystem& system) {
        return fixed_values(space, problem.dirichlet).and_then([&](const Fixed& fixed) -> Result<Vector> {
            if (std::ranges::none_of(fixed, [](const auto& v) { return v.has_value(); })) {
                // A constant that the matrix annihilates makes the solution not unique.
                double sum = 0;
                double size = 0;
                for (const auto& row : system.matrix.rows) {
                    double line = 0;
                    for (const auto& e : row) {
                        line += e.value;
                        size = std::max(size, std::abs(e.value));
                    }
                    sum = std::max(sum, std::abs(line));
                }
                if (sum <= 1e-12 * size) {
                    return domain<Vector>();
                }
            }
            Vector load = system.load;
            const SparseRows matrix = eliminate(system.matrix, load, fixed);
            return solve_system(matrix, load, !problem.velocity);
        });
    });
}

// --- Time ------------------------------------------------------------------------------------

namespace {

auto good_time(const TimeStepping& t) -> bool {
    return std::isfinite(t.start) && std::isfinite(t.end) && t.start < t.end && std::isfinite(t.end - t.start) && t.steps >= 1 && t.steps <= 1'000'000 && t.theta >= 0.5 && t.theta <= 1;
}
auto moment(const TimeStepping& t, std::size_t k) -> double {
    return k == t.steps ? t.end : t.start + (t.end - t.start) * static_cast<double>(k) / static_cast<double>(t.steps);
}
auto put(Vector& to, double factor, const Vector& what) -> void {
    for (const auto& [slot, v] : std::views::zip(to, what)) {
        slot += factor * v;
    }
}
auto image(const SparseRows& a, const Vector& x) -> Vector {
    Vector out;
    for (const auto& row : a.rows) {
        out.push_back(std::transform_reduce(row.begin(), row.end(), 0.0, std::plus{}, [&](const auto& e) { return e.value * x[e.column]; }));
    }
    return out;
}

// The end of a time step: its equation and the values that are given there.
struct StepEnd {
    FeSystem system;
    Fixed fixed;
};
auto as_domain_error(MathError) -> MathError { return MathError::domain_error; }
// All failures of the assembly are errors of the problem that was given.
auto assemble_step(const FeSpace& space, const EllipticProblem& problem) -> Result<FeSystem> {
    return assemble_elliptic(space, problem).transform_error(as_domain_error);
}
auto step_end(const FeSpace& space, const EllipticProblem& problem) -> Result<StepEnd> {
    return assemble_step(space, problem).and_then([&](FeSystem system) {
        return fixed_values(space, problem.dirichlet).transform([&](Fixed fixed) { return StepEnd{.system = std::move(system), .fixed = std::move(fixed)}; });
    });
}
auto each_of(const Vector& v, const std::function<double(double)>& f) -> Vector {
    Vector out;
    std::ranges::transform(v, std::back_inserter(out), f);
    return out;
}
auto largest(const Vector& v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
}

// The equation linear u - weight M R(u) = known of a step with the reaction R.
struct ReactionStep {
    const ParabolicProblem& problem;
    const SparseRows& mass;
    const SparseRows& linear;
    const Vector& known;
    const Fixed& fixed;
    double weight = 0.0;
};
struct NewtonState {
    Vector u;
    int rounds = 0;
    bool settled = false;
};
auto newton_step(const ReactionStep& s, const Fixed& still, NewtonState now) -> Result<NewtonState> {
    Vector residual = s.known;
    put(residual, -1, image(s.linear, now.u));
    put(residual, s.weight, image(s.mass, each_of(now.u, s.problem.rate)));
    const Vector slopes = each_of(now.u, s.problem.rate_slope);
    if (!finite(residual) || !finite(slopes)) {
        return domain<NewtonState>();
    }
    SparseRows scaled = s.mass;
    for (auto& row : scaled.rows) {
        std::ranges::for_each(row, [&](auto& e) { e.value *= slopes[e.column]; });
    }
    return add_rows(1, s.linear, -s.weight, scaled, now.u.size())
        .and_then([&](const SparseRows& jacobian) {
            const SparseRows matrix = eliminate(jacobian, residual, still);
            return solve_system(matrix, residual, false);
        })
        .transform([&](const Vector& change) {
            put(now.u, 1, change);
            const bool settled = largest(change) <= 1e-11 * (1 + largest(now.u));
            return NewtonState{.u = std::move(now.u), .rounds = now.rounds + 1, .settled = settled};
        });
}
auto solve_reaction(const ReactionStep& s, Vector start) -> Result<Vector> {
    for (const auto& [slot, value] : std::views::zip(start, s.fixed)) {
        slot = value.value_or(slot);
    }
    Fixed still(start.size());
    std::ranges::transform(s.fixed, still.begin(), [](const auto& v) { return v ? std::optional{0.0} : std::nullopt; });
    return try_while(NewtonState{.u = std::move(start)}, [](const NewtonState& n) { return n.rounds < 30 && !n.settled; },
                     [&](NewtonState n) { return newton_step(s, still, std::move(n)); })
        .and_then([](NewtonState n) { return n.settled ? Result<Vector>{std::move(n.u)} : make_error<Vector>(MathError::not_converged); });
}

struct ParabolicState {
    Vector u;
    FeSystem before;
};
// (M + theta dt K1) u1 - theta dt M R(u1) = known
auto parabolic_step(const ParabolicProblem& problem, const SparseRows& mass, double theta, double dt, bool symmetric, const ParabolicState& from, const StepEnd& end)
    -> Result<Vector> {
    Vector known = image(mass, from.u);
    put(known, -(1 - theta) * dt, image(from.before.matrix, from.u));
    put(known, (1 - theta) * dt, from.before.load);
    put(known, theta * dt, end.system.load);
    if (problem.rate) {
        put(known, (1 - theta) * dt, image(mass, each_of(from.u, problem.rate)));
    }
    if (!finite(known)) {
        return domain<Vector>();
    }
    return add_rows(1, mass, theta * dt, end.system.matrix, from.u.size()).transform_error(as_domain_error).and_then([&](const SparseRows& linear) {
        if (problem.rate) {
            return solve_reaction({.problem = problem, .mass = mass, .linear = linear, .known = known, .fixed = end.fixed, .weight = theta * dt}, from.u);
        }
        const SparseRows matrix = eliminate(linear, known, end.fixed);
        return solve_system(matrix, known, symmetric);
    });
}

struct WaveMarch {
    WaveState state;
    FeSystem before;
};
// u1 = u0 + dt/2 (v0 + v1) and M (v1 - v0) = dt/2 (f0 + f1 - K0 u0 - K1 u1), v1 eliminated.
auto wave_step(const SparseRows& mass, double dt, const WaveMarch& from, const StepEnd& end) -> Result<Vector> {
    const Vector& u = from.state.displacement;
    Vector moved = u;
    put(moved, dt, from.state.velocity);
    Vector known = image(mass, moved);
    put(known, dt * dt / 4, from.before.load);
    put(known, dt * dt / 4, end.system.load);
    put(known, -dt * dt / 4, image(from.before.matrix, u));
    return add_rows(1, mass, dt * dt / 4, end.system.matrix, u.size()).and_then([&](const SparseRows& a) {
        const SparseRows matrix = eliminate(a, known, end.fixed);
        return solve_system(matrix, known, true);
    });
}
auto steps_of(const TimeStepping& time) { return std::views::iota(std::size_t{1}, time.steps + 1); }

}  // namespace

auto solve_parabolic(const FeSpace& space, const ParabolicProblem& problem, const FeScalar& initial, const TimeStepping& time) -> Result<Vector> {
    if (!good_time(time) || !problem.at || !problem.rate != !problem.rate_slope) {
        return domain<Vector>();
    }
    const auto step = [&](const SparseRows& mass, const ParabolicState& now, std::size_t k) -> Result<ParabolicState> {
        const double dt = moment(time, k) - moment(time, k - 1);
        const EllipticProblem next = problem.at(moment(time, k));
        if (next.streamline) {  // the time derivative is missing from the residual that streamline upwinding weights
            return domain<ParabolicState>();
        }
        return step_end(space, next).and_then([&](StepEnd end) {
            return parabolic_step(problem, mass, time.theta, dt, !next.velocity, now, end).transform([&](Vector u) {
                return ParabolicState{.u = std::move(u), .before = std::move(end.system)};
            });
        });
    };
    const auto start = [&]() -> Result<ParabolicState> {
        ParabolicState out;
        return interpolate_nodes(space, initial)
            .transform(assign_to(out.u))
            .and_then([&] { return assemble_step(space, problem.at(time.start)).transform(assign_to(out.before)); })
            .transform([&] { return std::move(out); });
    };
    return assemble_mass(space).and_then([&](const SparseRows& mass) {
        return start()
            .and_then([&](ParabolicState first) {
                return try_fold(steps_of(time), std::move(first), [&](const ParabolicState& now, std::size_t k) { return step(mass, now, k); });
            })
            .transform([](ParabolicState end) { return std::move(end.u); });
    });
}

auto solve_wave(const FeSpace& space, const std::function<EllipticProblem(double t)>& at, const FeScalar& displacement, const FeScalar& velocity,
                const TimeStepping& time) -> Result<WaveState> {
    if (!good_time(time) || !at) {
        return domain<WaveState>();
    }
    const auto step = [&](const SparseRows& mass, WaveMarch now, std::size_t k) -> Result<WaveMarch> {
        const double dt = moment(time, k) - moment(time, k - 1);
        const EllipticProblem next = at(moment(time, k));
        if (next.velocity) {
            return domain<WaveMarch>();
        }
        return step_end(space, next).and_then([&](StepEnd end) {
            return wave_step(mass, dt, now, end).transform([&](Vector u) {
                for (const auto& [rate, new_u, old_u] : std::views::zip(now.state.velocity, u, now.state.displacement)) {
                    rate = 2 * (new_u - old_u) / dt - rate;
                }
                return WaveMarch{.state = {.displacement = std::move(u), .velocity = std::move(now.state.velocity)}, .before = std::move(end.system)};
            });
        });
    };
    const auto start = [&]() -> Result<WaveMarch> {
        WaveMarch out;
        return interpolate_nodes(space, displacement)
            .transform(assign_to(out.state.displacement))
            .and_then([&] { return interpolate_nodes(space, velocity).transform(assign_to(out.state.velocity)); })
            .and_then([&] { return assemble_step(space, at(time.start)).transform(assign_to(out.before)); })
            .transform([&] { return std::move(out); });
    };
    return assemble_mass(space).transform_error(as_domain_error).and_then([&](const SparseRows& mass) {
        return start()
            .and_then([&](WaveMarch first) {
                return try_fold(steps_of(time), std::move(first), [&](WaveMarch now, std::size_t k) { return step(mass, std::move(now), k); });
            })
            .and_then([](WaveMarch end) { return finite(end.state.velocity) ? Result<WaveState>{std::move(end.state)} : domain<WaveState>(); });
    });
}

// --- Systems -------------------------------------------------------------------------------------

namespace {

// Component a of node i among the unknowns of a field with d components.
auto unknown_of(std::size_t d, std::size_t i, std::size_t a) -> std::size_t { return d * i + a; }

// A mesh with too few inner nodes leaves pressures that no velocity feels. The pivots are then rounding errors and
// the solution is arbitrary, so the size of the inverse is probed with a second right side.
auto solve_well_posed(const SparseRows& a, const Vector& load) -> Result<Vector> {
    return SparseLu::factorize(a).and_then([&](const SparseLu& lu) -> Result<Vector> {
        const auto size = [](const Vector& v) { return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); }); };
        Vector probe;
        double entry = 0;
        for (double k = 1; const auto& row : a.rows) {
            probe.push_back(std::sin(k * k));
            k += 1;
            for (const auto& e : row) {
                entry = std::max(entry, std::abs(e.value));
            }
        }
        const auto far = lu.solve(probe);
        if (!far || !(size(*far) * entry <= 1e10)) {
            return make_error<Vector>(MathError::division_by_zero);
        }
        return lu.solve(load).and_then([&](Vector x) {
            Vector residual = load;
            put(residual, -1, image(a, x));
            return lu.solve(residual).and_then([&](const Vector& correction) -> Result<Vector> {
                put(x, 1, correction);
                return finite(x) ? Result<Vector>{std::move(x)} : domain<Vector>();
            });
        });
    });
}

}  // namespace

auto solve_stokes(const SimplexMesh& mesh, const StokesProblem& problem) -> Result<StokesFlow> {
    if (!(problem.viscosity > 0) || !std::isfinite(problem.viscosity)) {
        return domain<StokesFlow>();
    }
    const auto made = make_space(mesh, 2);
    const auto rule = simplex_rule(mesh.dimension == 3 ? 3 : 2, 4);
    if (!made || !rule) {
        return domain<StokesFlow>();
    }
    const FeSpace& space = *made;
    const std::size_t d = mesh.dimension;
    const std::size_t pressures = d * space.nodes.size();  // where they start
    const std::size_t size = pressures + mesh.vertices.size();
    std::vector<MatrixEntry> entries;
    Vector load(size, 0.0);
    double outflow = 0;
    double flow = 0;
    Fixed fixed(size);
    for (const std::size_t i : space.boundary_nodes) {
        const FePoint g = value_of(problem.boundary, space.nodes[i]);
        if (!finite(g)) {
            return domain<StokesFlow>();
        }
        for (std::size_t a = 0; a < d; ++a) {
            fixed[unknown_of(d, i, a)] = g.at(a);
        }
    }
    for (const auto& [cell, nodes] : std::views::zip(mesh.cells, space.cell_nodes)) {
        const CellShape shape = cell_shape(mesh, cell);
        for (const auto& [at, part] : *rule) {
            const double w = part * shape.measure;
            // Divided by the viscosity, which leaves a matrix that depends on the mesh only.
            FePoint f = value_of(problem.force, place(mesh, cell, at));
            std::ranges::for_each(f, [&](double& v) { v /= problem.viscosity; });
            if (!finite(f)) {
                return domain<StokesFlow>();
            }
            const ShapeValues s = shape_values(space, shape, at);
            for (const auto& [i, vi, gi] : std::views::zip(nodes, s.values, s.slopes)) {
                for (std::size_t a = 0; a < d; ++a) {
                    load[unknown_of(d, i, a)] += w * f.at(a) * vi;
                    for (const auto& [j, gj] : std::views::zip(nodes, s.slopes)) {
                        entries.push_back({d * i + a, d * j + a, w * dot(gi, gj)});
                    }
                    for (const auto& [q, l] : std::views::zip(cell, at) | std::views::take(d + 1)) {
                        entries.push_back({d * i + a, pressures + q, -w * l * gi.at(a)});
                        entries.push_back({pressures + q, d * i + a, -w * l * gi.at(a)});
                    }
                    if (const auto& g = fixed[unknown_of(d, i, a)]) {  // the divergence of the boundary values alone
                        outflow += w * *g * gi.at(a);
                        flow += w * std::abs(*g * gi.at(a));
                    }
                }
            }
        }
    }
    if (std::abs(outflow) > 1e-2 * flow) {
        return domain<StokesFlow>();
    }
    fixed[pressures] = 0;  // the level of the pressure, set below
    return assemble_rows(size, size, entries).and_then([&](const SparseRows& a) {
        const SparseRows matrix = eliminate(a, load, fixed);
        return solve_well_posed(matrix, load).transform([&](const Vector& x) {
            StokesFlow out{.velocity_space = space};
            for (std::size_t i = 0; i < space.nodes.size(); ++i) {
                FePoint v{};
                for (std::size_t c = 0; c < d; ++c) {
                    v.at(c) = x[unknown_of(d, i, c)];
                }
                out.velocity.push_back(v);
            }
            out.pressure.assign(std::next(x.begin(), static_cast<std::ptrdiff_t>(pressures)), x.end());
            double mean = 0;
            double measure = 0;
            for (const Cell& cell : mesh.cells) {
                const double part = cell_shape(mesh, cell).measure;
                measure += part;
                for (const std::size_t v : cell | std::views::take(d + 1)) {
                    mean += part * out.pressure[v] / static_cast<double>(d + 1);
                }
            }
            std::ranges::for_each(out.pressure, [&](double& p) { p = (p - mean / measure) * problem.viscosity; });
            return out;
        });
    });
}

auto solve_elasticity(const FeSpace& space, const ElasticityProblem& problem) -> Result<std::vector<FePoint>> {
    using Out = std::vector<FePoint>;
    const double lambda = problem.lame_lambda;
    const double mu = problem.lame_mu;
    const std::size_t d = space.mesh.dimension;
    if (!good_space(space) || !(mu > 0) || !(static_cast<double>(d) * lambda + 2 * mu > 0) || !std::isfinite(lambda) || !std::isfinite(mu)) {
        return domain<Out>();
    }
    const auto rule = simplex_rule(d, space.degree + 2);
    const auto facet_rule = simplex_rule(d - 1, space.degree + 2);
    if (!rule || !facet_rule) {
        return domain<Out>();
    }
    const std::size_t size = d * space.nodes.size();
    Fixed fixed(size);
    std::vector<FePoint> held;
    if (problem.dirichlet) {
        for (const std::size_t i : space.boundary_nodes) {
            if (const auto g = problem.dirichlet(space.nodes[i])) {
                if (!finite(*g)) {
                    return domain<Out>();
                }
                held.push_back(space.nodes[i]);
                for (std::size_t a = 0; a < d; ++a) {
                    fixed[unknown_of(d, i, a)] = g->at(a);
                }
            }
        }
    }
    // Rotations are left unless two points are held, or in space three that are not in a line.
    const bool enough = std::ranges::any_of(held, [&](const FePoint& p) {
        const FePoint first = minus(held.back(), held.front());
        const FePoint second = minus(p, held.front());
        const FePoint normal = cross(first, second);
        return d == 2 ? dot(second, second) > 0 : dot(normal, normal) > 1e-20 * dot(first, first) * dot(second, second);
    });
    if (!enough) {
        return domain<Out>();
    }
    std::vector<MatrixEntry> entries;
    Vector load(size, 0.0);
    for (const auto& [cell, nodes] : std::views::zip(space.mesh.cells, space.cell_nodes)) {
        const CellShape shape = cell_shape(space.mesh, cell);
        std::vector<Vector> local(d * nodes.size(), Vector(d * nodes.size(), 0.0));
        for (const auto& [at, part] : *rule) {
            const double w = part * shape.measure;
            const FePoint f = value_of(problem.force, place(space.mesh, cell, at));
            if (!finite(f)) {
                return domain<Out>();
            }
            const ShapeValues s = shape_values(space, shape, at);
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                const FePoint& gi = s.slopes[i];
                for (std::size_t a = 0; a < d; ++a) {
                    load[unknown_of(d, nodes[i], a)] += w * f.at(a) * s.values[i];
                    for (std::size_t j = 0; j < nodes.size(); ++j) {
                        const FePoint& gj = s.slopes[j];
                        for (std::size_t b = 0; b < d; ++b) {
                            local.at(d * i + a).at(d * j + b) += w * (lambda * gi.at(a) * gj.at(b) + mu * gi.at(b) * gj.at(a) + (a == b ? mu * dot(gi, gj) : 0));
                        }
                    }
                }
            }
        }
        const auto node_of = [d](std::size_t unknown) { return unknown / d; };
        for (std::size_t i = 0; const Vector& line : local) {
            for (std::size_t j = 0; const double v : line) {
                entries.push_back({unknown_of(d, nodes.at(node_of(i)), i % d), unknown_of(d, nodes.at(node_of(j)), j % d), v});
                ++j;
            }
            ++i;
        }
    }
    if (problem.traction) {
        for (const FeSpace::Facet& facet : space.boundary) {
            if (std::ranges::all_of(facet_nodes(space, facet.cell, facet.vertices), [&](std::size_t i) { return fixed[unknown_of(d, i, 0)].has_value(); })) {
                continue;
            }
            const Cell& cell = space.mesh.cells[facet.cell];
            const CellShape shape = cell_shape(space.mesh, cell);
            const double measure = facet_measure(space.mesh, facet.vertices);
            for (const auto& [on_facet, part] : *facet_rule) {
                const Barycentric at = lift(space.mesh, cell, facet.vertices, on_facet);
                const FePoint t = value_of(problem.traction, place(space.mesh, cell, at));
                if (!finite(t)) {
                    return domain<Out>();
                }
                for (const auto& [i, vi] : std::views::zip(space.cell_nodes[facet.cell], shape_values(space, shape, at).values)) {
                    for (std::size_t a = 0; a < d; ++a) {
                        load[unknown_of(d, i, a)] += part * measure * t.at(a) * vi;
                    }
                }
            }
        }
    }
    return assemble_rows(size, size, entries).and_then([&](const SparseRows& a) -> Result<Out> {
        const SparseRows matrix = eliminate(a, load, fixed);
        if (!finite(load)) {
            return domain<Out>();
        }
        const auto iterated = ssor_preconditioner(matrix, 1.2).and_then([&](const MatVec& m) { return preconditioned_cg(matrix, load, m, 1e-12, 3000); });
        const auto x = iterated && iterated->converged ? Result<Vector>{iterated->x} : solve_sparse(matrix, load);
        return x.transform([&](const Vector& values) {
            Out out(space.nodes.size());
            auto next = values.begin();
            for (FePoint& at : out) {
                for (double& slot : at | std::views::take(d)) {
                    slot = *next++;
                }
            }
            return out;
        });
    });
}

// --- Error estimation --------------------------------------------------------------------------------

namespace {

// A coefficient taken linear on a cell, by its values at the vertices. They follow from points halfway between the centroid and the
// vertices, so that a coefficient may jump from one cell to the next.
auto linear_on(const SimplexMesh& mesh, const Cell& cell, const FeScalar& f) -> Barycentric {
    const std::size_t corners = mesh.dimension + 1;
    Barycentric inside{};
    for (std::size_t i = 0; double& slot : inside | std::views::take(corners)) {
        Barycentric at{};
        std::ranges::fill(at | std::views::take(corners), 0.5 / static_cast<double>(corners));
        at.at(i++) += 0.5;
        slot = value_of(f, place(mesh, cell, at), 1);
    }
    const double mean = std::ranges::fold_left(inside, 0.0, std::plus{}) / static_cast<double>(corners);
    std::ranges::for_each(inside | std::views::take(corners), [&](double& v) { v = 2 * v - mean; });
    return inside;
}
// The value of a linear function with these values at the vertices.
auto linear_value(const Barycentric& at_vertices, const Barycentric& at) -> double { return std::transform_reduce(at.begin(), at.end(), at_vertices.begin(), 0.0); }

}  // namespace

auto estimate_error(const FeSpace& space, const EllipticProblem& problem, std::span<const double> u) -> Result<Vector> {
    if (!good_space(space) || u.size() != space.nodes.size() || !finite(u)) {
        return domain<Vector>();
    }
    const SimplexMesh& mesh = space.mesh;
    const auto rule = simplex_rule(mesh.dimension, space.degree + 2);
    const auto facet_rule = simplex_rule(mesh.dimension - 1, space.degree + 2);
    const auto fixed = fixed_values(space, problem.dirichlet);
    if (!rule || !facet_rule || !fixed) {
        return domain<Vector>();
    }
    std::vector<CellShape> shapes;
    std::vector<Barycentric> diffusion;
    Vector squares;
    for (const auto& [cell, nodes] : std::views::zip(mesh.cells, space.cell_nodes)) {
        shapes.push_back(cell_shape(mesh, cell));
        diffusion.push_back(linear_on(mesh, cell, problem.diffusion));
        FePoint diffusion_slope{};
        for (const auto& [v, slope] : std::views::zip(diffusion.back(), shapes.back().slopes) | std::views::take(mesh.dimension + 1)) {
            add_scaled(diffusion_slope, v, slope);
        }
        double laplacian = 0;
        for (const auto& [i, v] : std::views::zip(nodes, shape_laplacians(space, shapes.back()))) {
            laplacian += u[i] * v;
        }
        double sum = 0;
        for (const auto& [at, part] : *rule) {
            const FePoint x = place(mesh, cell, at);
            const FieldValue here = combine(nodes, shape_values(space, shapes.back(), at), u);
            const double residual = value_of(problem.source, x, 0) + linear_value(diffusion.back(), at) * laplacian + dot(diffusion_slope, here.slope) - dot(value_of(problem.velocity, x), here.slope) -
                                    value_of(problem.reaction, x, 0) * here.value;
            sum += part * shapes.back().measure * residual * residual;
        }
        squares.push_back(std::pow(longest_edge(mesh, cell | std::views::take(mesh.dimension + 1) | std::ranges::to<std::vector>()), 2) * sum);
    }
    for (const auto& [key, cells] : facets_of(mesh)) {
        if (cells.size() == 1 && std::ranges::all_of(facet_nodes(space, cells.front().first, key), [&](std::size_t i) { return (*fixed)[i].has_value(); })) {
            continue;
        }
        const double length = longest_edge(mesh, std::span{key}.first(mesh.dimension));
        const double measure = facet_measure(mesh, key);
        for (const auto& [on_facet, part] : *facet_rule) {
            // The flux out of each cell; for a smooth solution the two cancel.
            double jump = 0;
            for (const auto& [c, opposite] : cells) {
                const Barycentric at = lift(mesh, mesh.cells[c], key, on_facet);
                const FieldValue here = combine(space.cell_nodes[c], shape_values(space, shapes[c], at), u);
                const FePoint& inward = shapes[c].slopes.at(opposite);
                jump -= linear_value(diffusion[c], at) * dot(here.slope, inward) / std::sqrt(dot(inward, inward));
                if (cells.size() == 1) {
                    const FePoint x = place(mesh, mesh.cells[c], at);
                    jump += value_of(problem.robin, x, 0) * here.value - value_of(problem.flux, x, 0);
                }
            }
            for (const auto& [c, opposite] : cells) {
                squares[c] += length * part * measure * jump * jump / static_cast<double>(cells.size());
            }
        }
    }
    std::ranges::transform(squares, squares.begin(), [](double v) { return std::sqrt(v); });
    return finite(squares) ? Result<Vector>{std::move(squares)} : domain<Vector>();
}

auto mark_cells(std::span<const double> indicators, double theta) -> Result<std::vector<std::size_t>> {
    using Out = std::vector<std::size_t>;
    if (!(theta > 0 && theta <= 1) || std::ranges::any_of(indicators, [](double v) { return !(v >= 0 && v <= 1e150); })) {
        return domain<Out>();
    }
    Out order(indicators.size());
    std::ranges::iota(order, std::size_t{0});
    std::ranges::stable_sort(order, std::ranges::greater{}, [&](std::size_t i) { return indicators[i]; });
    double total = 0;
    for (const std::size_t i : order) {
        total += indicators[i] * indicators[i];
    }
    double held = 0;
    const auto end = std::ranges::find_if(order, [&](std::size_t i) {
        const bool enough = held >= theta * total;
        held += indicators[i] * indicators[i];
        return enough;
    });
    order.erase(end, order.end());
    return order;
}

namespace {

struct AdaptiveRun {
    SimplexMesh mesh;
    AdaptiveSolution out;
    bool done = false;
};
// Solves on the mesh and refines it, unless the estimate or the size of the space ends the run.
auto adaptive_round(const EllipticProblem& problem, const AdaptiveOptions& options, AdaptiveRun run) -> Result<AdaptiveRun> {
    AdaptiveSolution& out = run.out;
    return make_space(run.mesh, options.degree)
        .transform(assign_to(out.space))
        .and_then([&] { return solve_elliptic(out.space, problem).transform(assign_to(out.u)); })
        .and_then([&] { return estimate_error(out.space, problem, out.u); })
        .and_then([&](const std::vector<double>& indicators) -> Result<AdaptiveRun> {
            // The squares alone could overflow.
            const double estimate = std::ranges::fold_left(indicators, 0.0, [](double sum, double v) { return std::hypot(sum, v); });
            out.history.emplace_back(out.space.nodes.size(), estimate);
            out.converged = estimate <= options.tolerance;
            run.done = out.converged || out.space.nodes.size() > options.max_nodes;
            if (run.done) {
                return std::move(run);
            }
            return mark_cells(indicators, options.theta)
                .and_then([&](const std::vector<std::size_t>& marked) { return bisect_cells(run.mesh, marked); })
                .transform([&](auto finer) {
                    run.mesh = std::move(finer.mesh);
                    return std::move(run);
                });
        });
}

}  // namespace

auto solve_adaptively(SimplexMesh mesh, const EllipticProblem& problem, const AdaptiveOptions& options) -> Result<AdaptiveSolution> {
    if (!(options.theta > 0 && options.theta <= 1) || !(options.tolerance >= 0) || options.max_nodes > 1'000'000) {
        return domain<AdaptiveSolution>();
    }
    return try_while(AdaptiveRun{.mesh = std::move(mesh)}, [](const AdaptiveRun& r) { return !r.done; },
                     [&](AdaptiveRun r) { return adaptive_round(problem, options, std::move(r)); })
        .transform([](AdaptiveRun r) { return std::move(r.out); });
}

}  // namespace nimblecas
