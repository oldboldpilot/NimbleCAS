// Solvers on rectangles of nimblecas.finite_differences.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_differences;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.stationary;
import nimblecas.krylov;
import nimblecas.sparse_solvers;

namespace nimblecas {
namespace {

using Vector = std::vector<double>;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto finite(std::span<const double> v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }

// A grid that has been checked, with its nodes by their two numbers.
struct Plane {
    std::size_t nx = 0;  // intervals
    std::size_t ny = 0;
    double hx = 0.0;
    double hy = 0.0;
    PlaneGrid grid;

    [[nodiscard]] auto size() const -> std::size_t { return (nx + 1) * (ny + 1); }
    [[nodiscard]] auto node(std::size_t i, std::size_t j) const -> std::size_t { return i + j * (nx + 1); }
    [[nodiscard]] auto x(std::size_t i) const -> double { return i == nx ? grid.upper.front() : grid.lower.front() + static_cast<double>(i) * hx; }
    [[nodiscard]] auto y(std::size_t j) const -> double { return j == ny ? grid.upper.back() : grid.lower.back() + static_cast<double>(j) * hy; }
    [[nodiscard]] auto inner(std::size_t i, std::size_t j) const -> bool { return i > 0 && i < nx && j > 0 && j < ny; }
    [[nodiscard]] auto sample(const std::function<double(double, double)>& f) const -> Vector {
        Vector out;
        out.reserve(size());
        for (std::size_t j = 0; j <= ny; ++j) {
            for (std::size_t i = 0; i <= nx; ++i) {
                out.push_back(f ? f(x(i), y(j)) : 0);
            }
        }
        return out;
    }
    [[nodiscard]] auto sample(const PlaneEvolution& f, double t) const -> Vector {
        return f ? sample([&](double a, double b) { return f(a, b, t); }) : Vector(size(), 0.0);
    }
    // u at (i - 1, j) - 2 u + u at (i + 1, j), and along y.
    [[nodiscard]] auto second_x(const Vector& u, std::size_t i, std::size_t j) const -> double { return value(u, i - 1, j) - 2 * value(u, i, j) + value(u, i + 1, j); }
    [[nodiscard]] auto second_y(const Vector& u, std::size_t i, std::size_t j) const -> double { return value(u, i, j - 1) - 2 * value(u, i, j) + value(u, i, j + 1); }

private:
    [[nodiscard]] auto value(const Vector& u, std::size_t i, std::size_t j) const -> double { return u[node(i, j)]; }
};
auto plane_of(const PlaneGrid& grid) -> Result<Plane> {
    const auto [nx, ny] = grid.intervals;
    const auto [ax, ay] = grid.lower;
    const auto [bx, by] = grid.upper;
    if (nx < 2 || ny < 2 || nx > 1'000'000 || ny > 1'000'000 || (nx + 1) * (ny + 1) > 1'000'000 || !finite(grid.lower) || !finite(grid.upper) || !(ax < bx) || !(ay < by) ||
        !std::isfinite(bx - ax) || !std::isfinite(by - ay)) {
        return domain<Plane>();
    }
    return Plane{.nx = nx, .ny = ny, .hx = (bx - ax) / static_cast<double>(nx), .hy = (by - ay) / static_cast<double>(ny), .grid = grid};
}
auto good_evolution(const PlaneProblem& problem, double end, std::size_t steps) -> bool {
    return problem.coefficient > 0 && std::isfinite(problem.coefficient) && end > 0 && std::isfinite(end) && steps >= 1 && steps <= 100'000'000;
}
auto moment(double end, std::size_t steps, std::size_t k) -> double { return k == steps ? end : end * static_cast<double>(k) / static_cast<double>(steps); }

// 1 - a (second difference) on n unknowns between fixed values, or with mirrored neighbours at the ends.
auto line_solver(std::size_t n, double a, bool mirrored) -> Result<SparseLu> {
    std::vector<MatrixEntry> entries;
    for (std::size_t i = 0; i < n; ++i) {
        entries.push_back({i, i, 1 + 2 * a});
        if (i > 0) {
            entries.push_back({i, i - 1, mirrored && i == n - 1 ? -2 * a : -a});
        }
        if (i + 1 < n) {
            entries.push_back({i, i + 1, mirrored && i == 0 ? -2 * a : -a});
        }
    }
    return assemble_rows(n, n, entries).and_then([](const SparseRows& m) { return SparseLu::factorize(m); });
}

}  // namespace

auto sample_plane(const PlaneGrid& grid, const PlaneFunction& f) -> Result<Vector> {
    return plane_of(grid).and_then([&](const Plane& p) {
        Vector out = p.sample(f);
        return f && finite(out) ? Result<Vector>{std::move(out)} : domain<Vector>();
    });
}

auto solve_poisson_grid(const PlaneGrid& grid, const PlaneFunction& f, const PlaneFunction& boundary, std::size_t order) -> Result<Vector> {
    const auto made = plane_of(grid);
    if (!made || (order != 2 && order != 4)) {
        return domain<Vector>();
    }
    const Plane& p = *made;
    const double cx = 1 / (p.hx * p.hx);
    const double cy = 1 / (p.hy * p.hy);
    // The nine-point formula adds (hx^2 + hy^2) / 12 times the product of both second differences.
    const double corner = order == 4 ? (cx + cy) / 12 : 0;
    const Vector source = p.sample(f);
    Vector u = p.sample(boundary);
    if (!std::isfinite(cx) || !std::isfinite(cy)) {
        return domain<Vector>();
    }
    const auto unknown = [&](std::size_t i, std::size_t j) { return (i - 1) + (j - 1) * (p.nx - 1); };
    const std::size_t size = (p.nx - 1) * (p.ny - 1);
    std::vector<MatrixEntry> entries;
    Vector load;
    for (std::size_t j = 1; j < p.ny; ++j) {
        for (std::size_t i = 1; i < p.nx; ++i) {
            double known = source[p.node(i, j)] + (order == 4 ? (p.second_x(source, i, j) + p.second_y(source, i, j)) / 12 : 0);
            for (std::size_t dj = 0; dj < 3; ++dj) {
                for (std::size_t di = 0; di < 3; ++di) {
                    const bool same_x = di == 1;
                    const bool same_y = dj == 1;
                    const double weight = same_x && same_y ? 2 * cx + 2 * cy - 4 * corner : same_y ? 2 * corner - cx : same_x ? 2 * corner - cy : -corner;
                    const std::size_t a = i + di - 1;
                    const std::size_t b = j + dj - 1;
                    if (p.inner(a, b)) {
                        entries.push_back({unknown(i, j), unknown(a, b), weight});
                    } else {
                        known -= weight * u[p.node(a, b)];
                    }
                }
            }
            load.push_back(known);
        }
    }
    if (!finite(load)) {
        return domain<Vector>();
    }
    return assemble_rows(size, size, entries)
        .and_then([&](const SparseRows& a) -> Result<Vector> {
            const auto iterated = Multigrid::algebraic(a).and_then([&](const Multigrid& m) { return preconditioned_cg(a, load, m.preconditioner(), 1e-12, 100); });
            const double scale = std::sqrt(std::transform_reduce(load.begin(), load.end(), 0.0, std::plus{}, [](double v) { return v * v; }));
            return iterated && iterated->residual <= 1e-10 * scale ? Result<Vector>{iterated->x} : solve_sparse(a, load);
        })
        .transform([&](const Vector& inside) {
            for (std::size_t j = 1; j < p.ny; ++j) {
                for (std::size_t i = 1; i < p.nx; ++i) {
                    u[p.node(i, j)] = inside.at(unknown(i, j));
                }
            }
            return u;
        });
}

auto solve_heat_grid(const PlaneGrid& grid, const PlaneProblem& problem, const PlaneFunction& initial, double end, std::size_t steps) -> Result<Vector> {
    const auto made = plane_of(grid);
    if (!made || !good_evolution(problem, end, steps)) {
        return domain<Vector>();
    }
    const Plane& p = *made;
    const double half = end / static_cast<double>(steps) / 2;
    const double a = problem.coefficient * half / (p.hx * p.hx);
    const double b = problem.coefficient * half / (p.hy * p.hy);
    const auto along_x = line_solver(p.nx - 1, a, false);
    const auto along_y = line_solver(p.ny - 1, b, false);
    if (!along_x || !along_y) {
        return domain<Vector>();
    }
    Vector u = p.sample(initial);
    Vector border = p.sample(problem.boundary, 0);
    return try_find_first(std::views::iota(1UZ, std::max<std::size_t>(1, steps + 1)), [&](std::size_t k) -> Result<std::optional<Vector>> {
        const double now = moment(end, steps, k);
        const Vector source = p.sample(problem.source, (moment(end, steps, k - 1) + now) / 2);
        const Vector next = p.sample(problem.boundary, now);
        Vector middle(u.size(), 0.0);
        // (1 - a dx^2) middle = (1 + b dy^2) u + dt/2 f. At the two sides the values that this and the second half step
        // imply together: (1 + b dy^2) g / 2 before and (1 - b dy^2) g / 2 after.
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, p.ny)), [&](std::size_t j) -> Result<void> {
            for (const std::size_t i : {0UZ, p.nx}) {
                middle[p.node(i, j)] = (border[p.node(i, j)] + next[p.node(i, j)] + b * (p.second_y(border, i, j) - p.second_y(next, i, j))) / 2;
            }
            Vector load;
            for (std::size_t i = 1; i < p.nx; ++i) {
                load.push_back(u[p.node(i, j)] + b * p.second_y(u, i, j) + half * source[p.node(i, j)]);
            }
            load.front() += a * middle[p.node(0, j)];
            load.back() += a * middle[p.node(p.nx, j)];
            return along_x->solve(load).transform([&](const auto& line) {
                for (std::size_t i = 1; const double v : line) {
                    middle[p.node(i++, j)] = v;
                }
            });
        }).and_then([&]() -> Result<std::optional<Vector>> {
            // (1 - b dy^2) u = (1 + a dx^2) middle + dt/2 f.
            u = next;
            return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, p.nx)), [&](std::size_t i) -> Result<void> {
                Vector load;
                for (std::size_t j = 1; j < p.ny; ++j) {
                    load.push_back(middle[p.node(i, j)] + a * p.second_x(middle, i, j) + half * source[p.node(i, j)]);
                }
                load.front() += b * next[p.node(i, 0)];
                load.back() += b * next[p.node(i, p.ny)];
                return along_y->solve(load).transform([&](const auto& line) {
                    for (std::size_t j = 1; const double v : line) {
                        u[p.node(i, j++)] = v;
                    }
                });
            }).and_then([&]() -> Result<std::optional<Vector>> {
                border = next;
                if (!finite(u)) {
                    return domain<Vector>();
                }
                return {};
            });
        });
    }).and_then([&](auto decided) -> Result<Vector> {
        if (decided) {
            return *std::move(decided);
        }
        return std::move(u);
    });
}

auto solve_wave_grid(const PlaneGrid& grid, const PlaneProblem& problem, const PlaneFunction& displacement, const PlaneFunction& velocity, double end, std::size_t steps)
    -> Result<Vector> {
    const auto made = plane_of(grid);
    if (!made || !good_evolution(problem, end, steps)) {
        return domain<Vector>();
    }
    const Plane& p = *made;
    const double dt = end / static_cast<double>(steps);
    const double reach = problem.coefficient * dt;
    if (!(reach * std::sqrt(1 / (p.hx * p.hx) + 1 / (p.hy * p.hy)) <= 1 + 1e-12)) {
        return domain<Vector>();
    }
    const double a = reach * reach / (p.hx * p.hx);
    const double b = reach * reach / (p.hy * p.hy);
    Vector before = p.sample(displacement);
    const Vector speed = p.sample(velocity);
    // dt^2 u_tt at an inner node.
    const auto pull = [&](const Vector& u, const Vector& source, std::size_t i, std::size_t j) {
        return a * p.second_x(u, i, j) + b * p.second_y(u, i, j) + dt * dt * source[p.node(i, j)];
    };
    Vector u = p.sample(problem.boundary, moment(end, steps, 1));
    {
        const Vector source = p.sample(problem.source, 0);
        for (std::size_t j = 1; j < p.ny; ++j) {
            for (std::size_t i = 1; i < p.nx; ++i) {
                u[p.node(i, j)] = before[p.node(i, j)] + dt * speed[p.node(i, j)] + pull(before, source, i, j) / 2;
            }
        }
    }
    for (std::size_t k = 1; k < steps && finite(u); ++k) {
        const Vector source = p.sample(problem.source, moment(end, steps, k));
        Vector next = p.sample(problem.boundary, moment(end, steps, k + 1));
        for (std::size_t j = 1; j < p.ny; ++j) {
            for (std::size_t i = 1; i < p.nx; ++i) {
                next[p.node(i, j)] = 2 * u[p.node(i, j)] - before[p.node(i, j)] + pull(u, source, i, j);
            }
        }
        before = std::exchange(u, std::move(next));
    }
    return finite(u) && finite(before) ? Result<Vector>{std::move(u)} : domain<Vector>();
}

auto solve_reaction_diffusion(const PlaneGrid& grid, std::span<const double> diffusivities, const std::function<Vector(std::span<const double>)>& reaction,
                              std::vector<Vector> initial, double end, std::size_t steps) -> Result<std::vector<Vector>> {
    using Out = std::vector<Vector>;
    const auto made = plane_of(grid);
    const std::size_t fields = initial.size();
    if (!made || !reaction || fields < 1 || fields > 20 || diffusivities.size() != fields || !good_evolution({}, end, steps) ||
        std::ranges::any_of(diffusivities, [](double d) { return !(d >= 0) || !std::isfinite(d); }) ||
        std::ranges::any_of(initial, [&](const Vector& u) { return u.size() != made->size() || !finite(u); })) {
        return domain<Out>();
    }
    const Plane& p = *made;
    const double dt = end / static_cast<double>(steps);
    struct Solvers {
        double a = 0.0;  // of half a Crank-Nicolson step over dt / 2
        double b = 0.0;
        SparseLu x;
        SparseLu y;
    };
    std::vector<Solvers> solvers;
    for (const double d : diffusivities) {
        const double a = d * dt / (4 * p.hx * p.hx);
        const double b = d * dt / (4 * p.hy * p.hy);
        auto x = line_solver(p.nx + 1, a, true);
        auto y = line_solver(p.ny + 1, b, true);
        if (!x || !y) {
            return domain<Out>();
        }
        solvers.push_back({a, b, std::move(*x), std::move(*y)});
    }
    // One Crank-Nicolson step along a line, whose ends are mirrors.
    const auto diffuse_line = [](Vector& line, const SparseLu& solver, double a) {
        const std::size_t last = line.size() - 1;
        Vector load;
        for (std::size_t i = 0; const double v : line) {
            const double left = line.at(i == 0 ? 1 : i - 1);
            const double right = line.at(i == last ? last - 1 : i + 1);
            load.push_back(v + a * (left - 2 * v + right));
            ++i;
        }
        return solver.solve(load).transform([&](Vector x) { line = std::move(x); });
    };
    const auto diffuse = [&](Out& u) -> Result<void> {
        for (const auto& [field, solver] : std::views::zip(u, solvers)) {
            const auto stride = static_cast<std::ptrdiff_t>(p.nx + 1);
            for (std::size_t j = 0; j <= p.ny; ++j) {
                const auto row = std::span{field}.subspan(p.node(0, j), p.nx + 1);
                Vector line(row.begin(), row.end());
                if (const auto done = diffuse_line(line, solver.x, solver.a); !done) {
                    return done;
                }
                std::ranges::copy(line, row.begin());
            }
            for (std::size_t i = 0; i <= p.nx; ++i) {
                auto column = field | std::views::drop(i) | std::views::stride(stride);
                Vector line(column.begin(), column.end());
                if (const auto done = diffuse_line(line, solver.y, solver.b); !done) {
                    return done;
                }
                std::ranges::copy(line, column.begin());
            }
        }
        return {};
    };
    const auto react = [&](Out& u) -> bool {
        Vector here(fields);
        for (std::size_t k = 0; k < p.size(); ++k) {
            std::ranges::transform(u, here.begin(), [&](const Vector& field) { return field[k]; });
            const Vector first = reaction(here);
            if (first.size() != fields) {
                return false;
            }
            Vector there = here;
            std::ranges::transform(here, first, there.begin(), [&](double v, double r) { return v + dt * r; });
            const Vector second = reaction(there);
            if (second.size() != fields) {
                return false;
            }
            for (const auto& [field, v, r, s] : std::views::zip(u, here, first, second)) {
                field[k] = v + dt / 2 * (r + s);
            }
        }
        return std::ranges::all_of(u, [](const Vector& field) { return finite(field); });
    };
    return try_find_first(std::views::iota(0UZ, steps), [&](std::size_t k) -> Result<std::optional<Out>> {
        return diffuse(initial).and_then([&]() -> Result<std::optional<Out>> {
            if (!react(initial)) {
                return domain<Out>();
            }
            return diffuse(initial).and_then([&]() -> Result<std::optional<Out>> { return {}; });
        });
    }).and_then([&](auto decided) -> Result<Out> {
        if (decided) {
            return *std::move(decided);
        }
        return initial;
    });
}

}  // namespace nimblecas
