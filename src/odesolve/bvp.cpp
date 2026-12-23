// Boundary value problems and forward sensitivities of nimblecas.odesolve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

using odesolve_detail::Dense;
using odesolve_detail::kRound;
using odesolve_detail::Lu;
using odesolve_detail::System;
using odesolve_detail::Vector;

auto largest(std::span<const double> v) -> double {
    double out = 0.0;
    for (double x : v) {
        out = std::max(out, std::abs(x));
    }
    return out;
}

auto boundary_values(const BoundaryResidual& boundary, std::span<const double> ya,
                     std::span<const double> yb) -> Result<Vector> {
    Vector r(ya.size(), 0.0);
    if (auto ok = boundary(ya, yb, r); !ok) {
        return std::unexpected(ok.error());
    }
    if (!odesolve_detail::all_finite(r)) {
        return make_error<Vector>(MathError::undefined_value);
    }
    return r;
}

// d boundary / d y(end) by forward differences; `first` picks the end.
auto boundary_jacobian(const BoundaryResidual& boundary, const Vector& ya, const Vector& yb,
                       const Vector& r, bool first) -> Result<Dense<double>> {
    const std::size_t n = ya.size();
    Dense<double> j(n, n);
    for (std::size_t c = 0; c < n; ++c) {
        Vector a = ya;
        Vector b = yb;
        Vector& moved = first ? a : b;
        const double step = std::sqrt(kRound) * std::max(std::abs(moved[c]), 1.0);
        const double before = moved[c];
        moved[c] += step;
        const double exact = moved[c] - before;
        const auto value = boundary_values(boundary, a, b);
        if (!value) {
            return std::unexpected(value.error());
        }
        for (std::size_t i = 0; i < n; ++i) {
            j[i, c] = ((*value)[i] - r[i]) / exact;
        }
    }
    return j;
}

// --- Collocation --------------------------------------------------------------

struct Mesh {
    Vector t;
    std::vector<Vector> y;
};

// The collocation equations on a mesh: for each interval Simpson's rule with the middle value of
// the cubic Hermite, and the boundary conditions.
struct Equations {
    std::vector<Vector> slope;   // f at the mesh points
    std::vector<Vector> middle;  // the middle states
    std::vector<Vector> centre;  // f at them
    std::vector<Vector> residual;  // one per interval, in units of y'
    Vector boundary;
    double size = 0.0;  // the largest scaled residual, boundary included
};

class Collocator {
public:
    Collocator(System& system, const BoundaryResidual& boundary) : system_(system), boundary_(boundary) {}

    [[nodiscard]] auto equations(const Mesh& mesh) -> Result<Equations> {
        const std::size_t n = system_.n;
        const std::size_t intervals = mesh.t.size() - 1;
        Equations e;
        e.slope.assign(mesh.t.size(), Vector(n));
        e.middle.assign(intervals, Vector(n));
        e.centre.assign(intervals, Vector(n));
        e.residual.assign(intervals, Vector(n));
        for (std::size_t i = 0; i < mesh.t.size(); ++i) {
            if (auto ok = system_.rhs_at(mesh.t[i], mesh.y[i], e.slope[i]); !ok) {
                return std::unexpected(ok.error());
            }
        }
        for (std::size_t i = 0; i < intervals; ++i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            for (std::size_t r = 0; r < n; ++r) {
                e.middle[i][r] = 0.5 * (mesh.y[i][r] + mesh.y[next][r]) +
                                 0.125 * h * (e.slope[i][r] - e.slope[next][r]);
            }
            if (auto ok = system_.rhs_at(mesh.t[i] + 0.5 * h, e.middle[i], e.centre[i]); !ok) {
                return std::unexpected(ok.error());
            }
            for (std::size_t r = 0; r < n; ++r) {
                e.residual[i][r] = (mesh.y[next][r] - mesh.y[i][r]) / h -
                                   (e.slope[i][r] + 4.0 * e.centre[i][r] + e.slope[next][r]) / 6.0;
                e.size = std::max(e.size, std::abs(e.residual[i][r]) / (1.0 + std::abs(e.centre[i][r])));
            }
        }
        auto boundary = boundary_values(boundary_, mesh.y.front(), mesh.y.back());
        if (!boundary) {
            return std::unexpected(boundary.error());
        }
        e.boundary = std::move(*boundary);
        e.size = std::max(e.size, largest(e.boundary));
        return e;
    }

    // The Newton correction. The matrix is block bidiagonal but for the rows of the boundary
    // conditions, which join the two ends; one unknown block is eliminated at a time, with row
    // pivoting among the rows that contain it, and the rows left over are carried on.
    [[nodiscard]] auto correction(const Mesh& mesh, const Equations& e) -> Result<std::vector<Vector>> {
        const std::size_t n = system_.n;
        const std::size_t intervals = mesh.t.size() - 1;
        const auto left = boundary_jacobian(boundary_, mesh.y.front(), mesh.y.back(), e.boundary, true);
        const auto right = boundary_jacobian(boundary_, mesh.y.front(), mesh.y.back(), e.boundary, false);
        if (!left || !right) {
            return std::unexpected(left ? right.error() : left.error());
        }
        // Columns of the working rows: y_i, y_{i+1}, y_last, the right-hand side.
        const std::size_t width = 3 * n + 1;
        Dense<double> carried(n, width);
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(left->row(r), carried.row(r).begin());
            std::ranges::copy(right->row(r), carried.row(r).subspan(2 * n, n).begin());
            carried.row(r).back() = -e.boundary[r];
        }
        std::vector<Dense<double>> pivots;  // the n rows that determine y_i
        std::optional<Dense<double>> here;  // J at the left end of the interval
        for (std::size_t i = 0; i < intervals; ++i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            if (!here) {
                auto j = system_.jacobian(mesh.t[i], mesh.y[i], e.slope[i]);
                if (!j) {
                    return std::unexpected(j.error());
                }
                here = std::move(*j);
            }
            auto there = system_.jacobian(mesh.t[next], mesh.y[next], e.slope[next]);
            const auto mid = system_.jacobian(mesh.t[i] + 0.5 * h, e.middle[i], e.centre[i]);
            if (!there || !mid) {
                return std::unexpected(there ? mid.error() : there.error());
            }
            Dense<double> work(2 * n, width);
            const bool final = next == intervals;
            for (std::size_t r = 0; r < n; ++r) {
                std::ranges::copy(carried.row(r), work.row(r).begin());
                const std::size_t below = n + r;
                auto row = work.row(below);
                for (std::size_t c = 0; c < n; ++c) {
                    double product_left = 0.0;
                    double product_right = 0.0;
                    for (std::size_t k = 0; k < n; ++k) {
                        product_left += (*mid)[r, k] * (*here)[k, c];
                        product_right += (*mid)[r, k] * (*there)[k, c];
                    }
                    const double unit = r == c ? 1.0 : 0.0;
                    const double a = -unit / h - ((*here)[r, c] + 2.0 * (*mid)[r, c] + 0.5 * h * product_left) / 6.0;
                    const double b = unit / h - ((*there)[r, c] + 2.0 * (*mid)[r, c] - 0.5 * h * product_right) / 6.0;
                    row.subspan(0, n)[c] = a;
                    row.subspan(n, n)[c] = b;
                }
                row.back() = -e.residual[i][r];
            }
            if (final) {
                // y_{i+1} is y_last: the two columns are one.
                for (std::size_t r = 0; r < 2 * n; ++r) {
                    auto row = work.row(r);
                    auto last = row.subspan(2 * n, n);
                    std::ranges::transform(last, row.subspan(n, n), last.begin(), std::plus{});
                    std::ranges::fill(row.subspan(n, n), 0.0);
                }
            }
            if (!eliminate(work, n)) {
                return make_error<std::vector<Vector>>(MathError::not_converged);
            }
            Dense<double> top(n, width);
            carried = Dense<double>(n, width);
            for (std::size_t r = 0; r < n; ++r) {
                std::ranges::copy(work.row(r), top.row(r).begin());
                const std::size_t below = n + r;
                const auto from = work.row(below);
                // The next block of columns moves into the place of the eliminated one.
                std::ranges::copy(from.subspan(n, n), carried.row(r).begin());
                std::ranges::copy(from.subspan(2 * n), carried.row(r).subspan(2 * n).begin());
            }
            pivots.push_back(std::move(top));
            here = std::move(*there);
        }
        // What is left involves y_last alone.
        Dense<double> closing(n, n);
        Vector last(n);
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(carried.row(r).subspan(2 * n, n), closing.row(r).begin());
            last[r] = carried.row(r).back();
        }
        const auto lu = Lu<double>::factor(std::move(closing));
        ++system_.statistics.factorizations;
        if (!lu) {
            return make_error<std::vector<Vector>>(MathError::not_converged);
        }
        lu->solve(last);
        std::vector<Vector> delta(mesh.t.size(), Vector(n));
        delta.back() = last;
        for (std::size_t i = intervals; i-- > 0;) {
            const Dense<double>& rows = pivots[i];
            const std::size_t next = i + 1;
            for (std::size_t r = n; r-- > 0;) {
                const auto row = rows.row(r);
                double value = row.back();
                for (std::size_t c = 0; c < n; ++c) {
                    if (next != intervals) {
                        value -= row.subspan(n, n)[c] * delta[next][c];
                    }
                    value -= row.subspan(2 * n, n)[c] * last[c];
                    if (c > r) {
                        value -= row[c] * delta[i][c];
                    }
                }
                delta[i][r] = value / row[r];
            }
            if (!odesolve_detail::all_finite(delta[i])) {
                return make_error<std::vector<Vector>>(MathError::not_converged);
            }
        }
        return delta;
    }

    // Whether perturbing every equation by `level`, relative to the terms in it, can change some
    // component of the solution by more than a tenth of its size. The perturbation starts as random
    // blocks along the interval and is then turned towards what the inverse of the matrix enlarges most.
    [[nodiscard]] auto is_singular(const Mesh& mesh, const Equations& e, double level) -> Result<bool> {
        const std::size_t n = system_.n;
        const std::size_t intervals = mesh.t.size() - 1;
        std::mt19937_64 random(1);
        const auto draw = [&random] { return static_cast<double>(random() >> 11) * 0x1p-52 - 1.0; };
        std::vector<Vector> pattern(intervals, Vector(n));
        Vector block(n);
        for (std::size_t i = 0; i < intervals; ++i) {
            if (i % (intervals / 8 + 1) == 0) {
                std::ranges::generate(block, draw);
            }
            pattern[i] = block;
        }
        Vector size(n, 1.0);
        for (const Vector& y : mesh.y) {
            std::ranges::transform(size, y, size.begin(), [](double a, double b) { return std::max(a, 1.0 + std::abs(b)); });
        }
        Equations moved = e;
        std::ranges::generate(moved.boundary, [&] { return level * draw(); });
        for (int turn = 0; turn < 3; ++turn) {
            for (std::size_t i = 0; i < intervals; ++i) {
                for (std::size_t r = 0; r < n; ++r) {
                    moved.residual[i][r] = level * (1.0 + std::abs(e.centre[i][r])) * pattern[i][r];
                }
            }
            const auto change = correction(mesh, moved);
            if (!change) {
                return std::unexpected(change.error());
            }
            Vector most(n, 0.0);
            for (const Vector& v : *change) {
                std::ranges::transform(most, v, most.begin(), [](double a, double b) { return std::max(a, std::abs(b)); });
            }
            for (const auto [a, b] : std::views::zip(most, size)) {
                if (!(a <= 0.1 * b)) {
                    return true;
                }
            }
            for (std::size_t i = 0; i < intervals; ++i) {
                std::ranges::transform((*change)[i], most, pattern[i].begin(),
                                       [](double v, double top) { return top > 0.0 ? v / top : 0.0; });
            }
        }
        return false;
    }

    // Damped Newton on one mesh.
    [[nodiscard]] auto solve(Mesh& mesh, double tolerance, std::size_t iterations) -> Result<Equations> {
        auto e = equations(mesh);
        if (!e) {
            return e;
        }
        for (std::size_t k = 0; k < iterations; ++k) {
            if (e->size <= 1e-2 * tolerance) {
                return e;
            }
            const auto delta = correction(mesh, *e);
            if (!delta) {
                return std::unexpected(delta.error());
            }
            bool improved = false;
            for (double damping = 1.0; damping > 1e-3; damping *= 0.5) {
                Mesh trial = mesh;
                for (std::size_t i = 0; i < trial.y.size(); ++i) {
                    std::ranges::transform(trial.y[i], (*delta)[i], trial.y[i].begin(),
                                           [damping](double y, double d) { return y + damping * d; });
                }
                auto value = equations(trial);
                if (value && value->size < e->size) {
                    mesh = std::move(trial);
                    e = std::move(value);
                    improved = true;
                    break;
                }
                if (!value && value.error() != MathError::undefined_value) {
                    return std::unexpected(value.error());
                }
            }
            if (!improved) {
                break;  // at the level of rounding, or stuck
            }
        }
        if (e->size <= tolerance) {
            return e;
        }
        return make_error<Equations>(MathError::not_converged);
    }

private:
    // Gaussian elimination of the first n columns with pivoting among all the rows.
    [[nodiscard]] static auto eliminate(Dense<double>& work, std::size_t n) -> bool {
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t best = k;
            for (std::size_t i = k + 1; i < work.rows(); ++i) {
                if (std::abs(work[i, k]) > std::abs(work[best, k])) {
                    best = i;
                }
            }
            const double size = std::abs(work[best, k]);
            if (!(size > 0.0) || !std::isfinite(size)) {
                return false;
            }
            std::ranges::swap_ranges(work.row(k), work.row(best));
            for (std::size_t i = k + 1; i < work.rows(); ++i) {
                const double factor = work[i, k] / work[k, k];
                if (factor != 0.0) {
                    std::ranges::transform(work.row(i), work.row(k), work.row(i).begin(),
                                           [factor](double x, double u) { return x - factor * u; });
                }
            }
        }
        return true;
    }

    System& system_;
    const BoundaryResidual& boundary_;
};

// The cubic Hermite and its derivative at the fraction s of an interval of length h.
auto cubic(double s, double h, std::span<const double> y0, std::span<const double> y1,
           std::span<const double> f0, std::span<const double> f1, Vector& y, Vector& slope) -> void {
    const double s2 = s * s;
    const double s3 = s2 * s;
    for (std::size_t r = 0; r < y0.size(); ++r) {
        y[r] = (1.0 - 3.0 * s2 + 2.0 * s3) * y0[r] + (3.0 * s2 - 2.0 * s3) * y1[r] +
               h * ((s - 2.0 * s2 + s3) * f0[r] + (s3 - s2) * f1[r]);
        slope[r] = 6.0 * (s - s2) * (y1[r] - y0[r]) / h + (1.0 - 4.0 * s + 3.0 * s2) * f0[r] +
                   (3.0 * s2 - 2.0 * s) * f1[r];
    }
}

auto valid_options(const BvpOptions& o) -> bool {
    return o.tolerance > 0.0 && std::isfinite(o.tolerance) && o.initial_intervals > 0 &&
           o.max_intervals >= o.initial_intervals && o.max_newton > 0;
}

}  // namespace

auto BvpSolution::at(double t) const -> Result<std::vector<double>> {
    if (!(t >= mesh_.front() && t <= mesh_.back())) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t n = states_.size() / mesh_.size();
    const auto it = std::ranges::upper_bound(mesh_, t);
    const auto after = std::min(static_cast<std::size_t>(it - mesh_.begin()), mesh_.size() - 1);
    const std::size_t i = after - 1;
    const double h = mesh_.at(after) - mesh_.at(i);
    const std::span<const double> y{states_};
    const std::span<const double> f{slopes_};
    Vector out(n);
    Vector slope(n);
    cubic((t - mesh_.at(i)) / h, h, y.subspan(i * n, n), y.subspan(after * n, n), f.subspan(i * n, n),
          f.subspan(after * n, n), out, slope);
    return out;
}

auto solve_bvp_collocation(const OdeRhs& f, const BoundaryResidual& boundary, double a, double b,
                           const BvpGuess& guess, const BvpOptions& options) -> Result<BvpSolution> {
    if (!f || !boundary || !guess || !std::isfinite(a) || !std::isfinite(b) || !(a < b) ||
        !valid_options(options)) {
        return make_error<BvpSolution>(MathError::domain_error);
    }
    Mesh mesh;
    for (std::size_t i = 0; i <= options.initial_intervals; ++i) {
        const double t = i == options.initial_intervals
                             ? b
                             : a + (b - a) * static_cast<double>(i) / static_cast<double>(options.initial_intervals);
        mesh.t.push_back(t);
        mesh.y.push_back(guess(t));
        if (mesh.y.back().size() != mesh.y.front().size() || mesh.y.back().empty() ||
            !odesolve_detail::all_finite(mesh.y.back())) {
            return make_error<BvpSolution>(MathError::domain_error);
        }
    }
    const std::size_t n = mesh.y.front().size();
    const OdeOptions plain;
    System system{.f = f, .options = plain, .n = n};
    Collocator collocator(system, boundary);
    while (true) {
        const auto e = collocator.solve(mesh, options.tolerance, options.max_newton);
        if (!e) {
            return std::unexpected(e.error());
        }
        // The residual of the cubic at the two inner points of the 5-point Lobatto rule.
        const std::size_t intervals = mesh.t.size() - 1;
        std::vector<std::size_t> parts(intervals, 1);
        double worst = 0.0;
        for (std::size_t i = 0; i < intervals; ++i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            double here = 0.0;
            for (const double side : {-1.0, 1.0}) {
                const double s = 0.5 + side * 0.5 * std::sqrt(3.0 / 7.0);
                Vector y(n);
                Vector slope(n);
                Vector value(n);
                cubic(s, h, mesh.y[i], mesh.y[next], e->slope[i], e->slope[next], y, slope);
                if (auto ok = system.rhs_at(mesh.t[i] + s * h, y, value); !ok) {
                    return std::unexpected(ok.error());
                }
                for (std::size_t r = 0; r < n; ++r) {
                    here = std::max(here, std::abs(slope[r] - value[r]) / (1.0 + std::abs(value[r])));
                }
            }
            worst = std::max(worst, here);
            if (here > options.tolerance) {
                parts[i] = here > 100.0 * options.tolerance ? 3 : 2;
            }
        }
        if (worst <= options.tolerance) {
            const auto singular = collocator.is_singular(mesh, *e, std::max({worst, e->size, 1e-14}));
            if (!singular) {
                return std::unexpected(singular.error());
            }
            if (*singular) {
                return make_error<BvpSolution>(MathError::not_converged);
            }
            Vector states;
            Vector slopes;
            for (std::size_t i = 0; i < mesh.t.size(); ++i) {
                states.insert(states.end(), mesh.y[i].begin(), mesh.y[i].end());
                slopes.insert(slopes.end(), e->slope[i].begin(), e->slope[i].end());
            }
            return BvpSolution{mesh.t, std::move(states), std::move(slopes), worst};
        }
        Mesh finer;
        for (std::size_t i = 0; i < intervals; ++i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            finer.t.push_back(mesh.t[i]);
            finer.y.push_back(mesh.y[i]);
            for (std::size_t k = 1; k < parts[i]; ++k) {
                const double s = static_cast<double>(k) / static_cast<double>(parts[i]);
                Vector y(n);
                Vector slope(n);
                cubic(s, h, mesh.y[i], mesh.y[next], e->slope[i], e->slope[next], y, slope);
                finer.t.push_back(mesh.t[i] + s * h);
                finer.y.push_back(std::move(y));
            }
        }
        finer.t.push_back(mesh.t.back());
        finer.y.push_back(mesh.y.back());
        if (finer.t.size() - 1 > options.max_intervals) {
            return make_error<BvpSolution>(MathError::not_converged);
        }
        mesh = std::move(finer);
    }
}

auto solve_bvp_shooting(const OdeRhs& f, const BoundaryResidual& boundary, double a, double b,
                        std::span<const double> initial_guess, const BvpOptions& options)
    -> Result<OdeSolution> {
    const std::size_t n = initial_guess.size();
    if (!f || !boundary || n == 0 || !std::isfinite(a) || !std::isfinite(b) || a == b ||
        !valid_options(options) || !odesolve_detail::all_finite(initial_guess) || !options.ode.events.empty()) {
        return make_error<OdeSolution>(MathError::domain_error);
    }
    Vector start(initial_guess.begin(), initial_guess.end());
    struct Shot {
        OdeSolution solution;
        Vector end;
        Vector residual;
    };
    const auto shoot = [&](const Vector& from) -> Result<Shot> {
        auto solution = solve_ivp(f, a, from, b, options.ode);
        if (!solution) {
            return std::unexpected(solution.error());
        }
        Vector end = solution->final_state();
        auto residual = boundary_values(boundary, from, end);
        if (!residual) {
            return std::unexpected(residual.error());
        }
        return Shot{std::move(*solution), std::move(end), std::move(*residual)};
    };
    auto current = shoot(start);
    if (!current) {
        return std::unexpected(current.error());
    }
    for (std::size_t k = 0; k < options.max_newton; ++k) {
        const double size = largest(current->residual);
        if (size <= options.tolerance) {
            return std::move(current->solution);
        }
        Dense<double> j(n, n);
        for (std::size_t c = 0; c < n; ++c) {
            // A difference well above the noise of the initial value solver.
            const double step = std::sqrt(std::max(options.ode.relative, kRound)) * std::max(std::abs(start[c]), 1.0);
            Vector moved = start;
            moved[c] += step;
            const double exact = moved[c] - start[c];
            const auto shot = shoot(moved);
            if (!shot) {
                return std::unexpected(shot.error());
            }
            for (std::size_t r = 0; r < n; ++r) {
                j[r, c] = (shot->residual[r] - current->residual[r]) / exact;
            }
        }
        const auto lu = Lu<double>::factor(std::move(j));
        if (!lu) {
            return make_error<OdeSolution>(MathError::not_converged);
        }
        Vector delta = current->residual;
        lu->solve(delta);
        bool improved = false;
        for (double damping = 1.0; damping > 1e-4 && !improved; damping *= 0.5) {
            Vector trial = start;
            std::ranges::transform(trial, delta, trial.begin(),
                                   [damping](double y, double d) { return y - damping * d; });
            if (!odesolve_detail::all_finite(trial)) {
                continue;
            }
            auto shot = shoot(trial);
            if (shot && largest(shot->residual) < size) {
                start = std::move(trial);
                current = std::move(shot);
                improved = true;
            }
        }
        if (!improved) {
            break;
        }
    }
    if (largest(current->residual) <= options.tolerance) {
        return std::move(current->solution);
    }
    return make_error<OdeSolution>(MathError::not_converged);
}

// --- Forward sensitivities ---------------------------------------------------

auto solve_sensitivities(const ParametricRhs& f, double t0, std::span<const double> y0,
                         std::span<const double> parameters, double t1, const OdeOptions& options)
    -> Result<SensitivitySolution> {
    const std::size_t n = y0.size();
    const std::size_t m = parameters.size();
    if (!f || n == 0 || m == 0 || !options.events.empty() || !options.mass.empty() || options.jacobian ||
        !options.absolute_by_component.empty() || !odesolve_detail::all_finite(parameters)) {
        return make_error<SensitivitySolution>(MathError::domain_error);
    }
    const Vector p(parameters.begin(), parameters.end());
    const OdeRhs augmented = [&f, &p, n, m](double t, std::span<const double> z, std::span<double> d)
        -> Result<void> {
        const auto y = z.first(n);
        if (auto ok = f(t, y, p, d.first(n)); !ok) {
            return ok;
        }
        const double size = largest(d.first(n));
        const double height = std::max(largest(y), 1.0);
        for (std::size_t j = 0; j < m; ++j) {
            const std::size_t block = j + 1;
            const auto column = z.subspan(block * n, n);
            // The central difference along (column, e_j) with this step.
            const auto difference = [&](double step) -> Result<Vector> {
                Vector up(y.begin(), y.end());
                Vector down = up;
                Vector q = p;
                std::ranges::transform(up, column, up.begin(), [step](double v, double s) { return v + step * s; });
                std::ranges::transform(down, column, down.begin(), [step](double v, double s) { return v - step * s; });
                q[j] = p[j] + step;
                Vector plus(n, 0.0);
                if (auto ok = f(t, up, q, plus); !ok) {
                    return std::unexpected(ok.error());
                }
                const double above = q[j];
                q[j] = p[j] - step;
                Vector minus(n, 0.0);
                if (auto ok = f(t, down, q, minus); !ok) {
                    return std::unexpected(ok.error());
                }
                const double width = above - q[j];
                std::ranges::transform(plus, minus, plus.begin(), [width](double a, double b) { return (a - b) / width; });
                return plus;
            };
            // f can vary on a scale far below |p_j| or |y|, which only f itself shows: the step
            // shrinks until halving it changes nothing, or until rounding hides the difference.
            const double weight = std::max(std::abs(p[j]), 1e-3);
            double step = std::cbrt(kRound) * weight / std::max(1.0, largest(column) * weight / height);
            auto out = d.subspan(block * n, n);
            std::optional<double> best;  // the least relative change; above 1/2 it is only rounding
            while (p[j] + 0.5 * step != p[j]) {
                const auto coarse = difference(step);
                const auto fine = difference(0.5 * step);
                if (!coarse || !fine) {
                    return std::unexpected(coarse ? fine.error() : coarse.error());
                }
                double change = 0.0;
                for (const auto [a, b] : std::views::zip(*coarse, *fine)) {
                    change = std::max(change, std::isfinite(a - b) ? std::abs(a - b) : std::numeric_limits<double>::infinity());
                }
                const double rounding = 8.0 * kRound * size / step;
                const double most = largest(*fine);
                const double relative = most > 0.0 ? (change + rounding) / most : std::numeric_limits<double>::infinity();
                if (!best || (relative < *best && relative < 0.5)) {
                    best = relative;
                    std::ranges::transform(*coarse, *fine, out.begin(), [](double a, double b) { return b + (b - a) / 3.0; });
                }
                // Nothing seen that stands clear of rounding: a small p_j itself says how much finer to look.
                const bool blind = most <= 100.0 * rounding && step > 1e-3 * std::abs(p[j]) && p[j] != 0.0;
                if (!blind && change <= std::max(1e-7 * most, rounding)) {
                    break;
                }
                step *= 0.125;
            }
        }
        return {};
    };
    Vector z0(n * (m + 1), 0.0);
    std::ranges::copy(y0, z0.begin());
    auto solution = solve_ivp(augmented, t0, z0, t1, options);
    if (!solution) {
        return std::unexpected(solution.error());
    }
    return SensitivitySolution{std::move(*solution), n, m};
}

auto SensitivitySolution::state(double t) const -> Result<std::vector<double>> {
    auto z = augmented_.at(t);
    if (z) {
        z->resize(dimension_);
    }
    return z;
}

auto SensitivitySolution::sensitivity(double t) const -> Result<std::vector<double>> {
    const auto z = augmented_.at(t);
    if (!z) {
        return std::unexpected(z.error());
    }
    Vector out(dimension_ * parameters_);
    for (std::size_t i = 0; i < dimension_; ++i) {
        for (std::size_t j = 0; j < parameters_; ++j) {
            out.at(i * parameters_ + j) = z->at((j + 1) * dimension_ + i);
        }
    }
    return out;
}

}  // namespace nimblecas
