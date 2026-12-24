// Boundary value problems and forward sensitivities of nimblecas.odesolve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;
import nimblecas.railway;
import :steppers;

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
    return boundary(ya, yb, r).and_then([&] {
        return odesolve_detail::all_finite(r) ? Result<Vector>{std::move(r)} : make_error<Vector>(MathError::undefined_value);
    });
}

// d boundary / d y(end) by forward differences; `first` picks the end.
auto boundary_jacobian(const BoundaryResidual& boundary, const Vector& ya, const Vector& yb,
                       const Vector& r, bool first) -> Result<Dense<double>> {
    const std::size_t n = ya.size();
    Dense<double> j(n, n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t c) {
        Vector a = ya;
        Vector b = yb;
        Vector& moved = first ? a : b;
        const double step = std::sqrt(kRound) * std::max(std::abs(moved[c]), 1.0);
        const double before = moved[c];
        moved[c] += step;
        const double exact = moved[c] - before;
        return boundary_values(boundary, a, b).transform([&](const Vector& value) {
            for (std::size_t i = 0; i < n; ++i) {
                j[i, c] = (value[i] - r[i]) / exact;
            }
        });
    }).transform([&] { return std::move(j); });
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
        const auto slope = [&](std::size_t i) { return system_.rhs_at(mesh.t[i], mesh.y[i], e.slope[i]); };
        const auto simpson = [&](std::size_t i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            for (const auto& [middle, y0, y1, f0, f1] : std::views::zip(e.middle[i], mesh.y[i], mesh.y[next], e.slope[i], e.slope[next])) {
                middle = 0.5 * (y0 + y1) + 0.125 * h * (f0 - f1);
            }
            return system_.rhs_at(mesh.t[i] + 0.5 * h, e.middle[i], e.centre[i]).transform([&, i, next, h] {
                for (const auto& [residual, y0, y1, f0, f, f1] :
                     std::views::zip(e.residual[i], mesh.y[i], mesh.y[next], e.slope[i], e.centre[i], e.slope[next])) {
                    residual = (y1 - y0) / h - (f0 + 4.0 * f + f1) / 6.0;
                    e.size = std::max(e.size, std::abs(residual) / (1.0 + std::abs(f)));
                }
            });
        };
        return try_for_each(std::views::iota(0UZ, mesh.t.size()), slope)
            .and_then([&] { return try_for_each(std::views::iota(0UZ, intervals), simpson); })
            .and_then([&] { return boundary_values(boundary_, mesh.y.front(), mesh.y.back()); })
            .transform([&](Vector boundary) {
                e.boundary = std::move(boundary);
                e.size = std::max(e.size, largest(e.boundary));
                return std::move(e);
            });
    }

    // The Newton correction. The matrix is block bidiagonal but for the rows of the boundary
    // conditions, which join the two ends; one unknown block is eliminated at a time, with row
    // pivoting among the rows that contain it, and the rows left over are carried on.
    [[nodiscard]] auto correction(const Mesh& mesh, const Equations& e) -> Result<std::vector<Vector>> {
        const std::size_t intervals = mesh.t.size() - 1;
        const auto at_ends = [&](bool first) { return boundary_jacobian(boundary_, mesh.y.front(), mesh.y.back(), e.boundary, first); };
        std::vector<Dense<double>> pivots;  // the n rows that determine y_i
        Dense<double> carried;
        std::optional<Dense<double>> here;  // J at the left end of the interval
        const auto eliminate_interval = [&](std::size_t i) {
            const std::size_t next = i + 1;
            const double h = mesh.t[next] - mesh.t[i];
            return (here ? Result<void>{} : system_.jacobian(mesh.t[i], mesh.y[i], e.slope[i]).transform([&](Dense<double> j) { here = std::move(j); }))
                .and_then([&] { return system_.jacobian(mesh.t[next], mesh.y[next], e.slope[next]); })
                .and_then([&](Dense<double> there) {
                    return system_.jacobian(mesh.t[i] + 0.5 * h, e.middle[i], e.centre[i])
                        .and_then([&](const Dense<double>& mid) {
                            return eliminated(interval_rows(carried, *here, there, mid, h, e.residual[i], next == intervals));
                        })
                        .transform([&](Dense<double> work) {
                            split(work, pivots, carried);
                            here = std::move(there);
                        });
                });
        };
        return at_ends(true)
            .and_then([&](const Dense<double>& left) {
                return at_ends(false).transform([&](const Dense<double>& right) { return boundary_rows(left, right, e.boundary); });
            })
            .transform(assign_to(carried))
            .and_then([&] { return try_for_each(std::views::iota(0UZ, intervals), eliminate_interval); })
            .and_then([&] { return last_unknown(carried); })
            .and_then([&](const Vector& last) { return substitute_back(pivots, last); });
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
        // Whether this change of the solution is large; if not, the next pattern follows it.
        const auto large = [&](const std::vector<Vector>& change) {
            Vector most(n, 0.0);
            for (const Vector& v : change) {
                std::ranges::transform(most, v, most.begin(), [](double a, double b) { return std::max(a, std::abs(b)); });
            }
            for (const auto [a, b] : std::views::zip(most, size)) {
                if (!(a <= 0.1 * b)) {
                    return std::optional{true};
                }
            }
            for (std::size_t i = 0; i < intervals; ++i) {
                std::ranges::transform(change[i], most, pattern[i].begin(),
                                       [](double v, double top) { return top > 0.0 ? v / top : 0.0; });
            }
            return std::optional<bool>{};
        };
        return try_find_first(std::views::iota(0, 3), [&](int) {
            for (std::size_t i = 0; i < intervals; ++i) {
                std::ranges::transform(e.centre[i], pattern[i], moved.residual[i].begin(), [level](double f, double x) { return level * (1.0 + std::abs(f)) * x; });
            }
            return correction(mesh, moved).transform(large);
        }).transform([](const std::optional<bool>& found) { return found.has_value(); });
    }

    // Damped Newton on one mesh.
    [[nodiscard]] auto solve(Mesh& mesh, double tolerance, std::size_t iterations) -> Result<Equations> {
        struct Newton {
            Equations e;
            std::size_t count = 0;
            bool stuck = false;  // or at the level of rounding
        };
        const auto open = [&](const Newton& x) { return !x.stuck && x.count < iterations && !(x.e.size <= 1e-2 * tolerance); };
        const auto step = [&](Newton x) {
            return correction(mesh, x.e)
                .and_then([&](const std::vector<Vector>& delta) { return damped(mesh, x.e.size, delta); })
                .transform([&](std::optional<Equations> better) {
                    ++x.count;
                    x.stuck = !better;
                    if (better) {
                        x.e = *std::move(better);
                    }
                    return std::move(x);
                });
        };
        return equations(mesh)
            .and_then([&](Equations e) { return try_while(Newton{.e = std::move(e)}, open, step); })
            .and_then([&](Newton x) {
                return x.e.size <= tolerance ? Result<Equations>{std::move(x.e)} : make_error<Equations>(MathError::not_converged);
            });
    }

private:
    // Moves the mesh values along delta by the first of the lengths 1, 1/2, ... that brings the
    // equations below `size`. Empty when none does. A value that is not finite counts as larger.
    [[nodiscard]] auto damped(Mesh& mesh, double size, const std::vector<Vector>& delta) -> Result<std::optional<Equations>> {
        using Better = std::optional<Equations>;
        return try_find_first(std::views::iota(0, 10), [&](int halvings) {
            const double damping = std::ldexp(1.0, -halvings);
            Mesh trial = mesh;
            for (std::size_t i = 0; i < trial.y.size(); ++i) {
                std::ranges::transform(trial.y[i], delta[i], trial.y[i].begin(),
                                       [damping](double y, double d) { return y + damping * d; });
            }
            return equations(trial)
                .transform([&](Equations value) {
                    if (!(value.size < size)) {
                        return Better{};
                    }
                    mesh = std::move(trial);
                    return Better{std::move(value)};
                })
                .or_else([](MathError why) { return why == MathError::undefined_value ? Result<Better>{Better{}} : make_error<Better>(why); });
        });
    }

    // The rows of the boundary conditions. Columns of the working rows: y_i, y_{i+1}, y_last, the
    // right-hand side.
    [[nodiscard]] static auto boundary_rows(const Dense<double>& left, const Dense<double>& right, const Vector& boundary)
        -> Dense<double> {
        const std::size_t n = boundary.size();
        Dense<double> rows(n, 3 * n + 1);
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(left.row(r), rows.row(r).begin());
            std::ranges::copy(right.row(r), rows.row(r).subspan(2 * n, n).begin());
            rows.row(r).back() = -boundary[r];
        }
        return rows;
    }

    // The carried rows and, below them, the equations of an interval of length h with the Jacobians
    // at its left end, its right end and its middle.
    [[nodiscard]] static auto interval_rows(const Dense<double>& carried, const Dense<double>& here, const Dense<double>& there,
                                            const Dense<double>& mid, double h, const Vector& residual, bool final) -> Dense<double> {
        const std::size_t n = residual.size();
        Dense<double> work(2 * n, carried.cols());
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(carried.row(r), work.row(r).begin());
            const std::size_t below = n + r;
            auto row = work.row(below);
            for (std::size_t c = 0; c < n; ++c) {
                double product_left = 0.0;
                double product_right = 0.0;
                for (std::size_t k = 0; k < n; ++k) {
                    product_left += mid[r, k] * here[k, c];
                    product_right += mid[r, k] * there[k, c];
                }
                const double unit = r == c ? 1.0 : 0.0;
                const double a = -unit / h - (here[r, c] + 2.0 * mid[r, c] + 0.5 * h * product_left) / 6.0;
                const double b = unit / h - (there[r, c] + 2.0 * mid[r, c] - 0.5 * h * product_right) / 6.0;
                row.subspan(0, n)[c] = a;
                row.subspan(n, n)[c] = b;
            }
            row.back() = -residual[r];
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
        return work;
    }

    [[nodiscard]] auto eliminated(Dense<double> work) const -> Result<Dense<double>> {
        return eliminate(work, system_.n) ? Result<Dense<double>>{std::move(work)} : make_error<Dense<double>>(MathError::not_converged);
    }

    // The upper half of the eliminated rows determines the first unknown, the lower half is carried on.
    static auto split(const Dense<double>& work, std::vector<Dense<double>>& pivots, Dense<double>& carried) -> void {
        const std::size_t n = carried.rows();
        Dense<double> top(n, work.cols());
        carried = Dense<double>(n, work.cols());
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(work.row(r), top.row(r).begin());
            const std::size_t below = n + r;
            const auto from = work.row(below);
            // The next block of columns moves into the place of the eliminated one.
            std::ranges::copy(from.subspan(n, n), carried.row(r).begin());
            std::ranges::copy(from.subspan(2 * n), carried.row(r).subspan(2 * n).begin());
        }
        pivots.push_back(std::move(top));
    }

    // What is left involves y_last alone.
    [[nodiscard]] auto last_unknown(const Dense<double>& carried) -> Result<Vector> {
        const std::size_t n = system_.n;
        Dense<double> closing(n, n);
        Vector last(n);
        for (std::size_t r = 0; r < n; ++r) {
            std::ranges::copy(carried.row(r).subspan(2 * n, n), closing.row(r).begin());
            last[r] = carried.row(r).back();
        }
        ++system_.statistics.factorizations;
        return Lu<double>::factor_or(std::move(closing), MathError::not_converged).transform([&](const Lu<double>& lu) {
            lu.solve(last);
            return std::move(last);
        });
    }

    [[nodiscard]] auto substitute_back(const std::vector<Dense<double>>& pivots, const Vector& last) const -> Result<std::vector<Vector>> {
        const std::size_t n = system_.n;
        const std::size_t intervals = pivots.size();
        std::vector<Vector> delta(intervals + 1, Vector(n));
        delta.back() = last;
        for (std::size_t i = intervals; i-- > 0;) {
            const Dense<double>& rows = pivots[i];
            const std::size_t next = i + 1;
            for (std::size_t r = n; r-- > 0;) {
                const auto row = rows.row(r);
                double value = row.back();
                for (std::size_t c = 0; const auto& [own, x, ahead, y, end, z] :
                                        std::views::zip(row.first(n), delta[i], row.subspan(n, n), delta[next], row.subspan(2 * n, n), last)) {
                    if (next != intervals) {
                        value -= ahead * y;
                    }
                    value -= end * z;
                    if (c++ > r) {
                        value -= own * x;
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
                    odesolve_detail::update<double>(work.row(i), work.row(k), [factor](double x, double u) { return x - factor * u; });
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
    for (const auto& [value, rate, a, b, fa, fb] : std::views::zip(y, slope, y0, y1, f0, f1)) {
        value = (1.0 - 3.0 * s2 + 2.0 * s3) * a + (3.0 * s2 - 2.0 * s3) * b +
                h * ((s - 2.0 * s2 + s3) * fa + (s3 - s2) * fb);
        rate = 6.0 * (s - s2) * (b - a) / h + (1.0 - 4.0 * s + 3.0 * s2) * fa +
               (3.0 * s2 - 2.0 * s) * fb;
    }
}

// For each interval the largest residual of the cubic at the two inner points of the 5-point
// Lobatto rule.
auto interval_errors(System& system, const Mesh& mesh, const Equations& e) -> Result<Vector> {
    const std::size_t n = system.n;
    return try_transform(std::views::iota(0UZ, mesh.t.size() - 1), [&](std::size_t i) {
        const std::size_t next = i + 1;
        const double h = mesh.t[next] - mesh.t[i];
        return try_fold(std::array{-1.0, 1.0}, 0.0, [&](double here, double side) {
            const double s = 0.5 + side * 0.5 * std::sqrt(3.0 / 7.0);
            Vector y(n);
            Vector slope(n);
            Vector value(n);
            cubic(s, h, mesh.y[i], mesh.y[next], e.slope[i], e.slope[next], y, slope);
            return system.rhs_at(mesh.t[i] + s * h, y, value).transform([&] {
                for (std::size_t r = 0; r < n; ++r) {
                    here = std::max(here, std::abs(slope[r] - value[r]) / (1.0 + std::abs(value[r])));
                }
                return here;
            });
        });
    });
}

// Divides the intervals whose error is above the tolerance.
auto refine(Mesh& mesh, const Equations& e, const Vector& errors, const BvpOptions& options) -> Result<void> {
    const std::size_t n = mesh.y.front().size();
    Mesh finer;
    for (std::size_t i = 0; i < errors.size(); ++i) {
        const std::size_t next = i + 1;
        const double h = mesh.t[next] - mesh.t[i];
        const std::size_t parts = !(errors[i] > options.tolerance) ? 1 : errors[i] > 100.0 * options.tolerance ? 3 : 2;
        finer.t.push_back(mesh.t[i]);
        finer.y.push_back(mesh.y[i]);
        for (std::size_t k = 1; k < parts; ++k) {
            const double s = static_cast<double>(k) / static_cast<double>(parts);
            Vector y(n);
            Vector slope(n);
            cubic(s, h, mesh.y[i], mesh.y[next], e.slope[i], e.slope[next], y, slope);
            finer.t.push_back(mesh.t[i] + s * h);
            finer.y.push_back(std::move(y));
        }
    }
    finer.t.push_back(mesh.t.back());
    finer.y.push_back(mesh.y.back());
    if (finer.t.size() - 1 > options.max_intervals) {
        return make_error<void>(MathError::not_converged);
    }
    mesh = std::move(finer);
    return {};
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
    const OdeOptions plain;
    System system{.f = f, .options = plain, .n = mesh.y.front().size()};
    Collocator collocator(system, boundary);
    return odesolve_detail::until_found<BvpSolution>([&] {
        return collocator.solve(mesh, options.tolerance, options.max_newton).and_then([&](const Equations& e) {
            return interval_errors(system, mesh, e).and_then([&](const Vector& errors) -> Result<std::optional<BvpSolution>> {
                const double worst = std::ranges::max(errors);
                if (worst > options.tolerance) {
                    return refine(mesh, e, errors, options).transform([] { return std::optional<BvpSolution>{}; });
                }
                return collocator.is_singular(mesh, e, std::max({worst, e.size, 1e-14})).and_then([&](bool singular) -> Result<std::optional<BvpSolution>> {
                    if (singular) {
                        return make_error<std::optional<BvpSolution>>(MathError::not_converged);
                    }
                    return BvpSolution{mesh.t, std::ranges::to<Vector>(mesh.y | std::views::join), std::ranges::to<Vector>(e.slope | std::views::join), worst};
                });
            });
        });
    });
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
    const auto shoot = [&](const Vector& from) {
        return solve_ivp(f, a, from, b, options.ode).and_then([&](OdeSolution solution) {
            Vector end = solution.final_state();
            return boundary_values(boundary, from, end).transform([&](Vector residual) {
                return Shot{std::move(solution), std::move(end), std::move(residual)};
            });
        });
    };
    // The differences of the residual at the present start.
    const auto jacobian = [&](const Shot& current) {
        Dense<double> j(n, n);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t c) {
            // A difference well above the noise of the initial value solver.
            const double step = std::sqrt(std::max(options.ode.relative, kRound)) * std::max(std::abs(start[c]), 1.0);
            Vector moved = start;
            moved[c] += step;
            const double exact = moved[c] - start[c];
            return shoot(moved).transform([&](const Shot& shot) {
                for (std::size_t r = 0; r < n; ++r) {
                    j[r, c] = (shot.residual[r] - current.residual[r]) / exact;
                }
            });
        }).transform([&] { return std::move(j); });
    };
    // The first of the damped steps that lowers the residual; a shot that fails does not.
    const auto improved = [&](const Vector& delta, double size) -> std::optional<Shot> {
        for (double damping = 1.0; damping > 1e-4; damping *= 0.5) {
            Vector trial = start;
            std::ranges::transform(trial, delta, trial.begin(),
                                   [damping](double y, double d) { return y - damping * d; });
            if (!odesolve_detail::all_finite(trial)) {
                continue;
            }
            auto shot = shoot(trial);
            if (shot && largest(shot->residual) < size) {
                start = std::move(trial);
                return *std::move(shot);
            }
        }
        return std::nullopt;
    };
    struct Newton {
        Shot shot;
        std::size_t count = 0;
        bool stuck = false;
    };
    const auto open = [&](const Newton& x) {
        return !x.stuck && x.count < options.max_newton && !(largest(x.shot.residual) <= options.tolerance);
    };
    const auto correct = [&](Newton x) {
        return jacobian(x.shot)
            .and_then([](Dense<double> j) { return Lu<double>::factor_or(std::move(j), MathError::not_converged); })
            .transform([&](const Lu<double>& lu) {
                Vector delta = x.shot.residual;
                lu.solve(delta);
                auto better = improved(delta, largest(x.shot.residual));
                ++x.count;
                x.stuck = !better;
                if (better) {
                    x.shot = *std::move(better);
                }
                return std::move(x);
            });
    };
    return shoot(start)
        .and_then([&](Shot first) { return try_while(Newton{.shot = std::move(first)}, open, correct); })
        .and_then([&](Newton x) {
            return largest(x.shot.residual) <= options.tolerance ? Result<OdeSolution>{std::move(x.shot.solution)}
                                                                 : make_error<OdeSolution>(MathError::not_converged);
        });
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
        // The central difference of f along (column, e_j) with this step.
        const auto difference = [&](std::span<const double> column, std::size_t j, double step) -> Result<Vector> {
            Vector up(y.begin(), y.end());
            Vector down = up;
            Vector q = p;
            std::ranges::transform(up, column, up.begin(), [step](double v, double s) { return v + step * s; });
            std::ranges::transform(down, column, down.begin(), [step](double v, double s) { return v - step * s; });
            q[j] = p[j] + step;
            Vector plus(n, 0.0);
            Vector minus(n, 0.0);
            return f(t, up, q, plus)
                .and_then([&] {
                    q[j] = p[j] - step;
                    return f(t, down, q, minus);
                })
                .transform([&] {
                    const double above = p[j] + step;
                    const double width = above - q[j];
                    std::ranges::transform(plus, minus, plus.begin(), [width](double a, double b) { return (a - b) / width; });
                    return std::move(plus);
                });
        };
        const auto sensitivity = [&](std::size_t j) {
            const double size = largest(d.first(n));
            const double height = std::max(largest(y), 1.0);
            const std::size_t block = j + 1;
            const auto column = z.subspan(block * n, n);
            // f can vary on a scale far below |p_j| or |y|, which only f itself shows: the step
            // shrinks until halving it changes nothing, or until rounding hides the difference.
            const double weight = std::max(std::abs(p[j]), 1e-3);
            auto out = d.subspan(block * n, n);
            struct Search {
                double step;
                bool done = false;
                std::optional<double> best = std::nullopt;  // the least relative change; above 1/2 it is only rounding
            };
            const auto open = [&](const Search& x) { return !x.done && p[j] + 0.5 * x.step != p[j]; };
            const auto judge = [&](Search x, const Vector& coarse, const Vector& fine) {
                double change = 0.0;
                for (const auto [a, b] : std::views::zip(coarse, fine)) {
                    change = std::max(change, std::isfinite(a - b) ? std::abs(a - b) : std::numeric_limits<double>::infinity());
                }
                const double rounding = 8.0 * kRound * size / x.step;
                const double most = largest(fine);
                const double relative = most > 0.0 ? (change + rounding) / most : std::numeric_limits<double>::infinity();
                if (!x.best || (relative < *x.best && relative < 0.5)) {
                    x.best = relative;
                    std::ranges::transform(coarse, fine, out.begin(), [](double a, double b) { return b + (b - a) / 3.0; });
                }
                // Nothing seen that stands clear of rounding: a small p_j itself says how much finer to look.
                const bool blind = most <= 100.0 * rounding && x.step > 1e-3 * std::abs(p[j]) && p[j] != 0.0;
                x.done = !blind && change <= std::max(1e-7 * most, rounding);
                x.step *= 0.125;
                return x;
            };
            return try_while(Search{.step = std::cbrt(kRound) * weight / std::max(1.0, largest(column) * weight / height)}, open, [&](const Search& x) {
                return difference(column, j, x.step).and_then([&](const Vector& coarse) {
                    return difference(column, j, 0.5 * x.step).transform([&](const Vector& fine) { return judge(x, coarse, fine); });
                });
            }).transform([](const Search&) {});
        };
        return f(t, y, p, d.first(n)).and_then([&] { return try_for_each(std::views::iota(0UZ, m), sensitivity); });
    };
    Vector z0(n * (m + 1), 0.0);
    std::ranges::copy(y0, z0.begin());
    return solve_ivp(augmented, t0, z0, t1, options).transform([&](OdeSolution solution) {
        return SensitivitySolution{std::move(solution), n, m};
    });
}

auto SensitivitySolution::state(double t) const -> Result<std::vector<double>> {
    return augmented_.at(t).transform([this](Vector z) {
        z.resize(dimension_);
        return z;
    });
}

auto SensitivitySolution::sensitivity(double t) const -> Result<std::vector<double>> {
    return augmented_.at(t).transform([this](const Vector& z) {
        Vector out(dimension_ * parameters_);
        for (std::size_t i = 0; i < dimension_; ++i) {
            for (std::size_t j = 0; j < parameters_; ++j) {
                out.at(i * parameters_ + j) = z.at((j + 1) * dimension_ + i);
            }
        }
        return out;
    });
}

}  // namespace nimblecas
