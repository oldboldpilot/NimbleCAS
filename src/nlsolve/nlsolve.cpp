// Implementation of nimblecas.nlsolve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.nlsolve;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.parallel;
import nimblecas.plugin;
import nimblecas.port.linear_solver;

namespace nimblecas::nlsolve::detail {

using Vec = std::vector<double>;
// A matrix-free linear operator y = A x that may fail (e.g. a non-finite evaluation);
// used by GMRES so the Jacobian-vector product need never be materialised.
using LinOp = std::function<Result<Vec>(std::span<const double>)>;

[[nodiscard]] auto all_finite(std::span<const double> v) noexcept -> bool {
    for (const double e : v) {
        if (!std::isfinite(e)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] auto dot(std::span<const double> a, std::span<const double> b) noexcept -> double {
    double acc = 0.0;
    const std::size_t n = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < n; ++i) {
        acc = std::fma(a[i], b[i], acc);
    }
    return acc;
}

[[nodiscard]] auto norm2(std::span<const double> v) noexcept -> double {
    return std::sqrt(dot(v, v));
}

[[nodiscard]] auto sub(std::span<const double> a, std::span<const double> b) -> Vec {
    const std::size_t n = a.size();
    Vec out(n);
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = a[i] - b[i];
    }
    return out;
}

[[nodiscard]] auto scale(std::span<const double> v, double s) -> Vec {
    Vec out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        out[i] = v[i] * s;
    }
    return out;
}

// y <- y + alpha*x  (in place; sizes must match).
auto axpy(Vec& y, double alpha, std::span<const double> x) -> void {
    for (std::size_t i = 0; i < y.size(); ++i) {
        y[i] = std::fma(alpha, x[i], y[i]);
    }
}

// x + lambda*s as a fresh vector.
[[nodiscard]] auto step_point(std::span<const double> x, double lambda,
                              std::span<const double> s) -> Vec {
    Vec out(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        out[i] = std::fma(lambda, s[i], x[i]);
    }
    return out;
}

[[nodiscard]] auto check_options(const Options& o) -> Result<void> {
    if (!(o.tol >= 0.0) || !(o.fd_step > 0.0) || !std::isfinite(o.fd_step) ||
        !(o.armijo_reduction > 0.0 && o.armijo_reduction < 1.0) ||
        !(o.armijo_alpha >= 0.0) || !std::isfinite(o.armijo_alpha)) {
        return make_error<void>(MathError::domain_error);
    }
    if (o.max_iter > kMaxIterations || o.max_backtrack > kMaxBacktrack) {
        return make_error<void>(MathError::not_implemented);
    }
    return {};
}

// Evaluate F(x), requiring the result to have exactly `expect` entries and be finite.
// A dimension mismatch or non-finite value is a hard domain_error (the caller controls
// whether that is fatal or merely a mid-iteration breakdown).
[[nodiscard]] auto eval_checked(const ResidualFn& F, std::span<const double> x,
                                std::size_t expect, std::size_t& fevals) -> Result<Vec> {
    Vec y = F(x);
    ++fevals;
    if (y.size() != expect) {
        return make_error<Vec>(MathError::domain_error);
    }
    if (!all_finite(y)) {
        return make_error<Vec>(MathError::domain_error);
    }
    return y;
}

// Dense forward/central finite-difference Jacobian, ROW-MAJOR m x n, where m = |F(x)|
// and n = |x|. Column j perturbs x_j by h_j = step*(1 + |x_j|) (a relative step that
// avoids a zero increment at x_j == 0). Fx is the (already computed) value F(x), reused
// for the forward difference. Truncation error is O(h) forward, O(h^2) central.
[[nodiscard]] auto fd_jacobian(const ResidualFn& F, std::span<const double> x,
                               std::span<const double> Fx, double step, bool central,
                               std::size_t& fevals) -> Result<Vec> {
    const std::size_t n = x.size();
    const std::size_t m = Fx.size();
    Vec J(m * n, 0.0);
    Vec xp(x.begin(), x.end());
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
        const double h = step * (1.0 + std::abs(x[j]));
        const double xj = x[j];
        const auto branch = [&]() -> Result<void> {
            if (central) {
                xp[j] = xj + h;
                return eval_checked(F, xp, m, fevals).and_then([&](const auto& fp) -> Result<void> {
                    xp[j] = xj - h;
                    return eval_checked(F, xp, m, fevals).transform([&](const auto& fm) {
                        const double inv = 1.0 / (2.0 * h);
                        for (std::size_t i = 0; i < m; ++i) {
                            J[i * n + j] = (fp[i] - fm[i]) * inv;
                        }
                    });
                });
            } else {
                xp[j] = xj + h;
                return eval_checked(F, xp, m, fevals).transform([&](const auto& fp) {
                    const double inv = 1.0 / h;
                    for (std::size_t i = 0; i < m; ++i) {
                        J[i * n + j] = (fp[i] - Fx[i]) * inv;
                    }
                });
            }
            return {};
        };
        return branch().transform([&] {
            xp[j] = xj;  // restore for the next column
        });
    }).and_then([&]() -> Result<Vec> { return std::move(J); });
}

// Matrix-free Jacobian-vector product Jv ~= (F(x + eps v) - Fx)/eps with Kelley's step
// eps = sqrt(u) (1 + ||x||) / ||v||, u = machine epsilon. Returns 0 for v == 0.
[[nodiscard]] auto jv_product(const ResidualFn& F, std::span<const double> x,
                              std::span<const double> Fx, std::span<const double> v,
                              std::size_t& fevals) -> Result<Vec> {
    const std::size_t m = Fx.size();
    const double vn = norm2(v);
    if (vn == 0.0) {
        return Vec(m, 0.0);
    }
    static const double sqrt_eps = std::sqrt(std::numeric_limits<double>::epsilon());
    const double eps = sqrt_eps * (1.0 + norm2(x)) / vn;
    const Vec xp = step_point(x, eps, v);
    return eval_checked(F, xp, m, fevals).and_then([&](const auto& fp) -> Result<Vec> {
        Vec jv = sub(fp, Fx);
        const double inv = 1.0 / eps;
        for (double& e : jv) {
            e *= inv;
        }
        return std::move(jv);
    });
}

using ports::ILinearSolver;

// The step that solves A x = b, for A row by row.
[[nodiscard]] auto solve_step(const ILinearSolver& linear, std::span<const double> A, std::span<const double> b) -> Result<Vec> {
    return linear.solve(A, b).transform([](ports::LinearSolution solution) { return std::move(solution.x); });
}

// Dense inverse of an n x n matrix (row-major) via n right-hand-side solves. Returns
// nullopt when the matrix is singular; callers fall back to a scaled identity.
[[nodiscard]] auto invert(const ILinearSolver& linear, const Vec& A, std::size_t n) -> std::optional<Vec> {
    Vec inv(n * n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        Vec e(n, 0.0);
        e[k] = 1.0;
        auto col = solve_step(linear, A, e);
        if (!col) {
            return std::nullopt;
        }
        for (std::size_t i = 0; i < n; ++i) {
            inv[i * n + k] = (*col)[i];
        }
    }
    return inv;
}

// y = M v for a dense row-major n x n matrix M.
[[nodiscard]] auto matvec(const Vec& M, std::span<const double> v, std::size_t n) -> Vec {
    Vec y(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double acc = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            acc = std::fma(M[i * n + j], v[j], acc);
        }
        y[i] = acc;
    }
    return y;
}

// Result of an Armijo backtracking line search along the direction s from x.
struct LineSearch {
    Vec x_new;        // accepted point x + lambda*s
    Vec F_new;        // F(x_new)
    double fnorm{0.0};  // ||F(x_new)||_2
    double lambda{0.0}; // accepted step length
    bool ok{false};     // did we find an acceptable (finite / decreasing) step?
};

// Armijo backtracking on the residual norm: accept the first lambda in {1, r, r^2, ...}
// with ||F(x + lambda s)|| <= (1 - alpha*lambda) ||F(x)||. When opts.line_search is off
// this degenerates to the full undamped Newton step (lambda == 1), accepted as long as
// F(x + s) is finite — that is exactly the globalisation-free behaviour that lets plain
// Newton diverge from a poor start.
[[nodiscard]] auto line_search(const ResidualFn& F, std::span<const double> x,
                               std::span<const double> s, double fnorm, std::size_t m,
                               const Options& opts, std::size_t& fevals) -> LineSearch {
    LineSearch out;
    if (!opts.line_search) {
        Vec xn = step_point(x, 1.0, s);
        if (!all_finite(xn)) {
            return out;  // ok == false: diverged off to non-finite
        }
        Vec fn = F(xn);
        ++fevals;
        if (fn.size() != m || !all_finite(fn)) {
            return out;
        }
        out.x_new = std::move(xn);
        out.fnorm = norm2(fn);
        out.F_new = std::move(fn);
        out.lambda = 1.0;
        out.ok = true;
        return out;
    }
    double lambda = 1.0;
    for (std::size_t bt = 0; bt <= opts.max_backtrack; ++bt) {
        Vec xn = step_point(x, lambda, s);
        if (all_finite(xn)) {
            Vec fn = F(xn);
            ++fevals;
            if (fn.size() == m && all_finite(fn)) {
                const double fnn = norm2(fn);
                if (fnn <= (1.0 - opts.armijo_alpha * lambda) * fnorm) {
                    out.x_new = std::move(xn);
                    out.fnorm = fnn;
                    out.F_new = std::move(fn);
                    out.lambda = lambda;
                    out.ok = true;
                    return out;
                }
            }
        }
        lambda *= opts.armijo_reduction;
    }
    return out;  // ok == false: could not achieve sufficient decrease
}

// Compact restarted GMRES(m) for A x = b with a matrix-free operator, no preconditioner,
// x0 = 0. Modified Gram-Schmidt Arnoldi + Givens rotations. `rtol` is relative to ||b||.
// Returns the best iterate found even if the inner tolerance was not met (an inexact
// Newton step is acceptable). Propagates an operator failure as its error.
[[nodiscard]] auto gmres(const LinOp& A, const Vec& b, std::size_t m, double rtol,
                         std::size_t max_restarts) -> Result<Vec> {
    const std::size_t n = b.size();
    Vec x(n, 0.0);
    const double bnorm = norm2(b);
    if (bnorm == 0.0 || m == 0) {
        return x;
    }
    const double target = rtol * bnorm;
    return try_find_first(std::views::iota(0UZ, max_restarts + 1), [&](std::size_t restart) -> Result<std::optional<Vec>> {
        Vec r;
        const auto branch = [&]() -> Result<void> {
            if (restart == 0) {
                r = b;  // since x == 0
            } else {
                return A(x).transform([&](const auto& Ax) { r = sub(b, Ax); });
            }
            return {};
        };
        return branch().and_then([&]() -> Result<std::optional<Vec>> {
            const double beta = norm2(r);
            if (beta <= target) {
                return x;
            }
            std::vector<Vec> V;
            V.reserve(m + 1);
            V.push_back(scale(r, 1.0 / beta));
            std::vector<Vec> H(m, Vec(m + 1, 0.0));  // H[col][row]
            Vec cs(m, 0.0);
            Vec sn(m, 0.0);
            Vec g(m + 1, 0.0);
            g[0] = beta;
            std::size_t kdim = 0;
            return try_find_first(std::views::iota(0UZ, m), [&](std::size_t k) -> Result<std::optional<bool>> {
                return A(V[k]).and_then([&](auto w_) -> Result<std::optional<bool>> {
                    Vec w = std::move(w_);
                    for (std::size_t i = 0; i <= k; ++i) {
                        const double hik = dot(w, V[i]);
                        H[k][i] = hik;
                        axpy(w, -hik, V[i]);
                    }
                    const double hkp = norm2(w);
                    H[k][k + 1] = hkp;
                    const bool lucky = !(hkp > 1e-14 * beta);
                    if (!lucky) {
                        V.push_back(scale(w, 1.0 / hkp));
                    }
                    // Apply the previously computed Givens rotations to column k.
                    for (std::size_t i = 0; i < k; ++i) {
                        const double t = H[k][i];
                        H[k][i] = cs[i] * t + sn[i] * H[k][i + 1];
                        H[k][i + 1] = -sn[i] * t + cs[i] * H[k][i + 1];
                    }
                    // New rotation to annihilate the sub-diagonal H[k][k+1].
                    const double h0 = H[k][k];
                    const double h1 = H[k][k + 1];
                    const double denom = std::hypot(h0, h1);
                    if (denom == 0.0) {
                        cs[k] = 1.0;
                        sn[k] = 0.0;
                    } else {
                        cs[k] = h0 / denom;
                        sn[k] = h1 / denom;
                    }
                    H[k][k] = cs[k] * h0 + sn[k] * h1;
                    H[k][k + 1] = 0.0;
                    const double g0 = g[k];
                    g[k] = cs[k] * g0;
                    g[k + 1] = -sn[k] * g0;
                    kdim = k + 1;
                    if (std::abs(g[k + 1]) <= target || lucky) {
                        return true;
                    }
                    return {};
                });
            }).and_then([&](const auto&) -> Result<std::optional<Vec>> {
                // Solve the kdim x kdim upper-triangular least-squares system R y = g.
                Vec y(kdim, 0.0);
                for (std::size_t i = kdim; i-- > 0;) {
                    double s = g[i];
                    for (std::size_t j = i + 1; j < kdim; ++j) {
                        s = std::fma(-H[j][i], y[j], s);
                    }
                    const double diag = H[i][i];
                    if (diag == 0.0) {
                        break;  // breakdown: keep the partial update accumulated so far
                    }
                    y[i] = s / diag;
                }
                for (std::size_t j = 0; j < kdim; ++j) {
                    axpy(x, y[j], V[j]);
                }
                return A(x).and_then([&](const auto& Ax) -> Result<std::optional<Vec>> {
                    if (norm2(sub(b, Ax)) <= target) {
                        return std::move(x);
                    }
                    return {};
                });
            });
        });
    }).and_then([&](auto decided) -> Result<Vec> {
        if (decided) {
            return *std::move(decided);
        }
        return std::move(x);  // best inexact step
    });
}

// A provider of the dense n x n Jacobian at (x, Fx): analytic wrappers ignore Fx, the
// finite-difference wrapper reuses it for the forward difference.
using JacProvider = std::function<Result<Vec>(std::span<const double>, std::span<const double>,
                                               std::size_t&)>;

// Shared driver for the dense Newton family. `refresh` controls how often the Jacobian
// is recomputed: 1 = every step (Newton), 0 = only once (chord), m = every m steps
// (Shamanskii). The linear step J s = -F is solved by dense Gaussian elimination; a
// singular factorisation or a failed line search ends the run with converged=false.
[[nodiscard]] auto dense_steps(const ILinearSolver& linear, const ResidualFn& F, const JacProvider& jac,
                               std::span<const double> x0, const Options& opts,
                               std::size_t refresh) -> Result<SolveResult> {
    const std::size_t n = x0.size();
    if (n == 0 || !all_finite(x0)) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return check_options(opts).and_then([&]() -> Result<SolveResult> {
        if (n > kMaxDenseUnknowns) {
            return make_error<SolveResult>(MathError::not_implemented);
        }
        std::size_t fevals = 0;
        Vec x(x0.begin(), x0.end());
        return eval_checked(F, x, n, fevals).and_then([&](auto Fx_) -> Result<SolveResult> {
            Vec Fx = std::move(Fx_);
            double fnorm = norm2(Fx);
            Vec J;
            bool have_J = false;
            return try_find_first(std::views::iota(0UZ, opts.max_iter), [&](std::size_t it) -> Result<std::optional<SolveResult>> {
                if (fnorm <= opts.tol) {
                    return SolveResult{std::move(x), fnorm, it, true, fevals};
                }
                const bool refresh_now = refresh >= 1 && (it % refresh == 0);
                if (!have_J || refresh_now) {
                    auto Jr = jac(x, Fx, fevals);
                    if (!Jr) {
                        // A singular/failed Jacobian at the start point is a domain_error; once
                        // iterating it is a breakdown -> stop with the best iterate so far.
                        if (!have_J) {
                            return make_error<std::optional<SolveResult>>(Jr.error());
                        }
                        return SolveResult{std::move(x), fnorm, it, false, fevals};
                    }
                    J = std::move(*Jr);
                    have_J = true;
                }
                Vec rhs = scale(Fx, -1.0);
                auto step = solve_step(linear, J, rhs);
                if (!step) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};  // singular
                }
                auto ls = line_search(F, x, *step, fnorm, n, opts, fevals);
                if (!ls.ok) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};  // stagnation
                }
                x = std::move(ls.x_new);
                Fx = std::move(ls.F_new);
                fnorm = ls.fnorm;
                return {};
            }).and_then([&](auto decided) -> Result<SolveResult> {
                if (decided) {
                    return *std::move(decided);
                }
                // The convergence test sits at the loop TOP, so an iterate that first meets tolerance on
                // the final permitted iteration would exit here — re-check the residual so it is reported
                // converged rather than falsely converged=false.
                return SolveResult{std::move(x), fnorm, opts.max_iter, fnorm <= opts.tol, fevals};
            });
        });
    });
}

[[nodiscard]] auto dense_family(const ResidualFn& F, const JacProvider& jac, std::span<const double> x0, const Options& opts,
                                std::size_t refresh) -> Result<SolveResult> {
    return service<ILinearSolver>().and_then(
        [&](const std::shared_ptr<ILinearSolver>& linear) { return dense_steps(*linear, F, jac, x0, opts, refresh); });
}

}  // namespace nimblecas::nlsolve::detail

namespace nimblecas::nlsolve {

auto finite_difference_jacobian(const ResidualFn& F, std::span<const double> x,
                                              double step, bool central)
    -> Result<std::vector<double>> {
    if (x.empty() || !detail::all_finite(x) || !(step > 0.0) || !std::isfinite(step)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::size_t fevals = 0;
    std::vector<double> Fx = F(x);
    ++fevals;
    if (Fx.empty() || !detail::all_finite(Fx)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (Fx.size() > kMaxDenseEntries / x.size()) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    return detail::fd_jacobian(F, x, Fx, step, central, fevals);
}

auto newton(const ResidualFn& F, std::span<const double> x0,
                          const Options& opts) -> Result<SolveResult> {
    const detail::JacProvider jac = [&](std::span<const double> x,
                                  std::span<const double> Fx,
                                        std::size_t& evals) -> Result<detail::Vec> {
        return detail::fd_jacobian(F, x, Fx, opts.fd_step, opts.central_diff, evals);
    };
    // Finite-difference evaluations inside the provider are not threaded into the public
    // function_evals count (they are an implementation detail of the Jacobian estimate).
    return detail::dense_family(F, jac, x0, opts, /*refresh=*/1);
}

auto newton(const ResidualFn& F, const JacobianFn& J,
                          std::span<const double> x0, const Options& opts)
    -> Result<SolveResult> {
    const std::size_t n = x0.size();
    const detail::JacProvider jac = [&, n](std::span<const double> x,
                                     std::span<const double>,
                                        std::size_t&) -> Result<detail::Vec> {
        std::vector<double> j = J(x);
        if (j.size() != n * n || !detail::all_finite(j)) {
            return make_error<detail::Vec>(MathError::domain_error);
        }
        return j;
    };
    return detail::dense_family(F, jac, x0, opts, /*refresh=*/1);
}

auto newton_scalar(const std::function<double(double)>& f, const std::function<double(double)>& slope,
                                 double x0, const Options& opts) -> Result<ScalarResult> {
    if (!std::isfinite(x0) || !f) {
        return make_error<ScalarResult>(MathError::domain_error);
    }
    return detail::check_options(opts).and_then([&]() -> Result<ScalarResult> {
        // As the norm of a vector of one entry.
        const auto size = [](double v) { return std::sqrt(v * v); };
        ScalarResult r{.x = x0};
        double value = f(x0);
        if (!std::isfinite(value)) {
            return make_error<ScalarResult>(MathError::domain_error);
        }
        r.residual = size(value);
        const auto slope_at = [&](double x, double fx) -> double {
            if (slope) {
                return slope(x);
            }
            const double h = opts.fd_step * (1.0 + std::abs(x));
            return opts.central_diff ? (f(x + h) - f(x - h)) * (1.0 / (2.0 * h)) : (f(x + h) - fx) * (1.0 / h);
        };
        for (; r.iterations < opts.max_iter; ++r.iterations) {
            if (r.residual <= opts.tol) {
                r.converged = true;
                return std::move(r);
            }
            const double d = slope_at(r.x, value);
            if (!std::isfinite(d) && r.iterations == 0) {
                return make_error<ScalarResult>(MathError::domain_error);
            }
            const double step = -value / d;
            if (!std::isfinite(d) || !std::isfinite(step)) {
                return std::move(r);
            }
            // The first of the halvings that decreases |f| enough.
            bool moved = false;
            double lambda = 1.0;
            const std::size_t halvings = opts.line_search ? opts.max_backtrack : 0;
            for (std::size_t k = 0; k <= halvings && !moved; ++k) {
                const double x = std::fma(lambda, step, r.x);
                const double fx = std::isfinite(x) ? f(x) : x;
                if (std::isfinite(fx) && (!opts.line_search || size(fx) <= (1.0 - opts.armijo_alpha * lambda) * r.residual)) {
                    r.x = x;
                    value = fx;
                    r.residual = size(fx);
                    moved = true;
                }
                lambda *= opts.armijo_reduction;
            }
            if (!moved) {
                return std::move(r);
            }
        }
        r.converged = r.residual <= opts.tol;
        return std::move(r);
    });
}

auto chord(const ResidualFn& F, std::span<const double> x0,
                         const Options& opts) -> Result<SolveResult> {
    const detail::JacProvider jac = [&](std::span<const double> x,
                                  std::span<const double> Fx,
                                        std::size_t& evals) -> Result<detail::Vec> {
        return detail::fd_jacobian(F, x, Fx, opts.fd_step, opts.central_diff, evals);
    };
    return detail::dense_family(F, jac, x0, opts, /*refresh=*/0);
}

auto chord(const ResidualFn& F, const JacobianFn& J,
                         std::span<const double> x0, const Options& opts)
    -> Result<SolveResult> {
    const std::size_t n = x0.size();
    const detail::JacProvider jac = [&, n](std::span<const double> x,
                                     std::span<const double>,
                                        std::size_t&) -> Result<detail::Vec> {
        std::vector<double> j = J(x);
        if (j.size() != n * n || !detail::all_finite(j)) {
            return make_error<detail::Vec>(MathError::domain_error);
        }
        return j;
    };
    return detail::dense_family(F, jac, x0, opts, /*refresh=*/0);
}

auto shamanskii(const ResidualFn& F, std::span<const double> x0,
                              std::size_t m, const Options& opts)
    -> Result<SolveResult> {
    const std::size_t refresh = m == 0 ? 1 : m;
    const detail::JacProvider jac = [&](std::span<const double> x,
                                  std::span<const double> Fx,
                                        std::size_t& evals) -> Result<detail::Vec> {
        return detail::fd_jacobian(F, x, Fx, opts.fd_step, opts.central_diff, evals);
    };
    return detail::dense_family(F, jac, x0, opts, refresh);
}

auto shamanskii(const ResidualFn& F, const JacobianFn& J,
                              std::span<const double> x0, std::size_t m,
                              const Options& opts) -> Result<SolveResult> {
    const std::size_t n = x0.size();
    const std::size_t refresh = m == 0 ? 1 : m;
    const detail::JacProvider jac = [&, n](std::span<const double> x,
                                     std::span<const double>,
                                        std::size_t&) -> Result<detail::Vec> {
        std::vector<double> j = J(x);
        if (j.size() != n * n || !detail::all_finite(j)) {
            return make_error<detail::Vec>(MathError::domain_error);
        }
        return j;
    };
    return detail::dense_family(F, jac, x0, opts, refresh);
}

namespace {
auto broyden_steps(const detail::ILinearSolver& linear, const ResidualFn& F, std::span<const double> x0, const Options& opts, BroydenVariant variant) -> Result<SolveResult> {
    using detail::Vec;
    const std::size_t n = x0.size();
    if (n == 0 || !detail::all_finite(x0)) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return detail::check_options(opts).and_then([&]() -> Result<SolveResult> {
        if (n > kMaxDenseUnknowns) {
            return make_error<SolveResult>(MathError::not_implemented);
        }
        std::size_t fevals = 0;
        Vec x(x0.begin(), x0.end());
        return detail::eval_checked(F, x, n, fevals).and_then([&](auto Fx_) -> Result<SolveResult> {
            Vec Fx = std::move(Fx_);
            double fnorm = detail::norm2(Fx);

            // Seed H ~ J(x0)^{-1}; fall back to the identity when J0 is singular.
            Vec H(n * n, 0.0);
            {
                auto J0 = detail::fd_jacobian(F, x, Fx, opts.fd_step, opts.central_diff, fevals);
                std::optional<Vec> Hopt = J0 ? detail::invert(linear, *J0, n) : std::nullopt;
                if (Hopt) {
                    H = std::move(*Hopt);
                } else {
                    for (std::size_t i = 0; i < n; ++i) {
                        H[i * n + i] = 1.0;
                    }
                }
            }

            for (std::size_t it = 0; it < opts.max_iter; ++it) {
                if (fnorm <= opts.tol) {
                    return SolveResult{std::move(x), fnorm, it, true, fevals};
                }
                // Quasi-Newton direction d = -H F.
                Vec d = detail::matvec(H, Fx, n);
                for (double& e : d) {
                    e = -e;
                }
                auto ls = detail::line_search(F, x, d, fnorm, n, opts, fevals);
                if (!ls.ok) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};
                }
                Vec s = detail::sub(ls.x_new, x);     // s = x_new - x = lambda*d
                Vec y = detail::sub(ls.F_new, Fx);    // y = F_new - F
                Vec Hy = detail::matvec(H, y, n);
                Vec u = detail::sub(s, Hy);           // s - H y
                if (variant == BroydenVariant::good) {
                    const double denom = detail::dot(s, Hy);  // s^T H y
                    if (std::abs(denom) > 1e-300) {
                        // sTH_j = sum_i s_i H[i][j]  (row vector s^T H)
                        Vec sTH(n, 0.0);
                        for (std::size_t i = 0; i < n; ++i) {
                            const double si = s[i];
                            for (std::size_t j = 0; j < n; ++j) {
                                sTH[j] = std::fma(si, H[i * n + j], sTH[j]);
                            }
                        }
                        const double inv = 1.0 / denom;
                        for (std::size_t i = 0; i < n; ++i) {
                            const double ui = u[i] * inv;
                            for (std::size_t j = 0; j < n; ++j) {
                                H[i * n + j] = std::fma(ui, sTH[j], H[i * n + j]);
                            }
                        }
                    }
                } else {
                    const double denom = detail::dot(y, y);  // y^T y
                    if (denom > 1e-300) {
                        const double inv = 1.0 / denom;
                        for (std::size_t i = 0; i < n; ++i) {
                            const double ui = u[i] * inv;
                            for (std::size_t j = 0; j < n; ++j) {
                                H[i * n + j] = std::fma(ui, y[j], H[i * n + j]);
                            }
                        }
                    }
                }
                x = std::move(ls.x_new);
                Fx = std::move(ls.F_new);
                fnorm = ls.fnorm;
            }
            return SolveResult{std::move(x), fnorm, opts.max_iter, fnorm <= opts.tol, fevals};
        });
    });
}
}  // namespace

auto broyden(const ResidualFn& F, std::span<const double> x0, const Options& opts, BroydenVariant variant) -> Result<SolveResult> {
    return service<detail::ILinearSolver>().and_then(
        [&](const std::shared_ptr<detail::ILinearSolver>& linear) { return broyden_steps(*linear, F, x0, opts, variant); });
}

auto newton_krylov(const ResidualFn& F, std::span<const double> x0,
                                 const Options& opts, std::size_t krylov_dim)
    -> Result<SolveResult> {
    using detail::Vec;
    const std::size_t n = x0.size();
    if (n == 0 || !detail::all_finite(x0)) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return detail::check_options(opts).and_then([&]() -> Result<SolveResult> {
        std::size_t fevals = 0;
        Vec x(x0.begin(), x0.end());
        return detail::eval_checked(F, x, n, fevals).and_then([&](auto Fx_) -> Result<SolveResult> {
            Vec Fx = std::move(Fx_);
            double fnorm = detail::norm2(Fx);

            // A Krylov space has at most n dimensions, and each one stores a vector.
            const std::size_t m =
                std::min({krylov_dim == 0 ? std::size_t{30} : krylov_dim, n, std::size_t{500}});
            constexpr double eta_max = 0.9;
            constexpr double gamma = 0.9;
            double eta = 0.5;  // initial forcing term

            for (std::size_t it = 0; it < opts.max_iter; ++it) {
                if (fnorm <= opts.tol) {
                    return SolveResult{std::move(x), fnorm, it, true, fevals};
                }
                // Matrix-free operator v |-> J(x) v via a finite-difference directional derivative.
                const detail::LinOp A = [&](std::span<const double> v) -> Result<Vec> {
                    return detail::jv_product(F, x, Fx, v, fevals);
                };
                const Vec b = detail::scale(Fx, -1.0);  // solve J s = -F
                auto step = detail::gmres(A, b, m, eta, /*max_restarts=*/2);
                if (!step) {
                    // Non-finite Jv breakdown inside the inner solve -> stop with best iterate.
                    return SolveResult{std::move(x), fnorm, it, false, fevals};
                }
                auto ls = detail::line_search(F, x, *step, fnorm, n, opts, fevals);
                if (!ls.ok) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};
                }
                const double fnorm_old = fnorm;
                x = std::move(ls.x_new);
                Fx = std::move(ls.F_new);
                fnorm = ls.fnorm;

                // Eisenstat-Walker Choice 2 update with the two standard safeguards.
                double eta_new = gamma * (fnorm / fnorm_old) * (fnorm / fnorm_old);
                const double eta_safe = gamma * eta * eta;
                if (eta_safe > 0.1) {
                    eta_new = std::max(eta_new, eta_safe);
                }
                eta = std::min(eta_max, eta_new);
                // Avoid oversolving near convergence: never demand more than ~0.5*tol/||F||.
                if (fnorm > 0.0) {
                    eta = std::max(eta, 0.5 * opts.tol / fnorm);
                }
                eta = std::min(eta, eta_max);
            }
            return SolveResult{std::move(x), fnorm, opts.max_iter, fnorm <= opts.tol, fevals};
        });
    });
}

namespace {
auto anderson_steps(const detail::ILinearSolver& linear, const ResidualFn& g, std::span<const double> x0, std::size_t window, const Options& opts) -> Result<SolveResult> {
    using detail::Vec;
    const std::size_t n = x0.size();
    if (n == 0 || !detail::all_finite(x0)) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return detail::check_options(opts).and_then([&]() -> Result<SolveResult> {
        std::size_t fevals = 0;
        Vec x(x0.begin(), x0.end());

        // No more than n differences can be independent, and depth + 1 cannot wrap.
        const std::size_t depth = std::min({window, n, std::size_t{64}});

        // History of g-values and residuals f = g(x) - x, capped to window+1 columns.
        std::deque<Vec> gh;
        std::deque<Vec> fh;

        const auto residual = [&](const Vec& xv) -> Result<std::pair<Vec, Vec>> {
            return detail::eval_checked(g, xv, n, fevals).and_then([&](auto gv) -> Result<std::pair<Vec, Vec>> {
                Vec f = detail::sub(gv, xv);
                return std::pair<Vec, Vec>{std::move(gv), std::move(f)};
            });
        };

        return residual(x).and_then([&](auto first) -> Result<SolveResult> {
            gh.push_back(std::move(first.first));
            fh.push_back(std::move(first.second));
            double fnorm = detail::norm2(fh.back());

            for (std::size_t it = 0; it < opts.max_iter; ++it) {
                if (fnorm <= opts.tol) {
                    return SolveResult{std::move(x), fnorm, it, true, fevals};
                }
                const Vec& g_k = gh.back();
                const Vec& f_k = fh.back();
                const std::size_t hist = fh.size() - 1;             // available difference columns
                const std::size_t mk = std::min(depth, hist);       // mixing depth this step

                Vec x_next;
                if (mk == 0) {
                    x_next = g_k;  // plain Picard step
                } else {
                    // Build difference matrices over the last mk+1 history entries:
                    //   dF columns: f_{j+1} - f_j     (n x mk)
                    //   dG columns: g_{j+1} - g_j     (n x mk)
                    const std::size_t base = fh.size() - mk - 1;
                    std::vector<Vec> dF(mk);
                    std::vector<Vec> dG(mk);
                    for (std::size_t c = 0; c < mk; ++c) {
                        dF[c] = detail::sub(fh[base + c + 1], fh[base + c]);
                        dG[c] = detail::sub(gh[base + c + 1], gh[base + c]);
                    }
                    // Normal equations (dF^T dF + mu I) gamma = dF^T f_k, mu a tiny Tikhonov term.
                    Vec ATA(mk * mk, 0.0);
                    Vec ATb(mk, 0.0);
                    for (std::size_t a = 0; a < mk; ++a) {
                        for (std::size_t bcol = 0; bcol < mk; ++bcol) {
                            ATA[a * mk + bcol] = detail::dot(dF[a], dF[bcol]);
                        }
                        ATb[a] = detail::dot(dF[a], f_k);
                    }
                    double tr = 0.0;
                    for (std::size_t a = 0; a < mk; ++a) {
                        tr += ATA[a * mk + a];
                    }
                    const double mu = 1e-12 * (tr > 0.0 ? tr : 1.0);
                    for (std::size_t a = 0; a < mk; ++a) {
                        ATA[a * mk + a] += mu;
                    }
                    auto gam = detail::solve_step(linear, ATA, ATb);
                    if (!gam) {
                        x_next = g_k;  // ill-conditioned mixing -> safe Picard fallback
                    } else {
                        // x_{k+1} = g_k - sum_c gamma_c dG_c.
                        x_next = g_k;
                        for (std::size_t c = 0; c < mk; ++c) {
                            detail::axpy(x_next, -(*gam)[c], dG[c]);
                        }
                    }
                }

                if (!detail::all_finite(x_next)) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};  // breakdown
                }
                auto nxt = residual(x_next);
                if (!nxt) {
                    return SolveResult{std::move(x), fnorm, it, false, fevals};
                }
                x = std::move(x_next);
                gh.push_back(std::move(nxt->first));
                fh.push_back(std::move(nxt->second));
                while (fh.size() > depth + 1) {
                    fh.pop_front();
                    gh.pop_front();
                }
                fnorm = detail::norm2(fh.back());
            }
            return SolveResult{std::move(x), fnorm, opts.max_iter, fnorm <= opts.tol, fevals};
        });
    });
}
}  // namespace

auto anderson(const ResidualFn& g, std::span<const double> x0, std::size_t window, const Options& opts) -> Result<SolveResult> {
    return service<detail::ILinearSolver>().and_then(
        [&](const std::shared_ptr<detail::ILinearSolver>& linear) { return anderson_steps(*linear, g, x0, window, opts); });
}

// --- Levenberg-Marquardt (nonlinear least squares) --------------------------
namespace detail_lm {
using detail::Vec;

// One LM driver parameterised by a Jacobian provider returning the DENSE m x n Jacobian.
[[nodiscard]] auto run(const detail::ILinearSolver& linear, const ResidualFn& F,
                              const std::function<Result<Vec>(std::span<const double>, std::size_t,
                                                        std::size_t&)>& jac,
                              std::span<const double> x0, const Options& opts, double lambda0)
    -> Result<SolveResult> {
    const std::size_t n = x0.size();
    if (n == 0 || !detail::all_finite(x0)) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return detail::check_options(opts).and_then([&]() -> Result<SolveResult> {
        if (n > kMaxDenseUnknowns) {
            return make_error<SolveResult>(MathError::not_implemented);
        }
        std::size_t fevals = 0;
        Vec x(x0.begin(), x0.end());
        Vec Fx = F(x);
        ++fevals;
        const std::size_t m = Fx.size();
        if (m == 0 || m < n || !detail::all_finite(Fx)) {
            // m < n is an under-determined least-squares problem (rank-deficient normal
            // equations); reject up front rather than silently returning a bogus point.
            return make_error<SolveResult>(MathError::domain_error);
        }
        if (m > kMaxDenseEntries / n) {
            return make_error<SolveResult>(MathError::not_implemented);
        }
        double fnorm = detail::norm2(Fx);
        double lambda = lambda0 > 0.0 ? lambda0 : 1e-3;

        return try_find_first(std::views::iota(0UZ, opts.max_iter), [&](std::size_t it) -> Result<std::optional<SolveResult>> {
            auto Jr = jac(x, m, fevals);
            if (!Jr) {
                if (it == 0) {
                    return make_error<std::optional<SolveResult>>(Jr.error());
                }
                return SolveResult{std::move(x), fnorm, it, false, fevals};
            }
            const Vec& J = *Jr;  // m x n row-major
            // Normal-equation pieces: A = J^T J (n x n), grad = J^T F (n).
            Vec A(n * n, 0.0);
            Vec grad(n, 0.0);
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    const double jij = J[i * n + j];
                    grad[j] = std::fma(jij, Fx[i], grad[j]);
                    for (std::size_t k = 0; k < n; ++k) {
                        A[j * n + k] = std::fma(jij, J[i * n + k], A[j * n + k]);
                    }
                }
            }
            // Stationarity test on the gradient of ||F||^2 (== 2 J^T F).
            double gmax = 0.0;
            for (const double gv : grad) {
                gmax = std::max(gmax, std::abs(gv));
            }
            if (fnorm <= opts.tol || gmax <= opts.tol) {
                return SolveResult{std::move(x), fnorm, it, true, fevals};
            }
            // Inner damping loop: grow lambda until the trial step reduces the cost.
            bool accepted = false;
            for (std::size_t inner = 0; inner < 40; ++inner) {
                Vec M = A;
                for (std::size_t j = 0; j < n; ++j) {
                    const double djj = A[j * n + j];
                    // Marquardt scaling: (J^T J + lambda diag(J^T J)) delta = -J^T F.
                    M[j * n + j] += lambda * (djj > 0.0 ? djj : 1.0);
                }
                Vec rhs = detail::scale(grad, -1.0);
                auto delta = detail::solve_step(linear, M, rhs);
                if (!delta) {
                    lambda *= 4.0;  // singular damped system -> more damping
                    if (lambda > 1e18) {
                        return SolveResult{std::move(x), fnorm, it, false, fevals};
                    }
                    continue;
                }
                Vec x_try = detail::step_point(x, 1.0, *delta);
                if (!detail::all_finite(x_try)) {
                    lambda *= 4.0;
                    continue;
                }
                Vec F_try = F(x_try);
                ++fevals;
                if (F_try.size() != m || !detail::all_finite(F_try)) {
                    lambda *= 4.0;
                    if (lambda > 1e18) {
                        return SolveResult{std::move(x), fnorm, it, false, fevals};
                    }
                    continue;
                }
                const double fn_try = detail::norm2(F_try);
                if (fn_try < fnorm) {
                    x = std::move(x_try);
                    Fx = std::move(F_try);
                    fnorm = fn_try;
                    lambda = std::max(lambda / 3.0, 1e-12);  // trust step -> less damping
                    accepted = true;
                    break;
                }
                lambda *= 4.0;  // reject -> gradient-descent-like, smaller step
                if (lambda > 1e18) {
                    return SolveResult{std::move(x), fnorm, it + 1, false, fevals};
                }
            }
            if (!accepted) {
                return SolveResult{std::move(x), fnorm, it + 1, false, fevals};
            }
            return {};
        }).and_then([&](auto decided) -> Result<SolveResult> {
            if (decided) {
                return *std::move(decided);
            }
            return SolveResult{std::move(x), fnorm, opts.max_iter, fnorm <= opts.tol, fevals};
        });
    });
}

}  // namespace detail_lm

auto levenberg_marquardt(const ResidualFn& F, std::span<const double> x0,
                                       const Options& opts, double lambda0)
    -> Result<SolveResult> {
    const auto jac = [&](std::span<const double> x, std::size_t m,
                         std::size_t& evals) -> Result<detail::Vec> {
        return detail::eval_checked(F, x, m, evals).and_then([&](const auto& Fx) -> Result<detail::Vec> { return detail::fd_jacobian(F, x, Fx, opts.fd_step, opts.central_diff, evals); });
    };
    return service<detail::ILinearSolver>().and_then([&](const std::shared_ptr<detail::ILinearSolver>& linear) {
        return detail_lm::run(*linear, F, jac, x0, opts, lambda0);
    });
}

auto levenberg_marquardt(const ResidualFn& F, const JacobianFn& J,
                                       std::span<const double> x0, const Options& opts,
                                       double lambda0) -> Result<SolveResult> {
    const auto jac = [&](std::span<const double> x, std::size_t m,
                         std::size_t&) -> Result<detail::Vec> {
        std::vector<double> j = J(x);
        if (j.size() != m * x.size() || !detail::all_finite(j)) {
            return make_error<detail::Vec>(MathError::domain_error);
        }
        return j;
    };
    return service<detail::ILinearSolver>().and_then([&](const std::shared_ptr<detail::ILinearSolver>& linear) {
        return detail_lm::run(*linear, F, jac, x0, opts, lambda0);
    });
}

}  // namespace nimblecas::nlsolve

namespace nimblecas::nlsolve::detail {

// A comparable summary of one start's outcome under the deterministic total order.
struct Candidate {
    std::size_t index{0};
    double residual{std::numeric_limits<double>::infinity()};
    bool converged{false};
    bool valid{false};
};

// Strict "a is better than b" under (valid > invalid, converged desc, residual asc,
// index asc). A total order over valid candidates (indices are unique), so the chosen
// minimum is independent of evaluation/fold order — the source of determinism.
[[nodiscard]] inline auto better_candidate(const Candidate& a, const Candidate& b) noexcept
    -> bool {
    if (a.valid != b.valid) {
        return a.valid;  // any real result beats "no result"
    }
    if (!a.valid) {
        return false;  // neither is a candidate
    }
    if (a.converged != b.converged) {
        return a.converged;  // a converged root beats a non-converged iterate
    }
    if (a.residual != b.residual) {
        return a.residual < b.residual;  // then smaller residual
    }
    return a.index < b.index;  // then lowest global start index
}

// Evaluate the solver from every start whose global index is in `which`, in parallel and
// order-preserving (results[k] <-> which[k]), then reduce to the single best under the
// deterministic total order. `which` MUST be ascending so the reduction's index tie-break
// is unambiguous; the fold is serial over a total order, hence thread-count independent.
[[nodiscard]] inline auto multistart_over(const ResidualFn& F,
                                          std::span<const std::vector<double>> starts,
                                          std::span<const std::size_t> which,
                                          const Solver& solver, const Options& opts,
                                          std::size_t grain) -> MultistartResult {
    MultistartResult best{};  // valid == false
    const std::size_t n = which.size();
    if (n == 0 || !solver) {
        return best;
    }
    // Fan-out: transform_index is blocking, order-preserving, and deterministic (the
    // result depends only on the solver, not on scheduling). Each task writes its own slot.
    std::vector<Result<SolveResult>> results = nimblecas::parallel::transform_index(
        n,
        [&](std::size_t k) -> Result<SolveResult> {
            return solver(F, std::span<const double>{starts[which[k]]}, opts);
        },
        grain);

    Candidate best_cand{};  // invalid sentinel (residual = +inf)
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t g = which[k];
        auto& r = results[k];
        const Candidate cand{
            g,
            r.has_value() ? r->residual_norm : std::numeric_limits<double>::infinity(),
            r.has_value() && r->converged,
            r.has_value()};
        if (better_candidate(cand, best_cand)) {
            best_cand = cand;
            best.result = std::move(*r);  // only reached when r has a value
            best.start_index = g;
            best.valid = true;
        }
    }
    return best;
}

}  // namespace nimblecas::nlsolve::detail

namespace nimblecas::nlsolve {

auto parallel_multistart(const ResidualFn& F,
                                       std::span<const std::vector<double>> starts,
                                       const Options& opts,
                                       const Solver& solver,
                                       std::size_t grain) -> Result<SolveResult> {
    std::vector<std::size_t> which(starts.size());
    std::iota(which.begin(), which.end(), std::size_t{0});
    MultistartResult best =
        detail::multistart_over(F, starts, std::span<const std::size_t>{which}, solver, opts, grain);
    if (!best.valid) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return std::move(best.result);
}

auto multistart_shard(const ResidualFn& F,
                                    std::span<const std::vector<double>> starts,
                                    std::size_t shard_index, std::size_t num_shards,
                                    const Options& opts,
                                    const Solver& solver) -> MultistartResult {
    if (num_shards == 0 || shard_index >= num_shards) {
        return MultistartResult{};  // invalid: no result
    }
    // i % num_shards == shard_index, enumerated in ascending global-index order.
    std::vector<std::size_t> which;
    which.reserve(starts.size() / num_shards + 1);
    for (std::size_t i = shard_index; i < starts.size(); i += num_shards) {
        which.push_back(i);
    }
    return detail::multistart_over(F, starts, std::span<const std::size_t>{which}, solver, opts,
                                   /*grain=*/1);
}

auto reduce_multistart(std::span<const MultistartResult> shard_results)
    -> Result<SolveResult> {
    detail::Candidate best_cand{};  // invalid sentinel
    std::optional<std::reference_wrapper<const MultistartResult>> best;
    for (const MultistartResult& s : shard_results) {
        const detail::Candidate cand{
            s.start_index,
            s.valid ? s.result.residual_norm : std::numeric_limits<double>::infinity(),
            s.valid && s.result.converged,
            s.valid};
        if (detail::better_candidate(cand, best_cand)) {
            best_cand = cand;
            best = s;
        }
    }
    if (!best || !best->get().valid) {
        return make_error<SolveResult>(MathError::domain_error);
    }
    return best->get().result;
}

}  // namespace nimblecas::nlsolve
