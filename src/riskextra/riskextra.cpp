// Implementation of nimblecas.riskextra.
// @author Olumuyiwa Oluwasanmi

module nimblecas.riskextra;

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.linear_solver;
import nimblecas.rng;

namespace nimblecas::riskextra {
namespace {

constexpr std::size_t kMaxMatrixDim = 4096;   // dense covariance / correlation cap (DoS guard)
constexpr std::size_t kMaxQpDim = 512;        // active-set QP asset cap (dense KKT is O(n)-sized)
constexpr std::size_t kMaxLpDim = 8192;       // simplex variables + constraints cap
constexpr std::size_t kMaxScenarios = 1024;   // CVaR scenario cap (dense simplex; each scenario
                                              // adds an LP variable and a constraint, kept well
                                              // inside kMaxLpDim so a within-cap instance always
                                              // fits the tableau)
constexpr std::size_t kMaxCvarAssets = 128;   // CVaR asset cap
constexpr std::int64_t kMaxPeriods = 100'000; // amortisation period cap

// --- small matrix predicates -----------------------------------------------

[[nodiscard]] auto is_square_finite(std::span<const std::vector<double>> m) -> bool {
    const std::size_t n = m.size();
    if (n == 0 || n > kMaxMatrixDim) { return false; }
    for (const auto& row : m) {
        if (row.size() != n) { return false; }
        for (const double v : row) {
            if (!std::isfinite(v)) { return false; }
        }
    }
    return true;
}

// A square matrix of finite entries that is symmetric but for rounding.
[[nodiscard]] auto is_covariance(std::span<const std::vector<double>> m) -> bool {
    if (!is_square_finite(m)) { return false; }
    for (std::size_t i = 0; i < m.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(m[i][j] - m[j][i]) > 1e-9 * (std::abs(m[i][j]) + std::abs(m[j][i]))) { return false; }
        }
    }
    return true;
}

// --- lower Cholesky (robust relative pivot floor; rejects non-PD/non-finite) -
// Matches the honesty contract of the analytics Cholesky: refuses a positive-SEMI-definite
// (collinear) matrix whose Schur pivot is a tiny positive float, and refuses a NaN pivot.
[[nodiscard]] auto cholesky_lower(std::span<const std::vector<double>> m)
    -> std::optional<std::vector<std::vector<double>>> {
    const std::size_t n = m.size();
    std::vector<std::vector<double>> L(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double s = m[i][j];
            for (std::size_t k = 0; k < j; ++k) { s -= L[i][k] * L[j][k]; }
            if (i == j) {
                const double pivot_floor = 1e-12 * std::abs(m[i][i]);
                if (!std::isfinite(s) || s <= pivot_floor) { return std::nullopt; }
                L[i][j] = std::sqrt(s);
            } else {
                L[i][j] = s / L[j][j];
            }
        }
    }
    return L;
}

// --- two-phase dense simplex core -------------------------------------------
// A single constraint after sign-normalisation (rhs made >= 0).
struct Con {
    std::vector<double> a;  // coefficients over the n structural variables
    int rel;                // 0: <=, 1: ==, 2: >=
    double rhs;             // >= 0
};

// Runs the simplex (minimisation) on a canonical tableau. Returns 0 optimal, 1 unbounded,
// 2 iteration budget exhausted. `forbidden[j]` blocks column j from entering the basis
// (used to freeze artificial columns out of phase 2). Entering column: smallest index with a
// strictly-negative reduced cost (Bland). Leaving row: min-ratio, ties broken by smallest
// basic index (Bland) — together these guarantee termination.
[[nodiscard]] auto simplex_run(std::vector<std::vector<double>>& tab, std::vector<double>& rhs,
                               std::vector<std::size_t>& basis, const std::vector<double>& cost,
                               const std::vector<bool>& forbidden, int max_iter) -> int {
    const std::size_t m = tab.size();
    if (m == 0) { return 0; }
    const std::size_t total = tab[0].size();
    for (int iter = 0; iter < max_iter; ++iter) {
        std::size_t entering = total;
        for (std::size_t j = 0; j < total; ++j) {
            if (forbidden[j]) { continue; }
            double red = cost[j];
            for (std::size_t i = 0; i < m; ++i) { red -= cost[basis[i]] * tab[i][j]; }
            if (red < -1e-9) { entering = j; break; }
        }
        if (entering == total) { return 0; }  // optimal
        std::size_t leaving = m;
        double best_ratio = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            const double col = tab[i][entering];
            if (col <= 1e-9) { continue; }
            const double ratio = rhs[i] / col;
            if (leaving == m || ratio < best_ratio - 1e-12 ||
                (std::abs(ratio - best_ratio) <= 1e-12 && basis[i] < basis[leaving])) {
                leaving = i;
                best_ratio = ratio;
            }
        }
        if (leaving == m) { return 1; }  // unbounded
        const double piv = tab[leaving][entering];
        for (std::size_t j = 0; j < total; ++j) { tab[leaving][j] /= piv; }
        rhs[leaving] /= piv;
        for (std::size_t i = 0; i < m; ++i) {
            if (i == leaving) { continue; }
            const double f = tab[i][entering];
            if (f == 0.0) { continue; }
            for (std::size_t j = 0; j < total; ++j) { tab[i][j] -= f * tab[leaving][j]; }
            rhs[i] -= f * rhs[leaving];
        }
        basis[leaving] = entering;
    }
    return 2;  // budget exhausted
}

[[nodiscard]] auto largest(std::span<const double> v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
}

// Solves min c.x s.t. the (already sign-normalised) constraint list, x >= 0, via two phases. The
// tolerances below are for numbers near 1.
[[nodiscard]] auto solve_scaled(std::size_t n, const std::vector<Con>& cons,
                                std::span<const double> c) -> Result<LinProgResult> {
    const std::size_t m = cons.size();
    // No constraints: the feasible region is just x >= 0. Any strictly-negative objective
    // coefficient lets that variable grow without bound; otherwise the optimum is x = 0.
    if (m == 0) {
        for (const double v : c) {
            if (v < -1e-12) { return LinProgResult{LinProgStatus::unbounded, 0.0, {}}; }
        }
        return LinProgResult{LinProgStatus::optimal, 0.0, std::vector<double>(n, 0.0)};
    }
    // Count auxiliary columns.
    std::size_t extra = 0;
    for (const auto& con : cons) {
        if (con.rel == 0) { extra += 1; }        // slack
        else if (con.rel == 2) { extra += 2; }   // surplus + artificial
        else { extra += 1; }                     // artificial
    }
    const std::size_t total = n + extra;
    if (total > kMaxLpDim || m > kMaxLpDim) {
        return make_error<LinProgResult>(MathError::domain_error);
    }
    std::vector<std::vector<double>> tab(m, std::vector<double>(total, 0.0));
    std::vector<double> rhs(m, 0.0);
    std::vector<std::size_t> basis(m, 0);
    std::vector<bool> is_art(total, false);
    std::size_t col = n;
    // Phases 1 and 2 pivot on the tableau; the columns that are the unit matrix here hold the inverse of
    // the basis at the end, and the equations as they are here show the error that has gathered.
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) { tab[i][j] = cons[i].a[j]; }
        rhs[i] = cons[i].rhs;
        if (cons[i].rel == 0) {                 // <=
            tab[i][col] = 1.0; basis[i] = col; ++col;
        } else if (cons[i].rel == 2) {          // >=
            tab[i][col] = -1.0; ++col;          // surplus
            tab[i][col] = 1.0; is_art[col] = true; basis[i] = col; ++col;
        } else {                                // ==
            tab[i][col] = 1.0; is_art[col] = true; basis[i] = col; ++col;
        }
    }
    const std::vector<std::vector<double>> equations = tab;
    const std::vector<std::size_t> unit_columns = basis;
    // Phase 1: minimise the sum of artificials.
    std::vector<double> cost1(total, 0.0);
    for (std::size_t j = 0; j < total; ++j) { if (is_art[j]) { cost1[j] = 1.0; } }
    const std::vector<bool> none(total, false);
    const int budget = static_cast<int>(20 * (m + total) + 1000);
    if (simplex_run(tab, rhs, basis, cost1, none, budget) == 2) {
        return make_error<LinProgResult>(MathError::not_converged);
    }
    double phase1_obj = 0.0;
    for (std::size_t i = 0; i < m; ++i) { phase1_obj += cost1[basis[i]] * rhs[i]; }
    if (phase1_obj > 1e-9) {
        return LinProgResult{LinProgStatus::infeasible, 0.0, {}};
    }
    // Drive any basic artificials out of the basis where the row permits it (keeps a stray
    // artificial from re-inflating during phase 2).
    for (std::size_t i = 0; i < m; ++i) {
        if (!is_art[basis[i]]) { continue; }
        for (std::size_t j = 0; j < total; ++j) {
            if (is_art[j] || std::abs(tab[i][j]) <= 1e-9) { continue; }
            const double piv = tab[i][j];
            for (std::size_t k = 0; k < total; ++k) { tab[i][k] /= piv; }
            rhs[i] /= piv;
            for (std::size_t r = 0; r < m; ++r) {
                if (r == i) { continue; }
                const double f = tab[r][j];
                if (f == 0.0) { continue; }
                for (std::size_t k = 0; k < total; ++k) { tab[r][k] -= f * tab[i][k]; }
                rhs[r] -= f * rhs[i];
            }
            basis[i] = j;
            break;
        }
    }
    // Phase 2: minimise the real objective; artificials are frozen out.
    std::vector<double> cost2(total, 0.0);
    for (std::size_t j = 0; j < n; ++j) { cost2[j] = c[j]; }
    const int status = simplex_run(tab, rhs, basis, cost2, is_art, budget);
    if (status == 2) { return make_error<LinProgResult>(MathError::not_converged); }
    if (status == 1) { return LinProgResult{LinProgStatus::unbounded, 0.0, {}}; }
    // Two steps of iterative refinement for the values of the basis.
    std::vector<double> all(total, 0.0);
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t i = 0; i < m; ++i) { all[basis[i]] = rhs[i]; }
        std::vector<double> missing(m);
        for (std::size_t i = 0; i < m; ++i) {
            missing[i] = cons[i].rhs - std::inner_product(all.begin(), all.end(), equations[i].begin(), 0.0);
        }
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t k = 0; k < m; ++k) { rhs[i] += tab[i][unit_columns[k]] * missing[k]; }
        }
    }
    std::vector<double> x(n, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        if (basis[i] < n) { x[basis[i]] = rhs[i] > -1e-9 ? std::max(rhs[i], 0.0) : rhs[i]; }  // a zero but for rounding
    }
    double obj = 0.0;
    for (std::size_t j = 0; j < n; ++j) { obj += c[j] * x[j]; }
    return LinProgResult{LinProgStatus::optimal, obj, std::move(x)};
}

// The same for data of any size. The table of the constraints, with the right-hand sides as one more
// column and the costs as one more row, is brought near 1: each row and each column is divided by the
// geometric mean of its nonzero entries until that changes nothing (Curtis and Reid's scaling). To
// balance the largest entries instead could leave a coefficient tiny between a large side and a large cost.
[[nodiscard]] auto solve_lp(std::size_t n, std::vector<Con> cons, std::span<const double> c)
    -> Result<LinProgResult> {
    constexpr int kNone = std::numeric_limits<int>::min();
    const auto size_of = [](double v) { return v == 0.0 ? kNone : std::ilogb(v); };
    std::vector<std::vector<int>> table;  // binary exponents; the last row holds the costs
    for (const Con& con : cons) {
        table.emplace_back();
        std::ranges::transform(con.a, std::back_inserter(table.back()), size_of);
        table.back().push_back(size_of(con.rhs));
    }
    table.emplace_back();
    std::ranges::transform(c, std::back_inserter(table.back()), size_of);
    table.back().push_back(kNone);
    std::vector<double> down(table.size(), 0.0);  // exponents of the factors of the rows
    std::vector<double> across(n + 1, 0.0);       // and of the columns
    for (int pass = 0; pass < 100; ++pass) {
        double change = 0.0;
        std::vector<double> sums(n + 1, 0.0);
        std::vector<int> counts(n + 1, 0);
        const auto settle = [&](double& factor, double sum, int count) {
            const double next = count == 0 ? factor : -sum / count;
            change = std::max(change, std::abs(next - factor));
            factor = next;
        };
        for (std::size_t i = 0; i < table.size(); ++i) {
            double sum = 0.0;
            int count = 0;
            for (std::size_t j = 0; j <= n; ++j) {
                if (table[i][j] != kNone) { sum += table[i][j] + across[j]; ++count; }
            }
            settle(down[i], sum, count);
            for (std::size_t j = 0; j <= n; ++j) {
                if (table[i][j] != kNone) { sums[j] += table[i][j] + down[i]; ++counts[j]; }
            }
        }
        for (std::size_t j = 0; j <= n; ++j) { settle(across[j], sums[j], counts[j]); }
        if (change < 0.01) { break; }
    }
    // Powers of 2, which round nothing.
    const auto power = [](double e) { return std::ldexp(1.0, static_cast<int>(std::clamp(std::nearbyint(e), -1000.0, 1000.0))); };
    std::vector<double> column(n);
    std::ranges::transform(across | std::views::take(n), column.begin(), power);
    const double sides = power(across.back());
    const double costs = power(down.back());
    for (std::size_t i = 0; i < cons.size(); ++i) {
        const double row = power(down[i]);
        for (std::size_t j = 0; j < n; ++j) { cons[i].a[j] *= row * column[j]; }
        cons[i].rhs *= row * sides;
    }
    std::vector<double> cost(n);
    for (std::size_t j = 0; j < n; ++j) { cost[j] = c[j] * column[j] * costs; }
    return solve_scaled(n, cons, cost).and_then([&](LinProgResult r) -> Result<LinProgResult> {
        if (r.status != LinProgStatus::optimal) { return r; }
        std::ranges::transform(r.x, column, r.x.begin(), [sides](double y, double s) { return y * s / sides; });
        r.objective = std::inner_product(r.x.begin(), r.x.end(), c.begin(), 0.0);
        if (!std::isfinite(r.objective) || !std::isfinite(largest(r.x))) { return make_error<LinProgResult>(MathError::overflow); }
        return r;
    });
}

// --- active-set box QP ------------------------------------------------------
// A linear equality a.x = b or inequality a.x >= b.
struct LinCon {
    std::vector<double> a;
    double b;
};

// Minimise 1/2 x'G x subject to the equalities `eqs` and the box lo <= x <= hi, starting from
// a feasible x0. Primal active-set method (Nocedal & Wright, Alg. 16.3): box faces enter the
// working set as they block a step and leave when their multiplier turns strictly negative.
// Returns not_converged if a KKT solve is singular or the iteration budget is exhausted.
[[nodiscard]] auto active_set_box_qp(const ports::ILinearSolver& linear,
                                     const std::vector<std::vector<double>>& G,
                                     const std::vector<LinCon>& eqs,
                                     const std::vector<double>& lo, const std::vector<double>& hi,
                                     std::vector<double> x) -> Result<std::vector<double>> {
    const std::size_t n = G.size();
    const std::size_t n_eq = eqs.size();
    // Inequality faces: x_i >= lo_i  (a = +e_i, b = lo_i) and x_i <= hi_i  (a = -e_i, b = -hi_i).
    struct Face { std::size_t idx; int sign; double bound; };  // sign +1 lower, -1 upper
    std::vector<Face> faces;
    faces.reserve(2 * n);
    for (std::size_t i = 0; i < n; ++i) { faces.push_back({i, +1, lo[i]}); }
    for (std::size_t i = 0; i < n; ++i) { faces.push_back({i, -1, hi[i]}); }
    const auto face_dot = [&](const Face& f, const std::vector<double>& v) -> double {
        return static_cast<double>(f.sign) * v[f.idx];
    };
    const auto face_val = [&](const Face& f) -> double { return static_cast<double>(f.sign) * f.bound; };

    std::vector<bool> in_ws(faces.size(), false);  // active inequality faces

    const int max_iter = 500;
    for (int iter = 0; iter < max_iter; ++iter) {
        // Assemble the working set A_W: equalities first, then active faces.
        std::vector<std::vector<double>> aw;  // rows
        std::vector<std::size_t> ws_face;     // face index per active-face row
        aw.reserve(n_eq + faces.size());
        for (const auto& e : eqs) { aw.push_back(e.a); }
        for (std::size_t fi = 0; fi < faces.size(); ++fi) {
            if (!in_ws[fi]) { continue; }
            std::vector<double> row(n, 0.0);
            row[faces[fi].idx] = static_cast<double>(faces[fi].sign);
            aw.push_back(std::move(row));
            ws_face.push_back(fi);
        }
        const std::size_t m_a = aw.size();
        const std::size_t dim = n + m_a;
        // Gradient g = G x.
        std::vector<double> g(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < n; ++j) { s += G[i][j] * x[j]; }
            g[i] = s;
        }
        // KKT system  [ G   -A_W' ] [ p ]   [ -g ]
        //             [ A_W   0   ] [ lam ] = [ 0 ].
        std::vector<double> K(dim * dim, 0.0);
        std::vector<double> rhs(dim, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            const auto row = std::span{K}.subspan(i * dim, dim);
            std::ranges::copy(G[i], row.begin());
            for (auto [entry, a] : std::views::zip(row.subspan(n), aw)) { entry = -a[i]; }
            rhs[i] = -g[i];
        }
        for (std::size_t r = 0; r < m_a; ++r) {
            std::ranges::copy(aw[r], std::span{K}.subspan((n + r) * dim, n).begin());
        }
        const auto sol = linear.solve(K, rhs).and_then(&ports::LinearSolution::unless_singular);
        if (!sol) { return make_error<std::vector<double>>(MathError::not_converged); }
        std::vector<double> p((*sol).begin(), (*sol).begin() + static_cast<std::ptrdiff_t>(n));
        // What the working set forbids is 0 and not a rounding error: a face added because of one would
        // depend on those that are there.
        for (const std::size_t fi : ws_face) { p[faces[fi].idx] = 0.0; }
        if (m_a >= n) { std::ranges::fill(p, 0.0); }
        double pnorm = 0.0;
        for (const double v : p) { pnorm += v * v; }
        pnorm = std::sqrt(pnorm);

        if (pnorm < 1e-11) {
            // Stationary on the current working set: check inequality multipliers. lam for the
            // active faces sits in sol[n + n_eq ...]; a strictly-negative one means releasing
            // that face lowers the objective.
            double most_neg = -1e-12;
            std::size_t drop_row = m_a;
            for (std::size_t r = 0; r < ws_face.size(); ++r) {
                const double lam = (*sol)[n + n_eq + r];
                if (lam < most_neg) { most_neg = lam; drop_row = r; }
            }
            if (drop_row == m_a) { return x; }  // KKT satisfied -> optimal
            in_ws[ws_face[drop_row]] = false;   // release and continue
            continue;
        }
        // Ratio test: shrink the step so no inactive face is violated.
        double alpha = 1.0;
        std::size_t block = faces.size();
        for (std::size_t fi = 0; fi < faces.size(); ++fi) {
            if (in_ws[fi]) { continue; }
            const double ap = face_dot(faces[fi], p);
            if (ap >= -1e-14) { continue; }  // moving into the feasible side (or parallel)
            const double slack = face_dot(faces[fi], x) - face_val(faces[fi]);  // >= 0
            const double t = slack / (-ap);
            if (t < alpha - 1e-15) { alpha = std::max(t, 0.0); block = fi; }
        }
        for (std::size_t i = 0; i < n; ++i) { x[i] += alpha * p[i]; }
        if (block != faces.size()) { in_ws[block] = true; }
    }
    return make_error<std::vector<double>>(MathError::not_converged);  // budget exhausted
}

// The point of lo <= x <= hi with the equalities `eqs` where cost.x is least; domain_error when there
// is none. The unknowns of the linear program are x - lo, since they cannot be negative and x can.
[[nodiscard]] auto lowest_cost_in_box(std::span<const double> cost, const std::vector<LinCon>& eqs,
                                      std::span<const double> lo, std::span<const double> hi) -> Result<std::vector<double>> {
    const std::size_t n = lo.size();
    std::vector<Con> cons;
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<double> row(n, 0.0);
        row[i] = 1.0;
        cons.push_back({.a = std::move(row), .rel = 0, .rhs = hi[i] - lo[i]});
    }
    for (const LinCon& e : eqs) {
        Con con{.a = e.a, .rel = 1, .rhs = e.b - std::inner_product(lo.begin(), lo.end(), e.a.begin(), 0.0)};
        if (con.rhs < 0.0) {
            for (double& v : con.a) { v = -v; }
            con.rhs = -con.rhs;
        }
        cons.push_back(std::move(con));
    }
    return solve_lp(n, std::move(cons), cost).and_then([&](LinProgResult r) -> Result<std::vector<double>> {
        if (r.status != LinProgStatus::optimal) { return make_error<std::vector<double>>(MathError::domain_error); }
        std::ranges::transform(r.x, lo, r.x.begin(), std::plus{});
        return std::move(r.x);
    });
}

// Build the box vectors, validate, find a feasible point with a linear program, and run the QP.
[[nodiscard]] auto solve_box_qp(std::span<const std::vector<double>> cov,
                                std::vector<LinCon> eqs, std::span<const double> upper,
                                std::span<const double> lower)
    -> Result<std::vector<double>> {
    if (!is_covariance(cov)) { return make_error<std::vector<double>>(MathError::domain_error); }
    const std::size_t n = cov.size();
    if (n > kMaxQpDim || upper.size() != n || (!lower.empty() && lower.size() != n)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> lo(n, 0.0);
    std::vector<double> hi(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!lower.empty()) {
            if (!std::isfinite(lower[i])) {
                return make_error<std::vector<double>>(MathError::domain_error);
            }
            lo[i] = lower[i];
        }
        if (!std::isfinite(upper[i]) || upper[i] < lo[i]) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        hi[i] = upper[i];
    }
    // The tolerances of the active-set method are for numbers near 1. Neither scale moves the minimum,
    // and powers of 2 round nothing.
    const auto inverse_power = [](double size) { return size > 0.0 ? std::ldexp(1.0, -std::clamp(std::ilogb(size), -1000, 1000)) : 1.0; };
    const double shrink = inverse_power(std::ranges::fold_left(cov, 0.0, [](double m, const auto& row) { return std::max(m, largest(row)); }));
    std::vector<std::vector<double>> G(cov.begin(), cov.end());
    for (auto& row : G) {
        for (double& v : row) { v *= shrink; }
    }
    for (LinCon& e : eqs) {
        const double s = inverse_power(largest(e.a));
        for (double& v : e.a) { v *= s; }
        e.b *= s;
    }
    const std::vector<double> any(n, 0.0);
    return lowest_cost_in_box(any, eqs, lo, hi)
        .and_then([&](const std::vector<double>& start) {
            return service<ports::ILinearSolver>().and_then([&](const std::shared_ptr<ports::ILinearSolver>& linear) {
                return active_set_box_qp(*linear, G, eqs, lo, hi, start);
            });
        })
        .and_then([&](std::vector<double> w) -> Result<std::vector<double>> {
            // Clamp tiny box excursions from round-off back into [lo, hi].
            for (std::size_t i = 0; i < n; ++i) {
                w[i] = std::min(std::max(w[i], lo[i]), hi[i]);
                if (!std::isfinite(w[i])) { return make_error<std::vector<double>>(MathError::not_converged); }
            }
            return w;
        });
}

[[nodiscard]] auto quad_form(std::span<const double> w, std::span<const std::vector<double>> cov)
    -> double {
    double s = 0.0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        for (std::size_t j = 0; j < w.size(); ++j) { s += w[i] * cov[i][j] * w[j]; }
    }
    return s;
}

// Fill `out` with independent standard normals via Box-Muller from the RNG's uniform draws.
auto fill_normals(nimblecas::Rng& rng, std::span<double> out) -> void {
    const double two_pi = 2.0 * std::numbers::pi;
    const auto pos_unit = [&] -> double {
        const double u = rng.next_unit();
        return u <= 0.0 ? std::numeric_limits<double>::min() : u;
    };
    std::size_t i = 0;
    for (; i + 1 < out.size(); i += 2) {
        const double r = std::sqrt(-2.0 * std::log(pos_unit()));
        const double a = two_pi * rng.next_unit();
        out[i] = r * std::cos(a);
        out[i + 1] = r * std::sin(a);
    }
    if (i < out.size()) {
        const double r = std::sqrt(-2.0 * std::log(pos_unit()));
        const double a = two_pi * rng.next_unit();
        out[i] = r * std::cos(a);
    }
}

[[nodiscard]] auto round_half_up(double x) -> double { return std::floor(x + 0.5); }

}  // namespace

// --- corr <-> cov -----------------------------------------------------------

auto corr2cov(std::span<const std::vector<double>> corr, std::span<const double> stddevs)
    -> Result<std::vector<std::vector<double>>> {
    if (!is_square_finite(corr)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    const std::size_t n = corr.size();
    if (stddevs.size() != n) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    for (const double s : stddevs) {
        if (!std::isfinite(s) || s < 0.0) {
            return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
        }
    }
    std::vector<std::vector<double>> cov(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) { cov[i][j] = corr[i][j] * stddevs[i] * stddevs[j]; }
    }
    if (!is_square_finite(cov)) { return make_error<std::vector<std::vector<double>>>(MathError::overflow); }
    return cov;
}

auto cov2corr(std::span<const std::vector<double>> cov)
    -> Result<std::vector<std::vector<double>>> {
    if (!is_square_finite(cov)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    const std::size_t n = cov.size();
    std::vector<double> sd(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (cov[i][i] <= 0.0) {  // zero/negative variance -> correlation undefined
            return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
        }
        sd[i] = std::sqrt(cov[i][i]);
    }
    std::vector<std::vector<double>> corr(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) { corr[i][j] = cov[i][j] / (sd[i] * sd[j]); }
    }
    return corr;
}

// --- lower partial moment / downside deviation ------------------------------

auto lower_partial_moment(std::span<const double> returns, double order, double threshold)
    -> Result<double> {
    if (returns.empty() || !(order >= 0.0) || !std::isfinite(threshold)) {
        return make_error<double>(MathError::domain_error);
    }
    double acc = 0.0;
    for (const double r : returns) {
        if (!std::isfinite(r)) { return make_error<double>(MathError::domain_error); }
        const double shortfall = threshold - r;
        if (shortfall > 0.0) { acc += std::pow(shortfall, order); }
    }
    const double lpm = acc / static_cast<double>(returns.size());
    if (!std::isfinite(lpm)) { return make_error<double>(MathError::overflow); }
    return lpm;
}

auto downside_deviation(std::span<const double> returns, double mar) -> Result<double> {
    return lower_partial_moment(returns, 2.0, mar).transform(
        [](double v) { return std::sqrt(v); });
}

// --- exponentially-weighted moments -----------------------------------------

auto ew_mean(std::span<const double> x, double lambda) -> Result<double> {
    if (x.empty() || !(lambda > 0.0 && lambda <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const std::size_t n = x.size();
    double wsum = 0.0;
    double acc = 0.0;
    double w = 1.0;  // weight of the most recent element x[n-1]; older elements get lambda^k
    for (std::size_t k = 0; k < n; ++k) {
        const double v = x[n - 1 - k];
        if (!std::isfinite(v)) { return make_error<double>(MathError::domain_error); }
        acc += w * v;
        wsum += w;
        w *= lambda;
    }
    if (wsum == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double m = acc / wsum;
    if (!std::isfinite(m)) { return make_error<double>(MathError::overflow); }
    return m;
}

auto ew_cov(std::span<const double> x, std::span<const double> y, double lambda) -> Result<double> {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n || !(lambda > 0.0 && lambda <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    // From the newest pair to the oldest, with the means of the ones before (Welford). A small lambda
    // leaves almost all the weight on the newest pair: the deviations from the final means and
    // W1 - W2/W1 would be differences of nearly equal numbers.
    double w1 = 0.0;     // sum of weights
    double cross = 0.0;  // sum of w_i w_j over i < j, which is (W1^2 - W2)/2
    double acc = 0.0;
    double mean_x = 0.0;
    double mean_y = 0.0;
    double w = 1.0;
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t t = n - 1 - k;
        if (!std::isfinite(x[t]) || !std::isfinite(y[t])) {
            return make_error<double>(MathError::domain_error);
        }
        const double before = w1;
        w1 += w;
        cross += w * before;
        const double dx = x[t] - mean_x;
        const double dy = y[t] - mean_y;
        acc += w * (before / w1) * dx * dy;
        mean_x += dx * (w / w1);
        mean_y += dy * (w / w1);
        w *= lambda;
    }
    // W1 - W2/W1, the unbiased denominator for reliability weights; n - 1 when every weight is 1, so
    // the estimator is then the ordinary sample covariance.
    const double denom = 2.0 * cross / w1;
    if (!(denom > 0.0)) { return make_error<double>(MathError::division_by_zero); }
    const double c = acc / denom;
    if (!std::isfinite(c)) { return make_error<double>(MathError::overflow); }
    return c;
}

auto ew_covariance_matrix(std::span<const std::vector<double>> series, double lambda)
    -> Result<std::vector<std::vector<double>>> {
    if (series.empty() || series.size() > kMaxMatrixDim || !(lambda > 0.0 && lambda <= 1.0)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    const std::size_t k = series.size();
    const std::size_t obs = series[0].size();
    for (const auto& s : series) {
        if (s.size() != obs) {
            return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
        }
    }
    std::vector<std::vector<double>> cov(k, std::vector<double>(k, 0.0));
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = i; j < k; ++j) {
            auto c = ew_cov(series[i], series[j], lambda);
            if (!c) { return make_error<std::vector<std::vector<double>>>(c.error()); }
            cov[i][j] = *c;
            cov[j][i] = *c;
        }
    }
    return cov;
}

// --- correlated Gaussian simulation -----------------------------------------

auto simulate_correlated_returns(std::span<const double> mean,
                                 std::span<const std::vector<double>> cov, std::size_t n,
                                 std::uint64_t seed)
    -> Result<std::vector<std::vector<double>>> {
    if (!is_covariance(cov)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    const std::size_t d = cov.size();
    // Bound the OUTPUT PRODUCT n*d, not just each factor: 100000 rows * 4096 cols would
    // materialize ~3.3 GB. 1e7 cells (~80 MB of doubles) is a generous, safe ceiling.
    constexpr std::size_t kMaxSimCells = 10'000'000;
    if (mean.size() != d || n == 0 || n > 100'000 || (d != 0 && n > kMaxSimCells / d)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    for (const double v : mean) {
        if (!std::isfinite(v)) {
            return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
        }
    }
    auto L = cholesky_lower(cov);
    if (!L) { return make_error<std::vector<std::vector<double>>>(MathError::domain_error); }  // non-PD
    nimblecas::Rng rng = nimblecas::Rng::seeded(seed);
    std::vector<std::vector<double>> out(n, std::vector<double>(d, 0.0));
    std::vector<double> z(d, 0.0);
    for (std::size_t s = 0; s < n; ++s) {
        fill_normals(rng, z);
        for (std::size_t i = 0; i < d; ++i) {
            double v = mean[i];
            for (std::size_t k = 0; k <= i; ++k) { v += (*L)[i][k] * z[k]; }
            out[s][i] = v;
        }
    }
    return out;
}

// --- linprog ----------------------------------------------------------------

auto linprog(std::span<const double> c, std::span<const std::vector<double>> A_le,
             std::span<const double> b_le, std::span<const std::vector<double>> A_eq,
             std::span<const double> b_eq) -> Result<LinProgResult> {
    const std::size_t n = c.size();
    if (n == 0 || n > kMaxLpDim) { return make_error<LinProgResult>(MathError::domain_error); }
    for (const double v : c) {
        if (!std::isfinite(v)) { return make_error<LinProgResult>(MathError::domain_error); }
    }
    if (A_le.size() != b_le.size() || A_eq.size() != b_eq.size()) {
        return make_error<LinProgResult>(MathError::domain_error);
    }
    // Bound the tableau PRODUCT m*n: two individually-in-range dimensions (e.g. 8192 vars x
    // 8192 constraints, 6.7e7 cells) would build a ~500 MB tableau and a pivot loop long enough
    // to be an effective hang. The ceiling must stay ABOVE the largest LP the in-house callers
    // build so the documented "within-cap always fits" invariant (see kMaxScenarios) holds: a
    // CVaR at its caps (S=1024, N=128) is ~1.33e6 cells, so 4e6 clears it with headroom while
    // still refusing the 8192^2 case. Larger is refused honestly.
    const std::size_t m = A_le.size() + A_eq.size();
    constexpr std::size_t kMaxLpCells = 4'000'000;
    if (m > kMaxLpDim || (m != 0 && n > kMaxLpCells / m)) {
        return make_error<LinProgResult>(MathError::domain_error);
    }
    std::vector<Con> cons;
    const auto add = [&](std::span<const std::vector<double>> A, std::span<const double> b,
                         bool eq) -> bool {
        for (std::size_t i = 0; i < A.size(); ++i) {
            if (A[i].size() != n || !std::isfinite(b[i])) { return false; }
            std::vector<double> a = A[i];
            double r = b[i];
            int rel = eq ? 1 : 0;
            for (const double v : a) { if (!std::isfinite(v)) { return false; } }
            if (r < 0.0) {                         // normalise rhs >= 0
                for (double& v : a) { v = -v; }
                r = -r;
                if (!eq) { rel = 2; }              // flipped <= becomes >=
            }
            cons.push_back({std::move(a), rel, r});
        }
        return true;
    };
    if (!add(A_le, b_le, false) || !add(A_eq, b_eq, true)) {
        return make_error<LinProgResult>(MathError::domain_error);
    }
    return solve_lp(n, cons, c);
}

// --- constrained mean-variance ----------------------------------------------

auto constrained_min_variance(std::span<const std::vector<double>> cov,
                              std::span<const double> upper, std::span<const double> lower)
    -> Result<std::vector<double>> {
    if (!is_square_finite(cov)) { return make_error<std::vector<double>>(MathError::domain_error); }
    const std::size_t n = cov.size();
    std::vector<LinCon> eqs;
    eqs.push_back({std::vector<double>(n, 1.0), 1.0});  // fully invested
    return solve_box_qp(cov, eqs, upper, lower);
}

auto constrained_efficient_portfolio(std::span<const std::vector<double>> cov,
                                     std::span<const double> mean_returns, double target_return,
                                     std::span<const double> upper, std::span<const double> lower)
    -> Result<FrontierPoint> {
    if (!is_square_finite(cov)) { return make_error<FrontierPoint>(MathError::domain_error); }
    const std::size_t n = cov.size();
    if (mean_returns.size() != n || !std::isfinite(target_return)) {
        return make_error<FrontierPoint>(MathError::domain_error);
    }
    for (const double v : mean_returns) {
        if (!std::isfinite(v)) { return make_error<FrontierPoint>(MathError::domain_error); }
    }
    std::vector<LinCon> eqs;
    eqs.push_back({std::vector<double>(n, 1.0), 1.0});
    const auto [least, most] = std::ranges::minmax(mean_returns);
    if (most - least > 1e-13 * largest(mean_returns)) {
        eqs.push_back({std::vector<double>(mean_returns.begin(), mean_returns.end()), target_return});
    } else if (std::abs(target_return - most) > 1e-9 * std::abs(most)) {
        // Every portfolio returns the same, so that a second equation would repeat the first.
        return make_error<FrontierPoint>(MathError::domain_error);
    }
    auto w = solve_box_qp(cov, eqs, upper, lower);
    if (!w) { return make_error<FrontierPoint>(w.error()); }
    double ret = 0.0;
    for (std::size_t i = 0; i < n; ++i) { ret += (*w)[i] * mean_returns[i]; }
    // Before the weights are moved: the fields are initialized in their order.
    const double risk = std::sqrt(std::max(quad_form(*w, cov), 0.0));
    return FrontierPoint{.weights = std::move(*w), .risk = risk, .ret = ret};
}

auto constrained_frontier(std::span<const std::vector<double>> cov,
                          std::span<const double> mean_returns, int points,
                          std::span<const double> upper, std::span<const double> lower)
    -> Result<std::vector<FrontierPoint>> {
    if (!is_square_finite(cov)) {
        return make_error<std::vector<FrontierPoint>>(MathError::domain_error);
    }
    const std::size_t n = cov.size();
    if (points < 2 || mean_returns.size() != n ||
        !std::ranges::all_of(mean_returns, [](double v) { return std::isfinite(v); })) {
        return make_error<std::vector<FrontierPoint>>(MathError::domain_error);
    }
    const auto return_of = [&](std::span<const double> w) { return std::inner_product(w.begin(), w.end(), mean_returns.begin(), 0.0); };
    std::vector<double> cost(n);
    std::ranges::transform(mean_returns, cost.begin(), std::negate{});
    const std::vector<double> lo = lower.empty() ? std::vector<double>(n, 0.0) : std::vector<double>(lower.begin(), lower.end());
    // The low end is the return of the portfolio of least variance, which also checks the box; the
    // high end is the largest return in the box, found by a linear program.
    return constrained_min_variance(cov, upper, lower).and_then([&](const std::vector<double>& safest) {
        return lowest_cost_in_box(cost, {{std::vector<double>(n, 1.0), 1.0}}, lo, upper)
            .and_then([&](const std::vector<double>& richest) {
                const double from = return_of(safest);
                const double to = std::max(return_of(richest), from);
                std::vector<FrontierPoint> frontier;
                Result<void> state;
                for (int i = 0; i < points && state; ++i) {
                    const double target = from + (to - from) * static_cast<double>(i) / static_cast<double>(points - 1);
                    state = constrained_efficient_portfolio(cov, mean_returns, target, upper, lower)
                                .transform([&](FrontierPoint p) { frontier.push_back(std::move(p)); });
                }
                return state.transform([&] { return std::move(frontier); });
            });
    });
}

// --- CVaR (Rockafellar-Uryasev LP) ------------------------------------------

auto cvar_optimal_weights(std::span<const std::vector<double>> scenarios, double beta,
                          std::span<const double> upper) -> Result<CVaRResult> {
    if (scenarios.empty() || scenarios.size() > kMaxScenarios || !(beta >= 0.0 && beta < 1.0)) {
        return make_error<CVaRResult>(MathError::domain_error);
    }
    const std::size_t S = scenarios.size();
    const std::size_t N = scenarios[0].size();
    if (N == 0 || N > kMaxCvarAssets) { return make_error<CVaRResult>(MathError::domain_error); }
    for (const auto& row : scenarios) {
        if (row.size() != N) { return make_error<CVaRResult>(MathError::domain_error); }
        for (const double v : row) {
            if (!std::isfinite(v)) { return make_error<CVaRResult>(MathError::domain_error); }
        }
    }
    const bool has_ub = !upper.empty();
    if (has_ub && upper.size() != N) { return make_error<CVaRResult>(MathError::domain_error); }
    // Variable layout: w_0..w_{N-1}, ap, an (alpha = ap - an, free), z_0..z_{S-1}.
    const std::size_t n = N + 2 + S;
    const std::size_t I_ap = N, I_an = N + 1, I_z0 = N + 2;
    const double tail = (1.0 - beta) * static_cast<double>(S);
    if (tail <= 0.0) { return make_error<CVaRResult>(MathError::domain_error); }
    std::vector<double> c(n, 0.0);
    c[I_ap] = 1.0;               // + alpha
    c[I_an] = -1.0;              // - (an) => alpha = ap - an
    for (std::size_t k = 0; k < S; ++k) { c[I_z0 + k] = 1.0 / tail; }
    // Scenario constraints: z_k + sum_i w_i r_{k,i} + ap - an >= 0.
    std::vector<std::vector<double>> A_le;   // (we express >= via A_eq? no — use A_le with negation)
    std::vector<double> b_le;
    for (std::size_t k = 0; k < S; ++k) {
        std::vector<double> row(n, 0.0);
        for (std::size_t i = 0; i < N; ++i) { row[i] = scenarios[k][i]; }
        row[I_ap] = 1.0; row[I_an] = -1.0; row[I_z0 + k] = 1.0;
        // z_k + w.r + ap - an >= 0  <=>  -(...) <= 0.
        for (double& v : row) { v = -v; }
        A_le.push_back(std::move(row));
        b_le.push_back(0.0);
    }
    // Optional box: w_i <= ub_i.
    if (has_ub) {
        for (std::size_t i = 0; i < N; ++i) {
            if (!std::isfinite(upper[i]) || upper[i] < 0.0) {
                return make_error<CVaRResult>(MathError::domain_error);
            }
            std::vector<double> row(n, 0.0); row[i] = 1.0;
            A_le.push_back(std::move(row)); b_le.push_back(upper[i]);
        }
    }
    // Budget equality: sum_i w_i = 1.
    std::vector<std::vector<double>> A_eq;
    std::vector<double> b_eq;
    {
        std::vector<double> row(n, 0.0);
        for (std::size_t i = 0; i < N; ++i) { row[i] = 1.0; }
        A_eq.push_back(std::move(row)); b_eq.push_back(1.0);
    }
    auto lp = linprog(c, A_le, b_le, A_eq, b_eq);
    if (!lp) { return make_error<CVaRResult>(lp.error()); }
    if (lp->status == LinProgStatus::infeasible) {
        return make_error<CVaRResult>(MathError::domain_error);
    }
    if (lp->status == LinProgStatus::unbounded) {
        // The RU program is bounded below; unboundedness signals a malformed instance.
        return make_error<CVaRResult>(MathError::not_converged);
    }
    CVaRResult out;
    out.weights.assign(lp->x.begin(), lp->x.begin() + static_cast<std::ptrdiff_t>(N));
    out.var = lp->x[I_ap] - lp->x[I_an];
    out.cvar = lp->objective;
    if (!std::isfinite(out.cvar) || !std::isfinite(out.var)) {
        return make_error<CVaRResult>(MathError::not_converged);
    }
    return out;
}

// --- French depreciation ----------------------------------------------------

auto amordegrc_coefficient(double asset_life) -> double {
    if (asset_life < 3.0) { return 1.0; }
    if (asset_life < 5.0) { return 1.5; }   // covers 3 and 4 year lives
    if (asset_life <= 6.0) { return 2.0; }  // covers 5 and 6 year lives
    return 2.5;
}

namespace {
[[nodiscard]] auto amor_valid(double cost, double salvage, std::int64_t period, double rate,
                              double f) -> bool {
    return std::isfinite(cost) && std::isfinite(salvage) && std::isfinite(rate) &&
           std::isfinite(f) && cost > 0.0 && rate > 0.0 && salvage >= 0.0 &&
           salvage <= cost && period >= 0 && period <= kMaxPeriods && f > 0.0 && f <= 1.0;
}
}  // namespace

auto amorlinc(double cost, double salvage, std::int64_t period, double rate,
              double first_period_fraction) -> Result<double> {
    if (!amor_valid(cost, salvage, period, rate, first_period_fraction)) {
        return make_error<double>(MathError::domain_error);
    }
    const double one_rate = cost * rate;                 // full-period depreciation
    const double cost_delta = cost - salvage;            // total depreciable base
    // The prorated first period, but no more than there is to write off.
    const double f0 = std::min(first_period_fraction * rate * cost, cost_delta);
    if (!(one_rate > 0.0) || !std::isfinite(one_rate)) { return make_error<double>(MathError::domain_error); }
    const double full = (cost - salvage - f0) / one_rate;
    if (!std::isfinite(full)) {
        // Individually-finite hostile inputs can overflow `one_rate`/`f0` to +inf, making
        // `full = (finite - inf)/inf = NaN`. NaN defeats the clamp below (min/max with NaN
        // returns NaN), so floor(NaN) then static_cast<int64_t>(NaN) would be UB. Refuse here.
        return make_error<double>(MathError::domain_error);
    }
    // Clamp before the float->int64 cast: a tiny rate makes `full` ~1e298, and casting a double
    // that exceeds INT64_MAX is undefined behaviour. 4e18 is far above the kMaxPeriods cap yet
    // safely below 2^63, so the clamp changes no realistic result — it only tames a hostile rate.
    constexpr double kSafeIntCeil = 4.0e18;
    const double full_capped = std::min(std::max(full, 0.0), kSafeIntCeil);
    const std::int64_t n_full = static_cast<std::int64_t>(std::floor(full_capped));
    if (period == 0) { return f0; }
    if (period <= n_full) { return one_rate; }
    if (period == n_full + 1) {
        const double remainder = cost_delta - one_rate * static_cast<double>(n_full) - f0;
        return std::max(remainder, 0.0);
    }
    return 0.0;
}

auto amordegrc(double cost, double salvage, std::int64_t period, double rate,
               double first_period_fraction) -> Result<double> {
    if (!amor_valid(cost, salvage, period, rate, first_period_fraction)) {
        return make_error<double>(MathError::domain_error);
    }
    const double life = 1.0 / rate;
    const double arate = rate * amordegrc_coefficient(life);
    // Whole number of periods over which the asset is written down (used to switch to
    // straight-line completion near the end, the defining French terminal behaviour). Clamp
    // before the float->int64 cast: a tiny rate makes `life` ~1e300, and casting a double past
    // INT64_MAX is UB. 4e18 is far above kMaxPeriods yet below 2^63 — no realistic result moves.
    constexpr double kSafeIntCeil = 4.0e18;
    const std::int64_t total_life =
        std::max<std::int64_t>(1, static_cast<std::int64_t>(std::min(round_half_up(life), kSafeIntCeil)));
    // Period 0: the prorated (rounded) first charge.
    double dep = round_half_up(first_period_fraction * arate * cost);
    dep = std::min(dep, cost - salvage);
    double book = cost - dep;
    if (period == 0) { return std::max(dep, 0.0); }
    for (std::int64_t p = 1; p <= period; ++p) {
        const double remaining_base = book - salvage;
        if (remaining_base <= 0.0) { dep = 0.0; book = salvage; continue; }
        const std::int64_t remaining_life = std::max<std::int64_t>(1, total_life - p);
        const double degressive = arate * book;
        const double straight = remaining_base / static_cast<double>(remaining_life);
        double charge = round_half_up(std::max(degressive, straight));
        charge = std::min(charge, remaining_base);  // never below salvage
        dep = charge;
        book -= charge;
    }
    return std::max(dep, 0.0);
}

// --- continuous compounding & annuity variants ------------------------------

auto effective_continuous(double nominal_rate) -> Result<double> {
    if (!std::isfinite(nominal_rate)) { return make_error<double>(MathError::domain_error); }
    const double e = std::expm1(nominal_rate);
    if (!std::isfinite(e)) { return make_error<double>(MathError::overflow); }
    return e;
}

auto nominal_continuous(double effective_rate) -> Result<double> {
    if (!std::isfinite(effective_rate) || effective_rate <= -1.0) {
        return make_error<double>(MathError::domain_error);
    }
    return std::log1p(effective_rate);
}

auto pay_per(double rate, std::int64_t nper, double pv) -> Result<double> {
    if (!std::isfinite(rate) || !std::isfinite(pv) || nper < 1 || nper > kMaxPeriods ||
        rate <= -1.0) {
        return make_error<double>(MathError::domain_error);
    }
    if (rate == 0.0) { return pv / static_cast<double>(nper); }
    // 1 - (1 + rate)^-nper, without the digits that 1 + rate loses for a small rate.
    const double p = pv * (rate / -std::expm1(-static_cast<double>(nper) * std::log1p(rate)));
    if (!std::isfinite(p)) { return make_error<double>(MathError::overflow); }
    return p;
}

auto pay_odd(double rate, double odd_period_fraction, double pv, bool simple) -> Result<double> {
    if (!std::isfinite(rate) || !std::isfinite(pv) || !std::isfinite(odd_period_fraction) ||
        odd_period_fraction < 0.0 || rate <= -1.0) {
        return make_error<double>(MathError::domain_error);
    }
    const double factor = simple ? rate * odd_period_fraction
                                 : std::expm1(odd_period_fraction * std::log1p(rate));
    const double interest = pv * factor;
    if (!std::isfinite(interest)) { return make_error<double>(MathError::overflow); }
    return interest;
}

auto pay_uni(double rate, std::int64_t nper, double pv, double odd_period_fraction, bool simple)
    -> Result<double> {
    auto odd = pay_odd(rate, odd_period_fraction, pv, simple);
    if (!odd) { return odd; }
    return pay_per(rate, nper, pv + *odd);
}

auto amortize(double rate, std::int64_t nper, double principal) -> Result<AmortSchedule> {
    if (!std::isfinite(rate) || !std::isfinite(principal) || nper < 1 || nper > kMaxPeriods ||
        principal <= 0.0 || rate <= -1.0) {
        return make_error<AmortSchedule>(MathError::domain_error);
    }
    return pay_per(rate, nper, principal).and_then([&](double payment) -> Result<AmortSchedule> {
        AmortSchedule sch{.payment = payment, .interest = {}, .principal = {}, .balance = {}};
        const double growth = std::log1p(rate);
        // What is owed with k payments left is their value now. Taking each payment off the balance
        // instead would multiply every rounding error by 1 + rate in each of the periods after it.
        const auto owed = [&](std::int64_t k) {
            const auto left = static_cast<double>(k);
            return rate == 0.0 ? payment * left : payment * (-std::expm1(-left * growth) / rate);
        };
        double balance = principal;
        for (std::int64_t left = nper; left > 0; --left) {
            sch.interest.push_back(balance * rate);
            sch.principal.push_back(payment * std::exp(-static_cast<double>(left) * growth));
            balance = owed(left - 1);
            sch.balance.push_back(balance);
            if (!std::isfinite(balance) || !std::isfinite(sch.principal.back())) {
                return make_error<AmortSchedule>(MathError::overflow);
            }
        }
        return sch;
    });
}

}  // namespace nimblecas::riskextra
