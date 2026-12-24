// Implementation of nimblecas.compsense.
// @author Olumuyiwa Oluwasanmi

module nimblecas.compsense;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.plugin;
import nimblecas.port.linear_solver;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.lp;
import nimblecas.parallel;

namespace nimblecas {
namespace {

// --- exact-rational helpers ------------------------------------------------------

// A canonical Rational has den > 0, so the whole fraction's sign is its numerator's.
[[nodiscard]] auto is_negative(const Rational& r) noexcept -> bool { return r.numerator() < 0; }

// Three-way exact compare of a and b (both denominators positive): returns -1, 0, +1.
// Cross-multiplication is overflow-checked (Rule 32) and surfaces MathError::overflow.
[[nodiscard]] auto compare(const Rational& a, const Rational& b) -> Result<int> {
    std::int64_t lhs = 0;
    std::int64_t rhs = 0;
    if (__builtin_mul_overflow(a.numerator(), b.denominator(), &lhs) ||
        __builtin_mul_overflow(b.numerator(), a.denominator(), &rhs)) {
        return make_error<int>(MathError::overflow);
    }
    if (lhs < rhs) {
        return -1;
    }
    if (lhs > rhs) {
        return 1;
    }
    return 0;
}

// The exact inner product of columns i and j of a rational matrix stored as rows.
[[nodiscard]] auto column_dot(const std::vector<std::vector<Rational>>& A, std::size_t i,
                              std::size_t j) -> Result<Rational> {
    Rational acc;  // 0/1
    return try_for_each(A, [&](const auto& row) -> Result<void> {
        return row[i].multiply(row[j]).and_then([&](const auto& term) { return acc.add(term); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<Rational> { return std::move(acc); });
}

// --- numeric (double) helpers ----------------------------------------------------

// Column j of a row-major rows x cols matrix dotted with a length-rows vector.
[[nodiscard]] auto col_dot_vec(std::span<const double> A, std::size_t rows, std::size_t cols,
                               std::size_t j, std::span<const double> v) noexcept -> double {
    double acc = 0.0;
    for (std::size_t i = 0; i < rows; ++i) {
        acc = std::fma(A[i * cols + j], v[i], acc);
    }
    return acc;
}

// Euclidean norm of a vector.
[[nodiscard]] auto norm2(std::span<const double> v) noexcept -> double {
    double acc = 0.0;
    for (const double e : v) {
        acc = std::fma(e, e, acc);
    }
    return std::sqrt(acc);
}

// A x for a row-major rows x cols matrix and a length-cols vector x.
[[nodiscard]] auto matvec(std::span<const double> A, std::size_t rows, std::size_t cols,
                          std::span<const double> x) -> std::vector<double> {
    std::vector<double> out(rows, 0.0);
    for (std::size_t i = 0; i < rows; ++i) {
        double acc = 0.0;
        for (std::size_t j = 0; j < cols; ++j) {
            acc = std::fma(A[i * cols + j], x[j], acc);
        }
        out[i] = acc;
    }
    return out;
}

// b - A x (the residual of a candidate solution x).
[[nodiscard]] auto residual(std::span<const double> A, std::size_t rows, std::size_t cols,
                            std::span<const double> b, std::span<const double> x)
    -> std::vector<double> {
    std::vector<double> r = matvec(A, rows, cols, x);
    for (std::size_t i = 0; i < rows; ++i) {
        r[i] = b[i] - r[i];
    }
    return r;
}

// Least-squares fit of the columns of A indexed by `active` against b, via the normal
// equations (A_S^T A_S) g = A_S^T b. Returns the coefficients aligned with `active`,
// or domain_error if the active Gram matrix is singular.
[[nodiscard]] auto least_squares(std::span<const double> A, std::size_t rows, std::size_t cols,
                                 std::span<const double> b, std::span<const std::size_t> active)
    -> Result<std::vector<double>> {
    const std::size_t k = active.size();
    if (k == 0) {
        return std::vector<double>{};
    }
    std::vector<double> gram(k * k, 0.0);
    std::vector<double> rhs(k, 0.0);
    for (std::size_t a = 0; a < k; ++a) {
        const std::size_t ca = active[a];
        for (std::size_t bcol = a; bcol < k; ++bcol) {
            const std::size_t cb = active[bcol];
            double acc = 0.0;
            for (std::size_t i = 0; i < rows; ++i) {
                acc = std::fma(A[i * cols + ca], A[i * cols + cb], acc);
            }
            gram[a * k + bcol] = acc;
            gram[bcol * k + a] = acc;  // symmetric
        }
        rhs[a] = col_dot_vec(A, rows, cols, ca, b);
    }
    return service<ports::ILinearSolver>()
        .and_then([&](const std::shared_ptr<ports::ILinearSolver>& linear) { return linear->solve(gram, rhs); })
        .and_then(&ports::LinearSolution::unless_singular);
}

// The indices of the `keep` largest-magnitude entries of x (or all of them, when keep
// exceeds x.size()).
[[nodiscard]] auto largest_magnitude(std::span<const double> x, std::size_t keep)
    -> std::vector<std::size_t> {
    std::vector<std::size_t> idx(x.size());
    std::iota(idx.begin(), idx.end(), std::size_t{0});
    keep = std::min(keep, x.size());
    // Descending by magnitude; a full sort is cheap here (the candidate sets are small)
    // and matches the ranges-sort idiom used elsewhere in the engine.
    std::ranges::sort(idx, [&](std::size_t a, std::size_t b) {
        return std::abs(x[a]) > std::abs(x[b]);
    });
    idx.resize(keep);
    return idx;
}

}  // namespace

// --- basis pursuit (exact over Q) ------------------------------------------------

auto basis_pursuit(const std::vector<std::vector<Rational>>& A, const std::vector<Rational>& b)
    -> Result<std::vector<Rational>> {
    const std::size_t m = A.size();
    if (m == 0) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const std::size_t n = A.front().size();
    if (n == 0) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    for (const auto& row : A) {
        if (row.size() != n) {  // ragged
            return make_error<std::vector<Rational>>(MathError::domain_error);
        }
    }
    if (b.size() != m) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }

    // --- Build the exact dual LP:  max b.y  s.t.  |a_j . y| <= 1,  y free -----------
    // maximize() wants y >= 0, so split y = p - q (p, q >= 0) into 2m variables, and
    // wants A z <= rhs with rhs >= 0 — satisfied because every rhs here is 1. Each atom
    // a_j contributes two rows:  a_j.(p - q) <= 1  and  -a_j.(p - q) <= 1.
    const std::size_t vars = 2 * m;
    const Rational one = Rational::from_int(1);

    std::vector<std::vector<Rational>> dual_A;
    dual_A.reserve(2 * n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
        std::vector<Rational> pos(vars);
        std::vector<Rational> neg(vars);
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
            const Rational& aij = A[i][j];
            // fails only on INT64_MIN
            return aij.negate().transform([&](const auto& minus) {
                pos[i] = aij;         // coefficient of p_i
                pos[m + i] = minus;  // coefficient of q_i  =>  a_j.(p - q)
                neg[i] = minus;      // -a_j.(p - q)
                neg[m + i] = aij;
            });
        }).transform([&] {
            dual_A.push_back(std::move(pos));
            dual_A.push_back(std::move(neg));
        });
    }).and_then([&]() -> Result<std::vector<Rational>> {
        const std::vector<Rational> dual_b(2 * n, one);  // all-ones RHS (>= 0)

        // Dual objective coefficients: [b ; -b] so that the objective is b.(p - q) = b.y.
        std::vector<Rational> dual_c(vars);
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
            return b[i].negate().transform([&](const auto& minus) {
                dual_c[i] = b[i];
                dual_c[m + i] = minus;
            });
        }).and_then([&] { return maximize(dual_A, dual_b, dual_c); }).and_then([&](const auto& solved) -> Result<std::vector<Rational>> {
            // An unbounded dual certifies an INFEASIBLE primal: b is not in range(A), so there
            // is no x with A x = b and hence no basis-pursuit solution.
            if (solved.status != LpStatus::optimal) {
                return make_error<std::vector<Rational>>(MathError::domain_error);
            }

            // Recover y* = p* - q* from the dual optimum.
            std::vector<Rational> y(m);
            return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
                return solved.solution[i].subtract(solved.solution[m + i]).transform(assign_to(y[i]));
            }).and_then([&] {
                // --- Complementary slackness: the support is exactly {j : |a_j . y*| = 1} --------
                return one.negate();
            }).and_then([&](const auto& neg_one) -> Result<std::vector<Rational>> {
                std::vector<std::size_t> support;
                return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                    Rational s;  // a_j . y*
                    return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
                        return A[i][j].multiply(y[i]).and_then([&](const auto& term) { return s.add(term); }).transform(assign_to(s));
                    }).transform([&] {
                        if (s == one || s == neg_one) {  // exact rational tightness test
                            support.push_back(j);
                        }
                    });
                }).and_then([&]() -> Result<std::vector<Rational>> {

                    std::vector<Rational> x(n);  // 0/1 everywhere; nonbasic atoms stay exactly zero
                    if (support.empty()) {
                        // No tight constraint means the optimum is at y* = 0 with value 0, i.e. b = 0
                        // and the exact minimiser is the zero vector.
                        return std::move(x);
                    }

                    // --- Exact recovery on the support via normal equations through nimblecas.matrix -
                    // On the support S, x_S is the exact solution of A_S x_S = b (consistent by
                    // construction). Solve the square system (A_S^T A_S) x_S = A_S^T b exactly over Q.
                    const std::size_t k = support.size();
                    std::vector<std::vector<Rational>> as_rows(m, std::vector<Rational>(k));
                    for (std::size_t i = 0; i < m; ++i) {
                        for (std::size_t t = 0; t < k; ++t) {
                            as_rows[i][t] = A[i][support[t]];
                        }
                    }
                    return Matrix::from_rows(std::move(as_rows)).and_then([&](const auto& as) -> Result<std::vector<Rational>> {
                        return as.transpose().and_then([&](const auto& as_t) -> Result<std::vector<Rational>> {
                            // k x k
                            return as_t.multiply(as).and_then([&](const auto& gram) -> Result<std::vector<Rational>> {
                                std::vector<std::vector<Rational>> b_rows(m, std::vector<Rational>(1));
                                for (std::size_t i = 0; i < m; ++i) {
                                    b_rows[i][0] = b[i];
                                }
                                return Matrix::from_rows(std::move(b_rows)).and_then([&](const auto& b_mat) {
                                    // k x 1
                                    return as_t.multiply(b_mat);
                                }).and_then([&](const auto& rhs) {
                                    // A singular Gram (dependent tight columns under degeneracy) => domain_error: the
                                    // exact support cannot be uniquely resolved, and we refuse to guess.
                                    return gram.solve(rhs);
                                }).and_then([&](const auto& xs) -> Result<std::vector<Rational>> {
                                    for (std::size_t t = 0; t < k; ++t) {
                                        x[support[t]] = xs.at(t, 0);
                                    }
                                    return std::move(x);
                                });
                            });
                        });
                    });
                });
            });
        });
    });
}

// --- mutual coherence (exact squared form) ---------------------------------------

auto mutual_coherence_squared(const std::vector<std::vector<Rational>>& A) -> Result<Rational> {
    const std::size_t m = A.size();
    if (m == 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    const std::size_t n = A.front().size();
    if (n < 2) {  // coherence is a pairwise quantity
        return make_error<Rational>(MathError::domain_error);
    }
    for (const auto& row : A) {
        if (row.size() != n) {
            return make_error<Rational>(MathError::domain_error);
        }
    }

    // Precompute the exact squared norms ||a_j||^2; a zero norm is undefined coherence.
    std::vector<Rational> norms(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
        return column_dot(A, j, j).and_then([&](const auto& nn) -> Result<void> {
            if (nn.is_zero()) {
                return make_error<void>(MathError::domain_error);  // zero-norm atom
            }
            norms[j] = nn;
            return {};
        });
    }).and_then([&]() -> Result<Rational> {

        Rational best;  // 0/1: the running maximum squared coherence
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
            return try_for_each(std::views::iota(i + 1, std::max<std::size_t>(i + 1, n)), [&](std::size_t j) -> Result<void> {
                return column_dot(A, i, j).and_then([&](const auto& dot) {
                    // <a_i,a_j>^2 >= 0
                    return dot.multiply(dot);
                }).and_then([&](const auto& num) -> Result<void> {
                    // > 0
                    return norms[i].multiply(norms[j]).and_then([&](const auto& den) { return num.divide(den); }).and_then([&](const auto& ratio) -> Result<void> {
                        return compare(ratio, best).transform([&](const auto& cmp) {
                            if (cmp > 0) {
                                best = ratio;
                            }
                        });
                    });
                });
            });
        }).and_then([&]() -> Result<Rational> { return std::move(best); });
    });
}

auto coherence_guarantees_recovery(const Rational& mu_squared, std::size_t k) -> Result<bool> {
    if (k == 0) {
        return make_error<bool>(MathError::domain_error);
    }
    if (is_negative(mu_squared)) {  // a squared coherence is never negative
        return make_error<bool>(MathError::domain_error);
    }
    // k < (1 + 1/mu)/2  <=>  2k - 1 < 1/mu  <=>  mu (2k - 1) < 1  <=>  mu^2 (2k-1)^2 < 1
    // (all quantities non-negative). Everything below stays exact over Q.
    const std::int64_t two_k_minus_1 = static_cast<std::int64_t>(2 * k - 1);
    const Rational factor = Rational::from_int(two_k_minus_1);
    // (2k - 1)^2
    return factor.multiply(factor).and_then([&](const auto& sq) {
        // mu^2 (2k - 1)^2
        return mu_squared.multiply(sq);
    }).and_then([&](const auto& lhs) { return compare(lhs, Rational::from_int(1)); }).and_then([&](const auto& cmp) -> Result<bool> { return cmp < 0; });
}

// --- OMP (numerical) -------------------------------------------------------------

auto orthogonal_matching_pursuit(std::span<const double> A, std::size_t rows, std::size_t cols,
                                 std::span<const double> b, std::size_t sparsity, double tol)
    -> Result<std::vector<double>> {
    if (A.size() != rows * cols || b.size() != rows) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> x(cols, 0.0);
    std::vector<double> r(b.begin(), b.end());  // residual, starts at b
    std::vector<std::size_t> active;
    std::vector<char> in_active(cols, 0);

    const std::size_t budget = std::min(sparsity, cols);
    while (active.size() < budget && norm2(r) > tol) {
        // Select the atom most correlated with the residual (largest |<a_j, r>|).
        std::size_t best_j = cols;
        double best_corr = tol;  // ignore atoms that are essentially orthogonal
        for (std::size_t j = 0; j < cols; ++j) {
            if (in_active[j] != 0) {
                continue;
            }
            const double corr = std::abs(col_dot_vec(A, rows, cols, j, r));
            if (corr > best_corr) {
                best_corr = corr;
                best_j = j;
            }
        }
        if (best_j == cols) {
            break;  // no atom improves the fit
        }
        active.push_back(best_j);
        in_active[best_j] = 1;

        // Re-solve the least squares over the whole active set against the ORIGINAL b.
        auto coeffs = least_squares(A, rows, cols, b, active);
        if (!coeffs) {
            return coeffs;  // singular
        }
        std::ranges::fill(x, 0.0);
        for (std::size_t t = 0; t < active.size(); ++t) {
            x[active[t]] = (*coeffs)[t];
        }
        r = residual(A, rows, cols, b, x);
    }
    return x;
}

// --- CoSaMP (numerical) ----------------------------------------------------------

auto cosamp(std::span<const double> A, std::size_t rows, std::size_t cols, std::span<const double> b,
            std::size_t sparsity, int max_iter, double tol) -> Result<std::vector<double>> {
    if (A.size() != rows * cols || b.size() != rows) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t k = std::min(sparsity, cols);
    std::vector<double> x(cols, 0.0);
    if (k == 0) {
        return x;
    }
    std::vector<double> r(b.begin(), b.end());

    return try_for_each(std::views::iota(0) | std::views::take_while([&](int iter) { return iter < max_iter && norm2(r) > tol; }), [&](int iter) -> Result<void> {
        // Signal proxy A^T r, and its 2k largest-magnitude coordinates.
        std::vector<double> proxy(cols, 0.0);
        for (std::size_t j = 0; j < cols; ++j) {
            proxy[j] = col_dot_vec(A, rows, cols, j, r);
        }
        const auto add = largest_magnitude(proxy, 2 * k);

        // Merge with the current support.
        std::vector<char> in_set(cols, 0);
        for (std::size_t j = 0; j < cols; ++j) {
            if (x[j] != 0.0) {
                in_set[j] = 1;
            }
        }
        for (std::size_t j : add) {
            in_set[j] = 1;
        }
        std::vector<std::size_t> merged;
        for (std::size_t j = 0; j < cols; ++j) {
            if (in_set[j] != 0) {
                merged.push_back(j);
            }
        }

        // Least-squares on the merged support, then prune back to the k largest.
        return least_squares(A, rows, cols, b, merged).transform([&](const auto& coeffs) {
            std::vector<double> full(cols, 0.0);
            for (std::size_t t = 0; t < merged.size(); ++t) {
                full[merged[t]] = coeffs[t];
            }
            const auto keep = largest_magnitude(full, k);
            std::ranges::fill(x, 0.0);
            for (std::size_t j : keep) {
                x[j] = full[j];
            }
            r = residual(A, rows, cols, b, x);
        });
    }).and_then([&]() -> Result<std::vector<double>> { return std::move(x); });
}

// --- Iterative Hard Thresholding (numerical) -------------------------------------

auto iterative_hard_thresholding(std::span<const double> A, std::size_t rows, std::size_t cols,
                                 std::span<const double> b, std::size_t sparsity, double step,
                                 int max_iter, double tol) -> Result<std::vector<double>> {
    if (A.size() != rows * cols || b.size() != rows) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t k = std::min(sparsity, cols);
    std::vector<double> x(cols, 0.0);
    if (k == 0) {
        return x;
    }
    for (int iter = 0; iter < max_iter; ++iter) {
        const std::vector<double> r = residual(A, rows, cols, b, x);
        // Gradient step: x + step * A^T r.
        std::vector<double> g(cols, 0.0);
        for (std::size_t j = 0; j < cols; ++j) {
            g[j] = std::fma(step, col_dot_vec(A, rows, cols, j, r), x[j]);
        }
        // Hard threshold to the k largest-magnitude coordinates.
        const auto keep = largest_magnitude(g, k);
        std::vector<double> next(cols, 0.0);
        for (std::size_t j : keep) {
            next[j] = g[j];
        }
        // Convergence on the update size.
        double delta = 0.0;
        for (std::size_t j = 0; j < cols; ++j) {
            delta = std::fma(next[j] - x[j], next[j] - x[j], delta);
        }
        x = std::move(next);
        if (std::sqrt(delta) <= tol) {
            break;
        }
    }
    return x;
}

// --- mutual coherence (numerical) ------------------------------------------------

auto mutual_coherence(std::span<const double> A, std::size_t rows, std::size_t cols)
    -> Result<double> {
    if (A.size() != rows * cols) {
        return make_error<double>(MathError::domain_error);
    }
    if (cols < 2) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> norms(cols, 0.0);
    for (std::size_t j = 0; j < cols; ++j) {
        double acc = 0.0;
        for (std::size_t i = 0; i < rows; ++i) {
            const double v = A[i * cols + j];
            acc = std::fma(v, v, acc);
        }
        if (acc <= 0.0) {
            return make_error<double>(MathError::domain_error);  // zero-norm atom
        }
        norms[j] = std::sqrt(acc);
    }
    double best = 0.0;
    for (std::size_t i = 0; i < cols; ++i) {
        for (std::size_t j = i + 1; j < cols; ++j) {
            double dot = 0.0;
            for (std::size_t r = 0; r < rows; ++r) {
                dot = std::fma(A[r * cols + i], A[r * cols + j], dot);
            }
            const double coh = std::abs(dot) / (norms[i] * norms[j]);
            best = std::max(best, coh);
        }
    }
    return best;
}

// --- parallel batch recovery (deterministic; identical to serial) ----------------

auto parallel_omp_batch(std::span<const double> A, std::size_t rows, std::size_t cols,
                        std::span<const std::vector<double>> measurements, std::size_t sparsity,
                        double tol, std::size_t grain)
    -> std::vector<Result<std::vector<double>>> {
    // transform_index is an order-preserving parallel map writing per-index slots; the
    // closure reads only shared const state (A, and its own measurements[i]) and calls
    // the pure orthogonal_matching_pursuit — no data race, no scheduling dependence.
    return parallel::transform_index(
        measurements.size(),
        [A, rows, cols, sparsity, tol, measurements](std::size_t i) -> Result<std::vector<double>> {
            return orthogonal_matching_pursuit(A, rows, cols, measurements[i], sparsity, tol);
        },
        grain);
}

auto parallel_basis_pursuit_batch(const std::vector<std::vector<Rational>>& A,
                                  std::span<const std::vector<Rational>> measurements,
                                  std::size_t grain) -> std::vector<Result<std::vector<Rational>>> {
    // basis_pursuit reads only A and its own b, building purely local LP/matrix state, so
    // distinct columns recover concurrently with no interference. Exact over Q per column.
    return parallel::transform_index(
        measurements.size(),
        [&A, measurements](std::size_t i) -> Result<std::vector<Rational>> {
            return basis_pursuit(A, measurements[i]);
        },
        grain);
}

// --- distributed shard entrypoints (stateless, pure) -----------------------------

namespace {

// The ascending original indices assigned to shard `shard_index`: i with
// i % num_shards == shard_index. Empty when the shard has no work.
[[nodiscard]] auto shard_indices(std::size_t total, std::size_t shard_index,
                                 std::size_t num_shards) -> std::vector<std::size_t> {
    std::vector<std::size_t> idx;
    for (std::size_t i = shard_index; i < total; i += num_shards) {
        idx.push_back(i);
    }
    return idx;
}

}  // namespace

auto recover_batch_shard(std::span<const double> A, std::size_t rows, std::size_t cols,
                         std::span<const std::vector<double>> measurements,
                         std::size_t shard_index, std::size_t num_shards, std::size_t sparsity,
                         double tol, std::size_t grain)
    -> Result<std::vector<Result<std::vector<double>>>> {
    using Batch = std::vector<Result<std::vector<double>>>;
    if (num_shards == 0 || shard_index >= num_shards) {
        return make_error<Batch>(MathError::domain_error);
    }
    const std::vector<std::size_t> assigned =
        shard_indices(measurements.size(), shard_index, num_shards);
    // Recover only this shard's columns, in ascending assigned-index order, in parallel.
    return parallel::transform_index(
        assigned.size(),
        [A, rows, cols, sparsity, tol, measurements, &assigned](std::size_t t)
            -> Result<std::vector<double>> {
            return orthogonal_matching_pursuit(A, rows, cols, measurements[assigned[t]], sparsity,
                                               tol);
        },
        grain);
}

auto basis_pursuit_batch_shard(const std::vector<std::vector<Rational>>& A,
                               std::span<const std::vector<Rational>> measurements,
                               std::size_t shard_index, std::size_t num_shards, std::size_t grain)
    -> Result<std::vector<Result<std::vector<Rational>>>> {
    using Batch = std::vector<Result<std::vector<Rational>>>;
    if (num_shards == 0 || shard_index >= num_shards) {
        return make_error<Batch>(MathError::domain_error);
    }
    const std::vector<std::size_t> assigned =
        shard_indices(measurements.size(), shard_index, num_shards);
    return parallel::transform_index(
        assigned.size(),
        [&A, measurements, &assigned](std::size_t t) -> Result<std::vector<Rational>> {
            return basis_pursuit(A, measurements[assigned[t]]);
        },
        grain);
}

}  // namespace nimblecas
