// Implementation of nimblecas.svd.
// @author Olumuyiwa Oluwasanmi

module nimblecas.svd;

import std;
import nimblecas.core;
import nimblecas.eigensolve;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.eigen;

// Unwrap a Result or propagate its error as make_error<RetType>. Each enclosing function
// defines `using RetType = ...;` before its first use. Variadic so the wrapped expression
// may itself contain commas.
#define TRY(var, ...)                                                \
    auto var##__r = (__VA_ARGS__);                                   \
    if (!(var##__r)) return make_error<RetType>((var##__r).error()); \
    const auto var = std::move(*var##__r)

// As TRY, but binds the unwrapped value mutably. Use it only where the value is moved
// onward or modified afterwards: TRY's binding is const, which would turn such a move into
// a silent copy of a Matrix or a polynomial.
#define TRY_MUT(var, ...)                                                \
    auto var##__r = (__VA_ARGS__);                                       \
    if (!(var##__r)) return make_error<RetType>((var##__r).error());     \
    auto var = std::move(*var##__r)

namespace nimblecas {
namespace {

// Guard a rows*cols allocation size against std::size_t wrap.
[[nodiscard]] auto area_fits(std::size_t rows, std::size_t cols) -> bool {
    return rows == 0 || cols <= std::numeric_limits<std::size_t>::max() / rows;
}

// a < b for exact Rationals, via a 128-bit cross-multiply (both denominators are
// canonically positive, so no sign flip is needed and the products cannot overflow
// int64*int64 widened to __int128). Used only to order exact_singular_value_squares'
// output -- never to compute a returned value, so this stays outside the checked-Rational
// arithmetic surface deliberately.
[[nodiscard]] auto rational_less(const Rational& a, const Rational& b) -> bool {
    const __int128 lhs = static_cast<__int128>(a.numerator()) * static_cast<__int128>(b.denominator());
    const __int128 rhs = static_cast<__int128>(b.numerator()) * static_cast<__int128>(a.denominator());
    return lhs < rhs;
}

[[nodiscard]] auto finite_norm(double v) -> Result<double> {
    if (!std::isfinite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

// The data are scaled to a largest entry near 1, so a column this short is nothing but
// underflow.
constexpr double kNothing = 1e-290;

// A zero singular value has no left vector of its own: complete such columns of U (m x r,
// row-major) to unit vectors orthogonal to all the others, by Gram-Schmidt on the standard basis in
// index order, taking the first candidate that keeps more than half its length.
auto complete_columns(std::vector<double>& U, const std::vector<double>& sigma, std::size_t m) -> void {
    const std::size_t n = sigma.size();
    const double cutoff = sigma.front() * kNothing;
    std::vector<std::vector<double>> accepted;
    const auto column = [&](std::size_t j) {
        std::vector<double> c(m);
        for (std::size_t i = 0; i < m; ++i) {
            c[i] = U[i * n + j];
        }
        return c;
    };
    for (std::size_t j = 0; j < n; ++j) {
        if (sigma[j] > cutoff) {
            accepted.push_back(column(j));
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (sigma[j] > cutoff) {
            continue;
        }
        double best_norm = -1.0;
        std::vector<double> best;
        for (std::size_t k = 0; k < m && best_norm <= 0.5; ++k) {
            std::vector<double> e(m, 0.0);
            e[k] = 1.0;
            for (const auto& a : accepted) {
                double dot = 0.0;
                for (std::size_t i = 0; i < m; ++i) {
                    dot += a[i] * e[i];
                }
                for (std::size_t i = 0; i < m; ++i) {
                    e[i] -= dot * a[i];
                }
            }
            double norm2 = 0.0;
            for (const double v : e) {
                norm2 += v * v;
            }
            if (std::sqrt(norm2) > best_norm) {
                best_norm = std::sqrt(norm2);
                best = std::move(e);
            }
        }
        for (std::size_t i = 0; i < m; ++i) {
            best[i] /= best_norm;  // above 0: fewer than m columns are accepted
            U[i * n + j] = best[i];
        }
        accepted.push_back(std::move(best));
    }
}

// Each column of U with its largest entry (the first, on a tie) not negative, V following.
auto fix_signs(std::vector<double>& U, std::vector<double>& V, std::size_t m, std::size_t n) -> void {
    const std::size_t r = std::min(m, n);
    for (std::size_t j = 0; j < r; ++j) {
        std::size_t best_row = 0;
        double best_mag = -1.0;
        for (std::size_t i = 0; i < m; ++i) {
            if (std::fabs(U[i * r + j]) > best_mag) {
                best_mag = std::fabs(U[i * r + j]);
                best_row = i;
            }
        }
        if (U[best_row * r + j] < 0.0) {
            for (std::size_t i = 0; i < m; ++i) {
                U[i * r + j] = -U[i * r + j];
            }
            for (std::size_t i = 0; i < n; ++i) {
                V[i * r + j] = -V[i * r + j];
            }
        }
    }
}

}  // namespace

auto svd(std::span<const double> a, std::size_t rows, std::size_t cols, double tol,
         std::size_t max_sweeps) -> Result<NumericSvd> {
    using RetType = NumericSvd;
    if (!area_fits(rows, cols)) {
        return make_error<RetType>(MathError::overflow);
    }
    if (a.size() != rows * cols) {
        return make_error<RetType>(MathError::domain_error);
    }
    if (!std::ranges::all_of(a, [](double x) { return std::isfinite(x); }) || !(tol >= 0.0)) {
        return make_error<RetType>(MathError::domain_error);
    }
    if (rows == 0 || cols == 0) {
        return NumericSvd{rows, cols, {}, {}, {}};
    }
    const std::size_t k = std::min(rows, cols);
    if (!area_fits(std::max(rows, cols), k)) {
        return make_error<RetType>(MathError::overflow);
    }
    auto f = real_jacobi_svd(rows, cols, a, {.tolerance = tol, .max_sweeps = max_sweeps});
    if (!f) {
        return make_error<RetType>(f.error());
    }
    // The vectors that come from the matrix's own columns, on its longer side, are the ones to
    // complete and the ones whose signs are fixed, so that A and its transpose answer alike.
    const bool transposed = rows < cols;
    std::vector<double>& from_matrix = transposed ? f->v : f->u;
    std::vector<double>& rotations = transposed ? f->u : f->v;
    const std::size_t longer = std::max(rows, cols);
    complete_columns(from_matrix, f->values, longer);
    fix_signs(from_matrix, rotations, longer, k);
    return NumericSvd{rows, cols, std::move(f->u), std::move(f->values), std::move(f->v)};
}

auto svd(const Matrix& a, double tol, std::size_t max_sweeps) -> Result<NumericSvd> {
    using RetType = NumericSvd;
    const std::size_t rows = a.rows();
    const std::size_t cols = a.cols();
    if (!area_fits(rows, cols)) {
        return make_error<RetType>(MathError::overflow);
    }
    std::vector<double> ad;
    ad.reserve(rows * cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            const Rational& r = a.at(i, j);
            ad.push_back(static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()));
        }
    }
    return svd(std::span<const double>(ad), rows, cols, tol, max_sweeps);
}

auto polar(std::span<const double> a, std::size_t n, double tol, std::size_t max_sweeps)
    -> Result<NumericPolar> {
    using RetType = NumericPolar;
    if (!area_fits(n, n)) {
        return make_error<RetType>(MathError::overflow);
    }
    if (a.size() != n * n) {
        return make_error<RetType>(MathError::domain_error);
    }
    if (n == 0) {
        return NumericPolar{0, {}, {}};
    }
    auto d = svd(a, n, n, tol, max_sweeps);
    if (!d) {
        return make_error<RetType>(d.error());
    }
    const auto& s = *d;  // s.u, s.v are n x n; s.singular_values has length n

    // U_p = U * V^T.
    std::vector<double> up(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < n; ++t) {
                sum += s.u[i * n + t] * s.v[j * n + t];
            }
            up[i * n + j] = sum;
        }
    }
    // P = V * diag(sigma) * V^T, then symmetrised: P := (P + P^T) / 2.
    std::vector<double> pp(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < n; ++t) {
                sum += s.v[i * n + t] * s.singular_values[t] * s.v[j * n + t];
            }
            pp[i * n + j] = sum;
        }
    }
    std::vector<double> psym(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            psym[i * n + j] = 0.5 * pp[i * n + j] + 0.5 * pp[j * n + i];
        }
    }
    // P can exceed the range of a double when A itself does not.
    if (!std::ranges::all_of(psym, [](double x) { return std::isfinite(x); })) {
        return make_error<RetType>(MathError::overflow);
    }
    return NumericPolar{n, std::move(up), std::move(psym)};
}

auto svd_residual(const NumericSvd& d, std::span<const double> a) -> Result<double> {
    using RetType = double;
    const std::size_t rows = d.rows;
    const std::size_t cols = d.cols;
    const std::size_t k = d.singular_values.size();
    if (!area_fits(rows, cols) || a.size() != rows * cols) {
        return make_error<RetType>(MathError::domain_error);
    }
    if (!area_fits(rows, k) || !area_fits(cols, k)) {
        return make_error<RetType>(MathError::overflow);
    }
    if (d.u.size() != rows * k || d.v.size() != cols * k) {
        return make_error<RetType>(MathError::domain_error);
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < k; ++t) {
                sum += d.u[i * k + t] * d.singular_values[t] * d.v[j * k + t];
            }
            const double e = sum - a[i * cols + j];
            acc = std::hypot(acc, e);
        }
    }
    return finite_norm(acc);
}

auto polar_residual(const NumericPolar& d, std::span<const double> a) -> Result<double> {
    using RetType = double;
    const std::size_t n = d.n;
    if (!area_fits(n, n) || a.size() != n * n || d.u.size() != n * n || d.p.size() != n * n) {
        return make_error<RetType>(MathError::domain_error);
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < n; ++t) {
                sum += d.u[i * n + t] * d.p[t * n + j];
            }
            const double e = sum - a[i * n + j];
            acc = std::hypot(acc, e);
        }
    }
    return finite_norm(acc);
}

auto gram_matrix(const Matrix& a) -> Result<Matrix> {
    using RetType = Matrix;
    TRY(at, a.transpose());
    TRY_MUT(g, at.multiply(a));  // moved out by the return below
    return g;
}

auto exact_singular_value_squares(const Matrix& a)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    using RetType = std::vector<std::pair<Rational, std::int64_t>>;
    TRY(g, gram_matrix(a));
    TRY_MUT(eigs, rational_eigenvalues_int64(g));  // sorted in place below
    std::sort(eigs.begin(), eigs.end(), [](const auto& lhs, const auto& rhs) {
        return rational_less(rhs.first, lhs.first);  // descending
    });
    return eigs;
}

}  // namespace nimblecas
