// The implementation of nimblecas.qrschur.
// @author Olumuyiwa Oluwasanmi

module nimblecas.qrschur;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

namespace nimblecas {
namespace {

// Guard a rows*cols allocation size against std::size_t wrap.
[[nodiscard]] auto area_fits(std::size_t rows, std::size_t cols) -> bool {
    return rows == 0 || cols <= std::numeric_limits<std::size_t>::max() / rows;
}

[[nodiscard]] auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

// The power of 2 just above the largest entry; 0 when all are zero.
[[nodiscard]] auto binary_exponent(std::span<const double> v) -> int {
    double largest = 0.0;
    for (const double x : v) {
        largest = std::max(largest, std::fabs(x));
    }
    int exponent = 0;
    static_cast<void>(std::frexp(largest, &exponent));
    return exponent;
}

[[nodiscard]] auto finite_norm(double v) -> Result<double> {
    if (!std::isfinite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

// --- (3) Schur internals: orthogonal Hessenberg + Francis double-shift QR ---
//
// Both routines operate on 0-indexed row-major buffers H (N×N) and V (N×N) with N == n.
// They are a faithful transcription of the classic EISPACK orthes/ortran + hqr2 algorithm
// (as popularised by JAMA), specialised to stop at the real Schur form: H becomes the
// quasi-triangular T and V accumulates the orthogonal Schur vectors, with A = V·H·Vᵀ.

// Householder reduction of H to upper Hessenberg (orthes), accumulating the orthogonal
// similarity into V (ortran). On entry V is ignored; on exit V is orthogonal and
// A0 = V·H·Vᵀ where A0 was H's entry value. A no-op transform for N < 3.
auto hessenberg_orthes(std::vector<double>& H, std::vector<double>& V, std::ptrdiff_t N) -> void {
    const std::ptrdiff_t low = 0;
    const std::ptrdiff_t high = N - 1;
    std::vector<double> ort(static_cast<std::size_t>(N), 0.0);
    const auto Hx = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& {
        return H[static_cast<std::size_t>(i * N + j)];
    };
    const auto Vx = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& {
        return V[static_cast<std::size_t>(i * N + j)];
    };
    const auto O = [&](std::ptrdiff_t i) -> double& { return ort[static_cast<std::size_t>(i)]; };

    for (std::ptrdiff_t m = low + 1; m <= high - 1; ++m) {
        // Scale the column below the diagonal to avoid under/overflow.
        double scale = 0.0;
        for (std::ptrdiff_t i = m; i <= high; ++i) {
            scale += std::fabs(Hx(i, m - 1));
        }
        if (scale != 0.0) {
            // Compute the Householder vector into ort[m..high].
            double h = 0.0;
            for (std::ptrdiff_t i = high; i >= m; --i) {
                O(i) = Hx(i, m - 1) / scale;
                h += O(i) * O(i);
            }
            double g = std::sqrt(h);
            if (O(m) > 0.0) {
                g = -g;
            }
            h = h - O(m) * g;
            O(m) = O(m) - g;
            // Apply H := (I - u·uᵀ/h)·H (rows m..high).
            for (std::ptrdiff_t j = m; j < N; ++j) {
                double f = 0.0;
                for (std::ptrdiff_t i = high; i >= m; --i) {
                    f += O(i) * Hx(i, j);
                }
                f = f / h;
                for (std::ptrdiff_t i = m; i <= high; ++i) {
                    Hx(i, j) -= f * O(i);
                }
            }
            // Apply H := H·(I - u·uᵀ/h) (columns m..high).
            for (std::ptrdiff_t i = 0; i <= high; ++i) {
                double f = 0.0;
                for (std::ptrdiff_t j = high; j >= m; --j) {
                    f += O(j) * Hx(i, j);
                }
                f = f / h;
                for (std::ptrdiff_t j = m; j <= high; ++j) {
                    Hx(i, j) -= f * O(j);
                }
            }
            O(m) = scale * O(m);
            Hx(m, m - 1) = scale * g;
        }
    }

    // V := I, then accumulate the Householder reflections back into V (ortran). ort[m]
    // persists from the reduction (each column-step m writes only ort[m..high], and steps
    // run in increasing m, so ort[m] is last written by step m itself); the tail
    // ort[m+1..high] is re-read from H's untouched subdiagonal column.
    for (std::ptrdiff_t i = 0; i < N; ++i) {
        for (std::ptrdiff_t j = 0; j < N; ++j) {
            Vx(i, j) = (i == j) ? 1.0 : 0.0;
        }
    }
    for (std::ptrdiff_t m = high - 1; m >= low + 1; --m) {
        if (Hx(m, m - 1) != 0.0) {
            for (std::ptrdiff_t i = m + 1; i <= high; ++i) {
                O(i) = Hx(i, m - 1);
            }
            for (std::ptrdiff_t j = m; j <= high; ++j) {
                double gg = 0.0;
                for (std::ptrdiff_t i = m; i <= high; ++i) {
                    gg += O(i) * Vx(i, j);
                }
                gg = (gg / O(m)) / Hx(m, m - 1);  // double division guards underflow
                for (std::ptrdiff_t i = m; i <= high; ++i) {
                    Vx(i, j) += gg * O(i);
                }
            }
        }
    }

    // What is left below the subdiagonal are the reflectors, not part of the matrix.
    for (std::ptrdiff_t i = 2; i < N; ++i) {
        for (std::ptrdiff_t j = 0; j + 1 < i; ++j) {
            Hx(i, j) = 0.0;
        }
    }
}

// Francis double-shift QR on the upper-Hessenberg H, accumulating the orthogonal
// transformations into V, until H is the quasi-triangular real Schur form. Returns
// nothing on success, or MathError::not_implemented if a deflated block fails to
// converge within `max_iter` sweeps (honest non-convergence). `tol` is the relative
// deflation threshold. Transcribed from EISPACK hqr2, stopped at the Schur form (the
// eigenvector back-substitution of hqr2 is deliberately NOT performed). Each eigenvalue is
// written to `values` as its block splits off. With V empty the rotations stay inside the active
// block, which is all the eigenvalues depend on.
[[nodiscard]] auto schur_qr(std::vector<double>& H, std::vector<double>& V, std::ptrdiff_t N,
                            double tol, std::size_t max_iter,
                            std::vector<std::complex<double>>& values) -> Result<void> {
    const bool vectors = !V.empty();
    const auto Hx = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& {
        return H[static_cast<std::size_t>(i * N + j)];
    };
    const auto Vx = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& {
        return V[static_cast<std::size_t>(i * N + j)];
    };
    const std::ptrdiff_t low = 0;
    const std::ptrdiff_t high = N - 1;

    // Matrix (block) norm used for the deflation cutoff on a wholly-zero shoulder.
    double norm = 0.0;
    for (std::ptrdiff_t i = 0; i < N; ++i) {
        for (std::ptrdiff_t j = std::max<std::ptrdiff_t>(i - 1, 0); j < N; ++j) {
            norm += std::fabs(Hx(i, j));
        }
    }

    std::ptrdiff_t en = high;  // trailing eigenvalue index currently being isolated
    double exshift = 0.0;      // accumulated shift folded back into the diagonal
    double p = 0.0, q = 0.0, r = 0.0, s = 0.0, z = 0.0, w = 0.0, x = 0.0, y = 0.0;
    std::size_t iter = 0;
    values.assign(static_cast<std::size_t>(N), {});
    const auto found = [&](std::ptrdiff_t i, double re, double im) {
        values[static_cast<std::size_t>(i)] = {re, im};
    };

    while (en >= low) {
        // Search for a negligible subdiagonal entry to deflate at (row l).
        std::ptrdiff_t l = en;
        while (l > low) {
            s = std::fabs(Hx(l - 1, l - 1)) + std::fabs(Hx(l, l));
            if (s == 0.0) {
                s = norm;
            }
            if (std::fabs(Hx(l, l - 1)) <= tol * s) {
                break;
            }
            --l;
        }

        if (l == en) {
            // One real eigenvalue (1×1 block) split off.
            Hx(en, en) += exshift;
            found(en, Hx(en, en), 0.0);
            if (en > low) {
                Hx(en, en - 1) = 0.0;
            }
            --en;
            iter = 0;
        } else if (l == en - 1) {
            // Trailing 2×2 block.
            w = Hx(en, en - 1) * Hx(en - 1, en);
            p = 0.5 * (Hx(en - 1, en - 1) - Hx(en, en));
            q = p * p + w;
            z = std::sqrt(std::fabs(q));
            Hx(en, en) += exshift;
            Hx(en - 1, en - 1) += exshift;
            x = Hx(en, en);
            const bool real_pair = q >= 0.0;  // the rotation below reuses q
            if (real_pair) {
                // Real pair: rotate the block to upper-triangular form (two 1×1 blocks).
                z = (p >= 0.0) ? p + z : p - z;
                found(en - 1, x + z, 0.0);
                found(en, z != 0.0 ? x - w / z : x + z, 0.0);
                x = Hx(en, en - 1);
                s = std::fabs(x) + std::fabs(z);
                p = x / s;
                q = z / s;
                r = std::sqrt(p * p + q * q);
                p = p / r;
                q = q / r;
                for (std::ptrdiff_t j = en - 1; j <= (vectors ? high : en); ++j) {  // row modification
                    z = Hx(en - 1, j);
                    Hx(en - 1, j) = q * z + p * Hx(en, j);
                    Hx(en, j) = q * Hx(en, j) - p * z;
                }
                for (std::ptrdiff_t i = vectors ? 0 : en - 1; i <= en; ++i) {  // column modification
                    z = Hx(i, en - 1);
                    Hx(i, en - 1) = q * z + p * Hx(i, en);
                    Hx(i, en) = q * Hx(i, en) - p * z;
                }
                for (std::ptrdiff_t i = low; vectors && i <= high; ++i) {  // accumulate into V
                    z = Vx(i, en - 1);
                    Vx(i, en - 1) = q * z + p * Vx(i, en);
                    Vx(i, en) = q * Vx(i, en) - p * z;
                }
            }
            // Complex pair (q < 0): the 2×2 block stays; its subdiagonal is preserved.
            if (!real_pair) {
                found(en - 1, x + p, -z);
                found(en, x + p, z);
            }
            if (real_pair) {
                Hx(en, en - 1) = 0.0;  // the rotation above has split the pair
            }
            if (en - 1 > low) {
                Hx(en - 1, en - 2) = 0.0;
            }
            en -= 2;
            iter = 0;
        } else {
            // No deflation yet: perform a Francis double-shift QR sweep.
            if (iter >= max_iter) {
                return make_error<void>(MathError::not_implemented);  // honest non-convergence signal
            }
            x = Hx(en, en);
            y = 0.0;
            w = 0.0;
            if (l < en) {
                y = Hx(en - 1, en - 1);
                w = Hx(en, en - 1) * Hx(en - 1, en);
            }
            // Wilkinson exceptional shift, again every tenth sweep once the other one has had its turn.
            if (iter == 10 || (iter > 30 && iter % 10 == 0)) {
                exshift += x;
                for (std::ptrdiff_t i = low; i <= en; ++i) {
                    Hx(i, i) -= x;
                }
                s = std::fabs(Hx(en, en - 1)) + std::fabs(Hx(en - 1, en - 2));
                x = y = 0.75 * s;
                w = -0.4375 * s * s;
            }
            if (iter == 30) {  // MATLAB exceptional shift
                s = 0.5 * (y - x);
                s = s * s + w;
                if (s > 0.0) {
                    s = std::sqrt(s);
                    if (y < x) {
                        s = -s;
                    }
                    s = x - w / (0.5 * (y - x) + s);
                    for (std::ptrdiff_t i = low; i <= en; ++i) {
                        Hx(i, i) -= s;
                    }
                    exshift += s;
                    x = y = w = 0.964;
                }
            }
            ++iter;

            // Locate the start row m of the bulge chase (two consecutive small subdiagonals).
            std::ptrdiff_t m = en - 2;
            while (m >= l) {
                z = Hx(m, m);
                r = x - z;
                s = y - z;
                p = (r * s - w) / Hx(m + 1, m) + Hx(m, m + 1);
                q = Hx(m + 1, m + 1) - z - r - s;
                r = Hx(m + 2, m + 1);
                s = std::fabs(p) + std::fabs(q) + std::fabs(r);
                p /= s;
                q /= s;
                r /= s;
                if (m == l) {
                    break;
                }
                if (std::fabs(Hx(m, m - 1)) * (std::fabs(q) + std::fabs(r)) <
                    tol * (std::fabs(p) * (std::fabs(Hx(m - 1, m - 1)) + std::fabs(z) +
                                           std::fabs(Hx(m + 1, m + 1))))) {
                    break;
                }
                --m;
            }
            for (std::ptrdiff_t i = m + 2; i <= en; ++i) {
                Hx(i, i - 2) = 0.0;
                if (i > m + 2) {
                    Hx(i, i - 3) = 0.0;
                }
            }

            // Chase the bulge down the subdiagonal with Householder reflections.
            for (std::ptrdiff_t k = m; k <= en - 1; ++k) {
                const bool notlast = (k != en - 1);
                if (k != m) {
                    p = Hx(k, k - 1);
                    q = Hx(k + 1, k - 1);
                    r = notlast ? Hx(k + 2, k - 1) : 0.0;
                    x = std::fabs(p) + std::fabs(q) + std::fabs(r);
                    if (x != 0.0) {
                        p /= x;
                        q /= x;
                        r /= x;
                    }
                }
                if (x == 0.0) {
                    break;
                }
                s = std::sqrt(p * p + q * q + r * r);
                if (p < 0.0) {
                    s = -s;
                }
                if (s != 0.0) {
                    if (k != m) {
                        Hx(k, k - 1) = -s * x;
                    } else if (l != m) {
                        Hx(k, k - 1) = -Hx(k, k - 1);
                    }
                    p += s;
                    x = p / s;
                    y = q / s;
                    z = r / s;
                    q /= p;
                    r /= p;
                    for (std::ptrdiff_t j = k; j <= (vectors ? high : en); ++j) {  // row modification
                        p = Hx(k, j) + q * Hx(k + 1, j);
                        if (notlast) {
                            p += r * Hx(k + 2, j);
                            Hx(k + 2, j) -= p * z;
                        }
                        Hx(k, j) -= p * x;
                        Hx(k + 1, j) -= p * y;
                    }
                    const std::ptrdiff_t ihi = std::min(en, k + 3);
                    for (std::ptrdiff_t i = vectors ? 0 : l; i <= ihi; ++i) {  // column modification
                        p = x * Hx(i, k) + y * Hx(i, k + 1);
                        if (notlast) {
                            p += z * Hx(i, k + 2);
                            Hx(i, k + 2) -= p * r;
                        }
                        Hx(i, k) -= p;
                        Hx(i, k + 1) -= p * q;
                    }
                    for (std::ptrdiff_t i = low; vectors && i <= high; ++i) {  // accumulate into V
                        p = x * Vx(i, k) + y * Vx(i, k + 1);
                        if (notlast) {
                            p += z * Vx(i, k + 2);
                            Vx(i, k + 2) -= p * r;
                        }
                        Vx(i, k) -= p;
                        Vx(i, k + 1) -= p * q;
                    }
                }
            }
        }
    }
    return {};
}

}  // namespace

namespace detail {

auto hessenberg_qr(std::vector<double>& h, std::vector<double>& v, std::size_t n, double tol,
                   std::size_t max_iter) -> Result<std::vector<std::complex<double>>> {
    std::vector<std::complex<double>> values;
    return schur_qr(h, v, static_cast<std::ptrdiff_t>(n), tol, max_iter, values).transform([&] { return std::move(values); });
}

}  // namespace detail

// --- (1) exact orthogonal decomposition over Q -----------------------------

namespace {

// The sum of x_i y_i.
[[nodiscard]] auto exact_dot(std::span<const Rational> x, std::span<const Rational> y) -> Result<Rational> {
    return try_fold(std::views::zip(x, y), Rational{}, [](const Rational& sum, const auto& pair) {
        const auto& [a, b] = pair;
        return sum + a.multiply(b);
    });
}

}  // namespace

auto exact_orthogonal_qr(const Matrix& a) -> Result<ExactOrthogonalQr> {
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();

    // An orthogonal column (length m) and its exact squared pseudo-norm <q,q>.
    struct Column {
        std::vector<Rational> q;
        Rational square;
    };
    std::vector<Column> done;
    done.reserve(n);
    std::vector<std::vector<Rational>> above(n);  // the entries of R above the diagonal, column by column
    const auto add_column = [&](std::size_t k) {
        const auto column = std::views::iota(0UZ, m) | std::views::transform([&](std::size_t i) { return a.at(i, k); }) | std::ranges::to<std::vector>();
        std::vector<Rational> q = column;
        // Subtract the projections onto the earlier orthogonal columns, whose squares are not 0.
        return try_for_each(done, [&](const Column& before) {
            return (exact_dot(column, before.q) / before.square).and_then([&](const Rational& r) {
                above.at(k).push_back(r);
                return try_for_each(std::views::zip(q, before.q), [&](auto pair) {
                    auto& [target, from] = pair;
                    return (target - r.multiply(from)).transform(assign_to(target));
                });
            });
        }).and_then([&] { return exact_dot(q, q); }).and_then([&](const Rational& square) -> Result<void> {
            if (square.is_zero()) {
                return make_error<void>(MathError::domain_error);  // rank-deficient: column k depends on the earlier ones
            }
            done.push_back({std::move(q), square});
            return {};
        });
    };
    return try_for_each(std::views::iota(0UZ, n), add_column).and_then([&] {
        // Q (m x n) and R (n x n, upper triangular with a unit diagonal), row by row.
        std::vector<Rational> q;
        std::vector<Rational> r;
        q.reserve(m * n);
        r.reserve(n * n);
        for (const std::size_t i : std::views::iota(0UZ, m)) {
            q.append_range(done | std::views::transform([i](const Column& c) { return c.q.at(i); }));
        }
        for (const std::size_t i : std::views::iota(0UZ, n)) {
            for (const auto& [k, entries] : above | std::views::enumerate) {
                const auto column = static_cast<std::size_t>(k);
                r.push_back(i < column ? entries.at(i) : Rational::from_int(i == column ? 1 : 0));
            }
        }
        return zip_results(Matrix::from_entries(m, m == 0 ? 0 : n, std::move(q)), Matrix::from_entries(n, n, std::move(r)));
    }).transform(unpacked([](const Matrix& q, const Matrix& r) { return ExactOrthogonalQr{q, r}; }));
}

// --- (2) numeric Householder QR --------------------------------------------

auto numeric_qr(std::span<const double> a, std::size_t m, std::size_t n) -> Result<NumericQr> {
    if (!area_fits(m, n)) {
        return make_error<NumericQr>(MathError::overflow);
    }
    if (a.size() != m * n) {
        return make_error<NumericQr>(MathError::domain_error);
    }
    if (!area_fits(m, m)) {
        return make_error<NumericQr>(MathError::overflow);
    }

    if (!all_finite(a)) {
        return make_error<NumericQr>(MathError::domain_error);
    }
    if (m > kMaxQrRows) {
        return make_error<NumericQr>(MathError::not_implemented);  // Q is m x m
    }
    std::vector<double> R(a.begin(), a.end());  // m×n, becomes upper-triangular
    std::vector<double> Q(m * m, 0.0);          // m×m, becomes orthonormal
    for (std::size_t i = 0; i < m; ++i) {
        Q[i * m + i] = 1.0;
    }
    std::vector<double> v(m, 0.0);  // Householder vector, active in rows k..m-1

    const int exponent = binary_exponent(R);
    for (double& x : R) {
        x = std::ldexp(x, -exponent);
    }

    const std::size_t steps = std::min(m, n);
    for (std::size_t k = 0; k < steps; ++k) {
        if (m - k < 2) {
            break;  // only the final 1×1 pivot remains; nothing below it to eliminate
        }
        double normx = 0.0;
        for (std::size_t i = k; i < m; ++i) {
            normx = std::hypot(normx, R[i * n + k]);
        }
        if (normx == 0.0) {
            continue;  // column already zero at/below the pivot; R diagonal stays 0
        }
        const double x0 = R[k * n + k];
        const double alpha = (x0 > 0.0) ? -normx : normx;  // -sign(x0)·‖x‖ for stability
        // The reflector of the column divided by its norm, so that v'v is between 2 and 4.
        v[k] = x0 / normx - alpha / normx;
        for (std::size_t i = k + 1; i < m; ++i) {
            v[i] = R[i * n + k] / normx;
        }
        double vn2 = 0.0;
        for (std::size_t i = k; i < m; ++i) {
            vn2 += v[i] * v[i];
        }
        if (vn2 == 0.0) {
            continue;
        }
        const double beta = 2.0 / vn2;
        // R := (I - beta·v·vᵀ)·R (rows k..m-1).
        for (std::size_t j = 0; j < n; ++j) {
            double d = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                d += v[i] * R[i * n + j];
            }
            d *= beta;
            for (std::size_t i = k; i < m; ++i) {
                R[i * n + j] -= v[i] * d;
            }
        }
        // Q := Q·(I - beta·v·vᵀ) (columns k..m-1).
        for (std::size_t i = 0; i < m; ++i) {
            double d = 0.0;
            for (std::size_t c = k; c < m; ++c) {
                d += Q[i * m + c] * v[c];
            }
            d *= beta;
            for (std::size_t c = k; c < m; ++c) {
                Q[i * m + c] -= d * v[c];
            }
        }
    }

    // Force the strictly-lower triangle of R to exact zero (the reflections leave ~1e-16
    // there); this makes R exactly upper-triangular at a residual cost far below tol.
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n && j < i; ++j) {
            R[i * n + j] = 0.0;
        }
    }
    for (double& x : R) {
        x = std::ldexp(x, exponent);
        if (!std::isfinite(x)) {
            return make_error<NumericQr>(MathError::overflow);
        }
    }
    return NumericQr{m, n, std::move(Q), std::move(R)};
}

// --- (3) numeric real Schur form -------------------------------------------

auto real_schur(std::span<const double> a, std::size_t n, double tol, std::size_t max_iter)
    -> Result<NumericSchur> {
    if (!area_fits(n, n)) {
        return make_error<NumericSchur>(MathError::overflow);
    }
    if (a.size() != n * n) {
        return make_error<NumericSchur>(MathError::domain_error);
    }
    if (!all_finite(a) || !(tol >= 0.0)) {
        return make_error<NumericSchur>(MathError::domain_error);
    }
    if (n == 0) {
        return NumericSchur{0, {}, {}};
    }
    if (n > kMaxSchurSize) {
        return make_error<NumericSchur>(MathError::not_implemented);
    }
    std::vector<double> H(a.begin(), a.end());
    // Work near 1 and scale T back: sums and products of entries near the ends of the range of
    // a double would overflow or vanish.
    const int exponent = binary_exponent(H);
    for (double& x : H) {
        x = std::ldexp(x, -exponent);
    }
    std::vector<double> V(n * n, 0.0);

    hessenberg_orthes(H, V, static_cast<std::ptrdiff_t>(n));
    // Below epsilon nothing can be told from zero; beyond kMaxSchurIterations nothing improves.
    const double threshold = std::max(tol, std::numeric_limits<double>::epsilon());
    return detail::hessenberg_qr(H, V, n, threshold, std::min(max_iter, kMaxSchurIterations)).and_then([&](const auto&) -> Result<NumericSchur> {
        // Mathematically zero after a full sweep; the rounding left there is not part of T.
        for (std::size_t i = 2; i < n; ++i) {
            std::ranges::fill(std::span{H}.subspan(i * n, i - 1), 0.0);
        }
        for (double& x : H) {
            x = std::ldexp(x, exponent);
            if (!std::isfinite(x)) {
                return make_error<NumericSchur>(MathError::overflow);
            }
        }
        return NumericSchur{n, std::move(V), std::move(H)};
    });
}

auto schur_eigenvalues(const NumericSchur& s, double tol)
    -> Result<std::vector<std::complex<double>>> {
    using cd = std::complex<double>;
    const std::size_t n = s.n;
    if (!area_fits(n, n) || s.t.size() != n * n || !all_finite(s.t) || !(tol >= 0.0)) {
        return make_error<std::vector<cd>>(MathError::domain_error);
    }
    const auto& T = s.t;
    std::vector<cd> out;
    out.reserve(n);
    std::size_t i = 0;
    while (i < n) {
        bool two = false;
        if (i + 1 < n) {
            const double sub = std::fabs(T[(i + 1) * n + i]);
            const double diag = std::fabs(T[i * n + i]) + std::fabs(T[(i + 1) * n + (i + 1)]);
            // Relative to the block alone: a block of any size is a block.
            const double ref = diag;
            // A small entry below a large one above can still make a complex pair.
            two = sub > tol * ref ||
                  std::sqrt(sub) * std::sqrt(std::fabs(T[i * n + (i + 1)])) > tol * ref;
        }
        if (two) {
            const double aii = T[i * n + i];
            const double ajj = T[(i + 1) * n + (i + 1)];
            const double mean = 0.5 * aii + 0.5 * ajj;
            const double half = 0.5 * aii - 0.5 * ajj;
            const double up = T[i * n + (i + 1)];
            const double down = T[(i + 1) * n + i];
            // sqrt(half^2 + up * down), in units of the largest of the terms.
            const double cross = std::sqrt(std::fabs(up)) * std::sqrt(std::fabs(down));
            const double unit = std::max(
                {std::fabs(half), cross, std::numeric_limits<double>::min()});
            const bool minus = std::signbit(up) != std::signbit(down);
            const double disc = (half / unit) * (half / unit) +
                                (minus ? -1.0 : 1.0) * (cross / unit) * (cross / unit);
            const double d = unit * std::sqrt(std::fabs(disc));
            if (disc >= 0.0) {
                out.emplace_back(mean + d, 0.0);
                out.emplace_back(mean - d, 0.0);
            } else {
                out.emplace_back(mean, d);
                out.emplace_back(mean, -d);
            }
            i += 2;
        } else {
            out.emplace_back(T[i * n + i], 0.0);
            i += 1;
        }
    }
    if (!std::ranges::all_of(out, [](const cd& z) {
            return std::isfinite(z.real()) && std::isfinite(z.imag());
        })) {
        return make_error<std::vector<cd>>(MathError::overflow);
    }
    return out;
}

// --- residual / verification helpers ---------------------------------------

auto qr_residual(const NumericQr& d, std::span<const double> a) -> Result<double> {
    const std::size_t m = d.rows;
    const std::size_t n = d.cols;
    if (!area_fits(m, n) || !area_fits(m, m) || a.size() != m * n || d.q.size() != m * m ||
        d.r.size() != m * n) {
        return make_error<double>(MathError::domain_error);
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < m; ++k) {
                sum += d.q[i * m + k] * d.r[k * n + j];
            }
            const double e = sum - a[i * n + j];
            acc = std::hypot(acc, e);
        }
    }
    return finite_norm(acc);
}

auto schur_residual(const NumericSchur& s, std::span<const double> a) -> Result<double> {
    const std::size_t n = s.n;
    if (!area_fits(n, n) || a.size() != n * n || s.q.size() != n * n || s.t.size() != n * n) {
        return make_error<double>(MathError::domain_error);
    }
    // M = Q·T, then residual of M·Qᵀ against A.
    std::vector<double> M(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                sum += s.q[i * n + k] * s.t[k * n + j];
            }
            M[i * n + j] = sum;
        }
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                sum += M[i * n + k] * s.q[j * n + k];  // (Qᵀ)_{k,j} = Q_{j,k}
            }
            const double e = sum - a[i * n + j];
            acc = std::hypot(acc, e);
        }
    }
    return finite_norm(acc);
}

auto orthonormality_defect(std::span<const double> q, std::size_t rows, std::size_t cols)
    -> Result<double> {
    if (!area_fits(rows, cols) || q.size() != rows * cols) {
        return make_error<double>(MathError::domain_error);
    }
    double acc = 0.0;
    for (std::size_t p = 0; p < cols; ++p) {
        for (std::size_t r = 0; r < cols; ++r) {
            double sum = 0.0;
            for (std::size_t i = 0; i < rows; ++i) {
                sum += q[i * cols + p] * q[i * cols + r];
            }
            const double target = (p == r) ? 1.0 : 0.0;
            const double e = sum - target;
            acc = std::hypot(acc, e);
        }
    }
    return finite_norm(acc);
}

}  // namespace nimblecas
