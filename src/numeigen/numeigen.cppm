// NimbleCAS numeric eigenvalues of a real matrix: all eigenvalues (real and complex)
// via the shifted QR algorithm reduced to real Schur form (ROADMAP 7.21 numeric path).
// @author Olumuyiwa Oluwasanmi
//
// The engine already answers two exact spectral questions: nimblecas.eigen returns the
// RATIONAL slice of the spectrum of an exact Matrix, and analysis::dominant_eigenvalue
// returns the single dominant eigenvalue magnitude of a symmetric double matrix. Neither
// returns ALL eigenvalues of a general real matrix, including the complex-conjugate pairs
// of a non-symmetric one. This module fills that gap NUMERICALLY.
//
// HONESTY BOUNDARY (Rule 32). Unlike the rest of nimblecas.eigen, the results here are
// NOT exact: they are double-precision approximations accurate to roughly `tol`, obtained
// by an iterative floating-point algorithm. A defective or severely ill-conditioned
// matrix can lose accuracy in the returned eigenvalues; a genuinely non-convergent block
// is reported as an honest error rather than returned as a plausible-but-wrong value.
// Because the core MathError enum has no dedicated "no convergence" variant, a block that
// fails to reach the deflation tolerance within `max_iter` QR sweeps returns
// MathError::not_implemented (the closest honest variant available) — it is the signal
// "this input was not solved", never a silently truncated or fabricated spectrum.
//
// ALGORITHM. Symmetric matrices go to cyclic Jacobi. The rest are reduced to Hessenberg form by
// elimination with pivoting (EISPACK elmhes) and run the Francis double-shift QR iteration of
// nimblecas.qrschur, where a subdiagonal entry is zeroed when |a_{l,l-1}| <= tol*(|a_{l-1,l-1}| + |a_{l,l}|).

export module nimblecas.numeigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.qrschur;

export namespace nimblecas {

// Sizes beyond these are refused or cut: the work grows with the cube of the dimension.
inline constexpr std::size_t kMaxNumeigenSize = 1000;
inline constexpr std::size_t kMaxNumeigenIterations = 10'000;

// All eigenvalues of the n x n real matrix given row-major in `a` (length n*n), computed
// numerically by the QR algorithm. Returned as std::complex<double>; real eigenvalues have
// (near-)zero imaginary part. `tol` sets the relative subdiagonal deflation threshold and
// `max_iter` caps the QR sweeps allowed per deflated block. A 0x0 matrix yields an empty
// vector. Fails with domain_error when a.size() != n*n, overflow when the index arithmetic
// for n would wrap, and not_implemented when a block does not converge within max_iter.
// A non-finite entry or a negative or NaN tol is domain_error; a tol below epsilon counts as
// epsilon; more than kMaxNumeigenSize rows are not_implemented and max_iter is cut to
// kMaxNumeigenIterations; an eigenvalue beyond a double is overflow.
[[nodiscard]] auto eigenvalues_qr(std::span<const double> a, std::size_t n,
                                  double tol = 1e-12, std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

// Convenience: all roots of a polynomial as the eigenvalues of its companion matrix.
// Builds the (real, double) companion matrix of the monic-normalized `p` and calls
// eigenvalues_qr. This is the numeric polynomial root finder (ROADMAP 7.21 numeric path).
// The zero polynomial is a domain_error (undefined root set); a non-zero constant has no
// roots and returns an empty vector.
[[nodiscard]] auto companion_eigenvalues(const RationalPoly& p,
                                         double tol = 1e-12, std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

// Structural class of a real square matrix, used to dispatch to the fastest correct
// eigen-algorithm. For a REAL matrix, "symmetric" is the Hermitian case and
// "skew_symmetric" the skew-Hermitian case; genuinely complex-Hermitian input (a complex
// matrix) is a future extension, not handled here.
enum class MatrixKind : std::uint8_t { diagonal, triangular, symmetric, skew_symmetric, general };

// Classify `a` (n x n, row-major). Diagonal is a special triangular, and both are checked
// before symmetry, so a diagonal matrix never reports "symmetric". The shortcuts hold for
// exact structure only: an entry that is small beside the largest one can still decide every
// eigenvalue. `general` is always correct, merely slower.
[[nodiscard]] auto classify(std::span<const double> a, std::size_t n) -> MatrixKind {
    bool lower_zero = true;  // all entries strictly below the diagonal are 0
    bool upper_zero = true;  // all entries strictly above the diagonal are 0
    bool sym = true;         // a_ij == a_ji
    bool skew = true;        // a_ij == -a_ji, which forces a zero diagonal
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double aij = a[i * n + j];
            const double aji = a[j * n + i];
            upper_zero = upper_zero && (i >= j || aij == 0.0);
            lower_zero = lower_zero && (i <= j || aij == 0.0);
            sym = sym && aij == aji;
            skew = skew && aij == -aji;
        }
    }
    if (upper_zero && lower_zero) {
        return MatrixKind::diagonal;
    }
    if (upper_zero || lower_zero) {
        return MatrixKind::triangular;
    }
    if (sym) {
        return MatrixKind::symmetric;
    }
    if (skew) {
        return MatrixKind::skew_symmetric;
    }
    return MatrixKind::general;
}

// Reduce the 1-indexed N x N matrix stored in H (row stride S = N+1, entries H[i*S+j] for
// i,j in 1..N) to upper Hessenberg form in place by Gaussian elimination with partial
// pivoting (EISPACK elmhes). A no-op for N < 3.
auto elmhes(std::vector<double>& H, std::ptrdiff_t N, std::ptrdiff_t S) -> void {
    const auto A = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& { return H[i * S + j]; };
    for (std::ptrdiff_t m = 2; m < N; ++m) {
        double x = 0.0;
        std::ptrdiff_t piv = m;
        for (std::ptrdiff_t j = m; j <= N; ++j) {
            if (std::fabs(A(j, m - 1)) > std::fabs(x)) {
                x = A(j, m - 1);
                piv = j;
            }
        }
        if (piv != m) {  // interchange rows and columns to bring the pivot into place
            for (std::ptrdiff_t j = m - 1; j <= N; ++j) {
                std::swap(A(piv, j), A(m, j));
            }
            for (std::ptrdiff_t j = 1; j <= N; ++j) {
                std::swap(A(j, piv), A(j, m));
            }
        }
        if (x != 0.0) {
            for (std::ptrdiff_t i = m + 1; i <= N; ++i) {
                double y = A(i, m - 1);
                if (y != 0.0) {
                    y /= x;
                    A(i, m - 1) = y;
                    for (std::ptrdiff_t j = m; j <= N; ++j) {
                        A(i, j) -= y * A(m, j);
                    }
                    for (std::ptrdiff_t j = 1; j <= N; ++j) {
                        A(j, m) += y * A(j, i);
                    }
                }
            }
        }
    }
}

// Eigenvalues of a real SYMMETRIC n x n matrix (0-indexed, row-major copy `M`, taken by
// value) by the cyclic Jacobi rotation method, written into `eig`. The eigenvalues of a
// real symmetric matrix are all REAL, so no complex output is possible here. Each rotation
// annihilates one off-diagonal pair by a similarity transform that preserves the spectrum;
// off-diagonal mass decays quadratically. Returns std::nullopt on success, or
// MathError::not_implemented if it does not reach the tolerance within `max_iter` sweeps.
[[nodiscard]] auto jacobi_symmetric(std::vector<double> M, std::ptrdiff_t n,
                                    std::vector<double>& eig, double tol, std::size_t max_iter)
    -> std::optional<MathError> {
    const auto A = [&](std::ptrdiff_t i, std::ptrdiff_t j) -> double& { return M[i * n + j]; };
    double scale = 0.0;
    for (const double v : M) {
        scale = std::max(scale, std::fabs(v));
    }
    if (scale == 0.0) {
        scale = 1.0;
    }
    const double thresh = tol * scale;
    for (std::size_t sweep = 0; sweep < max_iter; ++sweep) {
        double offmax = 0.0;
        for (std::ptrdiff_t i = 0; i < n; ++i) {
            for (std::ptrdiff_t j = i + 1; j < n; ++j) {
                offmax = std::max(offmax, std::fabs(A(i, j)));
            }
        }
        if (offmax <= thresh) {
            for (std::ptrdiff_t i = 0; i < n; ++i) {
                eig[static_cast<std::size_t>(i)] = A(i, i);
            }
            return std::nullopt;
        }
        for (std::ptrdiff_t p = 0; p < n - 1; ++p) {
            for (std::ptrdiff_t q = p + 1; q < n; ++q) {
                const double apq = A(p, q);
                if (apq == 0.0) {
                    continue;
                }
                const double app = A(p, p);
                const double aqq = A(q, q);
                // Rotation angle that zeros the (p,q) entry: t = tan(phi) is the smaller
                // root of t^2 + 2*theta*t - 1 = 0 with theta = (aqq - app) / (2*apq).
                const double theta = (aqq - app) / (2.0 * apq);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                                 (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                // Similarity M <- J^T M J, with new column p = c*col_p - s*col_q.
                for (std::ptrdiff_t i = 0; i < n; ++i) {
                    if (i == p || i == q) {
                        continue;
                    }
                    const double mip = A(i, p);
                    const double miq = A(i, q);
                    A(i, p) = c * mip - s * miq;
                    A(p, i) = A(i, p);
                    A(i, q) = s * mip + c * miq;
                    A(q, i) = A(i, q);
                }
                A(p, p) = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                A(q, q) = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                A(p, q) = 0.0;
                A(q, p) = 0.0;
            }
        }
    }
    return MathError::not_implemented;  // did not converge within max_iter sweeps
}

}  // namespace

auto eigenvalues_qr(std::span<const double> a, std::size_t n, double tol, std::size_t max_iter)
    -> Result<std::vector<std::complex<double>>> {
    using cd = std::complex<double>;
    if (n == 0) {
        return std::vector<cd>{};
    }
    // Guard the 1-indexed padded-buffer arithmetic: n+1 must not wrap, and (n+1)^2 must
    // stay within std::ptrdiff_t so every index i*S+j is representable.
    const std::size_t smax = std::numeric_limits<std::size_t>::max();
    const auto pmax = static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max());
    if (n >= smax) {
        return make_error<std::vector<cd>>(MathError::overflow);
    }
    const std::size_t stride = n + 1;
    if (stride > pmax / stride) {
        return make_error<std::vector<cd>>(MathError::overflow);
    }
    if (a.size() != n * n) {  // n*n <= (n+1)^2 <= PTRDIFF_MAX, so this cannot wrap
        return make_error<std::vector<cd>>(MathError::domain_error);
    }

    if (!(tol >= 0.0) ||
        !std::ranges::all_of(a, [](double x) { return std::isfinite(x); })) {
        return make_error<std::vector<cd>>(MathError::domain_error);
    }
    if (n > kMaxNumeigenSize) {
        return make_error<std::vector<cd>>(MathError::not_implemented);
    }
    // Below epsilon nothing can be told from zero; beyond the cap nothing improves.
    const double threshold = std::max(tol, std::numeric_limits<double>::epsilon());
    const std::size_t sweeps = std::min(max_iter, kMaxNumeigenIterations);
    // Work near 1 and scale the eigenvalues back, so that entries near the ends of the range
    // of a double neither overflow nor vanish on the way.
    double largest = 0.0;
    for (const double x : a) {
        largest = std::max(largest, std::fabs(x));
    }
    int exponent = 0;
    static_cast<void>(std::frexp(largest, &exponent));
    std::vector<double> scaled(a.begin(), a.end());
    for (double& x : scaled) {
        x = std::ldexp(x, -exponent);
    }
    const auto finished = [exponent](std::vector<cd> values) -> Result<std::vector<cd>> {
        for (cd& z : values) {
            z = {std::ldexp(z.real(), exponent), std::ldexp(z.imag(), exponent)};
            if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) {
                return make_error<std::vector<cd>>(MathError::overflow);
            }
        }
        return values;
    };

    const auto N = static_cast<std::ptrdiff_t>(n);
    const auto S = static_cast<std::ptrdiff_t>(stride);

    // Structure-aware dispatch: pick the fastest algorithm that is correct for this shape.
    switch (classify(a, n)) {
        case MatrixKind::diagonal:
        case MatrixKind::triangular: {
            // Eigenvalues of a (block-free) triangular matrix are its diagonal entries,
            // all real. O(n).
            std::vector<cd> out;
            out.reserve(n);
            for (std::size_t i = 0; i < n; ++i) {
                out.emplace_back(scaled[i * n + i], 0.0);
            }
            return finished(std::move(out));
        }
        case MatrixKind::symmetric: {
            // Symmetric => all eigenvalues real; solve by cyclic Jacobi (accurate, real).
            std::vector<double> eig(n, 0.0);
            if (auto err = jacobi_symmetric(scaled, N, eig, threshold, sweeps); err) {
                return make_error<std::vector<cd>>(*err);
            }
            std::vector<cd> out;
            out.reserve(n);
            for (double e : eig) {
                out.emplace_back(e, 0.0);
            }
            return finished(std::move(out));
        }
        case MatrixKind::skew_symmetric:  // purely imaginary +/- pairs; the general path's
        case MatrixKind::general:         // 2x2 blocks already yield them correctly.
            break;
    }

    // General (and skew-symmetric) real matrix: reduce to Hessenberg form by elimination, which
    // is half the work of the orthogonal reduction, then the shared QR iteration without vectors.
    // Copy the row-major input into a 1-indexed padded working buffer (row/col 0 unused).
    std::vector<double> H(stride * stride, 0.0);
    for (std::ptrdiff_t i = 1; i <= N; ++i) {
        for (std::ptrdiff_t j = 1; j <= N; ++j) {
            H[i * S + j] = scaled[static_cast<std::size_t>((i - 1) * N + (j - 1))];
        }
    }

    elmhes(H, N, S);
    // Below the subdiagonal elmhes leaves its multipliers, which are not part of the matrix.
    std::vector<double> hessenberg(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t first = i == 0 ? 0 : i - 1;
        const auto row = std::span<const double>{H}.subspan((i + 1) * stride + 1 + first, n - first);
        std::ranges::copy(row, std::span{hessenberg}.subspan(i * n + first, n - first).begin());
    }
    std::vector<double> none;
    auto values = detail::hessenberg_qr(hessenberg, none, n, threshold, sweeps);
    if (!values) {
        return values;
    }
    return finished(std::move(*values));
}

auto companion_eigenvalues(const RationalPoly& p, double tol, std::size_t max_iter)
    -> Result<std::vector<std::complex<double>>> {
    using cd = std::complex<double>;
    if (p.is_zero()) {
        return make_error<std::vector<cd>>(MathError::domain_error);
    }
    const std::int64_t deg = p.degree();
    if (deg == 0) {
        return std::vector<cd>{};  // a non-zero constant polynomial has no roots
    }
    const auto d = static_cast<std::size_t>(deg);
    if (d > kMaxNumeigenSize) {  // before the d x d matrix is built
        return make_error<std::vector<cd>>(MathError::not_implemented);
    }

    // Monic normalization: divide through by the (non-zero) leading coefficient.
    const Rational lc = p.leading_coefficient();
    const double lead =
        static_cast<double>(lc.numerator()) / static_cast<double>(lc.denominator());
    if (lead == 0.0) {  // unreachable for a trimmed non-zero polynomial; stay honest
        return make_error<std::vector<cd>>(MathError::domain_error);
    }

    // Companion matrix of x^d + c_{d-1} x^{d-1} + ... + c_0, with c_i = coeff(i)/lead:
    // ones on the subdiagonal and the negated coefficients in the last column. Its
    // characteristic polynomial is exactly the monic-normalized p.
    std::vector<double> comp(d * d, 0.0);
    for (std::size_t i = 0; i < d; ++i) {
        const Rational ci = p.coefficient(i);
        const double cid =
            (static_cast<double>(ci.numerator()) / static_cast<double>(ci.denominator())) / lead;
        comp[i * d + (d - 1)] = -cid;
    }
    for (std::size_t i = 1; i < d; ++i) {
        comp[i * d + (i - 1)] = 1.0;
    }

    return eigenvalues_qr(comp, d, tol, max_iter);
}

}  // namespace nimblecas
