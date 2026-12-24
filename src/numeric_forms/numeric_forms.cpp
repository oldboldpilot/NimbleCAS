// The implementation of nimblecas.numeric_forms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numeric_forms;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.matrix_functions;
import nimblecas.eigensolve;

namespace nimblecas {
namespace {

using C = std::complex<double>;

constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto usable(const ZMatrix& a) -> bool {
    return a.rows > 0 && a.cols > 0 && a.rows <= kMaxDenseDimension &&
           a.cols <= kMaxDenseDimension && a.data.size() == a.rows * a.cols && a.is_finite();
}

[[nodiscard]] auto square(const ZMatrix& a) -> bool { return usable(a) && a.rows == a.cols; }

[[nodiscard]] auto columns(const ZMatrix& a, std::size_t first, std::size_t count) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(a.rows, count);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < count; ++j) {
            out(i, j) = a(i, first + j);
        }
    }
    return out;
}

[[nodiscard]] auto rows_of(const ZMatrix& a, std::size_t first, std::size_t count) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(count, a.cols);
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out(i, j) = a(first + i, j);
        }
    }
    return out;
}

[[nodiscard]] auto column_norm(const ZMatrix& a, std::size_t j) -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.rows; ++i) {
        sum = std::hypot(sum, std::abs(a(i, j)));
    }
    return sum;
}

// A power of two that takes the largest entry near 1; 1 for the zero matrix.
[[nodiscard]] auto unit_scale(const ZMatrix& a) -> double {
    double largest = 0.0;
    for (const C z : a.data) {
        largest = std::max({largest, std::abs(z.real()), std::abs(z.imag())});
    }
    return largest > 0.0 ? std::exp2(std::clamp(-std::round(std::log2(largest)), -1000.0, 1000.0)) : 1.0;
}

[[nodiscard]] auto diagonal(const std::vector<double>& d) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(d.size(), d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        out(i, i) = d.at(i);
    }
    return out;
}

// --- Householder reflections ------------------------------------------------------

// H = I - 2 w w^H / (w^H w) on the rows from `first`, mapping column `x` to a multiple of its
// first entry. An empty w is the identity.
struct Reflector {
    std::size_t first{};
    std::vector<C> w;

    [[nodiscard]] static auto to_first(std::size_t first, std::vector<C> x) -> Reflector {
        double scale = 0.0;
        for (const C z : x) {
            scale = std::max(scale, std::abs(z));
        }
        double tail = 0.0;
        for (const C z : std::span(x).subspan(1)) {
            tail = std::max(tail, std::abs(z));
        }
        if (tail == 0.0) {
            return {};
        }
        double norm = 0.0;
        for (C& z : x) {
            z /= scale;
            norm += std::norm(z);
        }
        norm = std::sqrt(norm);
        const C lead = x.front();
        const C phase = lead == C{} ? C{1.0} : lead / std::abs(lead);
        x.front() += phase * norm;
        return {.first = first, .w = std::move(x)};
    }

    [[nodiscard]] auto weight() const -> double {
        double s = 0.0;
        for (const C z : w) {
            s += std::norm(z);
        }
        return 2.0 / s;
    }

    // m := H m
    auto left(ZMatrix& m) const -> void {
        if (w.empty()) {
            return;
        }
        const double beta = weight();
        for (std::size_t j = 0; j < m.cols; ++j) {
            C s{};
            for (std::size_t i = 0; i < w.size(); ++i) {
                s += std::conj(w.at(i)) * m(first + i, j);
            }
            s *= beta;
            for (std::size_t i = 0; i < w.size(); ++i) {
                m(first + i, j) -= s * w.at(i);
            }
        }
    }

    // m := m H
    auto right(ZMatrix& m) const -> void {
        if (w.empty()) {
            return;
        }
        const double beta = weight();
        for (std::size_t i = 0; i < m.rows; ++i) {
            C s{};
            for (std::size_t j = 0; j < w.size(); ++j) {
                s += m(i, first + j) * w.at(j);
            }
            s *= beta;
            for (std::size_t j = 0; j < w.size(); ++j) {
                m(i, first + j) -= s * std::conj(w.at(j));
            }
        }
    }
};

[[nodiscard]] auto qr_of(const ZMatrix& a) -> DenseQr {
    DenseQr out{.q = ZMatrix::identity(a.rows), .r = a};
    for (std::size_t k = 0; k < std::min(a.rows, a.cols); ++k) {
        std::vector<C> x;
        for (std::size_t i = k; i < a.rows; ++i) {
            x.push_back(out.r(i, k));
        }
        const Reflector h = Reflector::to_first(k, std::move(x));
        h.left(out.r);
        h.right(out.q);
        for (std::size_t i = k + 1; i < a.rows; ++i) {
            out.r(i, k) = 0.0;
        }
    }
    return out;
}

// Orthonormal columns spanning, column by column, what those of a do: the Householder q with the
// phases of r's diagonal moved into it. Zero columns still get unit vectors.
[[nodiscard]] auto orthonormalize(const ZMatrix& a) -> ZMatrix {
    const DenseQr f = qr_of(a);
    ZMatrix out = columns(f.q, 0, a.cols);
    for (std::size_t j = 0; j < a.cols; ++j) {
        const C d = f.r(j, j);
        const C phase = d == C{} ? C{1.0} : d / std::abs(d);
        for (std::size_t i = 0; i < a.rows; ++i) {
            out(i, j) *= phase;
        }
    }
    return out;
}

// --- One-sided Jacobi ---------------------------------------------------------------

// The library's one Jacobi kernel, with the columns of u completed to an orthonormal set.
[[nodiscard]] auto tall_svd(const ZMatrix& a) -> Result<ComplexSvd> {
    const std::size_t n = a.cols;
    const double floor = kEps * a.frobenius();
    DenseMatrix dense(a.rows, n);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            dense(i, j) = a(i, j);
        }
    }
    return jacobi_svd(dense).and_then([&](const auto& f) -> Result<ComplexSvd> {
        ZMatrix u = ZMatrix::zero(a.rows, n);
        ZMatrix vs = ZMatrix::zero(n, n);
        std::vector<double> values = f.values;
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                vs(i, j) = f.v(i, j);
            }
            // Columns at rounding level carry no direction; the completion supplies one.
            if (values.at(j) > floor) {
                for (std::size_t i = 0; i < a.rows; ++i) {
                    u(i, j) = f.u(i, j);
                }
            }
        }
        std::size_t rank = 0;
        while (rank < n && values.at(rank) > floor) {
            ++rank;
        }
        if (rank < n) {
            // Complete u's columns: the trailing columns of the QR factor of the leading ones.
            const ZMatrix basis = rank == 0 ? ZMatrix::identity(a.rows) : qr_of(columns(u, 0, rank)).q;
            for (std::size_t j = rank; j < n; ++j) {
                for (std::size_t i = 0; i < a.rows; ++i) {
                    u(i, j) = basis(i, j);
                }
            }
        }
        return ComplexSvd{.u = std::move(u), .values = std::move(values), .v = std::move(vs)};
    });
}

[[nodiscard]] auto hermitian(const ZMatrix& a) -> bool {
    return a.minus(a.adjoint()).frobenius() <=
           64.0 * kEps * static_cast<double>(a.rows) * a.frobenius();
}

[[nodiscard]] auto real_matrix(const ZMatrix& a) -> bool {
    return std::ranges::all_of(a.data, [](C z) { return z.imag() == 0.0; });
}

}  // namespace

auto unitarity_defect(const ZMatrix& q) -> Result<double> {
    if (!usable(q)) {
        return make_error<double>(MathError::domain_error);
    }
    const double d = q.adjoint().times(q).minus(ZMatrix::identity(q.cols)).frobenius();
    if (!std::isfinite(d)) {
        return make_error<double>(MathError::overflow);
    }
    return d;
}

auto householder_qr(const ZMatrix& a) -> Result<DenseQr> {
    if (!usable(a)) {
        return make_error<DenseQr>(MathError::domain_error);
    }
    DenseQr f = qr_of(a);
    if (!f.q.is_finite() || !f.r.is_finite()) {
        return make_error<DenseQr>(MathError::overflow);
    }
    return f;
}

auto complex_svd(const ZMatrix& a) -> Result<ComplexSvd> {
    if (!usable(a)) {
        return make_error<ComplexSvd>(MathError::domain_error);
    }
    double scale = 0.0;
    for (const C z : a.data) {
        scale = std::max(scale, std::abs(z));
    }
    if (!std::isfinite(scale)) {
        return make_error<ComplexSvd>(MathError::overflow);
    }
    // Scaled to unit size, so that no norm below overflows or vanishes.
    ZMatrix unit = a;
    if (scale > 0.0) {
        for (C& z : unit.data) {
            z /= scale;
        }
    }
    return (a.rows >= a.cols ? tall_svd(unit) : tall_svd(unit.adjoint())).and_then([&](auto f) -> Result<ComplexSvd> {
        if (a.rows < a.cols) {
            std::swap(f.u, f.v);
        }
        for (double& s : f.values) {
            s *= scale;
            if (!std::isfinite(s)) {
                return make_error<ComplexSvd>(MathError::overflow);
            }
        }
        return f;
    });
}

auto complex_polar(const ZMatrix& a) -> Result<ComplexPolar> {
    if (!square(a)) {
        return make_error<ComplexPolar>(MathError::domain_error);
    }
    return complex_svd(a).and_then([&](const auto& f) -> Result<ComplexPolar> {
        ComplexPolar out{.unitary = f.u.times(f.v.adjoint()),
                         .positive = f.v.times(diagonal(f.values)).times(f.v.adjoint())};
        if (!out.positive.is_finite()) {
            return make_error<ComplexPolar>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto bidiagonal_form(const ZMatrix& a) -> Result<Bidiagonal> {
    if (!usable(a)) {
        return make_error<Bidiagonal>(MathError::domain_error);
    }
    const std::size_t m = a.rows;
    const std::size_t n = a.cols;
    const double unit = unit_scale(a);
    Bidiagonal out{.u = ZMatrix::identity(m), .b = a.scaled(unit), .v = ZMatrix::identity(n)};
    for (std::size_t k = 0; k < std::min(m, n); ++k) {
        std::vector<C> x;
        for (std::size_t i = k; i < m; ++i) {
            x.push_back(out.b(i, k));
        }
        const Reflector h = Reflector::to_first(k, std::move(x));
        h.left(out.b);
        h.right(out.u);
        for (std::size_t i = k + 1; i < m; ++i) {
            out.b(i, k) = 0.0;
        }
        if (k + 1 < n) {
            // The reflector for the conjugated row acts from the right.
            std::vector<C> y;
            for (std::size_t j = k + 1; j < n; ++j) {
                y.push_back(std::conj(out.b(k, j)));
            }
            const Reflector g = Reflector::to_first(k + 1, std::move(y));
            g.right(out.b);
            g.right(out.v);
            for (std::size_t j = k + 2; j < n; ++j) {
                out.b(k, j) = 0.0;
            }
        }
    }
    // Unitary diagonal scalings make the entries real and nonnegative: row k, then column k+1.
    for (std::size_t k = 0; k < std::min(m, n); ++k) {
        const C d = out.b(k, k);
        if (d != C{}) {
            const C phase = d / std::abs(d);
            for (std::size_t j = 0; j < n; ++j) {
                out.b(k, j) *= std::conj(phase);
            }
            for (std::size_t i = 0; i < m; ++i) {
                out.u(i, k) *= phase;
            }
            out.b(k, k) = std::abs(d);
        }
        if (k + 1 < n && out.b(k, k + 1) != C{}) {
            const C e = out.b(k, k + 1);
            const C phase = std::conj(e) / std::abs(e);
            for (std::size_t i = 0; i < m; ++i) {
                out.b(i, k + 1) *= phase;
            }
            for (std::size_t i = 0; i < n; ++i) {
                out.v(i, k + 1) *= phase;
            }
            out.b(k, k + 1) = std::abs(e);
        }
    }
    out.b = out.b.scaled(1.0 / unit);
    if (!out.u.is_finite() || !out.b.is_finite() || !out.v.is_finite()) {
        return make_error<Bidiagonal>(MathError::overflow);
    }
    return out;
}

auto tridiagonal_form(const ZMatrix& a) -> Result<Tridiagonal> {
    if (!square(a) || !hermitian(a)) {
        return make_error<Tridiagonal>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    Tridiagonal out{.q = ZMatrix::identity(n), .t = a.plus(a.adjoint()).scaled(0.5)};
    for (std::size_t k = 0; k + 2 < n; ++k) {
        std::vector<C> x;
        for (std::size_t i = k + 1; i < n; ++i) {
            x.push_back(out.t(i, k));
        }
        const Reflector h = Reflector::to_first(k + 1, std::move(x));
        h.left(out.t);
        h.right(out.t);
        h.right(out.q);
        for (std::size_t i = k + 2; i < n; ++i) {
            out.t(i, k) = 0.0;
            out.t(k, i) = 0.0;
        }
    }
    // A diagonal unitary scaling makes the off-diagonal real and nonnegative.
    for (std::size_t k = 0; k + 1 < n; ++k) {
        const C e = out.t(k + 1, k);
        if (e != C{}) {
            const C phase = e / std::abs(e);
            for (std::size_t j = 0; j < n; ++j) {
                out.t(k + 1, j) *= std::conj(phase);
            }
            for (std::size_t i = 0; i < n; ++i) {
                out.t(i, k + 1) *= phase;
                out.q(i, k + 1) *= phase;
            }
        }
        out.t(k + 1, k) = std::abs(e);
        out.t(k, k + 1) = std::abs(e);
    }
    for (std::size_t k = 0; k < n; ++k) {
        out.t(k, k) = out.t(k, k).real();
    }
    if (!out.q.is_finite() || !out.t.is_finite()) {
        return make_error<Tridiagonal>(MathError::overflow);
    }
    return out;
}

auto generalized_schur(const ZMatrix& given_a, const ZMatrix& given_b) -> Result<GeneralizedSchur> {
    using Out = GeneralizedSchur;
    if (!square(given_a) || !square(given_b) || given_a.rows != given_b.rows) {
        return make_error<Out>(MathError::domain_error);
    }
    const double unit_a = unit_scale(given_a);
    const double unit_b = unit_scale(given_b);
    const ZMatrix a = given_a.scaled(unit_a);
    const ZMatrix b = given_b.scaled(unit_b);
    const std::size_t n = a.rows;
    const double na = a.frobenius();
    const double nb = b.frobenius();
    if (!std::isfinite(na) || !std::isfinite(nb)) {
        return make_error<Out>(MathError::overflow);
    }
    const double balance = nb > 0.0 && na > 0.0 ? na / nb : 1.0;
    // The shift whose A - sigma B is farthest from singular.
    C sigma{};
    double best = 0.0;
    return try_for_each(std::array{C{0.0}, C{0.6, 0.8}, C{-1.1, 0.3}, C{0.2, -1.7}, C{2.3, 0.9},
                         C{-0.4, -0.5}, C{0.05, 0.02}, C{13.0, 7.0}}, [&](const C unit) -> Result<void> {
        const C candidate = unit * balance;
        return complex_svd(a.minus(b.scaled(candidate))).transform([&](const auto& s) {
            const double ratio = s.values.front() > 0.0 ? s.values.back() / s.values.front() : 0.0;
            if (ratio > best) {
                best = ratio;
                sigma = candidate;
            }
        });
    }).and_then([&]() -> Result<Out> {
        if (best <= 16.0 * static_cast<double>(n) * kEps) {
            return make_error<Out>(MathError::domain_error);
        }
        const ZMatrix shifted = a.minus(b.scaled(sigma));
        return dense_solve(shifted, b).and_then([&](const auto& m) { return complex_schur(m); }).and_then([&](const auto& schur) -> Result<Out> {
            Out out{.q = orthonormalize(shifted.times(schur.q)), .z = schur.q, .s = {}, .t = {}};
            out.s = out.q.adjoint().times(a).times(out.z);
            out.t = out.q.adjoint().times(b).times(out.z);
            double below = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    below = std::max({below, na > 0.0 ? std::abs(out.s(i, j)) / na : 0.0,
                                      nb > 0.0 ? std::abs(out.t(i, j)) / nb : 0.0});
                    out.s(i, j) = 0.0;
                    out.t(i, j) = 0.0;
                }
            }
            if (!(below <= 1e-9)) {
                return make_error<Out>(MathError::not_converged);
            }
            out.s = out.s.scaled(1.0 / unit_a);
            out.t = out.t.scaled(1.0 / unit_b);
            if (!out.s.is_finite() || !out.t.is_finite()) {
                return make_error<Out>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

auto cs_decomposition(const ZMatrix& q, std::size_t m1) -> Result<ThinCs> {
    using Out = ThinCs;
    if (!usable(q) || m1 > q.rows ||
        q.adjoint().times(q).minus(ZMatrix::identity(q.cols)).frobenius() > 1e-8) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = q.cols;
    const std::size_t m2 = q.rows - m1;
    if (m1 < n || m2 < n) {
        return make_error<Out>(MathError::not_implemented);
    }
    const ZMatrix top = rows_of(q, 0, m1);
    const ZMatrix bottom = rows_of(q, m1, m2);
    return complex_svd(top).and_then([&](const auto& first) -> Result<Out> {
        ZMatrix v = first.v;
        ZMatrix u1 = first.u;
        ZMatrix image = bottom.times(v);
        // The columns with cosines near 1 have sines too small to divide by: there the SVD of the
        // bottom block picks the basis, and the cosines, being large, are safe to divide by instead.
        std::size_t large = 0;
        while (large < n && first.values.at(large) > std::numbers::sqrt2 / 2.0) {
            ++large;
        }
        return (large > 0 ? complex_svd(columns(image, 0, large)).transform([&](const auto& second) {
                // Ascending sines, so that the cosines stay descending.
                ZMatrix rotate = ZMatrix::zero(large, large);
                for (std::size_t i = 0; i < large; ++i) {
                    for (std::size_t j = 0; j < large; ++j) {
                        rotate(i, j) = second.v(i, large - 1 - j);
                    }
                }
                const ZMatrix head = columns(v, 0, large).times(rotate);
                const ZMatrix lifted = orthonormalize(top.times(head));
                const ZMatrix low = bottom.times(head);
                for (std::size_t j = 0; j < large; ++j) {
                    for (std::size_t i = 0; i < n; ++i) {
                        v(i, j) = head(i, j);
                    }
                    for (std::size_t i = 0; i < m1; ++i) {
                        u1(i, j) = lifted(i, j);
                    }
                    for (std::size_t i = 0; i < m2; ++i) {
                        image(i, j) = low(i, j);
                    }
                }
            }) : Result<void>{}).and_then([&]() -> Result<Out> {
            // Orthonormalize the sine side from the longest column to the shortest.
            ZMatrix reversed = ZMatrix::zero(m2, n);
            for (std::size_t i = 0; i < m2; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    reversed(i, j) = image(i, n - 1 - j);
                }
            }
            const ZMatrix basis = orthonormalize(reversed);
            Out out{.u1 = std::move(u1), .u2 = ZMatrix::zero(m2, n), .v = std::move(v), .c = {}, .s = {}};
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t i = 0; i < m2; ++i) {
                    out.u2(i, j) = basis(i, n - 1 - j);
                }
            }
            for (std::size_t j = 0; j < n; ++j) {
                // Both sides from their own block, then normalized together.
                const double c = column_norm(top.times(columns(out.v, j, 1)), 0);
                const double s = column_norm(image, j);
                const double h = std::hypot(c, s);
                // Equal cosines can come out an ulp out of order.
                const bool later = !out.c.empty();
                out.c.push_back(later ? std::min(c / h, out.c.back()) : c / h);
                out.s.push_back(later ? std::max(s / h, out.s.back()) : s / h);
            }
            return std::move(out);
        });
    });
}

auto unitary_cs_decomposition(const ZMatrix& q) -> Result<UnitaryCs> {
    using Out = UnitaryCs;
    if (!square(q) || q.rows % 2 != 0) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = q.rows / 2;
    return cs_decomposition(columns(q, 0, n), n).and_then([&](auto thin) -> Result<Out> {
        const ZMatrix right = columns(q, n, n);
        // S u1^H Q12 = -S^2 v2^H and C u2^H Q22 = C^2 v2^H.
        const ZMatrix v2h =
            diagonal(thin.c)
                .times(thin.u2.adjoint().times(rows_of(right, n, n)))
                .minus(diagonal(thin.s).times(thin.u1.adjoint().times(rows_of(right, 0, n))));
        return Out{.u1 = std::move(thin.u1),
                   .u2 = std::move(thin.u2),
                   .v1 = std::move(thin.v),
                   .v2 = v2h.adjoint(),
                   .c = std::move(thin.c),
                   .s = std::move(thin.s)};
    });
}

auto generalized_svd(const ZMatrix& a, const ZMatrix& b) -> Result<GeneralizedSvd> {
    using Out = GeneralizedSvd;
    if (!usable(a) || !usable(b) || a.cols != b.cols || a.rows + b.rows > kMaxDenseDimension) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = a.cols;
    if (a.rows < n || b.rows < n) {
        return make_error<Out>(MathError::not_implemented);
    }
    // Each at its own size: in the stacked matrix the smaller one would lose its digits.
    const double unit_a = unit_scale(a);
    const double unit_b = unit_scale(b);
    ZMatrix stacked = ZMatrix::zero(a.rows + b.rows, n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < a.rows; ++i) {
            stacked(i, j) = unit_a * a(i, j);
        }
        for (std::size_t i = 0; i < b.rows; ++i) {
            stacked(a.rows + i, j) = unit_b * b(i, j);
        }
    }
    return complex_svd(stacked).and_then([&](const auto& svd) -> Result<Out> {
        if (!(svd.values.back() >
              16.0 * static_cast<double>(stacked.rows) * kEps * svd.values.front())) {
            return make_error<Out>(MathError::domain_error);
        }
        return cs_decomposition(svd.u, a.rows).and_then([&](auto cs) -> Result<Out> {
            ZMatrix x = cs.v.adjoint().times(diagonal(svd.values)).times(svd.v.adjoint());
            for (std::size_t i = 0; i < n; ++i) {
                const double c = cs.c.at(i) / unit_a;
                const double s = cs.s.at(i) / unit_b;
                const double size = std::hypot(c, s);
                const double before = i == 0 ? 1.0 : cs.c.at(i - 1);
                cs.c.at(i) = std::min(c / size, before);  // rounding must not break the order
                cs.s.at(i) = s / size;
                for (std::size_t j = 0; j < n; ++j) {
                    x(i, j) *= size;
                }
            }
            if (!x.is_finite()) {
                return make_error<Out>(MathError::overflow);
            }
            return Out{.u = std::move(cs.u1),
                       .v = std::move(cs.u2),
                       .x = std::move(x),
                       .c = std::move(cs.c),
                       .s = std::move(cs.s)};
        });
    });
}

auto takagi_factorization(const ZMatrix& a) -> Result<Takagi> {
    if (!square(a) || 2 * a.rows > kMaxDenseDimension ||
        a.minus(a.transposed()).frobenius() >
            64.0 * kEps * static_cast<double>(a.rows) * a.frobenius()) {
        return make_error<Takagi>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    // A conj(u) = s u is the symmetric eigenproblem [[X, Y], [Y, -X]] (x, y) = s (x, y).
    ZMatrix m = ZMatrix::zero(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const C z = 0.5 * (a(i, j) + a(j, i));
            m(i, j) = z.real();
            m(i, n + j) = z.imag();
            m(n + i, j) = z.imag();
            m(n + i, n + j) = -z.real();
        }
    }
    return hermitian_eigen(m).and_then([&](const auto& eig) -> Result<Takagi> {
        Takagi out{.u = ZMatrix::zero(n, n), .values = {}};
        std::size_t found = 0;
        for (std::size_t k = 2 * n; k-- > 0 && found < n;) {
            std::vector<C> u(n);
            for (std::size_t i = 0; i < n; ++i) {
                u.at(i) = {eig.vectors(i, k).real(), eig.vectors(n + i, k).real()};
            }
            // Where s = 0, x + iy and its multiple by i are both there: keep complex-independent ones.
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t j = 0; j < found; ++j) {
                    C dot{};
                    for (std::size_t i = 0; i < n; ++i) {
                        dot += std::conj(out.u(i, j)) * u.at(i);
                    }
                    for (std::size_t i = 0; i < n; ++i) {
                        u.at(i) -= dot * out.u(i, j);
                    }
                }
            }
            double norm = 0.0;
            for (const C z : u) {
                norm = std::hypot(norm, std::abs(z));
            }
            if (norm < 0.5) {
                continue;
            }
            for (std::size_t i = 0; i < n; ++i) {
                out.u(i, found) = u.at(i) / norm;
            }
            out.values.push_back(std::max(0.0, eig.values.at(k)));
            ++found;
        }
        const double residual =
            out.u.times(diagonal(out.values)).times(out.u.transposed()).minus(a).frobenius();
        if (found < n || !(residual <= 1e-9 * a.frobenius())) {
            return make_error<Takagi>(MathError::not_converged);
        }
        return std::move(out);
    });
}

auto real_skew_schur(const ZMatrix& a) -> Result<SkewSchur> {
    if (!square(a) || !real_matrix(a) ||
        a.plus(a.transposed()).frobenius() >
            64.0 * kEps * static_cast<double>(a.rows) * a.frobenius()) {
        return make_error<SkewSchur>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    const ZMatrix skew = a.minus(a.transposed()).scaled(0.5);
    // i A is Hermitian with eigenvalues +-f; w = x + i y for +f gives A y = -f x, A x = f y.
    return hermitian_eigen(skew.scaled({0.0, 1.0})).and_then([&](const auto& eig) -> Result<SkewSchur> {
        const double floor = 32.0 * static_cast<double>(n) * kEps * skew.frobenius();
        SkewSchur out{.q = ZMatrix::zero(n, n), .t = ZMatrix::zero(n, n), .frequencies = {}};
        std::size_t at = 0;
        for (std::size_t k = n; k-- > 0 && at + 1 < n;) {
            const double f = eig.values.at(k);
            if (!(f > floor)) {
                break;
            }
            for (std::size_t i = 0; i < n; ++i) {
                out.q(i, at) = std::numbers::sqrt2 * eig.vectors(i, k).imag();
                out.q(i, at + 1) = std::numbers::sqrt2 * eig.vectors(i, k).real();
            }
            out.t(at, at + 1) = f;
            out.t(at + 1, at) = -f;
            out.frequencies.push_back(f);
            at += 2;
        }
        if (at > 0) {
            // Rounding in nearly equal frequencies is removed; the order of the columns is kept.
            const ZMatrix basis = at == n ? orthonormalize(out.q) : qr_of(columns(out.q, 0, at)).q;
            ZMatrix q = orthonormalize(columns(out.q, 0, at));
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t i = 0; i < n; ++i) {
                    out.q(i, j) = j < at ? q(i, j) : basis(i, j);
                }
            }
        } else {
            out.q = ZMatrix::identity(n);
        }
        for (C& z : out.q.data) {
            z = z.real();
        }
        const double residual = out.q.times(out.t).times(out.q.transposed()).minus(skew).frobenius();
        if (!(residual <= 1e-9 * skew.frobenius())) {
            return make_error<SkewSchur>(MathError::not_converged);
        }
        return std::move(out);
    });
}

auto williamson_form(const ZMatrix& a) -> Result<Williamson> {
    if (!square(a) || a.rows % 2 != 0 || !real_matrix(a) || !hermitian(a)) {
        return make_error<Williamson>(MathError::domain_error);
    }
    const std::size_t size = a.rows;
    const std::size_t n = size / 2;
    return hermitian_eigen(a).and_then([&](const auto& eig) -> Result<Williamson> {
        if (!(eig.values.front() > 1e-12 * eig.values.back())) {
            return make_error<Williamson>(MathError::domain_error);
        }
        std::vector<double> root;
        std::vector<double> inverse_root;
        for (const double v : eig.values) {
            root.push_back(std::sqrt(v));
            inverse_root.push_back(1.0 / std::sqrt(v));
        }
        const auto with = [&](const std::vector<double>& d) {
            ZMatrix m = eig.vectors.times(diagonal(d)).times(eig.vectors.adjoint());
            for (C& z : m.data) {
                z = z.real();
            }
            return m;
        };
        const ZMatrix half = with(root);
        ZMatrix j = ZMatrix::zero(size, size);
        for (std::size_t i = 0; i < n; ++i) {
            j(i, n + i) = 1.0;
            j(n + i, i) = -1.0;
        }
        ZMatrix k = half.times(j).times(half);
        k = k.minus(k.transposed()).scaled(0.5);
        return real_skew_schur(k).and_then([&](const auto& skew) -> Result<Williamson> {
            if (skew.frequencies.size() != n) {
                return make_error<Williamson>(MathError::not_converged);
            }
            // Columns ordered (first vectors, second vectors), frequencies ascending.
            ZMatrix o = ZMatrix::zero(size, size);
            Williamson out{.symplectic = {}, .nu = {}};
            for (std::size_t p = 0; p < n; ++p) {
                const std::size_t from = n - 1 - p;
                out.nu.push_back(skew.frequencies.at(from));
                const double scale = std::sqrt(skew.frequencies.at(from));
                for (std::size_t i = 0; i < size; ++i) {
                    o(i, p) = skew.q(i, 2 * from) * scale;
                    o(i, n + p) = skew.q(i, 2 * from + 1) * scale;
                }
            }
            out.symplectic = with(inverse_root).times(o);
            if (!out.symplectic.is_finite()) {
                return make_error<Williamson>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

}  // namespace nimblecas
