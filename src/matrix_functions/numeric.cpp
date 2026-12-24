// The double-precision layer of nimblecas.matrix_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.eigensolve;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using Complex64 = std::complex<double>;

constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto finite_or_overflow(ZMatrix m) -> Result<ZMatrix> {
    if (!m.is_finite()) {
        return make_error<ZMatrix>(MathError::overflow);
    }
    return m;
}

[[nodiscard]] auto square_input(const ZMatrix& a) -> bool {
    return a.rows == a.cols && a.rows > 0 && a.rows <= kMaxDenseDimension &&
           a.data.size() == a.rows * a.cols && a.is_finite();
}

// A rotation G = [[c, s], [-conj(s), c]] with G (x, y)^T = (r, 0)^T.
struct Givens {
    double c{1.0};
    Complex64 s{};

    [[nodiscard]] static auto to_zero(Complex64 x, Complex64 y) -> Givens {
        const double ay = std::abs(y);
        if (ay == 0.0) {
            return {};
        }
        const double ax = std::abs(x);
        if (ax == 0.0) {
            return {.c = 0.0, .s = std::conj(y) / ay};
        }
        const double r = std::hypot(ax, ay);
        return {.c = ax / r, .s = (x / ax) * std::conj(y) / r};
    }

    // Rows i and k of m become G applied to them.
    auto from_left(ZMatrix& m, std::size_t i, std::size_t k) const -> void {
        for (std::size_t j = 0; j < m.cols; ++j) {
            const Complex64 a = m(i, j);
            const Complex64 b = m(k, j);
            m(i, j) = c * a + s * b;
            m(k, j) = -std::conj(s) * a + c * b;
        }
    }

    // Columns i and k of m become themselves times G^H.
    auto from_right(ZMatrix& m, std::size_t i, std::size_t k) const -> void {
        for (std::size_t r = 0; r < m.rows; ++r) {
            const Complex64 a = m(r, i);
            const Complex64 b = m(r, k);
            m(r, i) = c * a + std::conj(s) * b;
            m(r, k) = -s * a + c * b;
        }
    }
};

auto to_hessenberg(ZMatrix& h, ZMatrix& q) -> void {
    const std::size_t n = h.rows;
    for (std::size_t k = 0; k + 2 < n; ++k) {
        for (std::size_t i = n - 1; i > k + 1; --i) {
            const Givens g = Givens::to_zero(h(i - 1, k), h(i, k));
            g.from_left(h, i - 1, i);
            g.from_right(h, i - 1, i);
            g.from_right(q, i - 1, i);
            h(i, k) = 0.0;
        }
    }
}

// The smallest singular value of the upper triangular t - z I, from above, by inverse iteration.
[[nodiscard]] auto smallest_singular(const ZMatrix& t, Complex64 z, double floor) -> double {
    const std::size_t n = t.rows;
    const auto pivot = [&](std::size_t i) {
        const Complex64 d = t(i, i) - z;
        return std::abs(d) > floor * 1e-3 ? d : Complex64{std::max(floor * 1e-3, 1e-300)};
    };
    std::vector<Complex64> x(n, 1.0 / std::sqrt(static_cast<double>(n)));
    double estimate = std::numeric_limits<double>::infinity();
    for (int round = 0; round < 8; ++round) {
        // (t - z)^H y = x, then (t - z) w = y.
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < i; ++k) {
                x.at(i) -= std::conj(t(k, i)) * x.at(k);
            }
            x.at(i) /= std::conj(pivot(i));
        }
        for (std::size_t i = n; i-- > 0;) {
            for (std::size_t k = i + 1; k < n; ++k) {
                x.at(i) -= t(i, k) * x.at(k);
            }
            x.at(i) /= pivot(i);
        }
        double size = 0.0;
        for (const Complex64 v : x) {
            size = std::hypot(size, std::abs(v));
        }
        if (!std::isfinite(size)) {
            return 0.0;
        }
        estimate = std::min(estimate, std::sqrt(1.0 / size));
        for (Complex64& v : x) {
            v /= size;
        }
    }
    return estimate;
}

// Whether t is within rounding of a matrix with an eigenvalue on the set whose nearest point to z
// is nearest(z). An ill-conditioned eigenvalue can be computed far from the set it lies on, so
// besides the computed values and the means of defective clusters, the smallest singular value of
// t - p I is examined at the nearest point p to each of them.
[[nodiscard]] auto touches(const ZMatrix& t,
                           const std::function<Complex64(Complex64)>& nearest) -> bool {
    const auto distance = [&](Complex64 z) { return std::abs(z - nearest(z)); };
    const std::size_t n = t.rows;
    std::vector<Complex64> eig;
    for (std::size_t i = 0; i < n; ++i) {
        eig.push_back(t(i, i));
    }
    const double norm = t.norm1();
    const double floor = 4.0 * static_cast<double>(n) * kEps * norm;
    const double backward = 16.0 * static_cast<double>(n) * kEps * t.frobenius();
    for (const Complex64 lambda : eig) {
        if (distance(lambda) <= std::max(floor, 16.0 * kEps * std::abs(lambda)) ||
            smallest_singular(t, nearest(lambda), backward) <= backward) {
            return true;
        }
        std::vector<Complex64> near = eig;
        std::ranges::sort(near, {}, [&](Complex64 z) { return std::abs(z - lambda); });
        Complex64 sum = near.front();
        for (std::size_t k = 2; k <= n; ++k) {
            sum += near.at(k - 1);
            const Complex64 mean = sum / static_cast<double>(k);
            double spread = 0.0;
            for (const Complex64 z : std::span(near).first(k)) {
                spread = std::max(spread, std::abs(z - mean));
            }
            const double reach = 4.0 * norm * std::pow(kEps, 1.0 / static_cast<double>(k));
            if (spread <= reach && distance(mean) <= 1e-9 * norm) {
                return true;
            }
        }
    }
    return false;
}

// The point of the closed negative real axis nearest to z.
[[nodiscard]] auto nearest_on_cut(Complex64 z) -> Complex64 {
    return {std::min(z.real(), 0.0), 0.0};
}

// The principal square root of an upper triangular matrix with no eigenvalue on the cut.
[[nodiscard]] auto triangular_sqrt(const ZMatrix& t) -> ZMatrix {
    const std::size_t n = t.rows;
    ZMatrix r = ZMatrix::zero(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        r(j, j) = std::sqrt(t(j, j));
        for (std::size_t i = j; i-- > 0;) {
            Complex64 acc = t(i, j);
            for (std::size_t k = i + 1; k < j; ++k) {
                acc -= r(i, k) * r(k, j);
            }
            r(i, j) = acc / (r(i, i) + r(j, j));
        }
    }
    return r;
}

struct Node {
    double x;
    double w;
};

// Gauss-Legendre quadrature on [0, 1].
[[nodiscard]] auto gauss_legendre(int m) -> std::vector<Node> {
    std::vector<Node> out;
    for (int i = 1; i <= m; ++i) {
        double x = std::cos(std::numbers::pi * (i - 0.25) / (m + 0.5));
        double slope = 1.0;
        for (int step = 0; step < 60; ++step) {
            double previous = 1.0;
            double value = x;
            for (int k = 2; k <= m; ++k) {
                const double next = ((2 * k - 1) * x * value - (k - 1) * previous) / k;
                previous = value;
                value = next;
            }
            slope = m * (x * value - previous) / (x * x - 1.0);
            const double delta = value / slope;
            x -= delta;
            if (std::abs(delta) <= kEps) {
                break;
            }
        }
        out.push_back({.x = 0.5 * (x + 1.0), .w = 1.0 / ((1.0 - x * x) * slope * slope)});
    }
    return out;
}

[[nodiscard]] auto back_transform(const ComplexSchur& s, const ZMatrix& f) -> Result<ZMatrix> {
    return finite_or_overflow(s.q.times(f).times(s.q.adjoint()));
}

[[nodiscard]] auto schur_off_cut(const ZMatrix& a) -> Result<ComplexSchur> {
    return complex_schur(a).and_then([](ComplexSchur s) { return touches(s.t, nearest_on_cut) ? make_error<ComplexSchur>(MathError::domain_error) : Result<ComplexSchur>{std::move(s)}; });
}

[[nodiscard]] auto commutator(const ZMatrix& a, const ZMatrix& b) -> ZMatrix {
    return a.times(b).minus(b.times(a));
}

[[nodiscard]] auto block_of(const ZMatrix& m, std::size_t r, std::size_t c, std::size_t rows,
                            std::size_t cols) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out(i, j) = m(r + i, c + j);
        }
    }
    return out;
}

auto put_block(ZMatrix& m, std::size_t r, std::size_t c, const ZMatrix& b) -> void {
    for (std::size_t i = 0; i < b.rows; ++i) {
        for (std::size_t j = 0; j < b.cols; ++j) {
            m(r + i, c + j) = b(i, j);
        }
    }
}

}  // namespace

// --- ZMatrix -------------------------------------------------------------------

auto ZMatrix::zero(std::size_t rows, std::size_t cols) -> ZMatrix {
    return {.rows = rows, .cols = cols, .data = std::vector<Complex64>(rows * cols)};
}

auto ZMatrix::identity(std::size_t n) -> ZMatrix {
    ZMatrix m = zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m(i, i) = 1.0;
    }
    return m;
}

auto ZMatrix::from_real(std::size_t rows, std::size_t cols, std::span<const double> entries)
    -> Result<ZMatrix> {
    return from_complex(rows, cols, std::vector<Complex64>(entries.begin(), entries.end()));
}

auto ZMatrix::from_complex(std::size_t rows, std::size_t cols, std::vector<Complex64> entries)
    -> Result<ZMatrix> {
    if (rows > kMaxDenseDimension * 4 || cols > kMaxDenseDimension * 4 ||
        entries.size() != rows * cols) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    ZMatrix m{.rows = rows, .cols = cols, .data = std::move(entries)};
    if (!m.is_finite()) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    return m;
}

auto ZMatrix::times(const ZMatrix& o) const -> ZMatrix {
    ZMatrix out = zero(rows, o.cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t k = 0; k < cols; ++k) {
            const Complex64 x = data.at(i * cols + k);
            if (x == Complex64{}) {
                continue;
            }
            for (std::size_t j = 0; j < o.cols; ++j) {
                out(i, j) += x * o(k, j);
            }
        }
    }
    return out;
}

auto ZMatrix::plus(const ZMatrix& o) const -> ZMatrix {
    ZMatrix out = *this;
    std::ranges::transform(data, o.data, out.data.begin(), std::plus<>{});
    return out;
}

auto ZMatrix::minus(const ZMatrix& o) const -> ZMatrix {
    ZMatrix out = *this;
    std::ranges::transform(data, o.data, out.data.begin(), std::minus<>{});
    return out;
}

auto ZMatrix::scaled(Complex64 s) const -> ZMatrix {
    ZMatrix out = *this;
    for (Complex64& z : out.data) {
        z *= s;
    }
    return out;
}

auto ZMatrix::transposed() const -> ZMatrix {
    ZMatrix out = zero(cols, rows);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out(j, i) = data.at(i * cols + j);
        }
    }
    return out;
}

auto ZMatrix::conjugate() const -> ZMatrix {
    ZMatrix out = *this;
    for (Complex64& z : out.data) {
        z = std::conj(z);
    }
    return out;
}

auto ZMatrix::adjoint() const -> ZMatrix { return transposed().conjugate(); }

auto ZMatrix::norm1() const -> double {
    double best = 0.0;
    for (std::size_t j = 0; j < cols; ++j) {
        double sum = 0.0;
        for (std::size_t i = 0; i < rows; ++i) {
            sum += std::abs(data.at(i * cols + j));
        }
        best = std::isnan(sum) ? sum : std::max(best, sum);
    }
    return best;
}

auto ZMatrix::frobenius() const -> double {
    double scale = 0.0;
    for (const Complex64 z : data) {
        scale = std::max(scale, std::abs(z));
    }
    if (scale == 0.0 || !std::isfinite(scale)) {
        return scale;
    }
    double sum = 0.0;
    for (const Complex64 z : data) {
        sum += std::norm(z / scale);
    }
    return scale * std::sqrt(sum);
}

auto ZMatrix::is_finite() const -> bool {
    return std::ranges::all_of(data, [](Complex64 z) {
        return std::isfinite(z.real()) && std::isfinite(z.imag());
    });
}

auto ZMatrix::to_real(double tolerance) const -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    const double limit = tolerance * std::max(1.0, norm1());
    Out out;
    for (const Complex64 z : data) {
        if (!(std::abs(z.imag()) <= limit)) {
            return make_error<Out>(MathError::domain_error);
        }
        out.push_back(z.real());
    }
    return out;
}

auto dense_solve(const ZMatrix& a, const ZMatrix& b) -> Result<ZMatrix> {
    if (!square_input(a) || b.rows != a.rows || !b.is_finite()) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    ZMatrix m = a;
    ZMatrix x = b;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(m(i, k)) > std::abs(m(pivot, k))) {
                pivot = i;
            }
        }
        if (m(pivot, k) == Complex64{}) {
            return make_error<ZMatrix>(MathError::domain_error);
        }
        for (std::size_t j = 0; j < n; ++j) {
            std::swap(m(k, j), m(pivot, j));
        }
        for (std::size_t j = 0; j < x.cols; ++j) {
            std::swap(x(k, j), x(pivot, j));
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const Complex64 f = m(i, k) / m(k, k);
            for (std::size_t j = k; j < n; ++j) {
                m(i, j) -= f * m(k, j);
            }
            for (std::size_t j = 0; j < x.cols; ++j) {
                x(i, j) -= f * x(k, j);
            }
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = 0; j < x.cols; ++j) {
            Complex64 acc = x(i, j);
            for (std::size_t k = i + 1; k < n; ++k) {
                acc -= m(i, k) * x(k, j);
            }
            x(i, j) = acc / m(i, i);
        }
    }
    return finite_or_overflow(std::move(x));
}

// --- Schur and Hermitian eigen -------------------------------------------------------

auto complex_schur(const ZMatrix& a) -> Result<ComplexSchur> {
    if (!square_input(a)) {
        return make_error<ComplexSchur>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    ZMatrix h = a;
    ZMatrix q = ZMatrix::identity(n);
    to_hessenberg(h, q);
    const double tiny = kEps * h.frobenius();
    std::size_t end = n;  // the active block ends before `end`
    std::size_t stall = 0;
    std::size_t budget = 60 * n;
    while (end > 1) {
        std::size_t start = end - 1;
        while (start > 0) {
            const double local = std::abs(h(start, start)) + std::abs(h(start - 1, start - 1));
            if (std::abs(h(start, start - 1)) <= (local == 0.0 ? tiny : kEps * local)) {
                h(start, start - 1) = 0.0;
                break;
            }
            --start;
        }
        if (start == end - 1) {
            --end;
            stall = 0;
            continue;
        }
        if (budget-- == 0) {
            return make_error<ComplexSchur>(MathError::not_converged);
        }
        // Wilkinson's shift: the eigenvalue of the trailing 2x2 nearest its last entry.
        const Complex64 d = h(end - 1, end - 1);
        const Complex64 p = 0.5 * (h(end - 2, end - 2) - d);
        const Complex64 bc = h(end - 2, end - 1) * h(end - 1, end - 2);
        Complex64 root = std::sqrt(p * p + bc);
        if (std::real(std::conj(p) * root) < 0.0) {
            root = -root;
        }
        Complex64 shift = (p + root) == Complex64{} ? d : d - bc / (p + root);
        if (++stall % 12 == 0) {
            shift = d + Complex64{std::abs(h(end - 1, end - 2)), 0.3 * std::abs(h(end - 1, end - 2))};
        }
        Complex64 x = h(start, start) - shift;
        Complex64 y = h(start + 1, start);
        for (std::size_t k = start; k + 1 < end; ++k) {
            const Givens g = Givens::to_zero(x, y);
            g.from_left(h, k, k + 1);
            g.from_right(h, k, k + 1);
            g.from_right(q, k, k + 1);
            if (k > start) {
                h(k + 1, k - 1) = 0.0;
            }
            if (k + 2 < end) {
                x = h(k + 1, k);
                y = h(k + 2, k);
            }
        }
    }
    for (std::size_t i = 1; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            h(i, j) = 0.0;
        }
    }
    if (!h.is_finite() || !q.is_finite()) {
        return make_error<ComplexSchur>(MathError::overflow);
    }
    return ComplexSchur{.q = std::move(q), .t = std::move(h)};
}

auto reorder_schur(const ComplexSchur& s, const std::vector<bool>& select) -> Result<ComplexSchur> {
    const std::size_t n = s.t.rows;
    if (!square_input(s.t) || s.q.rows != n || s.q.cols != n || select.size() != n) {
        return make_error<ComplexSchur>(MathError::domain_error);
    }
    ComplexSchur out = s;
    std::vector<bool> flags = select;
    for (bool moved = true; moved;) {
        moved = false;
        for (std::size_t k = 0; k + 1 < n; ++k) {
            if (flags.at(k) || !flags.at(k + 1)) {
                continue;
            }
            const Complex64 upper = out.t(k, k);
            const Complex64 lower = out.t(k + 1, k + 1);
            // (t12, t22 - t11) is the eigenvector of the lower eigenvalue in the 2x2 block.
            const Givens g = Givens::to_zero(out.t(k, k + 1), lower - upper);
            if (out.t(k, k + 1) != Complex64{} || lower != upper) {
                g.from_left(out.t, k, k + 1);
                g.from_right(out.t, k, k + 1);
                g.from_right(out.q, k, k + 1);
                out.t(k + 1, k) = 0.0;
                out.t(k, k) = lower;
                out.t(k + 1, k + 1) = upper;
            }
            flags.at(k) = true;
            flags.at(k + 1) = false;
            moved = true;
        }
    }
    return out;
}

auto hermitian_eigen(const ZMatrix& a) -> Result<HermitianEigen> {
    if (!square_input(a)) {
        return make_error<HermitianEigen>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    DenseMatrix dense(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        std::ranges::copy(std::span{a.data}.subspan(i * n, n), dense.row(i).begin());
    }
    return jacobi_eigen(dense).transform([n](const EigenSpectrum& found) {
        HermitianEigen out{.values = {}, .vectors = ZMatrix::zero(n, n)};
        for (std::size_t j = 0; j < n; ++j) {
            const EigenPair& pair = found.pairs.at(j);
            out.values.push_back(pair.value.real());
            for (std::size_t i = 0; i < n; ++i) {
                out.vectors(i, j) = pair.vector.at(i);
            }
        }
        return out;
    });
}

// --- Exponential ----------------------------------------------------------------

auto expm_pade13(const ZMatrix& a) -> Result<Expm> {
    if (!square_input(a)) {
        return make_error<Expm>(MathError::domain_error);
    }
    constexpr std::array<double, 14> b{
        64764752532480000.0, 32382376266240000.0, 7771770303897600.0, 1187353796428800.0,
        129060195264000.0,   10559470521600.0,    670442572800.0,     33522128640.0,
        1323241920.0,        40840800.0,          960960.0,           16380.0,
        182.0,               1.0};
    constexpr double theta13 = 5.371920351148152;
    const double norm = a.norm1();
    if (!std::isfinite(norm)) {
        return make_error<Expm>(MathError::overflow);
    }
    int s = 0;
    if (norm > theta13) {
        s = static_cast<int>(std::ceil(std::log2(norm / theta13)));
    }
    const ZMatrix x = a.scaled(std::ldexp(1.0, -s));
    const ZMatrix id = ZMatrix::identity(a.rows);
    const ZMatrix x2 = x.times(x);
    const ZMatrix x4 = x2.times(x2);
    const ZMatrix x6 = x4.times(x2);
    const auto mix = [&](double c6, double c4, double c2) {
        return x6.scaled(c6).plus(x4.scaled(c4)).plus(x2.scaled(c2));
    };
    const ZMatrix u = x.times(x6.times(mix(b[13], b[11], b[9]))
                                  .plus(mix(b[7], b[5], b[3]))
                                  .plus(id.scaled(b[1])));
    const ZMatrix v =
        x6.times(mix(b[12], b[10], b[8])).plus(mix(b[6], b[4], b[2])).plus(id.scaled(b[0]));
    return dense_solve(v.minus(u), v.plus(u))
        .and_then([s](ZMatrix r) { return try_fold(std::views::iota(0, s), std::move(r), [](const ZMatrix& root, int) { return finite_or_overflow(root.times(root)); }); })
        .transform([s](ZMatrix r) { return Expm{.value = std::move(r), .squarings = s}; });
}

namespace {

[[nodiscard]] auto column_norms(const ZMatrix& a) -> std::vector<double> {
    std::vector<double> out(a.cols, 0.0);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out.at(j) += std::abs(a(i, j));
        }
    }
    return out;
}

}  // namespace

auto expm_action(const ZMatrix& a, const ZMatrix& v, double t) -> Result<ZMatrix> {
    if (!square_input(a) || v.rows != a.rows || v.cols == 0 || !v.is_finite() ||
        !std::isfinite(t)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    Complex64 shift{};
    for (std::size_t i = 0; i < n; ++i) {
        shift += a(i, i) / static_cast<double>(n);
    }
    const ZMatrix b = a.minus(ZMatrix::identity(n).scaled(shift)).scaled(t);
    const double norm = b.norm1();
    if (!(norm <= 1e5)) {
        return make_error<ZMatrix>(MathError::not_converged);
    }
    const double steps = std::max(1.0, std::ceil(norm));
    const ZMatrix step = b.scaled(1.0 / steps);
    const Complex64 growth = std::exp(shift * t / steps);
    ZMatrix f = v;
    for (std::size_t s = 0; s < static_cast<std::size_t>(steps); ++s) {
        ZMatrix term = f;
        ZMatrix sum = f;
        std::vector<double> previous = column_norms(term);
        for (int k = 1; k <= 60; ++k) {
            term = step.times(term).scaled(1.0 / k);
            sum = sum.plus(term);
            // Column by column: one large column must not end the series of a small one.
            const std::vector<double> current = column_norms(term);
            const std::vector<double> reached = column_norms(sum);
            bool done = true;
            for (std::size_t j = 0; j < v.cols; ++j) {
                done = done && previous.at(j) + current.at(j) <= kEps * reached.at(j);
            }
            if (done) {
                break;
            }
            previous = current;
        }
        f = sum.scaled(growth);
        if (!f.is_finite()) {
            return make_error<ZMatrix>(MathError::overflow);
        }
    }
    return f;
}

auto exp_frechet(const ZMatrix& a, const ZMatrix& e) -> Result<ZMatrix> {
    if (!square_input(a) || e.rows != a.rows || e.cols != a.cols || !e.is_finite() ||
        2 * a.rows > kMaxDenseDimension) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    const double size = e.norm1();
    if (size == 0.0) {
        return ZMatrix::zero(n, n);
    }
    // L is linear in E: a unit E keeps the block matrix's scaling that of A.
    ZMatrix block = ZMatrix::zero(2 * n, 2 * n);
    put_block(block, 0, 0, a);
    put_block(block, n, n, a);
    put_block(block, 0, n, e.scaled(1.0 / size));
    return expm_pade13(block).and_then([&](const Expm& x) { return finite_or_overflow(block_of(x.value, 0, n, n, n).scaled(size)); });
}

namespace {

// The matrix of E -> L(A, E): column i n + j belongs to the unit matrix with 1 at (i, j).
[[nodiscard]] auto frechet_matrix(const ZMatrix& a) -> Result<ZMatrix> {
    const std::size_t n = a.rows;
    ZMatrix k = ZMatrix::zero(n * n, n * n);
    return try_for_each(std::views::iota(0UZ, n * n), [&](std::size_t column) {
        ZMatrix e = ZMatrix::zero(n, n);
        e(column / n, column % n) = 1.0;
        return exp_frechet(a, e).transform([&](const ZMatrix& l) {
            for (std::size_t r = 0; r < n * n; ++r) {
                k(r, column) = l.data.at(r);
            }
        });
    }).transform([&] { return std::move(k); });
}

}  // namespace

auto exp_condition(const ZMatrix& a) -> Result<double> {
    if (!square_input(a)) {
        return make_error<double>(MathError::domain_error);
    }
    if (a.rows > 12) {
        return make_error<double>(MathError::not_implemented);
    }
    const auto finite = [](double v) { return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow); };
    return expm_pade13(a).and_then([&](const Expm& x) {
        return frechet_matrix(a).and_then([&](const ZMatrix& k) {
            const double scale = k.frobenius();
            const double f = x.value.frobenius();
            if (scale == 0.0 || f == 0.0 || !std::isfinite(scale)) {
                return make_error<double>(MathError::overflow);
            }
            const ZMatrix unit = k.scaled(1.0 / scale);
            return hermitian_eigen(unit.adjoint().times(unit)).and_then([&](const auto& eigen) { return finite(std::sqrt(std::max(0.0, eigen.values.back())) * scale * (a.frobenius() / f)); });
        });
    });
}

auto phi_functions(const ZMatrix& a, std::size_t p) -> Result<std::vector<ZMatrix>> {
    if (!square_input(a) || p > 10 || a.rows * (p + 1) > kMaxDenseDimension) {
        return make_error<std::vector<ZMatrix>>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    ZMatrix block = ZMatrix::zero(n * (p + 1), n * (p + 1));
    put_block(block, 0, 0, a);
    for (std::size_t k = 1; k <= p; ++k) {
        put_block(block, (k - 1) * n, k * n, ZMatrix::identity(n));
    }
    return expm_pade13(block).transform([&](const Expm& x) {
        return std::views::iota(0UZ, p + 1) | std::views::transform([&](std::size_t k) { return block_of(x.value, 0, k * n, n, n); }) | std::ranges::to<std::vector>();
    });
}

// --- Roots, logarithm, sign, trigonometric -------------------------------------------

auto principal_sqrt(const ZMatrix& a) -> Result<ZMatrix> {
    return schur_off_cut(a).and_then(
        [](const ComplexSchur& s) { return back_transform(s, triangular_sqrt(s.t)); });
}

auto principal_log(const ZMatrix& a) -> Result<ZMatrix> {
    return schur_off_cut(a).and_then([](const ComplexSchur& s) {
        const std::size_t n = s.t.rows;
        const ZMatrix id = ZMatrix::identity(n);
        ZMatrix t = s.t;
        int roots = 0;
        while (t.minus(id).norm1() > 0.25) {
            if (++roots > 100) {
                return make_error<ZMatrix>(MathError::not_converged);
            }
            t = triangular_sqrt(t);
        }
        const ZMatrix x = t.minus(id);
        return try_fold(gauss_legendre(8), ZMatrix::zero(n, n), [&](const ZMatrix& sum, const Node& node) {
            return dense_solve(id.plus(x.scaled(node.x)), x).transform([&](const ZMatrix& term) { return sum.plus(term.scaled(node.w)); });
        }).and_then([&](const ZMatrix& sum) {
            ZMatrix log = sum.scaled(std::ldexp(1.0, roots));
            // The diagonal is known without the square roots.
            for (std::size_t i = 0; i < n; ++i) {
                log(i, i) = std::log(s.t(i, i));
            }
            return back_transform(s, log);
        });
    });
}

auto principal_root(const ZMatrix& a, std::size_t p) -> Result<ZMatrix> {
    if (p == 0 || !square_input(a)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    if (p == 1) {
        return a;
    }
    if (p == 2) {
        return principal_sqrt(a);
    }
    return principal_log(a)
        .and_then([&](const ZMatrix& l) { return expm_pade13(l.scaled(1.0 / static_cast<double>(p))); })
        .transform([](const Expm& e) { return e.value; });
}

namespace {

// Newton's iteration x = (x + x^-1) / 2, scaled while it is far from the limit.
[[nodiscard]] auto sign_iteration(const ZMatrix& a) -> Result<ZMatrix> {
    struct State {
        ZMatrix x;
        double change{std::numeric_limits<double>::infinity()};
        int step{0};
        bool scaling{true};
        bool done{false};
    };
    const ZMatrix id = ZMatrix::identity(a.rows);
    const auto improved = [&](const State& s) {
        return dense_solve(s.x, id).and_then([&](const ZMatrix& inverse) {
            const double mu = s.scaling ? std::sqrt(inverse.frobenius() / s.x.frobenius()) : 1.0;
            ZMatrix next = s.x.scaled(0.5 * mu).plus(inverse.scaled(0.5 / mu));
            const double change = next.minus(s.x).frobenius() / next.frobenius();
            // Quadratic convergence until rounding stops it.
            const bool done = change <= 16.0 * kEps || (change < 1e-8 && change >= s.change);
            return finite_or_overflow(std::move(next)).transform([&](ZMatrix x) { return State{.x = std::move(x), .change = change, .step = s.step + 1, .scaling = s.scaling && !(change < 1e-2), .done = done}; });
        });
    };
    return try_while(State{.x = a}, [](const State& s) { return !s.done && s.step < 100; }, improved).and_then([](State s) { return s.done ? Result<ZMatrix>{std::move(s.x)} : make_error<ZMatrix>(MathError::not_converged); });
}

}  // namespace

auto matrix_sign(const ZMatrix& a) -> Result<ZMatrix> {
    return complex_schur(a).and_then([&](const ComplexSchur& s) {
        const bool on_axis = touches(s.t, [](Complex64 z) { return Complex64{0.0, z.imag()}; });
        return on_axis ? make_error<ZMatrix>(MathError::domain_error) : sign_iteration(a);
    });
}

auto matrix_cos(const ZMatrix& a) -> Result<ZMatrix> {
    return zip_results(expm_pade13(a.scaled({0.0, 1.0})), expm_pade13(a.scaled({0.0, -1.0}))).and_then(unpacked([](const Expm& plus, const Expm& minus) { return finite_or_overflow(plus.value.plus(minus.value).scaled(0.5)); }));
}

auto matrix_sin(const ZMatrix& a) -> Result<ZMatrix> {
    return zip_results(expm_pade13(a.scaled({0.0, 1.0})), expm_pade13(a.scaled({0.0, -1.0}))).and_then(unpacked([](const Expm& plus, const Expm& minus) { return finite_or_overflow(plus.value.minus(minus.value).scaled({0.0, -0.5})); }));
}

namespace {

// f of one triangular block by the Taylor series about the mean of its eigenvalues, stopped by
// the remainder bound of Davies and Higham (SIAM J. Matrix Anal. Appl. 25, 2003, Algorithm 2.6):
// a small or vanishing term says nothing about those after it.
// omega(k), the largest |f^(k)| at some points, computed when it is first asked for.
class LargestDerivatives {
public:
    LargestDerivatives(const ComplexDerivatives& f, std::vector<Complex64> points) : f_(f), points_(std::move(points)) {}

    [[nodiscard]] auto operator()(std::size_t order) -> Result<double> {
        return try_for_each(std::views::iota(known_.size(), std::max(known_.size(), order + 1)), [&](std::size_t k) {
            return try_fold(points_, 0.0, [&](double largest, Complex64 z) { return f_.get()(z, k).transform([&](Complex64 d) { return std::max(largest, std::abs(d)); }); }).transform([&](double w) { known_.push_back(w); });
        }).transform([&] { return known_.at(order); });
    }

private:
    std::reference_wrapper<const ComplexDerivatives> f_;
    std::vector<Complex64> points_;
    std::vector<double> known_;
};

// Whether mu size max_r omega(from + r) / r! for r < m, a bound of the terms from `from` on, is within the tolerance.
[[nodiscard]] auto rest_is_small(LargestDerivatives& omega, std::size_t from, std::size_t m, double mu_size, double tolerance) -> Result<bool> {
    double factorial = 1.0;
    return try_find_first(std::views::iota(0UZ, m), [&](std::size_t r) {
        factorial *= r == 0 ? 1.0 : static_cast<double>(r);
        return omega(from + r).transform([&](double w) { return mu_size * (w / factorial) > tolerance ? std::optional{false} : std::nullopt; });
    }).transform([](std::optional<bool> large) { return large.value_or(true); });
}

[[nodiscard]] auto block_function(const ZMatrix& block, Complex64 mean, const ComplexDerivatives& f)
    -> Result<ZMatrix> {
    const std::size_t m = block.rows;
    const ZMatrix id = ZMatrix::identity(m);
    if (m == 1) {
        return f(block(0, 0), 0).transform([&](Complex64 v) { return id.scaled(v); });
    }
    constexpr std::size_t kTerms = 150;
    // mu = ||(I - |N|)^-1 e||, N the strictly upper part.
    std::vector<double> y(m, 1.0);
    for (std::size_t i = m; i-- > 0;) {
        for (std::size_t j = i + 1; j < m; ++j) {
            y.at(i) += std::abs(block(i, j)) * y.at(j);
        }
    }
    const double mu = std::ranges::max(y);
    std::vector<Complex64> points{mean};
    for (std::size_t i = 0; i < m; ++i) {
        points.push_back(block(i, i));
    }
    LargestDerivatives omega{f, std::move(points)};
    const ZMatrix shifted = block.minus(id.scaled(mean));
    ZMatrix power = id;  // shifted^s / s!
    ZMatrix sum = ZMatrix::zero(m, m);
    // Adds the term s; true when no more are needed.
    const auto add_term = [&](std::size_t s, Complex64 derivative) -> Result<bool> {
        const ZMatrix term = power.scaled(derivative);
        sum = sum.plus(term);
        power = power.times(shifted).scaled(1.0 / static_cast<double>(s + 1));
        if (!sum.is_finite() || !power.is_finite()) {
            return make_error<bool>(MathError::overflow);
        }
        const double tolerance = kEps * sum.frobenius();
        if (s == 0 || term.frobenius() > tolerance) {
            return false;
        }
        const double size = power.norm1();
        return size > 0.0 ? rest_is_small(omega, s + 1, m, mu * size, tolerance) : Result<bool>{true};
    };
    return try_find_first(std::views::iota(0UZ, kTerms), [&](std::size_t s) {
        return f(mean, s).and_then([&](Complex64 d) { return add_term(s, d); }).transform([](bool done) { return done ? std::optional{true} : std::nullopt; });
    }).and_then([&](std::optional<bool> done) { return done ? Result<ZMatrix>{std::move(sum)} : make_error<ZMatrix>(MathError::not_converged); });
}

}  // namespace

namespace {

// The labels of the connected components of "closer than 0.1" among the diagonal entries.
[[nodiscard]] auto eigenvalue_clusters(const ZMatrix& t) -> std::vector<std::size_t> {
    std::vector<std::size_t> cluster(t.rows);
    std::ranges::iota(cluster, std::size_t{0});
    for (std::size_t i = 0; i < t.rows; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(t(i, i) - t(j, j)) <= 0.1) {
                const std::size_t from = cluster.at(i);
                const std::size_t to = cluster.at(j);
                std::ranges::replace(cluster, from, to);
            }
        }
    }
    return cluster;
}

// A Schur form with the eigenvalues of each cluster next to each other; starts has the first index of each, and the order.
struct Clustered {
    ComplexSchur schur;
    std::vector<std::size_t> labels;
    std::vector<std::size_t> starts;
    std::size_t placed{0};
};

// Brings the cluster of the first eigenvalue that is not placed behind those that are.
[[nodiscard]] auto place_cluster(Clustered c) -> Result<Clustered> {
    const std::size_t n = c.labels.size();
    const std::size_t label = c.labels.at(c.placed);
    std::vector<bool> select(n, false);
    for (std::size_t i = 0; i < n; ++i) {
        select.at(i) = i < c.placed || c.labels.at(i) == label;
    }
    return reorder_schur(c.schur, select).transform([&](ComplexSchur next) {
        std::vector<std::size_t> moved;
        for (const bool wanted : {true, false}) {
            for (std::size_t i = 0; i < n; ++i) {
                if (select.at(i) == wanted) {
                    moved.push_back(c.labels.at(i));
                }
            }
        }
        c.schur = std::move(next);
        c.labels = std::move(moved);
        c.starts.push_back(c.placed);
        c.placed += static_cast<std::size_t>(std::ranges::count(c.labels, label));
        return std::move(c);
    });
}

[[nodiscard]] auto clustered(const ComplexSchur& s) -> Result<Clustered> {
    return try_while(Clustered{.schur = s, .labels = eigenvalue_clusters(s.t), .starts = {}}, [](const Clustered& c) { return c.placed < c.labels.size(); }, place_cluster).transform([](Clustered c) {
        c.starts.push_back(c.placed);
        return c;
    });
}

// f of the diagonal block b.
[[nodiscard]] auto diagonal_function(const Clustered& c, std::size_t b, const ComplexDerivatives& f) -> Result<ZMatrix> {
    const std::size_t lo = c.starts.at(b);
    const std::size_t m = c.starts.at(b + 1) - lo;
    const ZMatrix diagonal = block_of(c.schur.t, lo, lo, m, m);
    Complex64 mean{};
    for (std::size_t i = 0; i < m; ++i) {
        mean += diagonal(i, i) / static_cast<double>(m);
    }
    return block_function(diagonal, mean, f);
}

// F T = T F, one superdiagonal of blocks at a time: T_ii X - X T_jj = F_ii T_ij - T_ij F_jj plus the terms through the
// blocks between.
auto fill_above_diagonal(ZMatrix& out, const ZMatrix& t, const std::vector<std::size_t>& starts) -> void {
    const std::size_t blocks = starts.size() - 1;
    for (std::size_t distance = 1; distance < blocks; ++distance) {
        for (std::size_t i = 0; i + distance < blocks; ++i) {
            const std::size_t j = i + distance;
            const std::size_t ri = starts.at(i);
            const std::size_t rj = starts.at(j);
            const std::size_t mi = starts.at(i + 1) - ri;
            const std::size_t mj = starts.at(j + 1) - rj;
            const ZMatrix tij = block_of(t, ri, rj, mi, mj);
            ZMatrix rhs = block_of(out, ri, ri, mi, mi).times(tij).minus(tij.times(block_of(out, rj, rj, mj, mj)));
            for (std::size_t k = i + 1; k < j; ++k) {
                const std::size_t rk = starts.at(k);
                const std::size_t mk = starts.at(k + 1) - rk;
                rhs = rhs.plus(block_of(out, ri, rk, mi, mk).times(block_of(t, rk, rj, mk, mj)))
                          .minus(block_of(t, ri, rk, mi, mk).times(block_of(out, rk, rj, mk, mj)));
            }
            ZMatrix x = ZMatrix::zero(mi, mj);
            for (std::size_t c = 0; c < mj; ++c) {
                for (std::size_t r = mi; r-- > 0;) {
                    Complex64 acc = rhs(r, c);
                    for (std::size_t k = r + 1; k < mi; ++k) {
                        acc -= t(ri + r, ri + k) * x(k, c);
                    }
                    for (std::size_t k = 0; k < c; ++k) {
                        acc += x(r, k) * t(rj + k, rj + c);
                    }
                    x(r, c) = acc / (t(ri + r, ri + r) - t(rj + c, rj + c));
                }
            }
            put_block(out, ri, rj, x);
        }
    }
}

}  // namespace

auto schur_parlett(const ZMatrix& a, const ComplexDerivatives& f) -> Result<ZMatrix> {
    if (!f) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    return complex_schur(a).and_then(clustered).and_then([&](const Clustered& c) {
        ZMatrix out = ZMatrix::zero(a.rows, a.rows);
        return try_for_each(std::views::iota(0UZ, c.starts.size() - 1), [&](std::size_t b) {
            return diagonal_function(c, b, f).transform([&](const ZMatrix& value) { put_block(out, c.starts.at(b), c.starts.at(b), value); });
        }).and_then([&] {
            fill_above_diagonal(out, c.schur.t, c.starts);
            return back_transform(c.schur, out);
        });
    });
}

// --- Magnus ---------------------------------------------------------------------------

namespace {

[[nodiscard]] auto sample(const MatrixOfTime& a, double t) -> Result<ZMatrix> {
    auto m = a(t);
    if (m && !square_input(*m)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    return m;
}

[[nodiscard]] auto exponential_of(const ZMatrix& omega) -> Result<ZMatrix> {
    return expm_pade13(omega).transform([](const Expm& e) { return e.value; });
}

}  // namespace

auto magnus_step4(const MatrixOfTime& a, double t, double h) -> Result<ZMatrix> {
    if (!a || !std::isfinite(t) || !std::isfinite(h)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const double offset = std::sqrt(3.0) / 6.0;
    return zip_results(sample(a, t + (0.5 - offset) * h), sample(a, t + (0.5 + offset) * h)).and_then(unpacked([h](const ZMatrix& a1, const ZMatrix& a2) {
        if (a1.rows != a2.rows) {
            return make_error<ZMatrix>(MathError::domain_error);
        }
        return exponential_of(a1.plus(a2).scaled(0.5 * h).plus(commutator(a2, a1).scaled(std::sqrt(3.0) * h * h / 12.0)));
    }));
}

auto magnus_step6(const MatrixOfTime& a, double t, double h) -> Result<ZMatrix> {
    if (!a || !std::isfinite(t) || !std::isfinite(h)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const double offset = std::sqrt(15.0) / 10.0;
    return zip_results(sample(a, t + (0.5 - offset) * h), sample(a, t + 0.5 * h), sample(a, t + (0.5 + offset) * h)).and_then(unpacked([h](const ZMatrix& a1, const ZMatrix& a2, const ZMatrix& a3) {
        if (a1.rows != a2.rows || a2.rows != a3.rows) {
            return make_error<ZMatrix>(MathError::domain_error);
        }
        const ZMatrix b1 = a2.scaled(h);
        const ZMatrix b2 = a3.minus(a1).scaled(std::sqrt(15.0) * h / 3.0);
        const ZMatrix b3 = a3.minus(a2.scaled(2.0)).plus(a1).scaled(10.0 * h / 3.0);
        const ZMatrix c1 = commutator(b1, b2);
        const ZMatrix c2 = commutator(b1, b3.scaled(2.0).plus(c1)).scaled(-1.0 / 60.0);
        return exponential_of(b1.plus(b3.scaled(1.0 / 12.0)).plus(commutator(c1.minus(b1.scaled(20.0)).minus(b3), b2.plus(c2)).scaled(1.0 / 240.0)));
    }));
}

auto magnus_propagator(const MatrixOfTime& a, double t0, double t1, std::size_t steps, int order)
    -> Result<ZMatrix> {
    if (!a || !std::isfinite(t0) || !std::isfinite(t1) || steps == 0 || steps > 1'000'000 ||
        (order != 4 && order != 6)) {
        return make_error<ZMatrix>(MathError::domain_error);
    }
    const double h = (t1 - t0) / static_cast<double>(steps);
    const auto step = [&](std::size_t i) {
        const double t = t0 + static_cast<double>(i) * h;
        return order == 4 ? magnus_step4(a, t, h) : magnus_step6(a, t, h);
    };
    return step(0).and_then(finite_or_overflow).and_then([&](ZMatrix first) {
        return try_fold(std::views::iota(1UZ, steps), std::move(first), [&](const ZMatrix& y, std::size_t i) {
            return step(i).and_then([&](const ZMatrix& next) { return next.rows == y.rows ? finite_or_overflow(next.times(y)) : make_error<ZMatrix>(MathError::domain_error); });
        });
    });
}

}  // namespace nimblecas
