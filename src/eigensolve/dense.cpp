// Dense kernels of nimblecas.eigensolve: LU, Jacobi, Schur, SVD, tridiagonal methods and inertia.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eigensolve;

import std;
import nimblecas.core;

namespace nimblecas::eigen_detail {

auto finite(ComplexDouble z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(std::span<const ComplexDouble> v) -> bool {
    return std::ranges::all_of(v, [](ComplexDouble z) { return finite(z); });
}
auto square(const DenseMatrix& a) -> bool { return a.rows() > 0 && a.rows() == a.cols() && a.rows() <= 2 * kMaxDenseSize && a.finite(); }

auto norm2(std::span<const ComplexDouble> x) -> double {
    // Scaled, so that neither tiny nor huge entries are lost.
    double big = 0.0;
    for (const ComplexDouble z : x) {
        big = std::max(big, std::max(std::abs(z.real()), std::abs(z.imag())));
    }
    if (big == 0.0 || !std::isfinite(big)) {
        return big;
    }
    double sum = 0.0;
    for (const ComplexDouble z : x) {
        sum += std::norm(z / big);
    }
    return big * std::sqrt(sum);
}
auto frobenius(const DenseMatrix& a) -> double { return a.frobenius(); }

auto hermitian_entries(const DenseMatrix& a) -> bool {
    const double slack = 64.0 * kEps * frobenius(a);
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            if (std::abs(a(i, j) - std::conj(a(j, i))) > slack) {
                return false;
            }
        }
    }
    return true;
}

auto dot(std::span<const ComplexDouble> x, std::span<const ComplexDouble> y) -> ComplexDouble {
    ComplexDouble sum{};
    for (const auto [a, b] : std::views::zip(x, y)) {
        sum += std::conj(a) * b;
    }
    return sum;
}
auto axpy(ComplexDouble s, std::span<const ComplexDouble> x, std::span<ComplexDouble> y) -> void {
    for (auto&& [a, b] : std::views::zip(x, y)) {
        b += s * a;
    }
}
auto scale(std::span<ComplexDouble> x, ComplexDouble s) -> void {
    for (ComplexDouble& z : x) {
        z *= s;
    }
}

auto Lu::factor(DenseMatrix a, bool perturb) -> Result<Lu> {
    const std::size_t n = a.rows();
    Lu f{.lu = std::move(a), .order = std::vector<std::size_t>(n)};
    std::iota(f.order.begin(), f.order.end(), std::size_t{0});
    const double tiny = std::max(kEps * frobenius(f.lu), std::numeric_limits<double>::min() / kEps);
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            p = std::abs(f.lu(i, k)) > std::abs(f.lu(p, k)) ? i : p;
        }
        if (p != k) {
            std::ranges::swap_ranges(f.lu.row(p), f.lu.row(k));
            std::swap(f.order[p], f.order[k]);
        }
        if (f.lu(k, k) == ComplexDouble{}) {
            if (!perturb) {
                return make_error<Lu>(MathError::division_by_zero);
            }
            f.lu(k, k) = tiny;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const ComplexDouble l = f.lu(i, k) / f.lu(k, k);
            f.lu(i, k) = l;
            axpy(-l, f.lu.row(k).subspan(k + 1), f.lu.row(i).subspan(k + 1));
        }
    }
    return f;
}

auto Lu::solve(std::span<const ComplexDouble> b) const -> ComplexVector {
    const std::size_t n = lu.rows();
    ComplexVector x;
    x.reserve(n);
    for (const std::size_t i : order) {
        x.push_back(b[i]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            x[i] -= lu(i, j) * x[j];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) {
            x[i] -= lu(i, j) * x[j];
        }
        x[i] /= lu(i, i);
    }
    return x;
}

auto Lu::determinant_phase() const -> ComplexDouble {
    ComplexDouble phase{1.0};
    auto permutation = order;
    for (std::size_t i = 0; i < permutation.size(); ++i) {
        while (permutation[i] != i) {
            std::swap(permutation[i], permutation[permutation[i]]);
            phase = -phase;
        }
    }
    for (std::size_t i = 0; i < lu.rows(); ++i) {
        const ComplexDouble u = lu(i, i);
        phase *= u / std::abs(u);
    }
    return phase;
}

namespace {

// The unitary 2 x 2 matrix [x, y; -conj(y), conj(x)] acting on two rows from the left, or its
// adjoint on two columns from the right.
struct Rotation {
    ComplexDouble c;
    ComplexDouble s;
    // Maps (a, b) to (r, 0).
    static auto zeroing(ComplexDouble a, ComplexDouble b) -> Rotation {
        const double r = std::hypot(std::abs(a), std::abs(b));
        return r == 0.0 ? Rotation{1.0, 0.0} : Rotation{std::conj(a) / r, std::conj(b) / r};
    }
    auto rows(DenseMatrix& m, std::size_t i, std::size_t j, std::size_t from) const -> void {
        for (std::size_t k = from; k < m.cols(); ++k) {
            const ComplexDouble x = m(i, k);
            const ComplexDouble y = m(j, k);
            m(i, k) = c * x + s * y;
            m(j, k) = -std::conj(s) * x + std::conj(c) * y;
        }
    }
    auto columns(DenseMatrix& m, std::size_t i, std::size_t j, std::size_t to) const -> void {
        for (std::size_t k = 0; k < to; ++k) {
            const ComplexDouble x = m(k, i);
            const ComplexDouble y = m(k, j);
            m(k, i) = x * std::conj(c) + y * std::conj(s);
            m(k, j) = -x * s + y * c;
        }
    }
};

auto hessenberg(Schur& s) -> void {
    const std::size_t n = s.t.rows();
    for (std::size_t k = 0; k + 2 < n; ++k) {
        for (std::size_t i = n - 1; i > k + 1; --i) {
            const auto g = Rotation::zeroing(s.t(i - 1, k), s.t(i, k));
            if (s.t(i, k) == ComplexDouble{}) {
                continue;
            }
            g.rows(s.t, i - 1, i, k);
            g.columns(s.t, i - 1, i, n);
            g.columns(s.q, i - 1, i, n);
            s.t(i, k) = 0.0;
        }
    }
}

// Shifted QR on a Hessenberg matrix until it is triangular.
auto triangularize(Schur& s) -> bool {
    const std::size_t n = s.t.rows();
    const double norm = frobenius(s.t);
    std::size_t end = n;  // rows from `end` on have converged
    std::size_t stalled = 0;
    while (end > 1) {
        std::size_t begin = end - 1;
        while (begin > 0) {
            double near = std::abs(s.t(begin - 1, begin - 1)) + std::abs(s.t(begin, begin));
            near = near == 0.0 ? norm : near;
            if (std::abs(s.t(begin, begin - 1)) <= kEps * near ||
                std::abs(s.t(begin, begin - 1)) < std::numeric_limits<double>::min()) {
                s.t(begin, begin - 1) = 0.0;
                break;
            }
            --begin;
        }
        if (begin == end - 1) {
            --end;
            stalled = 0;
            continue;
        }
        if (++stalled > 60) {
            return false;
        }
        const std::size_t l = end - 1;
        const ComplexDouble a = s.t(l - 1, l - 1);
        const ComplexDouble b = s.t(l - 1, l);
        const ComplexDouble c = s.t(l, l - 1);
        const ComplexDouble d = s.t(l, l);
        const ComplexDouble half = 0.5 * (a - d);
        const ComplexDouble root = std::sqrt(half * half + b * c);
        const ComplexDouble denom = std::abs(half + root) > std::abs(half - root) ? half + root : half - root;
        ComplexDouble shift = denom == ComplexDouble{} ? d : d - b * c / denom;
        if (stalled % 12 == 0) {
            shift = d + 1.5 * std::abs(c);  // an exceptional shift breaks cycles
        }
        std::vector<Rotation> rotations;
        for (std::size_t k = begin; k < end; ++k) {
            s.t(k, k) -= shift;
        }
        for (std::size_t k = begin; k + 1 < end; ++k) {
            const auto g = Rotation::zeroing(s.t(k, k), s.t(k + 1, k));
            g.rows(s.t, k, k + 1, k);
            s.t(k + 1, k) = 0.0;
            rotations.push_back(g);
        }
        for (std::size_t k = begin; k + 1 < end; ++k) {
            const auto& g = rotations.at(k - begin);
            g.columns(s.t, k, k + 1, k + 2);
            g.columns(s.q, k, k + 1, n);
        }
        for (std::size_t k = begin; k < end; ++k) {
            s.t(k, k) += shift;
        }
    }
    return true;
}

}  // namespace

auto reorder(Schur& s, const std::function<bool(ComplexDouble, ComplexDouble)>& before) -> void {
    const std::size_t n = s.t.rows();
    bool swapped = true;
    for (std::size_t pass = 0; swapped && pass < n; ++pass) {
        swapped = false;
        for (std::size_t k = 0; k + 1 < n; ++k) {
            const ComplexDouble a = s.t(k, k);
            const ComplexDouble d = s.t(k + 1, k + 1);
            if (!before(d, a)) {
                continue;
            }
            // The eigenvector of the 2 x 2 block for d becomes the first basis vector.
            const auto g = Rotation::zeroing(s.t(k, k + 1), d - a);
            g.rows(s.t, k, k + 1, k);
            g.columns(s.t, k, k + 1, k + 2);
            g.columns(s.q, k, k + 1, n);
            s.t(k + 1, k) = 0.0;
            s.t(k, k) = d;
            s.t(k + 1, k + 1) = a;
            swapped = true;
        }
    }
}

auto triangular_eigenvector(const DenseMatrix& t, std::size_t j) -> ComplexVector {
    ComplexVector y(t.rows(), 0.0);
    y.at(j) = 1.0;
    const double floor = std::max(kEps * frobenius(t), std::numeric_limits<double>::min() / kEps);
    for (std::size_t i = j; i-- > 0;) {
        ComplexDouble sum{};
        for (std::size_t k = i + 1; k <= j; ++k) {
            sum += t(i, k) * y[k];
        }
        ComplexDouble pivot = t(i, i) - t(j, j);
        // A repeated eigenvalue: any solution of the perturbed system is a good direction.
        if (std::abs(pivot) < floor) {
            pivot = floor;
        }
        y[i] = -sum / pivot;
        if (std::abs(y[i]) > 1e100) {
            scale(y, 1.0 / std::abs(y[i]));
        }
    }
    scale(y, 1.0 / norm2(y));
    return y;
}

}  // namespace nimblecas::eigen_detail

namespace nimblecas {

using namespace eigen_detail;

auto multiply(const DenseMatrix& a, std::span<const ComplexDouble> x) -> Result<ComplexVector> {
    if (a.rows() == 0 || x.size() != a.cols() || !a.finite() || !finite(x)) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    ComplexVector y(a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const auto [c, v] : std::views::zip(a.row(i), x)) {
            y[i] += c * v;
        }
    }
    return finite(y) ? Result<ComplexVector>{std::move(y)} : make_error<ComplexVector>(MathError::overflow);
}

auto as_operator(DenseMatrix a) -> LinearMap {
    return [a = std::move(a)](std::span<const ComplexDouble> x) {
        ComplexVector y(a.rows());
        if (x.size() != a.cols()) {
            return ComplexVector{};
        }
        for (std::size_t i = 0; i < a.rows(); ++i) {
            for (const auto [c, v] : std::views::zip(a.row(i), x)) {
                y[i] += c * v;
            }
        }
        return y;
    };
}

auto real_map(std::function<std::vector<double>(std::span<const double>)> f) -> LinearMap {
    return [f = std::move(f)](std::span<const ComplexDouble> x) {
        if (!f) {
            return ComplexVector{};
        }
        std::vector<double> re;
        std::vector<double> im;
        for (const ComplexDouble z : x) {
            re.push_back(z.real());
            im.push_back(z.imag());
        }
        const auto a = f(re);
        const bool real = std::ranges::all_of(im, [](double v) { return v == 0.0; });
        const auto b = real ? std::vector<double>(a.size(), 0.0) : f(im);
        ComplexVector y;
        for (const auto [u, v] : std::views::zip(a, b)) {
            y.emplace_back(u, v);
        }
        return y;
    };
}

namespace {

auto make_dense_problem(DenseMatrix a, std::optional<DenseMatrix> b) -> Result<EigenProblem> {
    if (!square(a) || a.rows() > kMaxDenseSize || (b && (!square(*b) || b->rows() != a.rows()))) {
        return make_error<EigenProblem>(MathError::domain_error);
    }
    EigenProblem p;
    p.size = a.rows();
    p.hermitian = hermitian_entries(a);
    if (b) {
        // Positive definite: the pencil is self-adjoint in the inner product of B.
        const auto negative = inertia_below(*b, 0.0);
        p.hermitian = p.hermitian && negative && *negative == 0;
        const auto lu = Lu::factor(*b, false);
        if (lu) {
            p.mass_solve = [f = *lu](std::span<const ComplexDouble> r) { return f.solve(r); };
        }
        p.mass = as_operator(*b);
    }
    p.apply = as_operator(a);
    // The factorization of the last shift is kept, since iterations repeat it.
    struct Cache {
        std::mutex mutex;
        std::optional<ComplexDouble> shift;
        Lu lu;
    };
    p.solve = [a = std::move(a), b = std::move(b), cache = std::make_shared<Cache>()](
                  ComplexDouble shift, std::span<const ComplexDouble> r) -> Result<ComplexVector> {
        if (r.size() != a.rows() || !finite(shift)) {
            return make_error<ComplexVector>(MathError::domain_error);
        }
        const std::scoped_lock lock(cache->mutex);
        if (cache->shift != shift) {
            DenseMatrix m = a;
            for (std::size_t i = 0; i < m.rows(); ++i) {
                if (b) {
                    axpy(-shift, b->row(i), m.row(i));
                } else {
                    m(i, i) -= shift;
                }
            }
            auto lu = Lu::factor(std::move(m), true);
            if (!lu) {
                return make_error<ComplexVector>(lu.error());
            }
            cache->lu = std::move(*lu);
            cache->shift = shift;
        }
        return cache->lu.solve(r);
    };
    return p;
}

}  // namespace

auto dense_problem(DenseMatrix a) -> Result<EigenProblem> { return make_dense_problem(std::move(a), {}); }
auto dense_problem(DenseMatrix a, DenseMatrix b) -> Result<EigenProblem> {
    return make_dense_problem(std::move(a), std::move(b));
}

auto solve_linear(const DenseMatrix& a, std::span<const ComplexDouble> b) -> Result<ComplexVector> {
    if (!square(a) || b.size() != a.rows() || !finite(b)) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    const auto lu = Lu::factor(a, false);
    if (!lu) {
        return make_error<ComplexVector>(lu.error());
    }
    auto x = lu->solve(b);
    return finite(x) ? Result<ComplexVector>{std::move(x)} : make_error<ComplexVector>(MathError::overflow);
}

auto solve_linear(const DenseMatrix& a, const DenseMatrix& b) -> Result<DenseMatrix> {
    if (!square(a) || b.rows() != a.rows() || !b.finite()) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    return Lu::factor(a, false).and_then([&b](const Lu& lu) {
        // Row by row, so that all right sides go through memory together.
        const std::size_t n = b.rows();
        DenseMatrix x(n, b.cols());
        for (std::size_t i = 0; i < n; ++i) {
            std::ranges::copy(b.row(lu.order[i]), x.row(i).begin());
            for (std::size_t j = 0; j < i; ++j) {
                axpy(-lu.lu(i, j), x.row(j), x.row(i));
            }
        }
        for (std::size_t i = n; i-- > 0;) {
            for (std::size_t j = i + 1; j < n; ++j) {
                axpy(-lu.lu(i, j), x.row(j), x.row(i));
            }
            std::ranges::for_each(x.row(i), [pivot = lu.lu(i, i)](ComplexDouble& v) { v /= pivot; });
        }
        return x.finite() ? Result<DenseMatrix>{std::move(x)} : make_error<DenseMatrix>(MathError::overflow);
    });
}

auto solve_conditioned(const DenseMatrix& a, std::span<const ComplexDouble> b) -> Result<ConditionedSolution> {
    if (!square(a) || b.size() != a.rows() || !finite(b)) {
        return make_error<ConditionedSolution>(MathError::domain_error);
    }
    const auto lu = Lu::factor(a, false);
    if (!lu) {
        return make_error<ConditionedSolution>(lu.error());
    }
    ConditionedSolution out{.x = lu->solve(b)};
    if (!finite(out.x)) {
        return make_error<ConditionedSolution>(MathError::overflow);
    }
    const auto largest = [](const ComplexVector& v) {
        return std::ranges::max(v | std::views::transform([](ComplexDouble z) { return std::abs(z); }));
    };
    // The terms of each equation, |A| |x| + |b|. For x = 0 those of a vector of ones.
    const double size = largest(out.x);
    std::vector<double> terms;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        double sum = std::abs(b[i]);
        for (const auto [entry, v] : std::views::zip(a.row(i), out.x)) {
            sum += std::abs(entry) * (size > 0.0 ? std::abs(v) : 1.0);
        }
        terms.push_back(sum);
    }
    std::mt19937_64 random(a.rows());
    for (int k = 0; k < 8; ++k) {
        ComplexVector r;
        for (const double v : terms) {
            // Between 1/2 and 1, so that a matrix with a pattern does not cancel equal terms exactly.
            const double part = 0.5 + 0x1p-54 * static_cast<double>(random() >> 11);
            r.emplace_back(random() % 2 == 0 ? part * v : -part * v);
        }
        const ComplexVector moved = lu->solve(r);
        out.amplification = finite(moved)
                                ? std::max(out.amplification, largest(moved) / (size > 0.0 ? size : 1.0))
                                : std::numeric_limits<double>::infinity();
    }
    return out;
}

namespace {

// The pair (value, x) of the dense matrix a, with its residual.
auto dense_pair(const DenseMatrix& a, ComplexDouble value, ComplexVector x, bool hermitian) -> EigenPair {
    ComplexVector r(a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const auto [c, v] : std::views::zip(a.row(i), x)) {
            r[i] += c * v;
        }
    }
    const double size = norm2(r);
    axpy(-value, x, r);
    EigenPair p{.value = value, .vector = std::move(x), .residual = norm2(r)};
    if (hermitian) {
        const double radius =
            p.residual + 16.0 * std::sqrt(static_cast<double>(a.rows())) * kEps * (size + std::abs(value));
        p.enclosure = EigenInterval{value.real() - radius, value.real() + radius};
    }
    return p;
}

auto column(const DenseMatrix& m, std::size_t j) -> ComplexVector {
    ComplexVector x(m.rows());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        x[i] = m(i, j);
    }
    return x;
}

// The rotation that diagonalizes the Hermitian [app, apq; conj(apq), aqq].
struct Jacobi {
    double c;
    ComplexDouble s;  // s e^{i arg apq}
    Jacobi(double app, ComplexDouble apq, double aqq) {
        const double size = std::abs(apq);
        const double tau = (aqq - app) / (2.0 * size);
        const double t = std::copysign(1.0, tau) / (std::abs(tau) + std::hypot(1.0, tau));
        c = 1.0 / std::hypot(1.0, t);
        s = t * c * (apq / size);
    }
    // The same for two columns with the norms np and nq and the cosine g / (np nq), from ratios
    // only, so that columns of very different or very small norms lose nothing.
    static auto of_columns(double np, ComplexDouble cosine, double nq) -> Jacobi {
        return {np / nq, cosine, nq / np};
    }
    auto apply(ComplexDouble& x, ComplexDouble& y) const -> void {  // the columns p and q
        const ComplexDouble a = x;
        x = c * a - std::conj(s) * y;
        y = s * a + c * y;
    }
};

}  // namespace

auto jacobi_eigen(const DenseMatrix& input) -> Result<EigenSpectrum> {
    if (!square(input) || input.rows() > kMaxDenseSize || !hermitian_entries(input)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const std::size_t n = input.rows();
    if (!(frobenius(input) <= 1e150)) {
        return make_error<EigenSpectrum>(MathError::overflow);
    }
    DenseMatrix a = input;
    DenseMatrix v = DenseMatrix::identity(n);
    for (std::size_t i = 0; i < n; ++i) {
        a(i, i) = a(i, i).real();
        for (std::size_t j = 0; j < i; ++j) {
            a(j, i) = std::conj(a(i, j));
        }
    }
    const double floor = kEps * kEps * frobenius(a);
    std::size_t sweep = 0;
    for (bool rotated = true; rotated; ++sweep) {
        if (sweep == 60) {
            return make_error<EigenSpectrum>(MathError::not_converged);
        }
        rotated = false;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double size = std::abs(a(p, q));
                const double near = std::sqrt(std::abs(a(p, p))) * std::sqrt(std::abs(a(q, q)));
                if (size <= kEps * near || size <= floor || size < std::numeric_limits<double>::min()) {
                    continue;
                }
                rotated = true;
                const Jacobi g(a(p, p).real(), a(p, q), a(q, q).real());
                for (std::size_t k = 0; k < n; ++k) {
                    g.apply(a(k, p), a(k, q));
                    g.apply(v(k, p), v(k, q));
                }
                for (std::size_t k = 0; k < n; ++k) {
                    if (k != p && k != q) {
                        a(p, k) = std::conj(a(k, p));
                        a(q, k) = std::conj(a(k, q));
                    }
                }
                // The 2 x 2 block, from the columns already rotated.
                const ComplexDouble pp = a(p, p);
                const ComplexDouble qp = a(q, p);
                const ComplexDouble pq = a(p, q);
                const ComplexDouble qq = a(q, q);
                a(p, p) = (g.c * pp - g.s * qp).real();
                a(q, q) = (std::conj(g.s) * pq + g.c * qq).real();
                a(p, q) = 0.0;
                a(q, p) = 0.0;
            }
        }
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return a(i, i).real(); });
    EigenSpectrum out{.iterations = sweep, .complete = true};
    for (const std::size_t i : order) {
        out.pairs.push_back(dense_pair(input, a(i, i).real(), column(v, i), true));
    }
    return out;
}

auto schur_decomposition(const DenseMatrix& a) -> Result<Schur> {
    if (!square(a) || a.rows() > 2 * kMaxDenseSize) {
        return make_error<Schur>(MathError::domain_error);
    }
    Schur s{.q = DenseMatrix::identity(a.rows()), .t = a};
    const double big = std::ranges::max(a.entries() | std::views::transform([](ComplexDouble z) { return std::abs(z); }));
    if (!std::isfinite(frobenius(a)) || big > 1e150) {
        return make_error<Schur>(MathError::overflow);
    }
    hessenberg(s);
    if (!triangularize(s)) {
        return make_error<Schur>(MathError::not_converged);
    }
    return s;
}

auto general_eigen(const DenseMatrix& a) -> Result<EigenSpectrum> {
    if (!square(a) || a.rows() > kMaxDenseSize) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    auto s = schur_decomposition(a);
    if (!s) {
        return make_error<EigenSpectrum>(s.error());
    }
    reorder(*s, [](ComplexDouble x, ComplexDouble y) { return std::abs(x) > std::abs(y); });
    EigenSpectrum out{.complete = true};
    for (std::size_t j = 0; j < a.rows(); ++j) {
        const ComplexVector y = triangular_eigenvector(s->t, j);
        ComplexVector x(a.rows());
        for (std::size_t i = 0; i < a.rows(); ++i) {
            for (const auto [c, v] : std::views::zip(s->q.row(i), y)) {
                x[i] += c * v;
            }
        }
        scale(x, 1.0 / norm2(x));
        out.pairs.push_back(dense_pair(a, s->t(j, j), std::move(x), false));
    }
    return out;
}

namespace {

auto conjugate(double x) -> double { return x; }
auto conjugate(ComplexDouble x) -> ComplexDouble { return std::conj(x); }

// The 2-norm, scaled so that neither tiny nor huge entries are lost.
auto length(std::span<const ComplexDouble> x) -> double { return norm2(x); }
auto length(std::span<const double> x) -> double {
    double big = 0.0;
    for (const double z : x) {
        big = std::max(big, std::abs(z));
    }
    if (big == 0.0 || !std::isfinite(big)) {
        return big;
    }
    double sum = 0.0;
    for (const double z : x) {
        sum += (z / big) * (z / big);
    }
    return big * std::sqrt(sum);
}

// x^* y / (nx ny), where nx and ny are the norms.
template <class T>
auto cosine_of(std::span<const T> x, double nx, std::span<const T> y, double ny) -> T {
    T sum{};
    if (nx > 1e-140 && ny > 1e-140) {
        for (const auto [a, b] : std::views::zip(x, y)) {
            sum += conjugate(a) * b;
        }
        return sum / nx / ny;
    }
    for (const auto [a, b] : std::views::zip(x, y)) {  // the products alone could underflow
        sum += conjugate(a / nx) * (b / ny);
    }
    return sum;
}

// The rotation that makes two columns orthogonal, from their norms and cosine: ratios only, so
// that columns of very different or very small norms lose nothing.
template <class T>
struct ColumnRotation {
    double c;
    T s;
    ColumnRotation(double np, T cosine, double nq) {
        const double size = std::abs(cosine);
        const double tau = (nq / np - np / nq) / (2.0 * size);
        const double t = std::copysign(1.0, tau) / (std::abs(tau) + std::hypot(1.0, tau));
        c = 1.0 / std::hypot(1.0, t);
        s = t * c * (cosine / size);
    }
    auto apply(std::vector<T>& p, std::vector<T>& q) const -> void {
        for (auto&& [x, y] : std::views::zip(p, q)) {
            const T a = x;
            x = c * a - conjugate(s) * y;
            y = s * a + c * y;
        }
    }
};

// Rotates the columns w until they are orthogonal, gathering the rotations in v, and leaves their
// norms in `sizes`. Every pair is judged against its own two columns only: a bound that depends on
// the rest of the matrix would leave its small singular values wrong. False when max_sweeps sweeps
// all found a rotation to apply.
template <class T>
auto orthogonalise(std::vector<std::vector<T>>& w, std::vector<std::vector<T>>& v,
                   std::vector<double>& sizes, JacobiLimits limits) -> bool {
    constexpr double floor = 1e-290;
    const double orthogonal = std::max(limits.tolerance, 4.0 * kEps);
    const std::size_t n = w.size();
    sizes.clear();
    for (const auto& c : w) {
        sizes.push_back(length(std::span<const T>{c}));
    }
    for (std::size_t sweep = 0; sweep < limits.max_sweeps; ++sweep) {
        bool rotated = false;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double np = sizes[p];
                const double nq = sizes[q];
                if (np <= floor || nq <= floor) {
                    continue;
                }
                const T cosine = cosine_of<T>(w[p], np, w[q], nq);
                if (std::abs(cosine) <= orthogonal) {
                    continue;
                }
                rotated = true;
                const ColumnRotation<T> rotation(np, cosine, nq);
                rotation.apply(w[p], w[q]);
                rotation.apply(v[p], v[q]);
                sizes[p] = length(std::span<const T>{w[p]});
                sizes[q] = length(std::span<const T>{w[q]});
            }
        }
        if (!rotated) {
            return true;
        }
    }
    return false;
}

// The columns in order of falling norm.
auto by_size(std::span<const double> sizes) -> std::vector<std::size_t> {
    std::vector<std::size_t> order(sizes.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, std::greater{}, [&](std::size_t i) { return sizes[i]; });
    return order;
}

}  // namespace

auto jacobi_svd(const DenseMatrix& a, JacobiLimits limits) -> Result<Svd> {
    if (a.rows() == 0 || a.cols() == 0 || !a.finite() || std::min(a.rows(), a.cols()) > kMaxDenseSize ||
        !(limits.tolerance >= 0.0)) {
        return make_error<Svd>(MathError::domain_error);
    }
    if (a.rows() < a.cols()) {
        auto f = jacobi_svd(a.adjoint(), limits);
        if (f) {
            std::swap(f->u, f->v);
        }
        return f;
    }
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    std::vector<ComplexVector> w;
    std::vector<ComplexVector> v(n, ComplexVector(n));
    for (std::size_t j = 0; j < n; ++j) {
        w.push_back(column(a, j));
        v[j][j] = 1.0;
    }
    const double total = frobenius(a);
    if (!std::isfinite(total) || total > 1e150) {
        return make_error<Svd>(MathError::overflow);
    }
    // A power of 2 brings the largest column near 1. Columns below 1e-290 then have lost digits to
    // the end of the range of double and are left as they are.
    const int exponent = total > 0.0 ? std::ilogb(total) : 0;
    for (auto& c : w) {
        for (ComplexDouble& z : c) {
            z = {std::scalbn(z.real(), -exponent), std::scalbn(z.imag(), -exponent)};
        }
    }
    std::vector<double> sizes;
    if (!orthogonalise(w, v, sizes, limits)) {
        return make_error<Svd>(MathError::not_converged);
    }
    const auto order = by_size(sizes);
    Svd out{.u = DenseMatrix(m, n), .values = {}, .v = DenseMatrix(n, n)};
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t from = order[j];
        out.values.push_back(std::scalbn(sizes[from], exponent));
        for (std::size_t i = 0; i < m && sizes[from] > 0.0; ++i) {
            out.u(i, j) = w[from][i] / sizes[from];
        }
        for (std::size_t i = 0; i < n; ++i) {
            out.v(i, j) = v[from][i];
        }
    }
    return out;
}

auto real_jacobi_svd(std::size_t rows, std::size_t cols, std::span<const double> a, JacobiLimits limits)
    -> Result<RealSvd> {
    if (rows == 0 || cols == 0 || a.size() / rows != cols || a.size() % rows != 0 ||
        !std::ranges::all_of(a, [](double x) { return std::isfinite(x); }) || !(limits.tolerance >= 0.0)) {
        return make_error<RealSvd>(MathError::domain_error);
    }
    // The columns of A, or of its transpose when that has fewer.
    const bool transposed = rows < cols;
    const std::size_t m = transposed ? cols : rows;
    const std::size_t n = transposed ? rows : cols;
    double big = 0.0;
    for (const double x : a) {
        big = std::max(big, std::abs(x));
    }
    int exponent = 0;
    static_cast<void>(std::frexp(big, &exponent));  // a zero matrix leaves 0
    std::vector<std::vector<double>> w(n, std::vector<double>(m));
    std::vector<std::vector<double>> v(n, std::vector<double>(n));
    auto entry = a.begin();
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j, ++entry) {
            (transposed ? w[i][j] : w[j][i]) = std::ldexp(*entry, -exponent);
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        v[j][j] = 1.0;
    }
    std::vector<double> sizes;
    if (!orthogonalise(w, v, sizes, limits)) {
        return make_error<RealSvd>(MathError::not_converged);
    }
    const auto order = by_size(sizes);
    std::vector<std::vector<double>> left;
    std::vector<std::vector<double>> right;
    RealSvd out;
    for (const std::size_t from : order) {
        const double value = std::ldexp(sizes[from], exponent);
        if (!std::isfinite(value)) {
            return make_error<RealSvd>(MathError::overflow);
        }
        out.values.push_back(value);
        if (sizes[from] > 0.0) {
            for (double& z : w[from]) {
                z /= sizes[from];
            }
        }
        left.push_back(std::move(w[from]));
        right.push_back(std::move(v[from]));
    }
    if (transposed) {
        std::swap(left, right);
    }
    const auto rows_of = [n](const std::vector<std::vector<double>>& columns, std::size_t height) {
        std::vector<double> flat;
        flat.reserve(height * n);
        for (std::size_t i = 0; i < height; ++i) {
            for (const auto& c : columns) {
                flat.push_back(c[i]);
            }
        }
        return flat;
    };
    out.u = rows_of(left, rows);
    out.v = rows_of(right, cols);
    return out;
}

// --- Tridiagonal ---------------------------------------------------------------

namespace {

auto valid_tridiagonal(std::span<const double> d, std::span<const double> e) -> bool {
    const auto ok = [](double v) { return std::abs(v) <= 1e150; };
    return !d.empty() && d.size() <= 100000 && e.size() + 1 == d.size() && std::ranges::all_of(d, ok) &&
           std::ranges::all_of(e, ok);
}

auto below(std::span<const double> d, std::span<const double> e, double x) -> std::size_t {
    double pivot = 1.0;
    double b = 0.0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        // b^2 / pivot, ordered so that it cannot overflow needlessly.
        pivot = d[i] - x - (b == 0.0 ? 0.0 : b * (b / pivot));
        if (pivot == 0.0) {
            // x is an eigenvalue of the leading block, which is not below x. The sign matters
            // only where no later row couples to this one; otherwise the next pivot corrects it.
            pivot = std::max(kEps * kEps * std::abs(b), std::numeric_limits<double>::min());
        }
        count += pivot < 0.0 ? 1 : 0;
        b = i < e.size() ? e[i] : 0.0;
    }
    return count;
}

// A bound on the modulus of every eigenvalue (Gershgorin).
auto gershgorin(std::span<const double> d, std::span<const double> e) -> double {
    double radius = 0.0;
    double before = 0.0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        const double after = i < e.size() ? std::abs(e[i]) : 0.0;
        radius = std::max(radius, std::abs(d[i]) + before + after);
        before = after;
    }
    return radius;
}

auto tridiagonal_pair(std::span<const double> d, std::span<const double> e, double value,
                      std::span<const double> x) -> EigenPair {
    double square_sum = 0.0;
    double size = 0.0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        double y = d[i] * x[i];
        if (i > 0) {
            y += e.subspan(i - 1).front() * x.subspan(i - 1).front();
        }
        if (i < e.size()) {
            y += e[i] * x.subspan(i).subspan(1).front();
        }
        size = std::hypot(size, y);
        square_sum = std::hypot(square_sum, y - value * x[i]);
    }
    const double radius =
        square_sum + 16.0 * std::sqrt(static_cast<double>(d.size())) * kEps * (size + std::abs(value));
    return {.value = value,
            .vector = ComplexVector(x.begin(), x.end()),
            .residual = square_sum,
            .enclosure = EigenInterval{value - radius, value + radius}};
}

// (T - value I) x = r by Gaussian elimination with partial pivoting.
auto shifted_solve(std::span<const double> d, std::span<const double> e, double value, std::vector<double> r)
    -> std::vector<double> {
    struct Row {
        double a, b, c;  // diagonal, first and second superdiagonal
    };
    const std::size_t n = d.size();
    const double tiny = std::max(kEps * gershgorin(d, e), std::numeric_limits<double>::min() / kEps);
    std::vector<Row> u(n);
    Row current{d[0] - value, n > 1 ? e[0] : 0.0, 0.0};
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const auto after = e.subspan(i).subspan(1);
        Row next{e[i], d.subspan(i).subspan(1).front() - value, after.empty() ? 0.0 : after.front()};
        if (std::abs(next.a) > std::abs(current.a)) {
            std::swap(current, next);
            std::swap(r.at(i), r.at(i + 1));
        }
        if (current.a == 0.0) {
            current.a = tiny;
        }
        const double l = next.a / current.a;
        r.at(i + 1) -= l * r.at(i);
        u[i] = current;
        current = {next.b - l * current.b, next.c - l * current.c, 0.0};
    }
    u.back() = current;
    for (std::size_t i = n; i-- > 0;) {
        double sum = r[i];
        if (i + 1 < n) {
            sum -= u[i].b * r.at(i + 1);
        }
        if (i + 2 < n) {
            sum -= u[i].c * r.at(i + 2);
        }
        r[i] = sum / (u[i].a == 0.0 ? tiny : u[i].a);
        if (std::abs(r[i]) > 1e150) {
            for (double& v : r) {
                v *= 1e-150;
            }
        }
    }
    return r;
}

auto bisect(std::span<const double> d, std::span<const double> e, std::size_t first, std::size_t count)
    -> std::vector<double> {
    const double radius = 1.01 * gershgorin(d, e) + std::numeric_limits<double>::min();
    std::vector<double> out;
    for (std::size_t k = first; k < first + count; ++k) {
        double low = out.empty() ? -radius : out.back();
        double high = radius;
        for (int step = 0; step < 2100; ++step) {
            const double middle = 0.5 * low + 0.5 * high;
            if (middle <= low || middle >= high || high - low <= 0.5 * kEps * radius) {
                break;
            }
            (below(d, e, middle) > k ? high : low) = middle;
        }
        out.push_back(0.5 * low + 0.5 * high);
    }
    return out;
}

// Eigenvalues (ascending) and eigenvectors of a small or merged symmetric tridiagonal matrix.
struct Real {
    std::vector<double> values;
    std::vector<std::vector<double>> vectors;
};

auto conquer(std::vector<double> d, std::span<const double> e) -> Result<Real> {
    const std::size_t n = d.size();
    if (n <= 16) {
        DenseMatrix t(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            t(i, i) = d[i];
        }
        for (std::size_t i = 0; i < e.size(); ++i) {
            t(i + 1, i) = e[i];
            t(i, i + 1) = e[i];
        }
        const auto s = jacobi_eigen(t);
        if (!s) {
            return make_error<Real>(s.error());
        }
        Real out;
        for (const auto& pair : s->pairs) {
            out.values.push_back(pair.value.real());
            out.vectors.emplace_back();
            for (const ComplexDouble z : pair.vector) {
                out.vectors.back().push_back(z.real());
            }
        }
        return out;
    }
    // T = diag(T1, T2) + rho u u^T with u the sum of two unit vectors, the second signed.
    const std::size_t m = n / 2;
    const double coupling = e.subspan(m - 1).front();
    const double rho = std::abs(coupling);
    const double sign = std::copysign(1.0, coupling);
    d.at(m - 1) -= rho;
    d.at(m) -= rho;
    const auto split = std::span(d);
    auto top = conquer({split.begin(), split.begin() + static_cast<std::ptrdiff_t>(m)}, e.first(m - 1));
    auto bottom = conquer({split.begin() + static_cast<std::ptrdiff_t>(m), split.end()}, e.subspan(m));
    if (!top || !bottom) {
        return make_error<Real>(top ? bottom.error() : top.error());
    }
    struct Column {
        double d;
        double z;
        std::vector<double> q;
    };
    std::vector<Column> columns;
    for (auto&& [value, q] : std::views::zip(top->values, top->vectors)) {
        const double z = q.back();
        q.resize(n, 0.0);
        columns.push_back({value, z, std::move(q)});
    }
    for (auto&& [value, q] : std::views::zip(bottom->values, bottom->vectors)) {
        const double z = sign * q.front();
        std::vector<double> full(m, 0.0);
        full.append_range(q);
        columns.push_back({value, z, std::move(full)});
    }
    std::ranges::stable_sort(columns, {}, &Column::d);

    double size = rho * 2.0;
    for (const auto& c : columns) {
        size = std::max(size, std::abs(c.d));
    }
    const double tolerance = 8.0 * kEps * size;
    std::vector<Column> kept;
    Real out;
    const auto deflate = [&](Column c) {
        out.values.push_back(c.d);
        out.vectors.push_back(std::move(c.q));
    };
    for (auto& c : columns) {
        if (rho * std::abs(c.z) <= tolerance) {
            deflate(std::move(c));
            continue;
        }
        if (!kept.empty() && c.d - kept.back().d <= tolerance) {
            // Two equal poles: rotate the weight onto one of them and deflate the other.
            Column& p = kept.back();
            const double r = std::hypot(p.z, c.z);
            const double cs = c.z / r;
            const double sn = p.z / r;
            for (auto&& [x, y] : std::views::zip(p.q, c.q)) {
                const double a = x;
                x = cs * a - sn * y;
                y = sn * a + cs * y;
            }
            const double dp = p.d;
            p.d = cs * cs * dp + sn * sn * c.d;
            c.d = sn * sn * dp + cs * cs * c.d;
            c.z = r;
            p.z = 0.0;
            Column gone = std::move(p);
            kept.pop_back();
            deflate(std::move(gone));
        }
        kept.push_back(std::move(c));
    }

    const std::size_t k = kept.size();
    double weight = 0.0;
    for (const auto& c : kept) {
        weight += c.z * c.z;
    }
    // delta[i][j] = d_i - lambda_j, kept to full relative accuracy.
    std::vector<std::vector<double>> delta(k, std::vector<double>(k));
    std::vector<double> roots(k);
    for (std::size_t j = 0; j < k; ++j) {
        const double left = kept[j].d;
        const double right = j + 1 < k ? kept.at(j + 1).d : left + rho * weight;
        const auto secular = [&](double origin, double mu) {
            double sum = 1.0;
            for (const auto& c : kept) {
                sum += rho * c.z * (c.z / ((c.d - origin) - mu));
            }
            return sum;
        };
        const double half = 0.5 * (right - left);
        const bool from_left = j + 1 == k || secular(left, half) > 0.0;
        const double origin = from_left ? left : right;
        double low = from_left ? 0.0 : -half;
        double high = from_left ? (j + 1 == k ? rho * weight : half) : 0.0;
        for (int step = 0; step < 1100; ++step) {
            const double middle = 0.5 * low + 0.5 * high;
            if (middle <= low || middle >= high) {
                break;
            }
            (secular(origin, middle) > 0.0 ? high : low) = middle;
        }
        const double mu = from_left ? (high == 0.0 ? low : high) : (low == 0.0 ? high : low);
        roots[j] = origin + mu;
        for (std::size_t i = 0; i < k; ++i) {
            delta[i][j] = (kept[i].d - origin) - mu;
        }
    }
    // The weights for which the computed roots are exact (Gu and Eisenstat).
    std::vector<double> z(k);
    for (std::size_t i = 0; i < k; ++i) {
        double product_value = -delta[i].back() / rho;
        for (std::size_t j = 0; j + 1 < k; ++j) {
            const double other = j < i ? kept[j].d : kept.at(j + 1).d;
            product_value *= delta[i][j] / (kept[i].d - other);
        }
        z[i] = std::copysign(std::sqrt(std::abs(product_value)), kept[i].z);
    }
    for (std::size_t j = 0; j < k; ++j) {
        std::vector<double> x(k);
        double length = 0.0;
        for (std::size_t i = 0; i < k; ++i) {
            x[i] = z[i] / delta[i][j];
            length = std::hypot(length, x[i]);
        }
        std::vector<double> q(n, 0.0);
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t t = 0; t < n; ++t) {
                q[t] += kept[i].q[t] * (x[i] / length);
            }
        }
        if (!std::isfinite(length) || length == 0.0) {
            return make_error<Real>(MathError::not_converged);
        }
        out.values.push_back(roots[j]);
        out.vectors.push_back(std::move(q));
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return out.values[i]; });
    Real sorted;
    for (const std::size_t i : order) {
        sorted.values.push_back(out.values[i]);
        sorted.vectors.push_back(std::move(out.vectors[i]));
    }
    return sorted;
}

}  // namespace

auto sturm_count(std::span<const double> diagonal, std::span<const double> off, double x)
    -> Result<std::size_t> {
    if (!valid_tridiagonal(diagonal, off) || std::isnan(x)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return below(diagonal, off, x);
}

auto bisection_eigenvalues(std::span<const double> diagonal, std::span<const double> off, std::size_t first,
                           std::size_t count) -> Result<std::vector<double>> {
    if (!valid_tridiagonal(diagonal, off) || count == 0 || first >= diagonal.size() ||
        count > diagonal.size() - first) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return bisect(diagonal, off, first, count);
}

auto tridiagonal_eigenpairs(std::span<const double> diagonal, std::span<const double> off, std::size_t first,
                            std::size_t count) -> Result<EigenSpectrum> {
    const auto values = bisection_eigenvalues(diagonal, off, first, count);
    if (!values || diagonal.size() > kMaxDenseSize * 5) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const std::size_t n = diagonal.size();
    const double norm = gershgorin(diagonal, off);
    std::mt19937_64 random(1);
    EigenSpectrum out;
    std::vector<std::vector<double>> found;
    std::size_t cluster = 0;  // index of the first vector of the current cluster
    double used = 0.0;
    for (std::size_t j = 0; j < values->size(); ++j) {
        const double value = (*values)[j];
        if (j > 0 && value - (*values).at(j - 1) > 1e-3 * norm) {
            cluster = j;
        }
        // Equal shifts would give equal vectors: separate them by a few ulps.
        double shift = value;
        if (j > cluster && shift <= used + 4.0 * kEps * norm) {
            shift = used + 4.0 * kEps * norm;
        }
        used = shift;
        std::vector<double> x(n);
        for (double& v : x) {
            v = static_cast<double>(random() >> 11) * 0x1p-53 - 0.5;
        }
        bool done = false;
        for (int step = 0; step < 8 && !done; ++step) {
            x = shifted_solve(diagonal, off, shift, std::move(x));
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t i = cluster; i < found.size(); ++i) {
                    const double p = std::inner_product(x.begin(), x.end(), found[i].begin(), 0.0);
                    for (auto&& [a, b] : std::views::zip(x, found[i])) {
                        a -= p * b;
                    }
                }
                double length = 0.0;
                for (const double v : x) {
                    length = std::hypot(length, v);
                }
                if (length == 0.0 || !std::isfinite(length)) {
                    return make_error<EigenSpectrum>(MathError::not_converged);
                }
                for (double& v : x) {
                    v /= length;
                }
            }
            done = step > 0 && tridiagonal_pair(diagonal, off, value, x).residual <=
                                   32.0 * std::sqrt(static_cast<double>(n)) * kEps * norm +
                                       std::numeric_limits<double>::min();
        }
        if (!done) {
            return make_error<EigenSpectrum>(MathError::not_converged);
        }
        out.pairs.push_back(tridiagonal_pair(diagonal, off, value, x));
        found.push_back(std::move(x));
    }
    out.complete = count == n;
    return out;
}

auto divide_and_conquer(std::span<const double> diagonal, std::span<const double> off) -> Result<EigenSpectrum> {
    if (!valid_tridiagonal(diagonal, off) || diagonal.size() > kMaxDenseSize) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const auto real = conquer({diagonal.begin(), diagonal.end()}, off);
    if (!real) {
        return make_error<EigenSpectrum>(real.error());
    }
    EigenSpectrum out{.complete = true};
    for (const auto [value, x] : std::views::zip(real->values, real->vectors)) {
        out.pairs.push_back(tridiagonal_pair(diagonal, off, value, x));
    }
    return out;
}

// --- Inertia -------------------------------------------------------------------

namespace {

// The number of negative eigenvalues of the Hermitian m, by Bunch-Kaufman pivoting.
auto negative_count(DenseMatrix m) -> Result<std::size_t> {
    const std::size_t n = m.rows();
    const double floor = static_cast<double>(n) * kEps * frobenius(m);
    const double alpha = (1.0 + std::sqrt(17.0)) / 8.0;
    std::size_t negative = 0;
    const auto swap = [&](std::size_t i, std::size_t j) {
        if (i != j) {
            std::ranges::swap_ranges(m.row(i), m.row(j));
            for (std::size_t r = 0; r < n; ++r) {
                std::swap(m(r, i), m(r, j));
            }
        }
    };
    // The largest off-diagonal entry of column j among the rows from k.
    const auto largest = [&](std::size_t k, std::size_t j) {
        std::pair<double, std::size_t> best{0.0, j};
        for (std::size_t i = k; i < n; ++i) {
            if (i != j && std::abs(m(i, j)) > best.first) {
                best = {std::abs(m(i, j)), i};
            }
        }
        return best;
    };
    std::size_t k = 0;
    while (k < n) {
        const auto [lambda, r] = largest(k, k);
        const double a = std::abs(m(k, k));
        bool pair = false;
        if (a < alpha * lambda) {
            const double sigma = largest(k, r).first;
            if (a * sigma >= alpha * lambda * lambda) {
            } else if (std::abs(m(r, r)) >= alpha * sigma) {
                swap(k, r);
            } else {
                swap(k + 1, r);
                pair = true;
            }
        }
        if (!pair) {
            const double d = m(k, k).real();
            if (std::abs(d) <= floor) {
                return make_error<std::size_t>(MathError::undefined_value);
            }
            negative += d < 0.0 ? 1 : 0;
            for (std::size_t i = k + 1; i < n; ++i) {
                const ComplexDouble l = m(i, k) / d;
                for (std::size_t j = k + 1; j < n; ++j) {
                    m(i, j) -= l * m(k, j);
                }
            }
            ++k;
            continue;
        }
        const std::size_t s = k + 1;
        const double d11 = m(k, k).real();
        const double d22 = m(s, s).real();
        const ComplexDouble d21 = m(s, k);
        const double det = d11 * d22 - std::norm(d21);
        if (std::abs(det) <= floor * (std::abs(d11) + std::abs(d22) + std::abs(d21))) {
            return make_error<std::size_t>(MathError::undefined_value);
        }
        negative += det < 0.0 ? 1 : (d11 + d22 < 0.0 ? 2 : 0);
        for (std::size_t i = k + 2; i < n; ++i) {
            const ComplexDouble x = m(i, k);
            const ComplexDouble y = m(i, s);
            const ComplexDouble l1 = (x * d22 - y * d21) / det;
            const ComplexDouble l2 = (y * d11 - x * std::conj(d21)) / det;
            for (std::size_t j = k + 2; j < n; ++j) {
                m(i, j) -= l1 * m(k, j) + l2 * m(s, j);
            }
        }
        k += 2;
    }
    return negative;
}

}  // namespace

auto inertia_below(const DenseMatrix& a, double sigma) -> Result<std::size_t> {
    if (!square(a) || a.rows() > kMaxDenseSize || !hermitian_entries(a) || !std::isfinite(sigma)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    DenseMatrix m = a;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        m(i, i) -= sigma;
    }
    if (!std::isfinite(frobenius(m))) {
        return make_error<std::size_t>(MathError::overflow);
    }
    return negative_count(std::move(m));
}

auto inertia_below(const DenseMatrix& a, const DenseMatrix& b, double sigma) -> Result<std::size_t> {
    if (!square(a) || a.rows() > kMaxDenseSize || !hermitian_entries(a) || !square(b) || b.rows() != a.rows() ||
        !hermitian_entries(b) || !std::isfinite(sigma)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto definite = negative_count(b);
    if (!definite || *definite != 0) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    DenseMatrix m = a;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        axpy(-sigma, b.row(i), m.row(i));
    }
    if (!std::isfinite(frobenius(m))) {
        return make_error<std::size_t>(MathError::overflow);
    }
    return negative_count(std::move(m));
}

}  // namespace nimblecas
