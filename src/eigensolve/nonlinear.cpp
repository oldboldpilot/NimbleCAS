// Polynomial and nonlinear eigenproblems and pseudospectra of nimblecas.eigensolve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eigensolve;

import std;
import nimblecas.core;

namespace nimblecas {

using namespace eigen_detail;

namespace {

// |P(z) x| relative to the size of its terms, for a unit vector x. Large |z| is handled through
// P(z) / z^d so that the powers cannot overflow.
auto backward_error(std::span<const DenseMatrix> a, ComplexDouble z, std::span<const ComplexDouble> x) -> double {
    const bool big = std::abs(z) > 1.0;
    const ComplexDouble w = big ? 1.0 / z : z;
    ComplexVector sum(x.size());
    double size = 0.0;
    for (std::size_t step = 0; step < a.size(); ++step) {
        const DenseMatrix& c = big ? a[step] : a.subspan(a.size() - 1 - step).front();
        for (std::size_t i = 0; i < x.size(); ++i) {
            ComplexDouble y{};
            for (const auto [entry, v] : std::views::zip(c.row(i), x)) {
                y += entry * v;
            }
            sum[i] = sum[i] * w + y;
        }
        size = size * std::abs(w) + frobenius(c);
    }
    return size > 0.0 ? norm2(sum) / size : 0.0;
}

}  // namespace

auto polynomial_eigen(std::span<const DenseMatrix> coefficients) -> Result<PolynomialSpectrum> {
    using Out = PolynomialSpectrum;
    if (coefficients.size() < 2 || !square(coefficients.front())) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = coefficients.front().rows();
    const std::size_t degree = coefficients.size() - 1;
    if (degree > kMaxDenseSize || n * degree > kMaxDenseSize ||
        !std::ranges::all_of(coefficients,
                             [&](const DenseMatrix& c) { return square(c) && c.rows() == n; })) {
        return make_error<Out>(MathError::domain_error);
    }
    // Fan, Lin and Van Dooren: balance the first and last coefficients.
    const double first = frobenius(coefficients.front());
    const double last = frobenius(coefficients.back());
    double gamma = first > 0.0 && last > 0.0 ? std::pow(first / last, 1.0 / static_cast<double>(degree)) : 1.0;
    gamma = std::isfinite(gamma) && gamma > 0.0 ? gamma : 1.0;
    std::vector<DenseMatrix> scaled;
    double power = 1.0;
    double largest = 0.0;
    for (const auto& c : coefficients) {
        DenseMatrix m = c;
        for (std::size_t i = 0; i < n; ++i) {
            scale(m.row(i), power);
        }
        largest = std::max(largest, frobenius(m));
        scaled.push_back(std::move(m));
        power *= gamma;
    }
    if (!(largest > 0.0) || !std::isfinite(largest)) {
        return make_error<Out>(largest == 0.0 ? MathError::domain_error : MathError::overflow);
    }
    for (auto& m : scaled) {
        for (std::size_t i = 0; i < n; ++i) {
            scale(m.row(i), 1.0 / largest);
        }
    }
    // L0 z = mu L1 z with z = [x; mu x; ...].
    const std::size_t size = n * degree;
    DenseMatrix l0(size, size);
    DenseMatrix l1 = DenseMatrix::identity(size);
    for (std::size_t i = 0; i + n < size; ++i) {
        l0(i, i + n) = 1.0;
    }
    const std::size_t corner = size - n;
    for (std::size_t block = 0; block < degree; ++block) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                l0(corner + i, block * n + j) = -scaled[block](i, j);
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            l1(corner + i, corner + j) = scaled.back()(i, j);
        }
    }
    // Of a few shifts on a circle, the one furthest from an eigenvalue by its pivots.
    ComplexDouble shift{};
    Lu best;
    double quality = 0.0;
    for (const double angle : {0.7, 2.3, 3.9, 5.5, 1.4}) {
        const ComplexDouble sigma = std::polar(1.0 + 0.1 * angle, angle);
        DenseMatrix m = l0;
        for (std::size_t i = 0; i < size; ++i) {
            axpy(-sigma, l1.row(i), m.row(i));
        }
        auto lu = Lu::factor(std::move(m), false);
        if (!lu) {
            continue;
        }
        double low = std::numeric_limits<double>::infinity();
        double high = 0.0;
        for (std::size_t i = 0; i < size; ++i) {
            low = std::min(low, std::abs(lu->lu(i, i)));
            high = std::max(high, std::abs(lu->lu(i, i)));
        }
        if (low / high > quality) {
            quality = low / high;
            shift = sigma;
            best = std::move(*lu);
        }
    }
    if (!(quality > 1e-13)) {
        return make_error<Out>(MathError::domain_error);
    }
    DenseMatrix c(size, size);
    for (std::size_t j = 0; j < size; ++j) {
        ComplexVector column(size);
        for (std::size_t i = 0; i < size; ++i) {
            column[i] = l1(i, j);
        }
        const ComplexVector y = best.solve(column);
        for (std::size_t i = 0; i < size; ++i) {
            c(i, j) = y[i];
        }
    }
    const auto eigen = general_eigen(c);
    if (!eigen) {
        return make_error<Out>(eigen.error());
    }
    Out out;
    const double zero = static_cast<double>(size) * kEps * frobenius(c);
    for (const auto& pair : eigen->pairs) {
        if (std::abs(pair.value) <= zero) {
            ++out.infinite;
            continue;
        }
        const ComplexDouble value = gamma * (shift + 1.0 / pair.value);
        if (!finite(value)) {
            ++out.infinite;
            continue;
        }
        EigenPair best_pair{.value = value, .vector = {}, .residual = std::numeric_limits<double>::infinity()};
        for (std::size_t block = 0; block < degree; ++block) {
            const auto part = std::span(pair.vector).subspan(block * n, n);
            ComplexVector x(part.begin(), part.end());
            const double length = norm2(x);
            if (!(length > 0.0)) {
                continue;
            }
            scale(x, 1.0 / length);
            const double error = backward_error(coefficients, value, x);
            if (error < best_pair.residual) {
                best_pair.vector = std::move(x);
                best_pair.residual = error;
            }
        }
        // Rounding leaves about 1e-16 of an eigenvalue 0, whose error is not small beside the terms
        // z^i Ai when they vanish with z. Then 0 itself is the better answer.
        if (std::abs(value) <= 1e-12 * gamma && !best_pair.vector.empty()) {
            const double at_zero = backward_error(coefficients, 0.0, best_pair.vector);
            if (at_zero < best_pair.residual) {
                best_pair.value = 0.0;
                best_pair.residual = at_zero;
            }
        }
        if (!(best_pair.residual <= 1e-8)) {
            return make_error<Out>(MathError::not_converged);
        }
        out.pairs.push_back(std::move(best_pair));
    }
    return out;
}

auto quadratic_eigen(const DenseMatrix& m, const DenseMatrix& c, const DenseMatrix& k)
    -> Result<PolynomialSpectrum> {
    const std::array coefficients{k, c, m};
    return polynomial_eigen(coefficients);
}

namespace {

auto evaluate(const MatrixFunction& t, ComplexDouble z, std::size_t n) -> Result<DenseMatrix> {
    DenseMatrix m = t(z);
    if (!square(m) || (n != 0 && m.rows() != n) || m.rows() > kMaxDenseSize) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    return m;
}

auto apply_dense(const DenseMatrix& m, std::span<const ComplexDouble> x) -> ComplexVector {
    ComplexVector y(m.rows());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (const auto [c, v] : std::views::zip(m.row(i), x)) {
            y[i] += c * v;
        }
    }
    return y;
}

}  // namespace

auto nonlinear_newton(const MatrixFunction& t, const MatrixFunction& derivative, ComplexDouble start,
                      const EigenOptions& options) -> Result<EigenPair> {
    if (!t || !derivative || !finite(start) || !(options.tolerance > 0.0 && options.tolerance < 1.0)) {
        return make_error<EigenPair>(MathError::domain_error);
    }
    auto m = evaluate(t, start, 0);
    if (!m) {
        return make_error<EigenPair>(m.error());
    }
    const std::size_t n = m->rows();
    const auto svd = jacobi_svd(*m);
    if (!svd) {
        return make_error<EigenPair>(svd.error());
    }
    ComplexVector x(n);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = svd->v(i, n - 1);
    }
    const ComplexVector normal = x;
    ComplexDouble z = start;
    // The size of T: at the start, and of z T'. |T(z)| itself vanishes with a 1 x 1 T.
    double size_of = frobenius(*m);
    for (std::size_t it = 0; it < options.max_iterations; ++it) {
        const auto d = evaluate(derivative, z, n);
        if (!d) {
            return make_error<EigenPair>(d.error());
        }
        size_of = std::max(size_of, frobenius(*d) * (1.0 + std::abs(z)));
        const ComplexVector residual = apply_dense(*m, x);
        const ComplexVector slope = apply_dense(*d, x);
        DenseMatrix bordered(n + 1, n + 1);
        for (std::size_t i = 0; i < n; ++i) {
            std::ranges::copy(m->row(i), bordered.row(i).begin());
            bordered(i, n) = slope[i];
            bordered(n, i) = std::conj(normal[i]);
        }
        ComplexVector rhs(n + 1);
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = -residual[i];
        }
        rhs.back() = 1.0 - dot(normal, x);
        const auto lu = Lu::factor(std::move(bordered), true);
        if (!lu) {
            return make_error<EigenPair>(lu.error());
        }
        const ComplexVector step = lu->solve(rhs);
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += step[i];
        }
        z += step.back();
        if (!finite(z) || !finite(x)) {
            break;
        }
        m = evaluate(t, z, n);
        if (!m) {
            return make_error<EigenPair>(m.error());
        }
        const double error = size_of > 0.0 ? norm2(apply_dense(*m, x)) / (size_of * norm2(x)) : 0.0;
        if (error <= options.tolerance && std::abs(step.back()) <= std::sqrt(options.tolerance) * (1.0 + std::abs(z))) {
            scale(x, 1.0 / norm2(x));
            return EigenPair{.value = z, .vector = std::move(x), .residual = error};
        }
    }
    return make_error<EigenPair>(MathError::not_converged);
}

auto winding_count(const MatrixFunction& t, ComplexDouble centre, double radius) -> Result<std::size_t> {
    if (!t || !finite(centre) || !std::isfinite(radius) || !(radius > 0.0)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    std::size_t n = 0;
    std::optional<MathError> failed;
    std::size_t evaluations = 0;
    const auto phase = [&](double angle) -> ComplexDouble {
        const auto m = evaluate(t, centre + std::polar(radius, angle), n);
        if (!m) {
            failed = m.error();
            return 1.0;
        }
        n = m->rows();
        const auto lu = Lu::factor(*m, false);
        if (!lu) {
            failed = MathError::not_converged;  // a zero of det on the circle
            return 1.0;
        }
        ++evaluations;
        return lu->determinant_phase();
    };
    const ComplexDouble at_zero = phase(0.0);
    if (failed) {
        return make_error<std::size_t>(*failed);
    }
    // One pass over `segments` parts of the circle. A part counts as resolved when the argument
    // turns by at most 1 radian over it; the others are halved until they are.
    struct Pass {
        double turns = 0.0;
        bool resolved = false;  // most parts needed no halving
    };
    struct Point {
        double angle;
        ComplexDouble phase;
        bool halved = false;
    };
    std::mt19937_64 random(20260731);
    constexpr double whole = 2.0 * std::numbers::pi;
    const auto pass = [&](std::size_t segments) {
        // The parts have unequal lengths. With equal ones a turn of 2 pi for each, as for
        // z^segments on the unit circle, looks like no turn at all.
        std::vector<Point> ahead{{whole, at_zero}};
        for (std::size_t j = segments - 1; j > 0 && !failed; --j) {
            const double jitter = static_cast<double>(random() >> 11) * 0x1p-54 - 0.25;
            const double angle = whole * (static_cast<double>(j) + jitter) / static_cast<double>(segments);
            ahead.push_back({angle, phase(angle)});
        }
        Pass out;
        double total = 0.0;
        std::size_t halved = 0;
        Point here{0.0, at_zero};
        while (!ahead.empty() && !failed) {
            const Point next = ahead.back();
            const double turn = std::arg(next.phase / here.phase);
            if (std::abs(turn) <= 1.0) {
                total += turn;
                here = next;
                ahead.pop_back();
                continue;
            }
            if (next.angle - here.angle < 1e-10 || evaluations > 200000) {
                failed = MathError::not_converged;
                break;
            }
            if (!next.halved) {
                ++halved;
                ahead.back().halved = true;
            }
            const double middle = 0.5 * (here.angle + next.angle);
            ahead.push_back({middle, phase(middle), true});
        }
        out.turns = std::round(total / whole);
        out.resolved = 4 * halved <= segments;
        return out;
    };
    // Two passes in a row, on different points and the second twice as fine, must be resolved and
    // agree.
    std::optional<double> before;
    for (std::size_t segments = std::max<std::size_t>(128, 16 * n); evaluations + segments <= 200000; segments *= 2) {
        const Pass now = pass(segments);
        if (failed) {
            return make_error<std::size_t>(*failed);
        }
        if (now.resolved && before == now.turns) {
            // A negative number of turns means poles inside.
            return now.turns < 0.0 ? make_error<std::size_t>(MathError::domain_error)
                                   : Result<std::size_t>{static_cast<std::size_t>(now.turns)};
        }
        before = now.resolved ? std::optional{now.turns} : std::nullopt;
    }
    return make_error<std::size_t>(MathError::not_converged);
}

auto contour_eigen(const MatrixFunction& t, ComplexDouble centre, double radius, const EigenOptions& options)
    -> Result<EigenSpectrum> {
    if (!(options.tolerance > 0.0 && options.tolerance < 1.0)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const auto counted = winding_count(t, centre, radius);
    if (!counted) {
        return make_error<EigenSpectrum>(counted.error());
    }
    const std::size_t count = *counted;
    if (count == 0) {
        return EigenSpectrum{};
    }
    const std::size_t n = t(centre + radius).rows();
    const std::size_t probes = std::min(n, count + 4);
    const std::size_t blocks = count <= n ? 1 : count / n + 2;
    if (blocks * n > kMaxDenseSize || blocks > 32) {
        return make_error<EigenSpectrum>(MathError::not_implemented);
    }
    std::mt19937_64 random(options.seed);
    std::vector<ComplexVector> v(probes, ComplexVector(n));
    for (auto& column : v) {
        for (ComplexDouble& z : column) {
            z = static_cast<double>(random() >> 11) * 0x1p-52 - 1.0;
        }
    }
    double size_of = 0.0;  // the largest |T| on the circle
    for (std::size_t nodes = 64; nodes <= 2048; nodes *= 2) {
        // moments[p](i, j) = the contour integral of ((z - c) / r)^p T(z)^{-1} V.
        std::vector<DenseMatrix> moments(2 * blocks, DenseMatrix(n, probes));
        for (std::size_t q = 0; q < nodes; ++q) {
            const ComplexDouble w = std::polar(1.0, 2.0 * std::numbers::pi * (static_cast<double>(q) + 0.5) /
                                                  static_cast<double>(nodes));
            const auto m = evaluate(t, centre + radius * w, n);
            if (!m) {
                return make_error<EigenSpectrum>(m.error());
            }
            size_of = std::max(size_of, frobenius(*m));
            const auto lu = Lu::factor(*m, false);
            if (!lu) {
                return make_error<EigenSpectrum>(MathError::not_converged);
            }
            for (std::size_t j = 0; j < probes; ++j) {
                const ComplexVector y = lu->solve(v[j]);
                ComplexDouble factor = radius * w / static_cast<double>(nodes);
                for (auto& moment : moments) {
                    for (std::size_t i = 0; i < n; ++i) {
                        moment(i, j) += factor * y[i];
                    }
                    factor *= w;
                }
            }
        }
        DenseMatrix b0(blocks * n, blocks * probes);
        DenseMatrix b1(blocks * n, blocks * probes);
        for (std::size_t row = 0; row < blocks; ++row) {
            for (std::size_t col = 0; col < blocks; ++col) {
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < probes; ++j) {
                        b0(row * n + i, col * probes + j) = moments.at(row + col)(i, j);
                        b1(row * n + i, col * probes + j) = moments.at(row + col + 1)(i, j);
                    }
                }
            }
        }
        const auto svd = jacobi_svd(b0);
        if (!svd) {
            return make_error<EigenSpectrum>(svd.error());
        }
        if (svd->values.size() < count || !(svd->values.at(count - 1) > 1e-12 * svd->values.front())) {
            continue;
        }
        DenseMatrix u(blocks * n, count);
        DenseMatrix right(blocks * probes, count);
        for (std::size_t j = 0; j < count; ++j) {
            for (std::size_t i = 0; i < u.rows(); ++i) {
                u(i, j) = svd->u(i, j);
            }
            for (std::size_t i = 0; i < right.rows(); ++i) {
                right(i, j) = svd->v(i, j) / svd->values[j];
            }
        }
        const auto eigen = general_eigen(product(adjoint(u), product(b1, right)));
        if (!eigen) {
            return make_error<EigenSpectrum>(eigen.error());
        }
        EigenSpectrum out{.iterations = nodes};
        for (const auto& pair : eigen->pairs) {
            const ComplexDouble z = centre + radius * pair.value;
            const ComplexVector full = apply_dense(u, pair.vector);
            ComplexVector x(full.begin(), full.begin() + static_cast<std::ptrdiff_t>(n));
            const double length = norm2(x);
            const auto m = evaluate(t, z, n);
            if (std::abs(pair.value) > 1.0 || !(length > 0.0) || !m) {
                break;
            }
            scale(x, 1.0 / length);
            const double error = size_of > 0.0 ? norm2(apply_dense(*m, x)) / size_of : 0.0;
            if (!(error <= std::max(options.tolerance, 1e-9))) {
                break;
            }
            out.pairs.push_back({.value = z, .vector = std::move(x), .residual = error});
        }
        if (out.pairs.size() == count) {
            return out;
        }
    }
    return make_error<EigenSpectrum>(MathError::not_converged);
}

// --- Pseudospectra ---------------------------------------------------------------

namespace {

auto sigma_min(const DenseMatrix& a, ComplexDouble z) -> Result<double> {
    DenseMatrix m = a;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        scale(m.row(i), -1.0);
        m(i, i) += z;
    }
    const auto svd = jacobi_svd(m);
    if (!svd) {
        return make_error<double>(svd.error());
    }
    return svd->values.back();
}

auto eigenvalues_of(const DenseMatrix& a) -> Result<ComplexVector> {
    const auto s = schur_decomposition(a);
    if (!s) {
        return make_error<ComplexVector>(s.error());
    }
    ComplexVector out;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        out.push_back(s->t(i, i));
    }
    return out;
}

// [p, q; r, s] of equal blocks.
auto blocks_of(const DenseMatrix& p, const DenseMatrix& q, const DenseMatrix& r, const DenseMatrix& s)
    -> DenseMatrix {
    const std::size_t n = p.rows();
    DenseMatrix m(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        std::ranges::copy(p.row(i), m.row(i).begin());
        std::ranges::copy(q.row(i), m.row(i).subspan(n).begin());
        std::ranges::copy(r.row(i), m.row(n + i).begin());
        std::ranges::copy(s.row(i), m.row(n + i).subspan(n).begin());
    }
    return m;
}

auto times_identity(std::size_t n, ComplexDouble c) -> DenseMatrix {
    DenseMatrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m(i, i) = c;
    }
    return m;
}

// a_scale A + shift I.
auto affine(const DenseMatrix& a, ComplexDouble a_scale, ComplexDouble shift) -> DenseMatrix {
    DenseMatrix m = a;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        scale(m.row(i), a_scale);
        m(i, i) += shift;
    }
    return m;
}

// The criss-cross iteration. `outward(u)` is the largest distance reached at position u (a height
// or an angle), `crossings(x)` the positions where the level curve of distance x can cross it, and
// `at(x, u)` the point. Every component of the pseudospectrum holds an eigenvalue, so the curve of
// the current distance meets every part that reaches further.
struct Sweep {
    std::function<Result<double>(double)> outward;
    std::function<Result<std::vector<double>>(double)> crossings;
    std::function<ComplexDouble(double, double)> at;
    bool circular;
};

auto criss_cross(const DenseMatrix& a, double eps, double start, const Sweep& sweep, double size)
    -> Result<double> {
    auto first = sweep.outward(start);
    if (!first) {
        return first;
    }
    double best = *first;
    for (int it = 0; it < 100; ++it) {
        auto cuts = sweep.crossings(best);
        if (!cuts) {
            return make_error<double>(cuts.error());
        }
        std::ranges::sort(*cuts);
        if (sweep.circular) {
            if (cuts->empty()) {
                *cuts = {0.0, 0.5 * std::numbers::pi, std::numbers::pi, 1.5 * std::numbers::pi};
            }
            cuts->push_back(cuts->front() + 2.0 * std::numbers::pi);
        }
        double reached = best;
        for (std::size_t j = 0; j + 1 < cuts->size(); ++j) {
            const double middle = 0.5 * ((*cuts)[j] + cuts->at(j + 1));
            const auto s = sigma_min(a, sweep.at(best, middle));
            if (!s) {
                return s;
            }
            if (*s < eps) {
                const auto further = sweep.outward(middle);
                if (!further) {
                    return further;
                }
                reached = std::max(reached, *further);
            }
        }
        if (reached <= best + 1e-12 * size) {
            return reached;
        }
        best = reached;
    }
    return make_error<double>(MathError::not_converged);
}

// The largest real x among the candidates whose point lies in the pseudospectrum.
auto furthest(const DenseMatrix& a, double eps, double size, const DenseMatrix& companion,
              const std::function<ComplexDouble(double)>& point) -> Result<double> {
    const auto values = eigenvalues_of(companion);
    if (!values) {
        return make_error<double>(values.error());
    }
    std::vector<double> candidates;
    for (const ComplexDouble z : *values) {
        if (std::abs(z.imag()) <= 1e-6 * size) {
            candidates.push_back(z.real());
        }
    }
    std::ranges::sort(candidates, std::greater{});
    for (const double x : candidates) {
        const auto s = sigma_min(a, point(x));
        if (!s) {
            return s;
        }
        if (*s <= eps * (1.0 + 1e-6) + 16.0 * kEps * size) {
            return x;
        }
    }
    return make_error<double>(MathError::not_converged);
}

auto pseudo_input(const DenseMatrix& a, double eps) -> bool {
    return square(a) && a.rows() <= 100 && std::isfinite(eps) && eps > 0.0 && frobenius(a) < 1e100 &&
           eps < 1e100;
}

}  // namespace

auto smallest_singular_value(const DenseMatrix& a, ComplexDouble z) -> Result<double> {
    if (!square(a) || !finite(z)) {
        return make_error<double>(MathError::domain_error);
    }
    return sigma_min(a, z);
}

auto pseudospectrum(const DenseMatrix& a, ComplexDouble lower_left, ComplexDouble upper_right, std::size_t nx,
                    std::size_t ny) -> Result<PseudospectrumGrid> {
    using Out = PseudospectrumGrid;
    const ComplexDouble span = upper_right - lower_left;
    if (!square(a) || !finite(lower_left) || !finite(upper_right) || !finite(span) || !(span.real() > 0.0) ||
        !(span.imag() > 0.0) || nx < 2 || ny < 2 || nx > 250000 / ny) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    for (std::size_t i = 0; i < nx; ++i) {
        out.real.push_back(lower_left.real() + span.real() * static_cast<double>(i) / static_cast<double>(nx - 1));
    }
    for (std::size_t j = 0; j < ny; ++j) {
        out.imaginary.push_back(lower_left.imag() +
                                span.imag() * static_cast<double>(j) / static_cast<double>(ny - 1));
    }
    for (const double y : out.imaginary) {
        for (const double x : out.real) {
            const auto s = sigma_min(a, {x, y});
            if (!s) {
                return make_error<Out>(s.error());
            }
            out.sigma.push_back(*s);
        }
    }
    return out;
}

auto pseudospectral_abscissa(const DenseMatrix& a, double eps) -> Result<double> {
    if (!pseudo_input(a, eps)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto values = eigenvalues_of(a);
    if (!values) {
        return make_error<double>(values.error());
    }
    const std::size_t n = a.rows();
    const double size = frobenius(a) + eps;
    const DenseMatrix star = adjoint(a);
    const DenseMatrix coupling = times_identity(n, eps);
    const Sweep sweep{
        .outward =
            [&](double y) {
                const auto m = blocks_of(affine(a, 1.0, ComplexDouble{0.0, -y}), coupling, coupling,
                                         affine(star, 1.0, ComplexDouble{0.0, y}));
                return furthest(a, eps, size, m, [y](double x) { return ComplexDouble{x, y}; });
            },
        .crossings = [&](double x) -> Result<std::vector<double>> {
            const auto m = blocks_of(affine(a, 1.0, -x), coupling, times_identity(n, -eps),
                                     affine(star, -1.0, x));
            const auto found = eigenvalues_of(m);
            if (!found) {
                return make_error<std::vector<double>>(found.error());
            }
            std::vector<double> ys;
            for (const ComplexDouble z : *found) {
                if (std::abs(z.real()) <= 1e-6 * size) {
                    ys.push_back(z.imag());
                }
            }
            return ys;
        },
        .at = [](double x, double y) { return ComplexDouble{x, y}; },
        .circular = false};
    const auto rightmost = std::ranges::max(*values, {}, [](ComplexDouble z) { return z.real(); });
    return criss_cross(a, eps, rightmost.imag(), sweep, size);
}

auto pseudospectral_radius(const DenseMatrix& a, double eps) -> Result<double> {
    if (!pseudo_input(a, eps)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto values = eigenvalues_of(a);
    if (!values) {
        return make_error<double>(values.error());
    }
    const std::size_t n = a.rows();
    const double size = frobenius(a) + eps;
    const DenseMatrix star = adjoint(a);
    const Sweep sweep{
        .outward =
            [&](double angle) {
                const ComplexDouble back = std::polar(1.0, -angle);
                const ComplexDouble on = std::polar(1.0, angle);
                const auto m = blocks_of(affine(a, back, 0.0), times_identity(n, back * eps),
                                         times_identity(n, on * eps), affine(star, on, 0.0));
                return furthest(a, eps, size, m,
                                [angle](double r) { return std::polar(1.0, angle) * r; });
            },
        .crossings = [&](double r) -> Result<std::vector<double>> {
            // [A, eps; 0, r] w = e^{i angle} [r, 0; eps, A^*] w, solved by shift and invert.
            const DenseMatrix zero(n, n);
            const DenseMatrix left = blocks_of(a, times_identity(n, eps), zero, times_identity(n, r));
            const DenseMatrix right = blocks_of(times_identity(n, r), zero, times_identity(n, eps), star);
            const double sigma = 0.3;
            DenseMatrix m = left;
            for (std::size_t i = 0; i < m.rows(); ++i) {
                axpy(-sigma, right.row(i), m.row(i));
            }
            const auto lu = Lu::factor(std::move(m), true);
            if (!lu) {
                return make_error<std::vector<double>>(lu.error());
            }
            DenseMatrix c(2 * n, 2 * n);
            for (std::size_t j = 0; j < 2 * n; ++j) {
                ComplexVector column(2 * n);
                for (std::size_t i = 0; i < 2 * n; ++i) {
                    column[i] = right(i, j);
                }
                const ComplexVector y = lu->solve(column);
                for (std::size_t i = 0; i < 2 * n; ++i) {
                    c(i, j) = y[i];
                }
            }
            const auto found = eigenvalues_of(c);
            if (!found) {
                return make_error<std::vector<double>>(found.error());
            }
            std::vector<double> angles;
            for (const ComplexDouble nu : *found) {
                const ComplexDouble z = sigma + 1.0 / nu;
                if (finite(z) && std::abs(std::abs(z) - 1.0) <= 1e-6) {
                    const double angle = std::arg(z);
                    angles.push_back(angle < 0.0 ? angle + 2.0 * std::numbers::pi : angle);
                }
            }
            return angles;
        },
        .at = [](double r, double angle) { return std::polar(1.0, angle) * r; },
        .circular = true};
    const auto outermost = std::ranges::max(*values, {}, [](ComplexDouble z) { return std::abs(z); });
    return criss_cross(a, eps, std::arg(outermost), sweep, size);
}

}  // namespace nimblecas
