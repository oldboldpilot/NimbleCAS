// Matrix helpers, Riccati equations, pole placement and linear quadratic design.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.linear_systems;

namespace nimblecas::design {

namespace detail {

// Unchecked: the shapes are validated at the entry points, and results are checked for overflow.
auto mm(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    auto out = lti::zeros(a.rows, b.cols);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t k = 0; k < a.cols; ++k) {
            for (std::size_t j = 0; j < b.cols; ++j) {
                out.ref(i, j) += a.at(i, k) * b.at(k, j);
            }
        }
    }
    return out;
}

auto ms(const RealMatrix& a, const RealMatrix& b, double f) -> RealMatrix {
    auto out = a;
    std::ranges::transform(a.values, b.values, out.values.begin(),
                           [f](double x, double y) { return x + f * y; });
    return out;
}

auto tr(const RealMatrix& a) -> RealMatrix {
    auto out = lti::zeros(a.cols, a.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out.ref(j, i) = a.at(i, j);
        }
    }
    return out;
}

auto scaled(RealMatrix a, double f) -> RealMatrix {
    for (double& v : a.values) {
        v *= f;
    }
    return a;
}

auto norm(const RealMatrix& a) -> double {
    double sum = 0.0;
    for (const double v : a.values) {
        sum = std::hypot(sum, v);
    }
    return sum;
}

auto good(const RealMatrix& a, std::size_t rows, std::size_t cols) -> bool {
    return a.rows == rows && a.cols == cols && a.values.size() == rows * cols &&
           std::ranges::all_of(a.values, [](double v) { return std::isfinite(v); });
}

auto part(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows, std::size_t cols)
    -> RealMatrix {
    auto out = lti::zeros(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out.ref(i, j) = a.at(row + i, col + j);
        }
    }
    return out;
}

auto put(RealMatrix& into, std::size_t row, std::size_t col, const RealMatrix& a) -> void {
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            into.ref(row + i, col + j) = a.at(i, j);
        }
    }
}

auto symmetric(const RealMatrix& a) -> RealMatrix { return scaled(ms(a, tr(a), 1.0), 0.5); }

auto is_symmetric(const RealMatrix& a) -> bool {
    return norm(ms(a, tr(a), -1.0)) <= 1e-10 * norm(a);
}

// Smallest eigenvalue of a symmetric matrix.
auto lowest(const RealMatrix& a) -> std::optional<double> {
    const auto e = lti::eigenvalues(symmetric(a));
    if (!e) {
        return std::nullopt;
    }
    double low = std::numeric_limits<double>::infinity();
    for (const Complex& z : *e) {
        low = std::min(low, z.real());
    }
    return low;
}

auto semidefinite(const RealMatrix& a) -> bool {
    const auto low = lowest(a);
    return is_symmetric(a) && low && *low >= -1e-9 * norm(a);
}

auto definite(const RealMatrix& a) -> bool {
    const auto low = lowest(a);
    return is_symmetric(a) && low && *low > 1e-12 * norm(a);
}

// The minimum-norm least-squares solution of a x = b; nothing when a lacks full column rank.
auto least_squares(const RealMatrix& a, const RealMatrix& b) -> std::optional<RealMatrix> {
    const auto d = lti::thin_svd(a);
    if (!d || d->s.size() < a.cols) {
        return std::nullopt;
    }
    if (a.cols > 0 && !(d->s.back() > 1e-11 * d->s.front())) {
        return std::nullopt;
    }
    auto y = mm(tr(d->u), b);
    for (std::size_t i = 0; i < y.rows; ++i) {
        for (std::size_t j = 0; j < y.cols; ++j) {
            y.ref(i, j) /= d->s[i];
        }
    }
    return mm(d->v, y);
}

auto unstable(const std::vector<Complex>& poles, bool discrete) -> bool {
    return std::ranges::any_of(poles, [discrete](Complex z) {
        return discrete ? !(std::abs(z) < 1.0 - 1e-10) : !(z.real() < -1e-10 * std::abs(z));
    });
}

}  // namespace detail

namespace {

using namespace detail;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

struct Weights {
    RealMatrix s;
    RealMatrix r_bt;  // r^-1 b'
    RealMatrix r_st;  // r^-1 s'
};

auto weights(const RealMatrix& a, const RealMatrix& b, const RealMatrix& q, const RealMatrix& r,
             const RealMatrix& s) -> std::optional<Weights> {
    const std::size_t n = a.rows;
    const std::size_t m = b.cols;
    if (!good(a, n, n) || !good(b, n, m) || !good(q, n, n) || !good(r, m, m) || m == 0 ||
        !is_symmetric(q) || !definite(r)) {
        return std::nullopt;
    }
    Weights out{.s = s.values.empty() ? lti::zeros(n, m) : s, .r_bt = {}, .r_st = {}};
    if (!good(out.s, n, m)) {
        return std::nullopt;
    }
    const auto x = lti::solve(r, tr(b));
    const auto y = lti::solve(r, tr(out.s));
    if (!x || !y) {
        return std::nullopt;
    }
    out.r_bt = *x;
    out.r_st = *y;
    return out;
}

}  // namespace

auto riccati(const RealMatrix& a, const RealMatrix& g, const RealMatrix& q) -> Result<RealMatrix> {
    const std::size_t n = a.rows;
    if (!good(a, n, n) || !good(g, n, n) || !good(q, n, n) || !is_symmetric(g) || !is_symmetric(q) ||
        n > 100) {
        return fail<RealMatrix>(n > 100 ? MathError::not_implemented : MathError::domain_error);
    }
    if (n == 0) {
        return lti::zeros(0, 0);
    }
    auto h = lti::zeros(2 * n, 2 * n);
    put(h, 0, 0, a);
    put(h, 0, n, scaled(g, -1.0));
    put(h, n, 0, scaled(q, -1.0));
    put(h, n, n, scaled(tr(a), -1.0));
    bool settled = false;
    for (int it = 0; it < 100 && !settled; ++it) {
        const auto inverse = lti::solve(h, lti::identity(2 * n));
        if (!inverse) {
            return fail<RealMatrix>();  // an eigenvalue on the imaginary axis
        }
        const double k = std::sqrt(norm(*inverse) / norm(h));
        auto next = ms(scaled(h, 0.5 * k), *inverse, 0.5 / k);
        const double moved = norm(ms(next, h, -1.0));
        h = std::move(next);
        settled = moved <= 1e-10 * norm(h);
    }
    if (!settled) {
        return fail<RealMatrix>();
    }
    auto left = lti::zeros(2 * n, n);
    auto right = lti::zeros(2 * n, n);
    put(left, 0, 0, part(h, 0, n, n, n));
    put(left, n, 0, ms(part(h, n, n, n, n), lti::identity(n), 1.0));
    put(right, 0, 0, scaled(ms(part(h, 0, 0, n, n), lti::identity(n), 1.0), -1.0));
    put(right, n, 0, scaled(part(h, n, 0, n, n), -1.0));
    const auto found = least_squares(left, right);
    if (!found) {
        return fail<RealMatrix>();
    }
    auto x = symmetric(*found);
    // Newton steps recover the digits the sign iteration loses.
    double residual = 0.0;
    for (int it = 0; it < 4; ++it) {
        const auto closed = ms(a, mm(g, x), -1.0);
        const auto res = ms(ms(ms(mm(tr(a), x), mm(x, a), 1.0), mm(x, mm(g, x)), -1.0), q, 1.0);
        const double size = 2.0 * norm(a) * norm(x) + norm(x) * norm(x) * norm(g) + norm(q);
        residual = size > 0.0 ? norm(res) / size : 0.0;
        if (!(residual > 1e-15) || it == 3) {
            break;
        }
        const auto step = lti::lyapunov(tr(closed), symmetric(res));
        if (!step) {
            break;
        }
        x = symmetric(ms(x, *step, 1.0));
    }
    const auto poles = lti::eigenvalues(ms(a, mm(g, x), -1.0));
    if (!poles || unstable(*poles, false) || !(residual <= 1e-7)) {
        return fail<RealMatrix>();
    }
    return x;
}

auto care(const RealMatrix& a, const RealMatrix& b, const RealMatrix& q, const RealMatrix& r,
          const RealMatrix& s) -> Result<RiccatiSolution> {
    const auto w = weights(a, b, q, r, s);
    if (!w) {
        return fail<RiccatiSolution>();
    }
    const auto x = riccati(ms(a, mm(b, w->r_st), -1.0), symmetric(mm(b, w->r_bt)),
                           symmetric(ms(q, mm(w->s, w->r_st), -1.0)));
    if (!x) {
        return fail<RiccatiSolution>(x.error());
    }
    RiccatiSolution out{.x = *x, .gain = ms(mm(w->r_bt, *x), w->r_st, 1.0), .closed_loop_poles = {}};
    const auto poles = lti::eigenvalues(ms(a, mm(b, out.gain), -1.0));
    if (!poles || unstable(*poles, false)) {
        return fail<RiccatiSolution>(MathError::not_converged);
    }
    out.closed_loop_poles = *poles;
    const auto xbs = ms(mm(*x, b), w->s, 1.0);
    const auto res = ms(ms(ms(mm(tr(a), *x), mm(*x, a), 1.0), mm(xbs, out.gain), -1.0), q, 1.0);
    const double size = 2.0 * norm(a) * norm(*x) + norm(xbs) * norm(out.gain) + norm(q);
    out.residual = size > 0.0 ? norm(res) / size : 0.0;
    if (!(out.residual <= 1e-7)) {
        return fail<RiccatiSolution>(MathError::not_converged);
    }
    return out;
}

auto dare(const RealMatrix& a, const RealMatrix& b, const RealMatrix& q, const RealMatrix& r,
          const RealMatrix& s) -> Result<RiccatiSolution> {
    const auto w = weights(a, b, q, r, s);
    if (!w) {
        return fail<RiccatiSolution>();
    }
    const std::size_t n = a.rows;
    auto ak = ms(a, mm(b, w->r_st), -1.0);
    auto gk = symmetric(mm(b, w->r_bt));
    auto hk = symmetric(ms(q, mm(w->s, w->r_st), -1.0));
    if (!semidefinite(hk)) {
        return fail<RiccatiSolution>();
    }
    bool settled = n == 0;
    for (int it = 0; it < 60 && !settled; ++it) {
        const auto system = ms(lti::identity(n), mm(gk, hk), 1.0);
        const auto v1 = lti::solve(system, ak);
        const auto v2 = lti::solve(system, gk);
        if (!v1 || !v2) {
            return fail<RiccatiSolution>();
        }
        const auto step = mm(tr(ak), mm(hk, *v1));
        gk = symmetric(ms(gk, mm(ak, mm(*v2, tr(ak))), 1.0));
        hk = symmetric(ms(hk, step, 1.0));
        ak = mm(ak, *v1);
        settled = norm(step) <= 1e-14 * std::max(norm(hk), 1e-300) || norm(ak) <= 1e-14;
        if (!std::isfinite(norm(hk))) {
            return fail<RiccatiSolution>();
        }
    }
    if (!settled) {
        return fail<RiccatiSolution>();
    }
    RiccatiSolution out{.x = hk, .gain = {}, .closed_loop_poles = {}};
    for (int it = 0;; ++it) {
        const auto weight = ms(r, mm(tr(b), mm(out.x, b)), 1.0);
        const auto cross = ms(mm(tr(b), mm(out.x, a)), tr(w->s), 1.0);
        const auto gain = lti::solve(weight, cross);
        if (!gain) {
            return fail<RiccatiSolution>();
        }
        out.gain = *gain;
        const auto axa = mm(tr(a), mm(out.x, a));
        const auto correction = mm(tr(cross), out.gain);
        const auto res = ms(ms(ms(axa, out.x, -1.0), correction, -1.0), q, 1.0);
        const double size = norm(axa) + norm(out.x) + norm(correction) + norm(q);
        out.residual = size > 0.0 ? norm(res) / size : 0.0;
        if (!(out.residual > 1e-15) || it == 3) {
            break;
        }
        const auto closed = ms(a, mm(b, out.gain), -1.0);
        const auto step = lti::discrete_lyapunov(tr(closed), symmetric(res));
        if (!step) {
            break;
        }
        out.x = symmetric(ms(out.x, *step, 1.0));
    }
    const auto poles = lti::eigenvalues(ms(a, mm(b, out.gain), -1.0));
    if (!poles || unstable(*poles, true)) {
        return fail<RiccatiSolution>();
    }
    out.closed_loop_poles = *poles;
    if (!(out.residual <= 1e-7)) {
        return fail<RiccatiSolution>(MathError::not_converged);
    }
    return out;
}

// --- Pole placement ----------------------------------------------------------------

namespace {

using Vector = std::vector<Complex>;

auto dot(const Vector& a, const Vector& b) -> Complex {
    Complex sum{};
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum += std::conj(a[i]) * b[i];
    }
    return sum;
}

auto length(const Vector& a) -> double { return std::sqrt(std::max(dot(a, a).real(), 0.0)); }

// Adds what v has outside the orthonormal basis, if it is more than `tiny`.
auto extend(std::vector<Vector>& basis, Vector v, double tiny) -> bool {
    for (int twice = 0; twice < 2; ++twice) {
        for (const auto& q : basis) {
            const Complex c = dot(q, v);
            for (std::size_t i = 0; i < v.size(); ++i) {
                v[i] -= c * q[i];
            }
        }
    }
    const double size = length(v);
    if (!(size > tiny)) {
        return false;
    }
    for (auto& x : v) {
        x /= size;
    }
    basis.push_back(std::move(v));
    return true;
}

// An orthonormal basis of the orthogonal complement of the orthonormal vectors.
auto complement(std::vector<Vector> basis, std::size_t n) -> std::vector<Vector> {
    const std::size_t taken = basis.size();
    while (basis.size() < n) {
        // The unit vector with most outside the basis so far.
        std::size_t best = 0;
        double most = -1.0;
        for (std::size_t k = 0; k < n; ++k) {
            double inside = 0.0;
            for (const auto& q : basis) {
                inside += std::norm(q[k]);
            }
            if (1.0 - inside > most) {
                most = 1.0 - inside;
                best = k;
            }
        }
        Vector e(n);
        e[best] = 1.0;
        if (!extend(basis, std::move(e), 1e-8)) {
            break;
        }
    }
    return {basis.begin() + static_cast<std::ptrdiff_t>(taken), basis.end()};
}

auto conjugate_closed(std::span<const Complex> poles) -> bool {
    return std::ranges::all_of(poles, [&](Complex z) {
        return std::isfinite(z.real()) && std::isfinite(z.imag()) &&
               std::ranges::count(poles, z) == std::ranges::count(poles, std::conj(z));
    });
}

// Each pole with a positive imaginary part is followed by its conjugate.
auto paired(std::span<const Complex> poles) -> std::vector<Complex> {
    std::vector<Complex> out;
    for (const Complex& z : poles) {
        if (z.imag() == 0.0) {
            out.push_back(z);
        } else if (z.imag() > 0.0) {
            out.push_back(z);
            out.push_back(std::conj(z));
        }
    }
    return out;
}

auto pencil_condition(const std::vector<Vector>& x) -> double {
    const std::size_t n = x.size();
    auto real = lti::zeros(2 * n, 2 * n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            real.ref(i, j) = x[j][i].real();
            real.ref(i + n, j + n) = x[j][i].real();
            real.ref(i + n, j) = x[j][i].imag();
            real.ref(i, j + n) = -x[j][i].imag();
        }
    }
    const auto d = lti::thin_svd(real);
    return d && !d->s.empty() && d->s.back() > 0.0 ? d->s.front() / d->s.back()
                                                   : std::numeric_limits<double>::infinity();
}

}  // namespace

auto ackermann(const RealMatrix& a, const RealMatrix& b, std::span<const Complex> poles)
    -> Result<RealMatrix> {
    const std::size_t n = a.rows;
    if (!good(a, n, n) || !good(b, n, 1) || n == 0 || poles.size() != n || !conjugate_closed(poles)) {
        return fail<RealMatrix>();
    }
    auto reach = lti::zeros(n, n);
    auto column = b;
    for (std::size_t k = 0; k < n; ++k) {
        put(reach, 0, k, column);
        column = mm(a, column);
    }
    // The product of (a - p I), pairs of complex poles together so that it stays real.
    auto phi = lti::identity(n);
    for (const Complex& z : paired(poles)) {
        if (z.imag() < 0.0) {
            continue;
        }
        if (z.imag() == 0.0) {
            phi = mm(ms(a, lti::identity(n), -z.real()), phi);
        } else {
            auto quadratic = ms(mm(a, a), a, -2.0 * z.real());
            quadratic = ms(quadratic, lti::identity(n), std::norm(z));
            phi = mm(quadratic, phi);
        }
    }
    auto last = lti::zeros(n, 1);
    last.ref(n - 1, 0) = 1.0;
    const auto row = lti::solve(tr(reach), last);
    if (!row) {
        return fail<RealMatrix>();
    }
    auto k = mm(tr(*row), phi);
    if (!good(k, 1, n)) {
        return fail<RealMatrix>(MathError::overflow);
    }
    return k;
}

auto place(const RealMatrix& a, const RealMatrix& b, std::span<const Complex> poles)
    -> Result<Placement> {
    const std::size_t n = a.rows;
    if (!good(a, n, n) || !good(b, n, b.cols) || n == 0 || b.cols == 0 || poles.size() != n ||
        !conjugate_closed(poles) || n > 50) {
        return fail<Placement>(n > 50 ? MathError::not_implemented : MathError::domain_error);
    }
    const auto d = lti::thin_svd(b);
    if (!d) {
        return fail<Placement>(d.error());
    }
    std::size_t m = 0;
    while (m < d->s.size() && d->s[m] > 1e-10 * d->s.front() && d->s[m] > 0.0) {
        ++m;
    }
    const auto controllable = lti::controllability(
        StateSpace{.a = a, .b = b, .c = lti::zeros(0, n), .d = lti::zeros(0, b.cols)});
    if (m == 0 || !controllable || controllable->rank != n) {
        return fail<Placement>();
    }
    const auto wanted = paired(poles);
    for (const Complex& z : wanted) {
        if (static_cast<std::size_t>(std::ranges::count(wanted, z)) > m) {
            return fail<Placement>();
        }
    }
    // u0 spans the range of b, u1 its complement.
    std::vector<Vector> u0;
    for (std::size_t j = 0; j < m; ++j) {
        Vector v(n);
        for (std::size_t i = 0; i < n; ++i) {
            v[i] = d->u.at(i, j);
        }
        u0.push_back(std::move(v));
    }
    const auto u1 = complement(u0, n);
    const double size = std::max(norm(a), 1.0);
    // For each pole, the vectors x with (a - p I) x in the range of b.
    std::vector<std::vector<Vector>> allowed;
    for (const Complex& p : wanted) {
        std::vector<Vector> rows;
        for (const auto& u : u1) {
            Vector v(n);  // (u' (a - p I))^H
            for (std::size_t j = 0; j < n; ++j) {
                Complex sum{};
                for (std::size_t i = 0; i < n; ++i) {
                    sum += std::conj(u[i]) * (a.at(i, j) - (i == j ? p : Complex{}));
                }
                v[j] = std::conj(sum);
            }
            extend(rows, std::move(v), 1e-13 * (size + std::abs(p)));
        }
        allowed.push_back(complement(std::move(rows), n));
        if (allowed.back().empty()) {
            return fail<Placement>();
        }
    }
    std::vector<Vector> x(n);
    for (std::size_t j = 0; j < n; ++j) {
        const auto& s = allowed[j];
        const auto same = static_cast<std::size_t>(std::count(wanted.begin(), wanted.begin() + static_cast<std::ptrdiff_t>(j), wanted[j]));
        Vector v = s.at(same % s.size());
        for (std::size_t k = 0; k < s.size(); ++k) {
            for (std::size_t i = 0; i < n; ++i) {
                v[i] += 0.1 / static_cast<double>(k + j + 2) * s[k][i];
            }
        }
        const double l = length(v);
        for (auto& e : v) {
            e /= l;
        }
        if (j > 0 && wanted[j].imag() < 0.0) {
            v = x.at(j - 1);
            for (auto& e : v) {
                e = std::conj(e);
            }
        }
        x[j] = std::move(v);
    }
    auto best = x;
    double condition = pencil_condition(x);
    for (int sweep = 0; sweep < 30 && m > 1; ++sweep) {
        for (std::size_t j = 0; j < n; ++j) {
            if (wanted[j].imag() < 0.0) {
                continue;
            }
            std::vector<Vector> others;
            for (std::size_t k = 0; k < n; ++k) {
                if (k != j) {
                    extend(others, x[k], 1e-12);
                }
            }
            const auto outside = complement(others, n);
            if (outside.empty()) {
                continue;
            }
            Vector v(n);
            for (const auto& s : allowed[j]) {
                const Complex c = dot(s, outside.front());
                for (std::size_t i = 0; i < n; ++i) {
                    v[i] += c * s[i];
                }
            }
            const double l = length(v);
            if (!(l > 1e-8)) {
                continue;
            }
            for (auto& e : v) {
                e /= l;
            }
            x[j] = v;
            if (wanted[j].imag() > 0.0) {
                for (auto& e : v) {
                    e = std::conj(e);
                }
                x.at(j + 1) = std::move(v);
            }
        }
        const double now = pencil_condition(x);
        if (now < condition) {
            condition = now;
            best = x;
        }
    }
    if (!(condition < 1e12)) {
        return fail<Placement>();
    }
    // The closed loop m = V L V^-1, with V and L real: a pair a +- ib gives the block
    // [[a, b], [-b, a]] on the real and imaginary parts of its eigenvector.
    auto v = lti::zeros(n, n);
    auto l = lti::zeros(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        if (wanted[j].imag() < 0.0) {
            continue;
        }
        for (std::size_t i = 0; i < n; ++i) {
            v.ref(i, j) = best[j][i].real();
        }
        l.ref(j, j) = wanted[j].real();
        if (wanted[j].imag() > 0.0) {
            for (std::size_t i = 0; i < n; ++i) {
                v.ref(i, j + 1) = best[j][i].imag();
            }
            l.ref(j + 1, j + 1) = wanted[j].real();
            l.ref(j, j + 1) = wanted[j].imag();
            l.ref(j + 1, j) = -wanted[j].imag();
        }
    }
    const auto closed = lti::solve(tr(v), tr(mm(v, l)));
    if (!closed) {
        return fail<Placement>();
    }
    const auto difference = ms(a, tr(*closed), -1.0);  // b k
    auto k = mm(tr(d->u), difference);
    auto gain = lti::zeros(b.cols, n);
    for (std::size_t r = 0; r < m; ++r) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < b.cols; ++i) {
                gain.ref(i, j) += d->v.at(i, r) * k.at(r, j) / d->s[r];
            }
        }
    }
    // The poles are placed if V still holds the eigenvectors.
    const auto got = ms(a, mm(b, gain), -1.0);
    const double wrong = norm(ms(mm(got, v), mm(v, l), -1.0));
    if (!(wrong <= 1e-8 * (size + norm(mm(b, gain))) * norm(v))) {
        return fail<Placement>(MathError::not_converged);
    }
    return Placement{.gain = std::move(gain), .eigenvector_condition = condition};
}

auto observer_gain(const RealMatrix& a, const RealMatrix& c, std::span<const Complex> poles)
    -> Result<RealMatrix> {
    if (!good(a, a.rows, a.rows) || !good(c, c.rows, a.rows)) {
        return fail<RealMatrix>();
    }
    const auto dual = place(tr(a), tr(c), poles);
    if (!dual) {
        return fail<RealMatrix>(dual.error());
    }
    return tr(dual->gain);
}

}  // namespace nimblecas::design
