// Dense linear algebra and polynomial roots for nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems;

import std;
import nimblecas.core;
import nimblecas.numeigen;

namespace nimblecas::lti {

auto zeros(std::size_t rows, std::size_t cols) -> RealMatrix {
    return {.rows = rows, .cols = cols, .values = std::vector<double>(rows * cols, 0.0)};
}

auto identity(std::size_t n) -> RealMatrix {
    auto m = zeros(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m.ref(i, i) = 1.0;
    }
    return m;
}

auto from_rows(const std::vector<std::vector<double>>& rows) -> Result<RealMatrix> {
    RealMatrix m{.rows = rows.size(), .cols = rows.empty() ? 0 : rows.front().size(), .values = {}};
    for (const auto& row : rows) {
        if (row.size() != m.cols) {
            return make_error<RealMatrix>(MathError::domain_error);
        }
        m.values.insert(m.values.end(), row.begin(), row.end());
    }
    return m;
}

namespace {

auto shaped(const RealMatrix& a) -> bool { return a.values.size() == a.rows * a.cols; }

auto all_finite(const RealMatrix& a) -> bool {
    return std::ranges::all_of(a.values, [](double v) { return std::isfinite(v); });
}

auto finished(RealMatrix m) -> Result<RealMatrix> {
    if (!all_finite(m)) {
        return make_error<RealMatrix>(MathError::overflow);
    }
    return m;
}

auto detail_sum(const RealMatrix& a, RealMatrix b) -> RealMatrix {
    std::ranges::transform(a.values, b.values, b.values.begin(), std::plus<>{});
    return b;
}

}  // namespace

auto multiply(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix> {
    if (a.cols != b.rows || !shaped(a) || !shaped(b)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    return finished(detail::mul(a, b));
}

auto add(const RealMatrix& a, const RealMatrix& b, double factor) -> Result<RealMatrix> {
    if (a.rows != b.rows || a.cols != b.cols || !shaped(a) || !shaped(b)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    return finished(detail::sum(a, b, factor));
}

auto transpose(const RealMatrix& a) -> Result<RealMatrix> {
    if (!shaped(a)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    return detail::flipped(a);
}

}  // namespace nimblecas::lti

namespace nimblecas::lti {

// One-sided Jacobi. A column pair counts as orthogonal also when its product is nothing against
// the whole matrix, so that rank deficiency and repeated values converge.
auto thin_svd(const RealMatrix& a) -> Result<SingularValues> {
    if (a.values.size() != a.rows * a.cols ||
        !std::ranges::all_of(a.values, [](double x) { return std::isfinite(x); })) {
        return make_error<SingularValues>(MathError::domain_error);
    }
    if (a.rows < a.cols) {
        auto other = thin_svd(detail::flipped(a));
        if (other) {
            std::swap(other->u, other->v);
        }
        return other;
    }
    const std::size_t m = a.rows;
    const std::size_t n = a.cols;
    auto w = a;
    auto v = identity(n);
    const double floor = 1e-32 * detail::frobenius(a) * detail::frobenius(a);
    const auto rotate = [](RealMatrix& x, std::size_t p, std::size_t q, double c, double s) {
        for (std::size_t i = 0; i < x.rows; ++i) {
            const double one = x.at(i, p);
            const double two = x.at(i, q);
            x.ref(i, p) = c * one - s * two;
            x.ref(i, q) = s * one + c * two;
        }
    };
    for (int sweep = 0; sweep < 80; ++sweep) {
        bool changed = false;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                double alpha = 0.0;
                double beta = 0.0;
                double gamma = 0.0;
                for (std::size_t i = 0; i < m; ++i) {
                    alpha += w.at(i, p) * w.at(i, p);
                    beta += w.at(i, q) * w.at(i, q);
                    gamma += w.at(i, p) * w.at(i, q);
                }
                if (!(std::abs(gamma) > 1e-15 * std::sqrt(alpha * beta) && std::abs(gamma) > floor)) {
                    continue;
                }
                changed = true;
                const double zeta = (beta - alpha) / (2.0 * gamma);
                const double tangent =
                    std::copysign(1.0, zeta) / (std::abs(zeta) + std::hypot(1.0, zeta));
                const double cosine = 1.0 / std::hypot(1.0, tangent);
                rotate(w, p, q, cosine, cosine * tangent);
                rotate(v, p, q, cosine, cosine * tangent);
            }
        }
        if (!changed) {
            break;
        }
    }
    std::vector<std::pair<double, std::size_t>> order;
    for (std::size_t j = 0; j < n; ++j) {
        double size = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            size = std::hypot(size, w.at(i, j));
        }
        order.emplace_back(size, j);
    }
    std::ranges::stable_sort(order, std::greater<>{}, [](const auto& e) { return e.first; });
    SingularValues out{.u = zeros(m, n), .v = zeros(n, n), .s = {}};
    for (std::size_t k = 0; k < n; ++k) {
        const auto [size, j] = order[k];
        out.s.push_back(size);
        for (std::size_t i = 0; i < m; ++i) {
            out.u.ref(i, k) = size > 0.0 ? w.at(i, j) / size : 0.0;
        }
        for (std::size_t i = 0; i < n; ++i) {
            out.v.ref(i, k) = v.at(i, j);
        }
    }
    return out;
}

}  // namespace nimblecas::lti

namespace nimblecas::lti::detail {

auto mul(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    auto out = zeros(a.rows, b.cols);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t k = 0; k < a.cols; ++k) {
            for (std::size_t j = 0; j < b.cols; ++j) {
                out.ref(i, j) += a.at(i, k) * b.at(k, j);
            }
        }
    }
    return out;
}

auto sum(const RealMatrix& a, const RealMatrix& b, double f) -> RealMatrix {
    auto out = a;
    std::ranges::transform(a.values, b.values, out.values.begin(),
                           [f](double x, double y) { return x + f * y; });
    return out;
}

auto flipped(const RealMatrix& a) -> RealMatrix {
    auto out = zeros(a.cols, a.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out.ref(j, i) = a.at(i, j);
        }
    }
    return out;
}

}  // namespace nimblecas::lti::detail

namespace nimblecas::lti {

auto solve(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix> {
    const std::size_t n = a.rows;
    if (a.cols != n || b.rows != n || !shaped(a) || !shaped(b) || !all_finite(a) || !all_finite(b)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    auto lu = a;
    auto x = b;
    double largest = 0.0;
    for (const double v : a.values) {
        largest = std::max(largest, std::abs(v));
    }
    const double tiny = static_cast<double>(n) * std::numeric_limits<double>::epsilon() * largest;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(lu.at(i, k)) > std::abs(lu.at(pivot, k))) {
                pivot = i;
            }
        }
        if (!(std::abs(lu.at(pivot, k)) > tiny)) {
            return make_error<RealMatrix>(MathError::domain_error);
        }
        for (std::size_t j = 0; j < n; ++j) {
            std::swap(lu.ref(k, j), lu.ref(pivot, j));
        }
        for (std::size_t j = 0; j < x.cols; ++j) {
            std::swap(x.ref(k, j), x.ref(pivot, j));
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = lu.at(i, k) / lu.at(k, k);
            for (std::size_t j = k + 1; j < n; ++j) {
                lu.ref(i, j) -= f * lu.at(k, j);
            }
            for (std::size_t j = 0; j < x.cols; ++j) {
                x.ref(i, j) -= f * x.at(k, j);
            }
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t j = 0; j < x.cols; ++j) {
            double v = x.at(k, j);
            for (std::size_t i = k + 1; i < n; ++i) {
                v -= lu.at(k, i) * x.at(i, j);
            }
            x.ref(k, j) = v / lu.at(k, k);
        }
    }
    return finished(std::move(x));
}

auto expm(const RealMatrix& a) -> Result<RealMatrix> {
    const std::size_t n = a.rows;
    if (a.cols != n || !shaped(a) || !all_finite(a)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    double norm = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        double sum = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            sum += std::abs(a.at(i, j));
        }
        norm = std::max(norm, sum);
    }
    if (!std::isfinite(norm) || norm > 1e6) {
        return make_error<RealMatrix>(MathError::overflow);
    }
    const int squarings = norm > 5.37 ? static_cast<int>(std::ceil(std::log2(norm / 5.37))) : 0;
    auto s = a;
    for (double& v : s.values) {
        v = std::ldexp(v, -squarings);
    }
    constexpr std::array<double, 14> c{64764752532480000.0, 32382376266240000.0,
                                       7771770303897600.0,  1187353796428800.0,
                                       129060195264000.0,   10559470521600.0,
                                       670442572800.0,      33522128640.0,
                                       1323241920.0,        40840800.0,
                                       960960.0,            16380.0,
                                       182.0,               1.0};
    const auto times = [](const RealMatrix& x, const RealMatrix& y) { return detail::mul(x, y); };
    const auto s2 = times(s, s);
    const auto s4 = times(s2, s2);
    const auto s6 = times(s4, s2);
    const auto combine = [&](double k6, double k4, double k2, double k0) {
        auto out = zeros(n, n);
        for (std::size_t i = 0; i < out.values.size(); ++i) {
            out.values[i] = k6 * s6.values[i] + k4 * s4.values[i] + k2 * s2.values[i];
        }
        for (std::size_t i = 0; i < n; ++i) {
            out.ref(i, i) += k0;
        }
        return out;
    };
    const auto high = [&](double k6, double k4, double k2) { return times(s6, combine(k6, k4, k2, 0.0)); };
    const auto u = times(s, detail_sum(high(c[13], c[11], c[9]), combine(c[7], c[5], c[3], c[1])));
    const auto v = detail_sum(high(c[12], c[10], c[8]), combine(c[6], c[4], c[2], c[0]));
    auto x = solve(detail::sum(v, u, -1.0), detail::sum(v, u));
    for (int i = 0; x && i < squarings; ++i) {
        x = multiply(*x, *x);
    }
    return x;
}

auto eigenvalues(const RealMatrix& a) -> Result<std::vector<Complex>> {
    const std::size_t n = a.rows;
    if (a.cols != n || !shaped(a) || !all_finite(a)) {
        return make_error<std::vector<Complex>>(MathError::domain_error);
    }
    // A diagonal similarity by powers of 2 first: the QR iteration is accurate relative to the norm.
    auto m = a;
    for (int sweep = 0; sweep < 40; ++sweep) {
        bool changed = false;
        for (std::size_t i = 0; i < n; ++i) {
            double column = 0.0;
            double row = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) {
                    column += std::abs(m.at(j, i));
                    row += std::abs(m.at(i, j));
                }
            }
            if (column == 0.0 || row == 0.0) {
                continue;
            }
            const int e = static_cast<int>(std::lround(0.5 * std::log2(row / column)));
            if (e != 0) {
                changed = true;
                for (std::size_t j = 0; j < n; ++j) {
                    m.ref(j, i) = std::ldexp(m.at(j, i), e);
                }
                for (std::size_t j = 0; j < n; ++j) {
                    m.ref(i, j) = std::ldexp(m.at(i, j), -e);
                }
            }
        }
        if (!changed) {
            break;
        }
    }
    auto found = eigenvalues_qr(m.values, n, 1e-15, 2000);
    if (!found) {
        found = eigenvalues_qr(m.values, n, 1e-12, 4000);
    }
    return found;
}

auto rank_of(const RealMatrix& a, double tolerance) -> Result<RankDecision> {
    if (!shaped(a) || !all_finite(a) || !(tolerance >= 0.0)) {
        return make_error<RankDecision>(MathError::domain_error);
    }
    return detail::range_basis(a, tolerance * std::max(1.0, detail::frobenius(a))).decision;
}

}  // namespace nimblecas::lti

namespace nimblecas::lti::detail {

auto solve_complex(ComplexRows a, ComplexRows b) -> std::optional<ComplexRows> {
    const std::size_t n = a.size();
    double largest = 0.0;
    for (const auto& row : a) {
        for (const auto& v : row) {
            largest = std::max(largest, std::abs(v));
        }
    }
    const double tiny = static_cast<double>(n) * std::numeric_limits<double>::epsilon() * largest;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(a.at(i).at(k)) > std::abs(a.at(pivot).at(k))) {
                pivot = i;
            }
        }
        if (!(std::abs(a.at(pivot).at(k)) > tiny)) {
            return std::nullopt;
        }
        std::swap(a.at(k), a.at(pivot));
        std::swap(b.at(k), b.at(pivot));
        for (std::size_t i = k + 1; i < n; ++i) {
            const Complex f = a.at(i).at(k) / a.at(k).at(k);
            for (std::size_t j = k; j < n; ++j) {
                a.at(i).at(j) -= f * a.at(k).at(j);
            }
            for (std::size_t j = 0; j < b.at(i).size(); ++j) {
                b.at(i).at(j) -= f * b.at(k).at(j);
            }
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t j = 0; j < b.at(k).size(); ++j) {
            Complex v = b.at(k).at(j);
            for (std::size_t i = k + 1; i < n; ++i) {
                v -= a.at(k).at(i) * b.at(i).at(j);
            }
            b.at(k).at(j) = v / a.at(k).at(k);
        }
    }
    return b;
}

auto frobenius(const RealMatrix& a) -> double {
    double sum = 0.0;
    for (const double v : a.values) {
        sum = std::hypot(sum, v);
    }
    return sum;
}

auto block(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows,
           std::size_t cols) -> RealMatrix {
    auto out = zeros(rows, cols);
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

// Householder QR with column pivoting.
auto range_basis(const RealMatrix& a, double threshold) -> RangeBasis {
    const std::size_t m = a.rows;
    const std::size_t n = a.cols;
    auto work = a;
    auto q = identity(m);
    RankDecision decision{.threshold = threshold};
    for (std::size_t k = 0; k < std::min(m, n); ++k) {
        std::size_t best = k;
        double norm = -1.0;
        for (std::size_t j = k; j < n; ++j) {
            double s = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                s = std::hypot(s, work.at(i, j));
            }
            if (s > norm) {
                norm = s;
                best = j;
            }
        }
        if (!(norm > threshold)) {
            decision.largest_dropped = std::max(norm, 0.0);
            break;
        }
        decision.rank = k + 1;
        decision.smallest_kept = norm;
        for (std::size_t i = 0; i < m; ++i) {
            std::swap(work.ref(i, k), work.ref(i, best));
        }
        std::vector<double> v(m, 0.0);
        for (std::size_t i = k; i < m; ++i) {
            v.at(i) = work.at(i, k);
        }
        v.at(k) += std::copysign(norm, v.at(k));
        double vv = 0.0;
        for (const double x : v) {
            vv += x * x;
        }
        for (std::size_t j = k; j < n; ++j) {
            double dot = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                dot += v.at(i) * work.at(i, j);
            }
            for (std::size_t i = k; i < m; ++i) {
                work.ref(i, j) -= 2.0 * dot / vv * v.at(i);
            }
        }
        for (std::size_t r = 0; r < m; ++r) {
            double dot = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                dot += q.at(r, i) * v.at(i);
            }
            for (std::size_t i = k; i < m; ++i) {
                q.ref(r, i) -= 2.0 * dot / vv * v.at(i);
            }
        }
    }
    return {.q = std::move(q), .decision = decision};
}

auto from_roots(std::span<const Complex> found) -> std::optional<Poly> {
    std::vector<Complex> c{1.0};
    std::vector<double> size{1.0};  // of the terms that make up each coefficient
    for (const Complex& r : found) {
        c.push_back(0.0);
        size.push_back(0.0);
        for (std::size_t k = c.size(); k-- > 0;) {
            const Complex below = k > 0 ? c.at(k - 1) : Complex{};
            const double below_size = k > 0 ? size.at(k - 1) : 0.0;
            c.at(k) = below - r * c.at(k);
            size.at(k) = below_size + std::abs(r) * size.at(k);
        }
    }
    Poly out;
    for (std::size_t k = 0; k < c.size(); ++k) {
        if (std::abs(c.at(k).imag()) > 1e-6 * size.at(k) || !std::isfinite(c.at(k).real())) {
            return std::nullopt;
        }
        out.push_back(c.at(k).real());
    }
    return out;
}

auto roots(Poly p) -> Result<std::vector<Complex>> {
    while (!p.empty() && p.back() == 0.0) {
        p.pop_back();
    }
    if (p.empty() || !std::ranges::all_of(p, [](double v) { return std::isfinite(v); })) {
        return make_error<std::vector<Complex>>(MathError::domain_error);
    }
    std::vector<Complex> found;
    const auto first = std::ranges::find_if(p, [](double v) { return v != 0.0; });
    found.assign(static_cast<std::size_t>(first - p.begin()), Complex{});
    p.erase(p.begin(), first);
    const std::size_t n = p.size() - 1;
    if (n == 0) {
        return found;
    }
    auto companion = zeros(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        companion.ref(0, j) = -p.at(n - 1 - j) / p.back();
    }
    for (std::size_t i = 1; i < n; ++i) {
        companion.ref(i, i - 1) = 1.0;
    }
    auto rest = eigenvalues(companion);
    if (!rest) {
        return rest;
    }
    found.insert(found.end(), rest->begin(), rest->end());
    return found;
}

auto largest_singular_value(const ComplexRows& m) -> double {
    const std::size_t rows = m.size();
    const std::size_t cols = rows == 0 ? 0 : m.front().size();
    if (rows == 0 || cols == 0) {
        return 0.0;
    }
    auto real = zeros(2 * rows, 2 * cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            real.ref(i, j) = m.at(i).at(j).real();
            real.ref(i + rows, j + cols) = m.at(i).at(j).real();
            real.ref(i + rows, j) = m.at(i).at(j).imag();
            real.ref(i, j + cols) = -m.at(i).at(j).imag();
        }
    }
    return thin_svd(real)->s.front();
}

}  // namespace nimblecas::lti::detail
