// Dense linear algebra and polynomial roots for nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems;

import std;
import nimblecas.core;
import nimblecas.eigensolve;
import nimblecas.numeigen;

namespace nimblecas::lti {

auto zeros(std::size_t rows, std::size_t cols) -> RealMatrix { return {rows, cols}; }
auto identity(std::size_t n) -> RealMatrix { return RealMatrix::identity(n); }
auto from_rows(const std::vector<std::vector<double>>& rows) -> Result<RealMatrix> { return RealMatrix::from_rows(rows); }

namespace {

auto finished(RealMatrix m) -> Result<RealMatrix> {
    return m.finite() ? Result<RealMatrix>{std::move(m)} : make_error<RealMatrix>(MathError::overflow);
}

}  // namespace

auto multiply(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix> {
    return a.cols() == b.rows() ? finished(a.times(b)) : make_error<RealMatrix>(MathError::domain_error);
}
auto add(const RealMatrix& a, const RealMatrix& b, double factor) -> Result<RealMatrix> {
    return a.rows() == b.rows() && a.cols() == b.cols() ? finished(a.plus(b, factor)) : make_error<RealMatrix>(MathError::domain_error);
}
auto transpose(const RealMatrix& a) -> Result<RealMatrix> { return a.transposed(); }

}  // namespace nimblecas::lti

namespace nimblecas::lti {

// The library's one Jacobi kernel, in the shape of this module's matrices.
auto thin_svd(const RealMatrix& a) -> Result<SingularValues> {
    if (a.rows() == 0 || a.cols() == 0) {
        const std::size_t r = std::min(a.rows(), a.cols());
        return SingularValues{.u = zeros(a.rows(), r), .v = zeros(a.cols(), r), .s = {}};
    }
    return real_jacobi_svd(a.rows(), a.cols(), a.entries()).and_then([&](auto f) -> Result<SingularValues> {
        const std::size_t r = f.values.size();
        return SingularValues{.u = RealMatrix{a.rows(), r, std::move(f.u)},
                              .v = RealMatrix{a.cols(), r, std::move(f.v)},
                              .s = std::move(f.values)};
    });
}

}  // namespace nimblecas::lti

namespace nimblecas::lti {

auto solve(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix> {
    const std::size_t n = a.rows();
    if (a.cols() != n || b.rows() != n || !a.finite() || !b.finite()) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    auto lu = a;
    auto x = b;
    double largest = 0.0;
    for (const double v : a.entries()) {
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
            std::swap(lu(k, j), lu(pivot, j));
        }
        for (std::size_t j = 0; j < x.cols(); ++j) {
            std::swap(x(k, j), x(pivot, j));
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = lu.at(i, k) / lu.at(k, k);
            for (std::size_t j = k + 1; j < n; ++j) {
                lu(i, j) -= f * lu.at(k, j);
            }
            for (std::size_t j = 0; j < x.cols(); ++j) {
                x(i, j) -= f * x.at(k, j);
            }
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t j = 0; j < x.cols(); ++j) {
            double v = x.at(k, j);
            for (std::size_t i = k + 1; i < n; ++i) {
                v -= lu.at(k, i) * x.at(i, j);
            }
            x(k, j) = v / lu.at(k, k);
        }
    }
    return finished(std::move(x));
}

auto expm(const RealMatrix& a) -> Result<RealMatrix> {
    const std::size_t n = a.rows();
    if (a.cols() != n || !a.finite()) {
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
    for (double& v : s.entries()) {
        v = std::ldexp(v, -squarings);
    }
    constexpr std::array<double, 14> c{64764752532480000.0, 32382376266240000.0,
                                       7771770303897600.0,  1187353796428800.0,
                                       129060195264000.0,   10559470521600.0,
                                       670442572800.0,      33522128640.0,
                                       1323241920.0,        40840800.0,
                                       960960.0,            16380.0,
                                       182.0,               1.0};
    const auto s2 = s.times(s);
    const auto s4 = s2.times(s2);
    const auto s6 = s4.times(s2);
    const auto combine = [&](double k6, double k4, double k2, double k0) {
        auto out = s6.scaled(k6).plus(s4, k4).plus(s2, k2);
        for (std::size_t i = 0; i < n; ++i) {
            out(i, i) += k0;
        }
        return out;
    };
    const auto high = [&](double k6, double k4, double k2) { return s6.times(combine(k6, k4, k2, 0.0)); };
    const auto u = s.times(high(c[13], c[11], c[9]).plus(combine(c[7], c[5], c[3], c[1])));
    const auto v = high(c[12], c[10], c[8]).plus(combine(c[6], c[4], c[2], c[0]));
    auto x = solve(v.plus(u, -1.0), v.plus(u));
    for (int i = 0; x && i < squarings; ++i) {
        x = multiply(*x, *x);
    }
    return x;
}

auto eigenvalues(const RealMatrix& a) -> Result<std::vector<Complex>> {
    const std::size_t n = a.rows();
    if (a.cols() != n || !a.finite()) {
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
                    m(j, i) = std::ldexp(m.at(j, i), e);
                }
                for (std::size_t j = 0; j < n; ++j) {
                    m(i, j) = std::ldexp(m.at(i, j), -e);
                }
            }
        }
        if (!changed) {
            break;
        }
    }
    auto found = eigenvalues_qr(m.entries(), n, 1e-15, 2000);
    if (!found) {
        found = eigenvalues_qr(m.entries(), n, 1e-12, 4000);
    }
    return found;
}

auto rank_of(const RealMatrix& a, double tolerance) -> Result<RankDecision> {
    if (!a.finite() || !(tolerance >= 0.0)) {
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
    for (const double v : a.entries()) {
        sum = std::hypot(sum, v);
    }
    return sum;
}

auto block(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows,
           std::size_t cols) -> RealMatrix {
    auto out = zeros(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out(i, j) = a.at(row + i, col + j);
        }
    }
    return out;
}

auto put(RealMatrix& into, std::size_t row, std::size_t col, const RealMatrix& a) -> void {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            into(row + i, col + j) = a.at(i, j);
        }
    }
}

// Householder QR with column pivoting.
auto range_basis(const RealMatrix& a, double threshold) -> RangeBasis {
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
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
            std::swap(work(i, k), work(i, best));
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
                work(i, j) -= 2.0 * dot / vv * v.at(i);
            }
        }
        for (std::size_t r = 0; r < m; ++r) {
            double dot = 0.0;
            for (std::size_t i = k; i < m; ++i) {
                dot += q.at(r, i) * v.at(i);
            }
            for (std::size_t i = k; i < m; ++i) {
                q(r, i) -= 2.0 * dot / vv * v.at(i);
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
        companion(0, j) = -p.at(n - 1 - j) / p.back();
    }
    for (std::size_t i = 1; i < n; ++i) {
        companion(i, i - 1) = 1.0;
    }
    return eigenvalues(companion).and_then([&](const auto& rest) -> Result<std::vector<Complex>> {
        found.insert(found.end(), rest.begin(), rest.end());
        return std::move(found);
    });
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
            real(i, j) = m.at(i).at(j).real();
            real(i + rows, j + cols) = m.at(i).at(j).real();
            real(i + rows, j) = m.at(i).at(j).imag();
            real(i, j + cols) = -m.at(i).at(j).imag();
        }
    }
    return thin_svd(real)->s.front();
}

}  // namespace nimblecas::lti::detail
