// @author Olumuyiwa Oluwasanmi
module nimblecas.statbase;

import std;
import nimblecas.core;
import nimblecas.special;

namespace nimblecas {
namespace {

[[nodiscard]] auto all_finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}

[[nodiscard]] auto compensated_sum(std::span<const double> x) -> double {
    double sum = 0.0;
    double carry = 0.0;
    for (const double v : x) {
        const double t = sum + v;
        carry += std::abs(sum) >= std::abs(v) ? (sum - t) + v : (v - t) + sum;
        sum = t;
    }
    return sum + carry;
}

[[nodiscard]] auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// The length of a vector without overflow or underflow of the squares.
[[nodiscard]] auto length(std::span<const double> v) -> double {
    double result = 0.0;
    for (const double e : v) {
        result = std::hypot(result, e);
    }
    return result;
}

[[nodiscard]] auto symmetric(const RealMatrix& a) -> bool {
    if (a.rows() != a.cols() || a.rows() == 0 || !a.finite()) {
        return false;
    }
    double scale = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const double v : a.row(i)) {
            scale = std::max(scale, std::abs(v));
        }
    }
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(a.at(i, j) - a.at(j, i)) > 1e-8 * scale) {
                return false;
            }
        }
    }
    return true;
}

// Solves L y = b, then L' x = y.
[[nodiscard]] auto cholesky_substitute(const RealMatrix& l, std::span<const double> b)
    -> std::vector<double> {
    const std::size_t n = l.rows();
    std::vector<double> x(b.begin(), b.end());
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = l.row(i);
        x[i] = (x[i] - dot(row.first(i), std::span{x}.first(i))) / row[i];
    }
    for (std::size_t i = n; i-- > 0;) {
        double s = x[i];
        for (std::size_t k = i + 1; k < n; ++k) {
            s -= l.at(k, i) * x[k];
        }
        x[i] = s / l.at(i, i);
    }
    return x;
}

[[nodiscard]] auto finite_result(double v) -> Result<double> {
    if (!std::isfinite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

}  // namespace

auto RealMatrix::from_rows(const std::vector<std::vector<double>>& rows) -> Result<RealMatrix> {
    RealMatrix m(rows.size(), rows.empty() ? 0 : rows.front().size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].size() != m.cols_ || !all_finite(rows[i])) {
            return make_error<RealMatrix>(MathError::domain_error);
        }
        std::ranges::copy(rows[i], m.row(i).begin());
    }
    return m;
}

auto RealMatrix::column(std::size_t j) const -> std::vector<double> {
    std::vector<double> out(rows_);
    for (std::size_t i = 0; i < rows_; ++i) {
        out[i] = at(i, j);
    }
    return out;
}

auto RealMatrix::finite() const -> bool { return all_finite(data_); }

auto real_transpose(const RealMatrix& a) -> RealMatrix {
    RealMatrix t(a.cols(), a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            t.set(j, i, a.at(i, j));
        }
    }
    return t;
}

auto real_product(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix> {
    if (a.cols() != b.rows() || !a.finite() || !b.finite()) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    const RealMatrix columns = real_transpose(b);
    RealMatrix c(a.rows(), b.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < b.cols(); ++j) {
            c.set(i, j, dot(a.row(i), columns.row(j)));
        }
    }
    if (!c.finite()) {
        return make_error<RealMatrix>(MathError::overflow);
    }
    return c;
}

auto with_intercept(const RealMatrix& x) -> RealMatrix {
    RealMatrix out(x.rows(), x.cols() + 1);
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const auto row = out.row(i);
        row.front() = 1.0;
        std::ranges::copy(x.row(i), row.subspan(1).begin());
    }
    return out;
}

auto householder_least_squares(const RealMatrix& x, std::span<const double> y)
    -> Result<LeastSquaresFit> {
    const std::size_t n = x.rows();
    const std::size_t p = x.cols();
    if (p == 0 || n < p || y.size() != n || !x.finite() || !all_finite(y)) {
        return make_error<LeastSquaresFit>(MathError::domain_error);
    }
    RealMatrix a = real_transpose(x);  // row j is column j of x
    std::vector<double> rhs(y.begin(), y.end());
    RealMatrix r(p, p);
    for (std::size_t k = 0; k < p; ++k) {
        const double whole = length(a.row(k));
        const auto v = a.row(k).subspan(k);
        const double norm = length(v);
        if (!(norm > 1e-10 * whole)) {
            return make_error<LeastSquaresFit>(MathError::domain_error);
        }
        const double alpha = v.front() > 0.0 ? -norm : norm;
        r.set(k, k, alpha);
        v.front() -= alpha;
        const double vnorm = length(v);
        for (double& e : v) {
            e /= vnorm;
        }
        const auto reflect = [&](std::span<double> target) {
            const double twice = 2.0 * dot(v, target);
            for (std::size_t i = 0; i < target.size(); ++i) {
                target[i] -= twice * v[i];
            }
        };
        for (std::size_t j = k + 1; j < p; ++j) {
            reflect(a.row(j).subspan(k));
            r.set(k, j, a.at(j, k));
        }
        reflect(std::span{rhs}.subspan(k));
    }

    LeastSquaresFit fit;
    fit.coefficients.assign(p, 0.0);
    for (std::size_t i = p; i-- > 0;) {
        double s = rhs[i];
        for (std::size_t j = i + 1; j < p; ++j) {
            s -= r.at(i, j) * fit.coefficients[j];
        }
        fit.coefficients[i] = s / r.at(i, i);
    }
    RealMatrix inverse(p, p);  // R^-1
    for (std::size_t c = 0; c < p; ++c) {
        for (std::size_t i = c + 1; i-- > 0;) {
            double s = i == c ? 1.0 : 0.0;
            for (std::size_t j = i + 1; j <= c; ++j) {
                s -= r.at(i, j) * inverse.at(j, c);
            }
            inverse.set(i, c, s / r.at(i, i));
        }
    }
    fit.unscaled_covariance = RealMatrix(p, p);
    for (std::size_t i = 0; i < p; ++i) {
        for (std::size_t j = 0; j < p; ++j) {
            fit.unscaled_covariance.set(i, j, dot(inverse.row(i), inverse.row(j)));
        }
    }
    const auto tail = std::span{rhs}.subspan(p);
    fit.residual_sum_squares = dot(tail, tail);
    if (!all_finite(fit.coefficients) || !fit.unscaled_covariance.finite() ||
        !std::isfinite(fit.residual_sum_squares)) {
        return make_error<LeastSquaresFit>(MathError::overflow);
    }
    return fit;
}

auto spd_cholesky(const RealMatrix& a) -> Result<RealMatrix> {
    if (!symmetric(a)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    RealMatrix l(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        const double pivot = a.at(j, j) - dot(l.row(j).first(j), l.row(j).first(j));
        if (!(pivot > 1e-13 * a.at(j, j))) {
            return make_error<RealMatrix>(MathError::domain_error);
        }
        l.set(j, j, std::sqrt(pivot));
        for (std::size_t i = j + 1; i < n; ++i) {
            l.set(i, j, (a.at(i, j) - dot(l.row(i).first(j), l.row(j).first(j))) / l.at(j, j));
        }
    }
    if (!l.finite()) {
        return make_error<RealMatrix>(MathError::overflow);
    }
    return l;
}

auto cholesky_solve(const RealMatrix& factor, std::span<const double> b) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (factor.rows() != factor.cols() || b.size() != factor.rows() || !all_finite(b)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out x = cholesky_substitute(factor, b);
    return all_finite(x) ? Result<Out>{std::move(x)} : make_error<Out>(MathError::overflow);
}

auto spd_solve(const RealMatrix& a, std::span<const double> b) -> Result<std::vector<double>> {
    return spd_cholesky(a).and_then([b](const RealMatrix& factor) { return cholesky_solve(factor, b); });
}
auto spd_inverse(const RealMatrix& a) -> Result<RealMatrix> {
    const auto l = spd_cholesky(a);
    if (!l) {
        return make_error<RealMatrix>(l.error());
    }
    const std::size_t n = a.rows();
    RealMatrix inverse(n, n);
    std::vector<double> unit(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        unit[j] = 1.0;
        const auto column = cholesky_substitute(*l, unit);
        unit[j] = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            inverse.set(i, j, column[i]);
        }
    }
    if (!inverse.finite()) {
        return make_error<RealMatrix>(MathError::overflow);
    }
    return inverse;
}

auto spd_log_determinant(const RealMatrix& a) -> Result<double> {
    const auto l = spd_cholesky(a);
    if (!l) {
        return make_error<double>(l.error());
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        sum += std::log(l->at(i, i));
    }
    return finite_result(2.0 * sum);
}

auto symmetric_eigen(const RealMatrix& a) -> Result<SymmetricEigen> {
    if (!symmetric(a)) {
        return make_error<SymmetricEigen>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    RealMatrix m = a;
    RealMatrix v(n, n);
    double scale = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        v.set(i, i, 1.0);
        for (std::size_t j = 0; j < n; ++j) {
            scale = std::max(scale, std::abs(a.at(i, j)));
            const double mean = 0.5 * a.at(i, j) + 0.5 * a.at(j, i);
            m.set(i, j, mean);
        }
    }
    bool done = false;
    for (int sweep = 0; sweep < 100 && !done; ++sweep) {
        done = true;
        for (std::size_t p = 0; p + 1 < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double off = m.at(p, q);
                if (std::abs(off) <= 1e-17 * scale) {
                    continue;
                }
                done = false;
                const double theta = (m.at(q, q) - m.at(p, p)) / (2.0 * off);
                const double t =
                    std::copysign(1.0, theta) / (std::abs(theta) + std::hypot(1.0, theta));
                const double c = 1.0 / std::hypot(1.0, t);
                const double s = t * c;
                const auto rotate = [c, s](double& x, double& y) {
                    const double u = c * x - s * y;
                    y = s * x + c * y;
                    x = u;
                };
                const double app = m.at(p, p) - t * off;
                const double aqq = m.at(q, q) + t * off;
                for (std::size_t k = 0; k < n; ++k) {
                    const auto row = m.row(k);
                    rotate(row[p], row[q]);
                    const auto vr = v.row(k);
                    rotate(vr[p], vr[q]);
                }
                const auto rp = m.row(p);
                const auto rq = m.row(q);
                for (std::size_t k = 0; k < n; ++k) {
                    rotate(rp[k], rq[k]);
                }
                m.set(p, p, app);
                m.set(q, q, aqq);
                m.set(p, q, 0.0);
                m.set(q, p, 0.0);
            }
        }
    }
    if (!done) {
        return make_error<SymmetricEigen>(MathError::not_converged);
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, std::greater{}, [&](std::size_t i) { return m.at(i, i); });
    SymmetricEigen out;
    out.values.reserve(n);
    out.vectors = RealMatrix(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t from = order[j];
        out.values.push_back(m.at(from, from));
        const auto column = v.column(from);
        const auto largest = std::ranges::max_element(column, {}, [](double e) { return std::abs(e); });
        const double sign = *largest < 0.0 ? -1.0 : 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            out.vectors.set(i, j, sign * column[i]);
        }
    }
    if (!all_finite(out.values) || !out.vectors.finite()) {
        return make_error<SymmetricEigen>(MathError::overflow);
    }
    return out;
}

auto real_mean(std::span<const double> x) -> Result<double> {
    if (x.empty() || !all_finite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    const double n = static_cast<double>(x.size());
    double mean = compensated_sum(x) / n;
    if (!std::isfinite(mean)) {
        // The sum overflowed although the mean cannot.
        std::vector<double> parts(x.begin(), x.end());
        for (double& v : parts) {
            v /= n;
        }
        mean = compensated_sum(parts);
    }
    return finite_result(mean);
}

auto real_variance(std::span<const double> x, std::size_t ddof) -> Result<double> {
    if (x.size() <= ddof) {
        return make_error<double>(MathError::domain_error);
    }
    return real_mean(x).and_then([&](double mean) {
        if (std::ranges::adjacent_find(x, std::ranges::not_equal_to{}) == x.end()) {
            return Result<double>{0.0};  // exactly, whatever the rounding of the mean
        }
        double squares = 0.0;
        double linear = 0.0;
        for (const double v : x) {
            const double d = v - mean;
            squares += d * d;
            linear += d;
        }
        // The second term removes the rounding error of the mean.
        const double corrected = squares - linear * linear / static_cast<double>(x.size());
        return finite_result(std::max(corrected, 0.0) / static_cast<double>(x.size() - ddof));
    });
}
auto sample_median(std::span<const double> x) -> Result<double> {
    if (x.empty() || !all_finite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> s(x.begin(), x.end());
    const auto mid = s.begin() + static_cast<std::ptrdiff_t>(s.size() / 2);
    std::ranges::nth_element(s, mid);
    if (s.size() % 2 == 1) {
        return *mid;
    }
    const double below = *std::max_element(s.begin(), mid);
    return std::midpoint(below, *mid);
}

auto average_ranks(std::span<const double> x) -> Result<std::vector<double>> {
    if (!all_finite(x)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<std::size_t> order(x.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(order, {}, [&](std::size_t i) { return x[i]; });
    std::vector<double> ranks(x.size());
    for (std::size_t first = 0; first < order.size();) {
        std::size_t last = first + 1;
        while (last < order.size() && x[order[last]] == x[order[first]]) {
            ++last;
        }
        const double rank = 0.5 * static_cast<double>(first + last + 1);
        for (; first < last; ++first) {
            ranks[order[first]] = rank;
        }
    }
    return ranks;
}

auto normal_two_sided(double z) -> Result<double> {
    if (std::isnan(z)) {
        return make_error<double>(MathError::domain_error);
    }
    return std::erfc(std::abs(z) / std::numbers::sqrt2);
}

auto student_t_two_sided(double t, double df) -> Result<double> {
    if (std::isnan(t) || !(df > 0.0) || !std::isfinite(df)) {
        return make_error<double>(MathError::domain_error);
    }
    if (std::isinf(t)) {
        return 0.0;
    }
    const double root = std::abs(t) / std::sqrt(df);
    return betainc_ratio_tails(0.5 * df, 0.5, root * root,
                               2.0 * std::log(std::abs(t)) - std::log(df))
        .transform([](const TailPair& p) { return p.lower; });
}

auto chi_square_sf(double x, double df) -> Result<double> {
    if (std::isnan(x) || !(df > 0.0) || !std::isfinite(df)) {
        return make_error<double>(MathError::domain_error);
    }
    if (x <= 0.0) {
        return 1.0;
    }
    if (std::isinf(x)) {
        return 0.0;
    }
    return gammainc_q(0.5 * df, 0.5 * x);
}

auto f_sf(double x, double df1, double df2) -> Result<double> {
    if (std::isnan(x) || !(df1 > 0.0) || !(df2 > 0.0) || !std::isfinite(df1) ||
        !std::isfinite(df2)) {
        return make_error<double>(MathError::domain_error);
    }
    if (x <= 0.0) {
        return 1.0;
    }
    if (std::isinf(x)) {
        return 0.0;
    }
    return betainc_ratio_tails(0.5 * df2, 0.5 * df1, x * (df1 / df2),
                               std::log(x) + std::log(df1) - std::log(df2))
        .transform([](const TailPair& p) { return p.lower; });
}

}  // namespace nimblecas
