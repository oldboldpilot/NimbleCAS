// Elimination, the Cholesky factor and products in 512 bits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wide_dense;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

auto width(const WideRows& a) -> std::size_t { return a.empty() ? 0 : a.front().size(); }
auto rectangular(const WideRows& a) -> bool {
    return std::ranges::all_of(a, [cols = width(a)](const WideRow& row) { return row.size() == cols; });
}

}  // namespace

auto wide_zeros(std::size_t rows, std::size_t cols) -> WideRows { return WideRows(rows, WideRow(cols)); }
auto wide_identity(std::size_t n) -> WideRows {
    WideRows out = wide_zeros(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        out[i][i] = 1.0;
    }
    return out;
}
auto wide_transpose(const WideRows& a) -> WideRows {
    if (!rectangular(a)) {
        return {};
    }
    WideRows out = wide_zeros(width(a), a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < out.size(); ++j) {
            out[j][i] = a[i][j];
        }
    }
    return out;
}
auto wide_dot(std::span<const WideReal> a, std::span<const WideReal> b) -> WideReal {
    WideReal sum;
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}
auto wide_accumulate(std::span<WideReal> target, const WideReal& factor, std::span<const WideReal> source) -> void {
    std::ranges::transform(target, source, target.begin(), [&factor](const WideReal& t, const WideReal& s) { return t + factor * s; });
}
auto wide_product(const WideRows& a, const WideRows& b) -> WideRows {
    if (!rectangular(a) || !rectangular(b) || width(a) != b.size()) {
        return {};
    }
    WideRows out = wide_zeros(a.size(), width(b));
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t k = 0; k < b.size(); ++k) {
            wide_accumulate(out[i], a[i][k], b[k]);
        }
    }
    return out;
}

auto wide_solve(WideRows a, WideRows b) -> Result<WideRows> {
    const std::size_t n = a.size();
    if (!rectangular(a) || width(a) != n || !rectangular(b) || b.size() != n) {
        return make_error<WideRows>(MathError::domain_error);
    }
    const auto exponents = a | std::views::join | std::views::transform([](const WideReal& x) { return x.exponent(); });
    const std::int64_t least = std::ranges::fold_left(exponents, WideReal{}.exponent(), [](std::int64_t x, std::int64_t y) { return std::max(x, y); }) - 480;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            pivot = a[i][k].abs() > a[pivot][k].abs() ? i : pivot;
        }
        std::swap(a[k], a[pivot]);
        std::swap(b[k], b[pivot]);
        if (!a[k][k].defined() || a[k][k].is_zero() || a[k][k].exponent() < least) {
            return make_error<WideRows>(MathError::domain_error);
        }
        const WideReal inverse = WideReal{1.0} / a[k][k];
        for (std::size_t i = 0; i < n; ++i) {
            if (i != k) {
                const WideReal factor = -(a[i][k] * inverse);
                wide_accumulate(a[i], factor, a[k]);
                wide_accumulate(b[i], factor, b[k]);
            }
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::ranges::for_each(b[k], [&pivot = a[k][k]](WideReal& x) { x /= pivot; });
    }
    return b;
}

auto wide_cholesky(const WideRows& a) -> Result<WideRows> {
    if (!rectangular(a) || width(a) != a.size()) {
        return make_error<WideRows>(MathError::domain_error);
    }
    WideRows l = wide_zeros(a.size(), a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            l[i][j] = (a[i][j] - wide_dot(l[i], l[j])) / l[j][j];
        }
        const WideReal rest = a[i][i] - wide_dot(l[i], l[i]);
        if (!(rest > WideReal{})) {
            return make_error<WideRows>(MathError::domain_error);
        }
        l[i][i] = wide_sqrt(rest);
    }
    return l;
}

auto wide_rounded(const WideRow& row) -> Result<std::vector<double>> {
    return try_transform(row, [](const WideReal& x) { return x.rounded(); });
}
auto wide_rounded(const WideRows& a) -> Result<RealMatrix> {
    return try_transform(a, [](const WideRow& row) { return wide_rounded(row); }).and_then([](const std::vector<std::vector<double>>& rows) {
        return RealMatrix::from_rows(rows);
    });
}

}  // namespace nimblecas
