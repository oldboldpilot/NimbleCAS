// LU decomposition over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matdecomp;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;

namespace nimblecas {
namespace {

// Is entry (i, j) of A equal to the given integer constant?
[[nodiscard]] auto entry_is(const Matrix& a, std::size_t i, std::size_t j, std::int64_t v)
    -> bool {
    return a.at(i, j) == Rational::from_int(v);
}

}  // namespace

// --- LU decomposition -------------------------------------------------------


// --- structure predicates ---------------------------------------------------

auto is_symmetric(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            if (!(a.at(i, j) == a.at(j, i))) {
                return false;
            }
        }
    }
    return true;
}

auto is_skew_symmetric(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        // Diagonal must be zero: A(i,i) == -A(i,i) forces A(i,i) == 0.
        if (!a.at(i, i).is_zero()) {
            return false;
        }
        for (std::size_t j = i + 1; j < n; ++j) {
            auto neg = a.at(j, i).negate();
            if (!neg || !(a.at(i, j) == *neg)) {
                return false;
            }
        }
    }
    return true;
}

auto is_diagonal(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_upper_triangular(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {  // strictly below the diagonal
            if (!a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_lower_triangular(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {  // strictly above the diagonal
            if (!a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_tridiagonal(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // Zero outside the main diagonal and the first sub/super-diagonals.
            const std::size_t diff = (i > j) ? (i - j) : (j - i);
            if (diff > 1 && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_banded(const Matrix& a, std::size_t lower_bandwidth, std::size_t upper_bandwidth)
    -> bool {
    const std::size_t rows = a.rows();
    const std::size_t cols = a.cols();
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            // Below the lower band: j < i - lower_bandwidth (guard the unsigned subtraction).
            const bool below = (i > lower_bandwidth) && (j < i - lower_bandwidth);
            // Above the upper band: j > i + upper_bandwidth.
            const bool above = (j > i) && (j - i > upper_bandwidth);
            if ((below || above) && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_upper_hessenberg(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i > j + 1 && !a.at(i, j).is_zero()) {  // below the first subdiagonal
                return false;
            }
        }
    }
    return true;
}

auto is_lower_hessenberg(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (j > i + 1 && !a.at(i, j).is_zero()) {  // above the first superdiagonal
                return false;
            }
        }
    }
    return true;
}

auto is_toeplitz(const Matrix& a) -> bool {
    const std::size_t rows = a.rows();
    const std::size_t cols = a.cols();
    for (std::size_t i = 1; i < rows; ++i) {
        for (std::size_t j = 1; j < cols; ++j) {
            if (!(a.at(i, j) == a.at(i - 1, j - 1))) {
                return false;
            }
        }
    }
    return true;
}

auto is_identity(const Matrix& a) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::int64_t expected = (i == j) ? 1 : 0;
            if (!entry_is(a, i, j, expected)) {
                return false;
            }
        }
    }
    return true;
}

}  // namespace nimblecas

namespace nimblecas {

auto lu_decompose(const Matrix& a) -> Result<LuDecomposition> {
    using Out = LuDecomposition;
    if (!a.is_square()) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n > kMaxLuSize) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (n == 0) {
        return Out{.l = Matrix::zero(0, 0), .u = Matrix::zero(0, 0), .permutation = {}, .sign = 1};
    }
    using Row = std::vector<BigRational>;
    std::vector<Row> m(n, Row(n));  // becomes U, with L's multipliers below the diagonal
    std::size_t i = 0;
    for (Row& row : m) {
        std::size_t j = 0;
        for (BigRational& v : row) {
            v = to_bigratpoly(RationalPoly::constant(a.at(i, j++))).coefficient(0);
        }
        ++i;
    }
    std::vector<std::size_t> perm(std::from_range, std::views::iota(std::size_t{0}, n));
    int sign = 1;
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        const auto top = std::ranges::next(m.begin(), static_cast<std::ptrdiff_t>(k));
        const auto found = std::ranges::find_if(
            top, m.end(), [k](const Row& row) { return !row.at(k).is_zero(); });
        if (found == m.end()) {
            return make_error<void>(MathError::domain_error);  // singular
        }
        if (found != top) {
            std::swap(perm.at(k), perm.at(static_cast<std::size_t>(found - m.begin())));
            std::ranges::iter_swap(found, top);
            sign = -sign;
        }
        auto row = std::ranges::next(top);
        return try_repeat([&] { return row != m.end(); }, [&]() -> Result<void> {
            return row->at(k).divide(top->at(k)).transform([&](auto factor) {
                for (auto&& [to, from] : std::views::zip(*row, *top) | std::views::drop(k + 1)) {
                    to = to.subtract(factor.multiply(from));
                }
                row->at(k) = std::move(factor);
                ++row;
            });
        });
    }).and_then([&]() -> Result<Out> {
        std::vector<std::vector<Rational>> lower(n, std::vector<Rational>(n));
        std::vector<std::vector<Rational>> upper(n, std::vector<Rational>(n));
        i = 0;
        return try_for_each(m, [&](const Row& row) -> Result<void> {
            std::size_t j = 0;
            return try_for_each(row, [&](const BigRational& v) -> Result<void> {
                return to_ratpoly(BigRationalPoly::constant(v)).transform([&](const auto& small) {
                    (i > j ? lower : upper).at(i).at(j) = small.coefficient(0);
                    ++j;
                });
            }).transform([&] {
                lower.at(i).at(i) = Rational::from_int(1);
                ++i;
            });
        }).and_then([&]() -> Result<Out> {
            auto l = Matrix::from_rows(std::move(lower));
            auto u = Matrix::from_rows(std::move(upper));
            if (!l || !u) {
                return make_error<Out>(MathError::domain_error);
            }
            return Out{.l = *std::move(l), .u = *std::move(u), .permutation = std::move(perm), .sign = sign};
        });
    });
}

}  // namespace nimblecas
