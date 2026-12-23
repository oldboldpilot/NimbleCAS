// LU decomposition over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matdecomp;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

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
            v = BigRationalPoly::from_ratpoly(RationalPoly::constant(a.at(i, j++))).coefficient(0);
        }
        ++i;
    }
    std::vector<std::size_t> perm(std::from_range, std::views::iota(std::size_t{0}, n));
    int sign = 1;
    for (std::size_t k = 0; k < n; ++k) {
        const auto top = std::ranges::next(m.begin(), static_cast<std::ptrdiff_t>(k));
        const auto found = std::ranges::find_if(
            top, m.end(), [k](const Row& row) { return !row.at(k).is_zero(); });
        if (found == m.end()) {
            return make_error<Out>(MathError::domain_error);  // singular
        }
        if (found != top) {
            std::swap(perm.at(k), perm.at(static_cast<std::size_t>(found - m.begin())));
            std::ranges::iter_swap(found, top);
            sign = -sign;
        }
        for (auto row = std::ranges::next(top); row != m.end(); ++row) {
            auto factor = row->at(k).divide(top->at(k));
            if (!factor) {
                return make_error<Out>(factor.error());
            }
            for (auto&& [to, from] : std::views::zip(*row, *top) | std::views::drop(k + 1)) {
                to = to.subtract(factor->multiply(from));
            }
            row->at(k) = *std::move(factor);
        }
    }
    std::vector<std::vector<Rational>> lower(n, std::vector<Rational>(n));
    std::vector<std::vector<Rational>> upper(n, std::vector<Rational>(n));
    i = 0;
    for (const Row& row : m) {
        std::size_t j = 0;
        for (const BigRational& v : row) {
            auto small = BigRationalPoly::constant(v).to_ratpoly();
            if (!small) {
                return make_error<Out>(small.error());
            }
            (i > j ? lower : upper).at(i).at(j) = small->coefficient(0);
            ++j;
        }
        lower.at(i).at(i) = Rational::from_int(1);
        ++i;
    }
    auto l = Matrix::from_rows(std::move(lower));
    auto u = Matrix::from_rows(std::move(upper));
    if (!l || !u) {
        return make_error<Out>(MathError::domain_error);
    }
    return Out{.l = *std::move(l), .u = *std::move(u), .permutation = std::move(perm), .sign = sign};
}

}  // namespace nimblecas
