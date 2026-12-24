// Eigenvalues and eigenvectors over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eigen;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigeigen;

namespace nimblecas {
namespace {

using Rows = std::vector<std::vector<BigRational>>;

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(v)).transform(
        [](const RationalPoly& p) { return p.coefficient(0); });
}

// Reduced row echelon form in place; returns the pivot column of each leading row.
[[nodiscard]] auto row_reduce(Rows& m, std::size_t n) -> Result<std::vector<std::size_t>> {
    using Out = std::vector<std::size_t>;
    Out pivots;
    auto top = m.begin();
    return try_for_each(std::views::iota(0UZ) | std::views::take_while([&](std::size_t col) { return col < n && top != m.end(); }), [&](std::size_t col) -> Result<void> {
        const auto found = std::ranges::find_if(
            top, m.end(), [&](const auto& row) { return !row.at(col).is_zero(); });
        if (found == m.end()) {
            return {};  // free column
        }
        std::ranges::iter_swap(found, top);
        return top->at(col).reciprocal().transform([&](const auto& inverse) {
            for (BigRational& v : *top) {
                v = v.multiply(inverse);
            }
            for (auto row = m.begin(); row != m.end(); ++row) {
                if (row == top || row->at(col).is_zero()) {
                    continue;
                }
                const BigRational factor = row->at(col);
                for (auto&& [to, from] : std::views::zip(*row, *top)) {
                    to = to.subtract(factor.multiply(from));
                }
            }
            pivots.push_back(col);
            ++top;
        });
    }).and_then([&]() -> Result<Out> { return std::move(pivots); });
}

}  // namespace

auto characteristic_polynomial_int64(const Matrix& a) -> Result<RationalPoly> {
    return to_bigmatrix(a)
        .and_then([](const BigMatrix& wide) { return characteristic_polynomial(wide); })
        .and_then([](std::vector<BigRational> c) { return to_ratpoly(BigRationalPoly::from_coeffs(std::move(c))); });
}

auto rational_eigenvalues_int64(const Matrix& a)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    return to_bigmatrix(a)
        .and_then([](const BigMatrix& wide) { return rational_eigenvalues(wide); })
        .and_then([](const std::vector<std::pair<BigRational, std::int64_t>>& found) {
            return try_transform(found, [](const std::pair<BigRational, std::int64_t>& one) {
                return narrow(one.first).transform([&](const Rational& value) { return std::pair{value, one.second}; });
            });
        });
}

auto eigenvectors_for(const Matrix& a, const Rational& eigenvalue)
    -> Result<std::vector<std::vector<Rational>>> {
    using Out = std::vector<std::vector<Rational>>;
    if (!a.is_square()) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n > kMaxBigEigenSize) {
        return make_error<Out>(MathError::not_implemented);
    }
    Rows b(n, std::vector<BigRational>(n));
    std::size_t i = 0;
    for (auto& row : b) {
        std::size_t j = 0;
        for (BigRational& v : row) {
            v = widen(a.at(i, j));
            if (i == j) {
                v = v.subtract(widen(eigenvalue));
            }
            ++j;
        }
        ++i;
    }
    return row_reduce(b, n).and_then([&](const auto& pivots) -> Result<Out> {
        Out basis;
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t free) -> Result<void> {
            if (std::ranges::contains(pivots, free)) {
                return {};
            }
            // x_free = 1, the other free variables 0; each pivot row gives its pivot variable.
            std::vector<Rational> v(n, Rational::from_int(0));
            v.at(free) = Rational::from_int(1);
            auto row = b.begin();
            return try_for_each(pivots, [&](const std::size_t p) -> Result<void> {
                return narrow((row++)->at(free).negate()).transform([&](const auto& entry) { v.at(p) = entry; });
            }).transform([&] { basis.push_back(std::move(v)); });
        }).and_then([&]() -> Result<Out> { return std::move(basis); });
    });
}

}  // namespace nimblecas
