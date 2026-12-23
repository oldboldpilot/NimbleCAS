// Eigenvalues and eigenvectors over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigeigen;

namespace nimblecas {
namespace {

using Rows = std::vector<std::vector<BigRational>>;

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return BigRationalPoly::from_ratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return BigRationalPoly::constant(v).to_ratpoly().transform(
        [](const RationalPoly& p) { return p.coefficient(0); });
}

// Reduced row echelon form in place; returns the pivot column of each leading row.
[[nodiscard]] auto row_reduce(Rows& m, std::size_t n) -> Result<std::vector<std::size_t>> {
    using Out = std::vector<std::size_t>;
    Out pivots;
    auto top = m.begin();
    for (std::size_t col = 0; col < n && top != m.end(); ++col) {
        const auto found = std::ranges::find_if(
            top, m.end(), [&](const auto& row) { return !row.at(col).is_zero(); });
        if (found == m.end()) {
            continue;  // free column
        }
        std::ranges::iter_swap(found, top);
        const auto inverse = top->at(col).reciprocal();
        if (!inverse) {
            return make_error<Out>(inverse.error());
        }
        for (BigRational& v : *top) {
            v = v.multiply(*inverse);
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
    }
    return pivots;
}

}  // namespace

auto characteristic_polynomial(const Matrix& a) -> Result<RationalPoly> {
    auto wide = BigMatrix::from_matrix(a);
    if (!wide) {
        return make_error<RationalPoly>(wide.error());
    }
    return characteristic_polynomial(*wide).and_then([](std::vector<BigRational> c) {
        return BigRationalPoly::from_coeffs(std::move(c)).to_ratpoly();
    });
}

auto rational_eigenvalues(const Matrix& a)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    using Out = std::vector<std::pair<Rational, std::int64_t>>;
    auto wide = BigMatrix::from_matrix(a);
    if (!wide) {
        return make_error<Out>(wide.error());
    }
    auto found = rational_eigenvalues(*wide);
    if (!found) {
        return make_error<Out>(found.error());
    }
    Out out;
    for (const auto& [value, multiplicity] : *found) {
        auto small = narrow(value);
        if (!small) {
            return make_error<Out>(small.error());
        }
        out.emplace_back(*small, multiplicity);
    }
    return out;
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
    auto pivots = row_reduce(b, n);
    if (!pivots) {
        return make_error<Out>(pivots.error());
    }
    Out basis;
    for (std::size_t free = 0; free < n; ++free) {
        if (std::ranges::contains(*pivots, free)) {
            continue;
        }
        // x_free = 1, the other free variables 0; each pivot row gives its pivot variable.
        std::vector<Rational> v(n, Rational::from_int(0));
        v.at(free) = Rational::from_int(1);
        auto row = b.begin();
        for (const std::size_t p : *pivots) {
            auto entry = narrow((row++)->at(free).negate());
            if (!entry) {
                return make_error<Out>(entry.error());
            }
            v.at(p) = *entry;
        }
        basis.push_back(std::move(v));
    }
    return basis;
}

}  // namespace nimblecas
