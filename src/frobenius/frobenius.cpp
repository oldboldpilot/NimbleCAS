// Invariant factors and the rational canonical form -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.frobenius;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigfrobenius;

namespace nimblecas {

auto companion_matrix(const RationalPoly& p) -> Result<Matrix> {
    if (p.degree() < 1) {
        return make_error<Matrix>(MathError::domain_error);  // zero / constant has no companion
    }
    auto monic = p.monic();
    if (!monic) {
        return make_error<Matrix>(monic.error());
    }
    const std::size_t n = static_cast<std::size_t>(monic->degree());

    // Right-column companion form: ones on the sub-diagonal, and the negated coefficients
    // c_0 .. c_{n-1} of the monic polynomial x^n + c_{n-1} x^{n-1} + ... + c_0 down the last
    // column. Its characteristic polynomial is exactly that monic polynomial.
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
    std::size_t i = 0;
    for (std::vector<Rational>& row : rows) {
        auto neg = monic->coefficient(i).negate();
        if (!neg) {
            return make_error<Matrix>(neg.error());
        }
        row.back() = *neg;
        if (i > 0) {
            *std::ranges::next(row.begin(), static_cast<std::ptrdiff_t>(i - 1)) =
                Rational::from_int(1);
        }
        ++i;
    }
    return Matrix::from_rows(std::move(rows));
}

auto invariant_factors_int64(const Matrix& a) -> Result<std::vector<RationalPoly>> {
    return BigMatrix::from_matrix(a)
        .and_then([](const BigMatrix& wide) { return invariant_factors(wide); })
        .and_then([](const std::vector<BigRationalPoly>& factors) {
            return try_transform(factors, [](const BigRationalPoly& f) { return f.to_ratpoly(); });
        });
}

auto minimal_polynomial_int64(const Matrix& a) -> Result<RationalPoly> {
    return BigMatrix::from_matrix(a)
        .and_then([](const BigMatrix& wide) { return minimal_polynomial(wide); })
        .and_then([](const BigRationalPoly& p) { return p.to_ratpoly(); });
}

auto rational_canonical_form_int64(const Matrix& a) -> Result<Matrix> {
    auto factors = invariant_factors_int64(a);
    if (!factors) {
        return make_error<Matrix>(factors.error());
    }
    const std::size_t n = a.rows();  // == sum of the invariant-factor degrees

    // Lay the companion block of each invariant factor along the diagonal.
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
    std::size_t off = 0;
    for (const RationalPoly& f : *factors) {
        auto block = companion_matrix(f);
        if (!block) {
            return make_error<Matrix>(block.error());
        }
        const std::size_t bs = block->rows();
        std::size_t i = 0;
        for (std::vector<Rational>& row :
             std::span{rows}.subspan(off, bs)) {
            std::size_t j = 0;
            for (Rational& entry : std::span{row}.subspan(off, bs)) {
                entry = block->at(i, j++);
            }
            ++i;
        }
        off += bs;
    }
    return Matrix::from_rows(std::move(rows));
}

}  // namespace nimblecas
