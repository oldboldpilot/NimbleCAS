// Invariant factors and the rational canonical form -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.frobenius;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigfrobenius;

namespace nimblecas {

auto companion_matrix(const RationalPoly& p) -> Result<Matrix> {
    if (p.degree() < 1) {
        return make_error<Matrix>(MathError::domain_error);  // zero / constant has no companion
    }
    return p.monic().and_then([&](const auto& monic) -> Result<Matrix> {
        const std::size_t n = static_cast<std::size_t>(monic.degree());

        // Right-column companion form: ones on the sub-diagonal, and the negated coefficients
        // c_0 .. c_{n-1} of the monic polynomial x^n + c_{n-1} x^{n-1} + ... + c_0 down the last
        // column. Its characteristic polynomial is exactly that monic polynomial.
        std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
        std::size_t i = 0;
        return try_for_each(rows, [&](std::vector<Rational>& row) -> Result<void> {
            return monic.coefficient(i).negate().transform([&](const auto& neg) {
                row.back() = neg;
                if (i > 0) {
                    *std::ranges::next(row.begin(), static_cast<std::ptrdiff_t>(i - 1)) =
                        Rational::from_int(1);
                }
                ++i;
            });
        }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
    });
}

auto invariant_factors_int64(const Matrix& a) -> Result<std::vector<RationalPoly>> {
    return to_bigmatrix(a)
        .and_then([](const BigMatrix& wide) { return invariant_factors(wide); })
        .and_then([](const std::vector<BigRationalPoly>& factors) {
            return try_transform(factors, [](const BigRationalPoly& f) { return to_ratpoly(f); });
        });
}

auto minimal_polynomial_int64(const Matrix& a) -> Result<RationalPoly> {
    return to_bigmatrix(a)
        .and_then([](const BigMatrix& wide) { return minimal_polynomial(wide); })
        .and_then([](const BigRationalPoly& p) { return to_ratpoly(p); });
}

auto rational_canonical_form_int64(const Matrix& a) -> Result<Matrix> {
    return invariant_factors_int64(a).and_then([&](const auto& factors) -> Result<Matrix> {
        const std::size_t n = a.rows();  // == sum of the invariant-factor degrees

        // Lay the companion block of each invariant factor along the diagonal.
        std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
        std::size_t off = 0;
        return try_for_each(factors, [&](const RationalPoly& f) -> Result<void> {
            return companion_matrix(f).transform([&](const auto& block) {
                const std::size_t bs = block.rows();
                std::size_t i = 0;
                for (std::vector<Rational>& row :
                     std::span{rows}.subspan(off, bs)) {
                    std::size_t j = 0;
                    for (Rational& entry : std::span{row}.subspan(off, bs)) {
                        entry = block.at(i, j++);
                    }
                    ++i;
                }
                off += bs;
            });
        }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
    });
}

}  // namespace nimblecas
