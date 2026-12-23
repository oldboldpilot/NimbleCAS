// Matrix exponential over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matexp;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;

namespace nimblecas {
namespace {

[[nodiscard]] auto too_large(const BigMatrix& m) -> bool {
    const auto bits = [](const BigInt& v) {
        return (v.abs().to_string().size() - 1) * 10 / 3 + 1;
    };
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            if (bits(m.at(i, j).numerator()) + bits(m.at(i, j).denominator()) > kMaxExpBits) {
                return true;
            }
        }
    }
    return false;
}

// a * b within the entry budget.
[[nodiscard]] auto times(const BigMatrix& a, const BigMatrix& b) -> Result<BigMatrix> {
    auto out = a.multiply(b);
    if (out && too_large(*out)) {
        return make_error<BigMatrix>(MathError::not_implemented);
    }
    return out;
}

[[nodiscard]] auto widen(const Matrix& a) -> Result<BigMatrix> {
    if (!a.is_square()) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    if (a.rows() > kMaxExpSize) {
        return make_error<BigMatrix>(MathError::not_implemented);
    }
    return BigMatrix::from_matrix(a);
}

[[nodiscard]] auto narrow(const BigMatrix& m) -> Result<Matrix> {
    if (m.rows() == 0) {
        return Matrix::zero(0, 0);
    }
    std::vector<std::vector<Rational>> rows(m.rows(), std::vector<Rational>(m.cols()));
    std::size_t i = 0;
    for (auto& row : rows) {
        std::size_t j = 0;
        for (Rational& entry : row) {
            auto small = BigRationalPoly::constant(m.at(i, j++)).to_ratpoly();
            if (!small) {
                return make_error<Matrix>(small.error());
            }
            entry = small->coefficient(0);
        }
        ++i;
    }
    return Matrix::from_rows(std::move(rows));
}

// The diagonal [q/q] approximant of e^A.
[[nodiscard]] auto pade(const BigMatrix& a, std::size_t q) -> Result<BigMatrix> {
    if (q > kMaxPadeDegree) {
        return make_error<BigMatrix>(MathError::not_implemented);
    }
    const std::size_t n = a.rows();
    BigMatrix power = BigMatrix::identity(n);
    BigMatrix num = BigMatrix::zero(n, n);
    BigMatrix den = BigMatrix::zero(n, n);
    BigRational c = BigRational::from_int(1);
    for (std::size_t k = 0; k <= q; ++k) {
        auto term = power.scale(c);
        if (!term) {
            return term;
        }
        auto signed_term = term->scale(BigRational::from_int(k % 2 == 0 ? 1 : -1));
        if (!signed_term) {
            return signed_term;
        }
        auto next_num = num.add(*term);
        auto next_den = den.add(*signed_term);
        if (!next_num || !next_den) {
            return make_error<BigMatrix>(MathError::domain_error);
        }
        num = *std::move(next_num);
        den = *std::move(next_den);
        if (k == q) {
            break;
        }
        auto next_power = times(power, a);
        if (!next_power) {
            return next_power;
        }
        power = *std::move(next_power);
        // c_{k+1} = c_k (q - k) / ((k + 1) (2q - k)).
        auto ratio = BigRational::from_int(static_cast<std::int64_t>(q - k))
                         .divide(BigRational::from_int(
                             static_cast<std::int64_t>((k + 1) * (2 * q - k))));
        if (!ratio) {
            return make_error<BigMatrix>(ratio.error());
        }
        c = c.multiply(*ratio);
    }
    if (n == 0) {
        return num;
    }
    auto out = den.solve(num);
    if (!out) {
        // A singular denominator has no approximant.
        return make_error<BigMatrix>(out.error() == MathError::division_by_zero
                                         ? MathError::domain_error
                                         : out.error());
    }
    return out;
}

}  // namespace

auto is_nilpotent(const Matrix& a) -> Result<bool> {
    auto wide = widen(a);
    if (!wide) {
        return make_error<bool>(wide.error());
    }
    const std::size_t n = a.rows();
    BigMatrix power = BigMatrix::identity(n);
    for (std::size_t k = 0; k < n; ++k) {
        auto next = times(power, *wide);
        if (!next) {
            return make_error<bool>(next.error());
        }
        power = *std::move(next);
    }
    return power.is_equal(BigMatrix::zero(n, n));
}

auto matrix_exp_taylor(const Matrix& a, std::int64_t terms) -> Result<Matrix> {
    if (terms < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    auto wide = widen(a);
    if (!wide) {
        return make_error<Matrix>(wide.error());
    }
    const std::size_t n = a.rows();
    BigMatrix term = BigMatrix::identity(n);  // A^k / k!
    BigMatrix sum = term;
    const BigMatrix nothing = BigMatrix::zero(n, n);
    for (std::int64_t k = 1; k < terms && !term.is_equal(nothing); ++k) {
        if (k > kMaxTaylorTerms) {
            return make_error<Matrix>(MathError::not_implemented);
        }
        auto inverse = BigRational::from_int(k).reciprocal();
        auto product = times(term, *wide);
        if (!inverse || !product) {
            return make_error<Matrix>(product ? inverse.error() : product.error());
        }
        auto next = product->scale(*inverse);
        if (!next) {
            return make_error<Matrix>(next.error());
        }
        term = *std::move(next);
        auto total = sum.add(term);
        if (!total) {
            return make_error<Matrix>(total.error());
        }
        sum = *std::move(total);
    }
    return narrow(sum);
}

auto matrix_exp_pade(const Matrix& a, std::size_t q) -> Result<Matrix> {
    if (q < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return widen(a).and_then([q](const BigMatrix& m) { return pade(m, q); }).and_then(narrow);
}

auto matrix_exp(const Matrix& a, std::size_t q, std::size_t scaling_power) -> Result<Matrix> {
    if (!a.is_square() || q < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (scaling_power > kMaxScalingPower) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    auto wide = widen(a);
    if (!wide) {
        return make_error<Matrix>(wide.error());
    }
    auto scale = BigRational::from_int(std::int64_t{1} << scaling_power).reciprocal();
    if (!scale) {
        return make_error<Matrix>(scale.error());
    }
    auto x = wide->scale(*scale).and_then([q](const BigMatrix& m) { return pade(m, q); });
    for (std::size_t i = 0; x && i < scaling_power; ++i) {
        x = times(*x, *x);
    }
    return x.and_then(narrow);
}

}  // namespace nimblecas
