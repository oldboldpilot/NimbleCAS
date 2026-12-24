// Matrix exponential over Q -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matexp;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;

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
    return to_bigmatrix(a);
}

[[nodiscard]] auto narrow(const BigMatrix& m) -> Result<Matrix> {
    if (m.rows() == 0) {
        return Matrix::zero(0, 0);
    }
    std::vector<std::vector<Rational>> rows(m.rows(), std::vector<Rational>(m.cols()));
    std::size_t i = 0;
    return try_for_each(rows, [&](auto& row) -> Result<void> {
        std::size_t j = 0;
        return try_for_each(row, [&](Rational& entry) -> Result<void> {
            return to_ratpoly(BigRationalPoly::constant(m.at(i, j++))).transform([&](const auto& small) { entry = small.coefficient(0); });
        }).transform([&] { ++i; });
    }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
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
    return widen(a).and_then([&](const auto& wide) -> Result<bool> {
        const std::size_t n = a.rows();
        BigMatrix power = BigMatrix::identity(n);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
            return times(power, wide).transform(assign_to(power));
        }).and_then([&]() -> Result<bool> { return power.is_equal(BigMatrix::zero(n, n)); });
    });
}

auto matrix_exp_taylor(const Matrix& a, std::int64_t terms) -> Result<Matrix> {
    if (terms < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return widen(a).and_then([&](const auto& wide) -> Result<Matrix> {
        const std::size_t n = a.rows();
        BigMatrix term = BigMatrix::identity(n);  // A^k / k!
        BigMatrix sum = term;
        const BigMatrix nothing = BigMatrix::zero(n, n);
        std::int64_t k = 1;
        return try_repeat([&] { return k < terms && !term.is_equal(nothing); }, [&]() -> Result<void> {
            if (k > kMaxTaylorTerms) {
                return make_error<void>(MathError::not_implemented);
            }
            return zip_results(BigRational::from_int(k).reciprocal(), times(term, wide)).and_then(unpacked([&](const auto& inverse, const auto& product) -> Result<void> {
                return product.scale(inverse).and_then([&](auto next) -> Result<void> {
                    term = std::move(next);
                    return sum.add(term).transform([&](auto total) {
                        sum = std::move(total);
                        ++k;
                    });
                });
            }));
        }).and_then([&]() -> Result<Matrix> { return narrow(sum); });
    });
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
    return widen(a).and_then([&](const auto& wide) -> Result<Matrix> {
        return BigRational::from_int(std::int64_t{1} << scaling_power).reciprocal().and_then([&](const auto& scale) -> Result<Matrix> {
            auto x = wide.scale(scale).and_then([q](const BigMatrix& m) { return pade(m, q); });
            for (std::size_t i = 0; x && i < scaling_power; ++i) {
                x = times(*x, *x);
            }
            return x.and_then(narrow);
        });
    });
}

}  // namespace nimblecas
