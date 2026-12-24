// Characteristic polynomial, determinant, inverse and rational eigenvalues over the unbounded
// rationals -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigeigen;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigratpoly;
import nimblecas.bigfactor;

namespace nimblecas {
namespace {

// Bits of the nonzero entries, to within a few per entry.
[[nodiscard]] auto entry_bits(const BigMatrix& a) -> std::size_t {
    const auto bits = [](const BigInt& v) {
        return (v.abs().to_string().size() - 1) * 10 / 3 + 1;
    };
    std::size_t total = 0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            const BigRational& v = a.at(i, j);
            if (!v.is_zero()) {
                total += bits(v.numerator()) + bits(v.denominator()) - 1;
            }
        }
    }
    return total;
}

// Sum of the diagonal entries of m (trace). For the square matrices used here rows == cols;
// the std::min guard keeps it well defined for any shape. BigRational add is infallible, so
// this cannot fail.
[[nodiscard]] auto matrix_trace(const BigMatrix& m) -> BigRational {
    BigRational acc{};  // 0/1
    const std::size_t d = std::min(m.rows(), m.cols());
    for (std::size_t i = 0; i < d; ++i) {
        acc = acc.add(m.at(i, i));
    }
    return acc;
}

// The characteristic polynomial by Faddeev and LeVerrier, low degree first. With M_1 = I and c_0 = 1,
//   c_k = -trace(A M_k) / k,   M_{k+1} = A M_k + c_k I,   p(x) = sum c_k x^(n-k).
[[nodiscard]] auto run_faddeev_leverrier(const BigMatrix& a) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (!a.is_square()) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n > kMaxBigEigenSize || entry_bits(a) > kMaxBigEigenBits) {
        return make_error<Out>(MathError::not_implemented);
    }
    BigMatrix m = BigMatrix::identity(n);
    return try_transform(std::views::iota(std::size_t{1}, n + 1),
                         [&](std::size_t k) {
                             return a.multiply(m).and_then([&](const BigMatrix& am) {
                                 return matrix_trace(am)
                                     .negate()
                                     .divide(BigRational::from_int(static_cast<std::int64_t>(k)))
                                     .and_then([&](const BigRational& ck) {
                                         return BigMatrix::identity(n)
                                             .scale(ck)
                                             .and_then([&](const BigMatrix& shift) { return am.add(shift); })
                                             .transform([&](BigMatrix next) {
                                                 m = std::move(next);
                                                 return ck;
                                             });
                                     });
                             });
                         })
        .transform([](Out down) {
            std::ranges::reverse(down);
            down.push_back(BigRational::from_int(1));
            return down;
        });
}

}  // namespace

// --- Public API -------------------------------------------------------------

auto characteristic_polynomial(const BigMatrix& a) -> Result<std::vector<BigRational>> {
    return run_faddeev_leverrier(a);
}

auto determinant(const BigMatrix& a) -> Result<BigRational> { return a.determinant(); }

auto inverse(const BigMatrix& a) -> Result<BigMatrix> {
    return a.solve(BigMatrix::identity(a.rows())).or_else([](MathError why) {
        // solve names a zero pivot, here it says that there is no inverse.
        return make_error<BigMatrix>(why == MathError::division_by_zero ? MathError::domain_error : why);
    });
}

auto rational_eigenvalues(const BigMatrix& a)
    -> Result<std::vector<std::pair<BigRational, std::int64_t>>> {
    using Eigenvalues = std::vector<std::pair<BigRational, std::int64_t>>;
    return characteristic_polynomial(a).and_then([&](auto poly) -> Result<Eigenvalues> {
        if (poly.size() <= 1) {
            return Eigenvalues{};  // 0x0
        }
        return factor_over_Q(BigRationalPoly::from_coeffs(std::move(poly))).and_then([&](const auto& factors) -> Result<Eigenvalues> {
            Eigenvalues out;
            return try_for_each(factors, [&](const auto& entry) -> Result<void> {
                const auto& [f, multiplicity] = entry;
                if (f.degree() != 1) {
                    return {};
                }
                return f.coefficient(0).negate().divide(f.coefficient(1)).transform([&](auto root) { out.emplace_back(std::move(root), multiplicity); });
            }).and_then([&]() -> Result<Eigenvalues> {
                std::ranges::sort(out, [](const auto& x, const auto& y) { return x.first < y.first; });
                return std::move(out);
            });
        });
    });
}

}  // namespace nimblecas
