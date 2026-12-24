// The implementation of nimblecas.bigalgnum.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigalgnum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

// Extended Euclidean algorithm over BigRationalPoly: returns (g, u, v) with u*a + v*b == g,
// g a greatest common divisor of a and b (the raw Bezout g, not normalised to monic — the
// inverse routine divides through by g's own leading value). Only divide is fallible; the
// magnitude-combining subtract/multiply are infallible over BigRational.
struct ExtGcd {
    BigRationalPoly g;
    BigRationalPoly u;
    BigRationalPoly v;
};

[[nodiscard]] auto ext_gcd(const BigRationalPoly& a, const BigRationalPoly& b)
    -> Result<ExtGcd> {
    BigRationalPoly r0 = a;
    BigRationalPoly r1 = b;
    BigRationalPoly s0 = BigRationalPoly::constant(BigRational::from_int(1));
    BigRationalPoly s1;  // zero
    BigRationalPoly t0;  // zero
    BigRationalPoly t1 = BigRationalPoly::constant(BigRational::from_int(1));
    return try_repeat([&] { return !r1.is_zero(); }, [&]() -> Result<void> {
        // r1 != 0
        return r0.divide(r1).transform([&](auto dm) {
            const BigRationalPoly& q = dm.quotient;
            // (s0, s1) <- (s1, s0 - q*s1); (t0, t1) <- (t1, t0 - q*t1); (r0, r1) <- (r1, rem).
            BigRationalPoly s_next = s0.subtract(q.multiply(s1));  // infallible
            BigRationalPoly t_next = t0.subtract(q.multiply(t1));  // infallible
            s0 = std::move(s1);
            s1 = std::move(s_next);
            t0 = std::move(t1);
            t1 = std::move(t_next);
            r0 = std::move(r1);
            r1 = std::move(dm.remainder);
        });
    }).and_then([&]() -> Result<ExtGcd> { return ExtGcd{.g = std::move(r0), .u = std::move(s0), .v = std::move(t0)}; });
}

// Exact determinant of a square BigRational matrix by Gaussian elimination over the field Q
// (BigRational is exact and unbounded, so this never rounds and never overflows). Row swaps
// flip the running sign; an all-zero pivot column yields a zero determinant.
[[nodiscard]] auto determinant(std::vector<std::vector<BigRational>> a) -> Result<BigRational> {
    const std::size_t n = a.size();
    BigRational det = BigRational::from_int(1);
    return try_find_first(std::views::iota(0UZ, n), [&](std::size_t col) -> Result<std::optional<BigRational>> {
        std::size_t piv = col;
        while (piv < n && a[piv][col].is_zero()) {
            ++piv;
        }
        if (piv == n) {
            return BigRational::from_int(0);  // singular: a full column of zeros below/at col
        }
        if (piv != col) {
            std::swap(a[piv], a[col]);
            det = det.negate();
        }
        const BigRational pivot = a[col][col];
        det = det.multiply(pivot);
        return try_for_each(std::views::iota(col + 1, std::max<std::size_t>(col + 1, n)), [&](std::size_t r) -> Result<void> {
            if (a[r][col].is_zero()) {
                return {};
            }
            // pivot != 0
            return a[r][col].divide(pivot).transform([&](const auto& factor) {
                for (std::size_t c = col; c < n; ++c) {
                    a[r][c] = a[r][c].subtract(factor.multiply(a[col][c]));
                }
            });
        }).and_then([&]() -> Result<std::optional<BigRational>> { return {}; });
    }).and_then([&](auto decided) -> Result<BigRational> {
        if (decided) {
            return *std::move(decided);
        }
        return std::move(det);
    });
}

}  // namespace

// --- BigNumberField ---------------------------------------------------------

auto BigNumberField::create(const BigRationalPoly& minimal) -> Result<BigNumberField> {
    if (minimal.is_zero() || minimal.degree() < 1) {
        // The zero polynomial and nonzero constants define no proper extension.
        return make_error<BigNumberField>(MathError::domain_error);
    }
    // Normalise to monic (same ideal, hence same field). No irreducibility proof: the
    // bignum tier has no factoring layer, so honesty is enforced at inverse() instead.
    return minimal.monic().and_then([&](auto monic) -> Result<BigNumberField> { return BigNumberField{CowPtr<BigRationalPoly>::make(std::move(monic))}; });
}

auto BigNumberField::zero() const -> BigAlgebraicNumber {
    return BigAlgebraicNumber{*this, BigRationalPoly{}};
}

auto BigNumberField::one() const -> BigAlgebraicNumber {
    return BigAlgebraicNumber{*this, BigRationalPoly::constant(BigRational::from_int(1))};
}

auto BigNumberField::from_bigrational(const BigRational& c) const -> BigAlgebraicNumber {
    return BigAlgebraicNumber{*this, BigRationalPoly::constant(c)};  // degree 0 < d
}

auto BigNumberField::from_poly(const BigRationalPoly& p) const -> Result<BigAlgebraicNumber> {
    // modulus is monic, hence nonzero
    return p.divide(*modulus_).and_then([&](auto dm) -> Result<BigAlgebraicNumber> { return BigAlgebraicNumber{*this, std::move(dm.remainder)}; });
}

auto BigNumberField::generator() const -> Result<BigAlgebraicNumber> {
    return from_poly(BigRationalPoly::monomial(BigRational::from_int(1), 1));  // x mod m
}

// --- BigAlgebraicNumber -----------------------------------------------------

auto BigAlgebraicNumber::add(const BigAlgebraicNumber& o) const -> Result<BigAlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    // Both degree < d => the sum is already reduced (infallible over BigRational).
    return BigAlgebraicNumber{field_, value_.add(o.value_)};
}

auto BigAlgebraicNumber::subtract(const BigAlgebraicNumber& o) const
    -> Result<BigAlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    return BigAlgebraicNumber{field_, value_.subtract(o.value_)};  // degree < d, reduced
}

auto BigAlgebraicNumber::negate() const -> Result<BigAlgebraicNumber> {
    return BigAlgebraicNumber{field_, value_.negate()};  // infallible; Result for parity
}

auto BigAlgebraicNumber::scale(const BigRational& s) const -> Result<BigAlgebraicNumber> {
    return BigAlgebraicNumber{field_, value_.scale(s)};  // degree unchanged, still reduced
}

auto BigAlgebraicNumber::multiply(const BigAlgebraicNumber& o) const
    -> Result<BigAlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    const BigRationalPoly prod = value_.multiply(o.value_);   // degree up to 2d-2 (infallible)
    // reduce mod m
    return prod.divide(field_.modulus()).and_then([&](auto dm) -> Result<BigAlgebraicNumber> { return BigAlgebraicNumber{field_, std::move(dm.remainder)}; });
}

auto BigAlgebraicNumber::inverse() const -> Result<BigAlgebraicNumber> {
    if (is_zero()) {
        return make_error<BigAlgebraicNumber>(MathError::division_by_zero);
    }
    // u*value_ + v*m = g. When m is irreducible g is a nonzero constant unit and
    // value_^{-1} = (u / g) mod m. When m is reducible and value_ shares a factor with it,
    // deg g >= 1 (not a unit): the element is a zero divisor, so it has no inverse.
    return ext_gcd(value_, field_.modulus()).and_then([&](const auto& eg) -> Result<BigAlgebraicNumber> {
        if (eg.g.degree() != 0) {  // non-unit gcd => not invertible (reducible modulus)
            return make_error<BigAlgebraicNumber>(MathError::division_by_zero);
        }
        const BigRational g_const = eg.g.coefficient(0);  // g has degree 0 here
        if (g_const.is_zero()) {  // unreachable for a nonzero element; honest guard regardless
            return make_error<BigAlgebraicNumber>(MathError::division_by_zero);
        }
        // g_const != 0
        return g_const.reciprocal().and_then([&](const auto& inv_g) -> Result<BigAlgebraicNumber> {
            return field_.from_poly(eg.u.scale(inv_g));  // (u / g) reduced mod m
        });
    });
}

auto BigAlgebraicNumber::divide(const BigAlgebraicNumber& o) const
    -> Result<BigAlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    // division_by_zero when o has no inverse
    return o.inverse().and_then([&](const auto& inv) -> Result<BigAlgebraicNumber> { return multiply(inv); });
}

auto BigAlgebraicNumber::pow(std::int64_t exponent) const -> Result<BigAlgebraicNumber> {
    if (exponent < 0) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    // Coefficients can double in length at every squaring. Past 2^16 bits the next product
    // would take seconds, and soon all of memory.
    const BigInt limit = BigInt::from_i64(2).pow(std::uint64_t{1} << 16U);
    const auto too_long = [&limit](const BigAlgebraicNumber& v) {
        return std::ranges::any_of(v.value_.coefficients(), [&limit](const BigRational& c) {
            return c.numerator().abs() > limit || c.denominator() > limit;
        });
    };
    BigAlgebraicNumber result = field_.one();
    BigAlgebraicNumber base = *this;
    // `exponent < 0` is refused above, so the exponent is a non-negative quantity;
    // holding it as one keeps the halving loop free of signed bit operations.
    auto e = static_cast<std::uint64_t>(exponent);
    return try_repeat([&] { return e > 0; }, [&]() -> Result<void> {
        return (((e & 1U) != 0) ? result.multiply(base).transform(assign_to(result)) : Result<void>{}).and_then([&]() -> Result<void> {
            e >>= 1U;
            if (too_long(result) || (e > 0 && too_long(base))) {
                return make_error<void>(MathError::overflow);
            }
            return e > 0 ? base.multiply(base).transform(assign_to(base)) : Result<void>{};
        });
    }).and_then([&]() -> Result<BigAlgebraicNumber> { return std::move(result); });
}

auto BigAlgebraicNumber::mult_matrix() const
    -> Result<std::vector<std::vector<BigRational>>> {
    const std::int64_t d = field_.degree();  // >= 1
    const std::size_t dd = static_cast<std::size_t>(d);
    const BigRationalPoly x = BigRationalPoly::monomial(BigRational::from_int(1), 1);
    std::vector<std::vector<BigRational>> rows(dd, std::vector<BigRational>(dd));
    BigRationalPoly current = value_;  // (*this) * alpha^0, already reduced
    return try_for_each(std::views::iota(0UZ, dd), [&](std::size_t j) -> Result<void> {
        for (std::size_t i = 0; i < dd; ++i) {
            rows[i][j] = current.coefficient(i);  // coordinate of alpha^i in current
        }
        const auto branch = [&]() -> Result<void> {
            if (j + 1 < dd) {
                const BigRationalPoly prod = current.multiply(x);  // multiply by alpha (infallible)
                // then reduce mod m
                return prod.divide(field_.modulus()).transform([&](auto dm) { current = std::move(dm.remainder); });
            }
            return {};
        };
        return branch();
    }).and_then([&]() -> Result<std::vector<std::vector<BigRational>>> { return std::move(rows); });
}

auto BigAlgebraicNumber::norm() const -> Result<BigRational> {
    return mult_matrix().and_then([&](auto m) -> Result<BigRational> { return determinant(std::move(m)); });
}

auto BigAlgebraicNumber::trace() const -> Result<BigRational> {
    return mult_matrix().and_then([&](const auto& m) -> Result<BigRational> {
        BigRational acc;  // canonical zero
        for (std::size_t i = 0; i < m.size(); ++i) {
            acc = acc.add(m[i][i]);  // diagonal sum
        }
        return std::move(acc);
    });
}

}  // namespace nimblecas
