// The implementation of nimblecas.algnum.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>

module nimblecas.algnum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.factor;
import nimblecas.matrix;

namespace nimblecas {
namespace {

// Extended Euclidean algorithm in Q[x]: returns (g, u, v) with u*a + v*b == g, where g is
// a greatest common divisor of a and b (not normalised to monic — the raw Bezout g is what
// the inverse routine needs, since it divides through by g's own leading value). Fails only
// on overflow, propagated from the underlying RationalPoly arithmetic.
struct ExtGcd {
    RationalPoly g;
    RationalPoly u;
    RationalPoly v;
};

[[nodiscard]] auto ext_gcd(const RationalPoly& a, const RationalPoly& b) -> Result<ExtGcd> {
    RationalPoly r0 = a;
    RationalPoly r1 = b;
    RationalPoly s0 = RationalPoly::constant(Rational::from_int(1));
    RationalPoly s1;  // zero
    RationalPoly t0;  // zero
    RationalPoly t1 = RationalPoly::constant(Rational::from_int(1));
    return try_repeat([&] { return !r1.is_zero(); }, [&]() -> Result<void> {
        // r1 != 0
        return r0.divide(r1).and_then([&](auto dm) -> Result<void> {
            const RationalPoly& q = dm.quotient;
            // (s0, s1) <- (s1, s0 - q*s1); (t0, t1) <- (t1, t0 - q*t1); (r0, r1) <- (r1, rem).
            return q.multiply(s1).and_then([&](const auto& qs) { return s0.subtract(qs); }).and_then([&](auto s_next) -> Result<void> {
                return q.multiply(t1).and_then([&](const auto& qt) { return t0.subtract(qt); }).transform([&](auto t_next) {
                    s0 = std::move(s1);
                    s1 = std::move(s_next);
                    t0 = std::move(t1);
                    t1 = std::move(t_next);
                    r0 = std::move(r1);
                    r1 = std::move(dm.remainder);
                });
            });
        });
    }).and_then([&]() -> Result<ExtGcd> { return ExtGcd{.g = std::move(r0), .u = std::move(s0), .v = std::move(t0)}; });
}

// The d x d rational matrix of multiplication by `value` on {1, alpha, ..., alpha^(d-1)}: column j holds the residue coordinates
// of value alpha^j.
[[nodiscard]] auto mult_matrix(const NumberField& field, const RationalPoly& value) -> Result<Matrix> {
    const std::int64_t d = field.degree();  // >= 1
    const std::size_t dd = static_cast<std::size_t>(d);
    const RationalPoly x = RationalPoly::monomial(Rational::from_int(1), 1);
    std::vector<std::vector<Rational>> rows(dd, std::vector<Rational>(dd));
    RationalPoly current = value;  // value alpha^0, already reduced
    return try_for_each(std::views::iota(0UZ, dd), [&](std::size_t j) -> Result<void> {
        for (std::size_t i = 0; i < dd; ++i) {
            rows[i][j] = current.coefficient(i);  // coordinate of alpha^i in current
        }
        const auto branch = [&]() -> Result<void> {
            if (j + 1 < dd) {
                // multiply by alpha, then reduce mod m
                return current.multiply(x).and_then([&](const auto& prod) { return prod.divide(field.modulus()); }).transform([&](auto dm) { current = std::move(dm.remainder); });
            }
            return {};
        };
        return branch();
    }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
}

}  // namespace

// --- NumberField ------------------------------------------------------------

auto NumberField::create(const RationalPoly& minimal) -> Result<NumberField> {
    if (minimal.is_zero() || minimal.degree() < 1) {
        // The zero polynomial and nonzero constants define no proper extension.
        return make_error<NumberField>(MathError::domain_error);
    }
    // Normalise to monic (same ideal, hence same field).
    return minimal.monic().and_then([&](auto monic) -> Result<NumberField> {
        // Verify irreducibility over Q: the factorization of the primitive part must be a
        // single irreducible factor of multiplicity 1. A reducible m (e.g. x^2 - 1) yields
        // two factors and is rejected here, keeping the field honest.
        return factor_over_Q_int64(monic).and_then([&](const auto& factors) -> Result<NumberField> {
            if (factors.size() != 1 || factors.front().second != 1) {
                return make_error<NumberField>(MathError::domain_error);
            }
            return NumberField{CowPtr<RationalPoly>::make(std::move(monic))};
        });
    });
}

auto NumberField::zero() const -> AlgebraicNumber {
    return AlgebraicNumber{*this, RationalPoly{}};
}

auto NumberField::one() const -> AlgebraicNumber {
    return AlgebraicNumber{*this, RationalPoly::constant(Rational::from_int(1))};
}

auto NumberField::from_rational(const Rational& c) const -> AlgebraicNumber {
    return AlgebraicNumber{*this, RationalPoly::constant(c)};  // degree 0 < d, already reduced
}

auto NumberField::from_poly(const RationalPoly& p) const -> Result<AlgebraicNumber> {
    // modulus is monic, hence nonzero
    return p.divide(*modulus_).and_then([&](auto dm) -> Result<AlgebraicNumber> { return AlgebraicNumber{*this, std::move(dm.remainder)}; });
}

auto NumberField::generator() const -> Result<AlgebraicNumber> {
    return from_poly(RationalPoly::monomial(Rational::from_int(1), 1));  // x mod m
}

// --- AlgebraicNumber --------------------------------------------------------

auto AlgebraicNumber::add(const AlgebraicNumber& o) const -> Result<AlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    // both degree < d => sum degree < d, already reduced
    return value_.add(o.value_).and_then([&](auto sum) -> Result<AlgebraicNumber> { return AlgebraicNumber{field_, std::move(sum)}; });
}

auto AlgebraicNumber::subtract(const AlgebraicNumber& o) const -> Result<AlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    // degree < d, already reduced
    return value_.subtract(o.value_).and_then([&](auto diff) -> Result<AlgebraicNumber> { return AlgebraicNumber{field_, std::move(diff)}; });
}

auto AlgebraicNumber::negate() const -> Result<AlgebraicNumber> {
    return value_.scale(Rational::from_int(-1)).and_then([&](auto neg) -> Result<AlgebraicNumber> { return AlgebraicNumber{field_, std::move(neg)}; });
}

auto AlgebraicNumber::multiply(const AlgebraicNumber& o) const -> Result<AlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    // degree up to 2d-2
    return value_.multiply(o.value_).and_then([&](const auto& prod) {
        // reduce mod m
        return prod.divide(field_.modulus());
    }).and_then([&](auto dm) -> Result<AlgebraicNumber> { return AlgebraicNumber{field_, std::move(dm.remainder)}; });
}

auto AlgebraicNumber::inverse() const -> Result<AlgebraicNumber> {
    if (is_zero()) {
        return make_error<AlgebraicNumber>(MathError::division_by_zero);
    }
    // gcd(value_, m) is a nonzero constant g (m irreducible, 0 != deg value_ < d), with
    // u*value_ + v*m = g. Then value_^{-1} = (u / g) reduced mod m.
    return ext_gcd(value_, field_.modulus()).and_then([&](const auto& eg) -> Result<AlgebraicNumber> {
        const Rational g_const = eg.g.coefficient(0);  // g has degree 0 here
        assert(eg.g.degree() == 0 && !g_const.is_zero() &&
               "gcd(a, m) must be a nonzero constant for irreducible m and 0 != deg a < d");
        if (g_const.is_zero()) {  // unreachable for a valid field; honest guard regardless
            return make_error<AlgebraicNumber>(MathError::domain_error);
        }
        return Rational::from_int(1).divide(g_const).and_then([&](const auto& inv_g) {
            // u / g
            return eg.u.scale(inv_g);
        }).and_then([&](const auto& u_scaled) -> Result<AlgebraicNumber> {
            return field_.from_poly(u_scaled);  // reduce mod m
        });
    });
}

auto AlgebraicNumber::divide(const AlgebraicNumber& o) const -> Result<AlgebraicNumber> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    // division_by_zero when o == 0
    return o.inverse().and_then([&](const auto& inv) -> Result<AlgebraicNumber> { return multiply(inv); });
}

auto AlgebraicNumber::pow(std::int64_t exponent) const -> Result<AlgebraicNumber> {
    if (exponent < 0) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    AlgebraicNumber result = field_.one();
    AlgebraicNumber base = *this;
    // `exponent < 0` is refused above, so the exponent is a non-negative quantity;
    // holding it as one keeps the halving loop free of signed bit operations.
    auto e = static_cast<std::uint64_t>(exponent);
    return try_repeat([&] { return e > 0; }, [&]() -> Result<void> {
        return (((e & 1U) != 0) ? result.multiply(base).transform(assign_to(result)) : Result<void>{}).and_then([&]() -> Result<void> {
            e >>= 1U;
            return e > 0 ? base.multiply(base).transform(assign_to(base)) : Result<void>{};
        });
    }).and_then([&]() -> Result<AlgebraicNumber> { return std::move(result); });
}

auto AlgebraicNumber::norm() const -> Result<Rational> {
    return mult_matrix(field_, value_).and_then([&](const auto& m) -> Result<Rational> { return m.determinant(); });
}

auto AlgebraicNumber::trace() const -> Result<Rational> {
    return mult_matrix(field_, value_).and_then([&](const auto& m) -> Result<Rational> { return m.trace(); });
}

}  // namespace nimblecas
