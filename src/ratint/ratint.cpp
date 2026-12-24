// Hermite reduction -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ratint;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.pfd;

namespace nimblecas {
namespace {

using Poly = BigRationalPoly;

// num / den, den never zero.
struct Frac {
    Poly num;
    Poly den;
};

[[nodiscard]] auto one_poly() -> Poly { return Poly::constant(BigRational::from_int(1)); }

// The sum in lowest terms; zero is 0/1.
[[nodiscard]] auto add(const Frac& x, const Frac& y) -> Result<Frac> {
    const Poly num = x.num.multiply(y.den).add(y.num.multiply(x.den));
    const Poly den = x.den.multiply(y.den);
    if (num.is_zero()) {
        return Frac{.num = Poly{}, .den = one_poly()};
    }
    return num.gcd(den).and_then([&](const auto& g) -> Result<Frac> {
        auto n = num.divide(g);
        auto d = den.divide(g);
        if (!n || !d) {
            return make_error<Frac>(MathError::domain_error);
        }
        return Frac{.num = std::move(n->quotient), .den = std::move(d->quotient)};
    });
}

// The antiderivative with constant term 0.
[[nodiscard]] auto antiderivative(const Poly& p) -> Result<Poly> {
    std::vector<BigRational> out{BigRational{}};
    std::int64_t power = 0;
    return try_for_each(p.coefficients(), [&](const BigRational& c) -> Result<void> {
        return c.divide(BigRational::from_int(++power)).transform([&](auto term) { out.push_back(std::move(term)); });
    }).and_then([&]() -> Result<Poly> { return Poly::from_coeffs(std::move(out)); });
}

// tau with v sigma + v' tau == 1, for a square-free v: the cofactor of v' in Euclid.
[[nodiscard]] auto derivative_cofactor(const Poly& v) -> Result<Poly> {
    Poly old_r = v;
    Poly r = v.derivative();
    Poly old_t;
    Poly t = one_poly();
    return try_repeat([&] { return !r.is_zero(); }, [&]() -> Result<void> {
        return old_r.divide(r).transform([&](auto dm) {
            old_r = std::exchange(r, std::move(dm.remainder));
            Poly next = old_t.subtract(dm.quotient.multiply(t));
            old_t = std::exchange(t, std::move(next));
        });
    }).and_then([&] { return old_r.coefficient(0).reciprocal(); }).and_then([&](const auto& unit) -> Result<Poly> { return old_t.scale(unit); });
}

}  // namespace

auto hermite_reduce(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<HermiteReduction> {
    using Out = HermiteReduction;
    // A/B = P + sum_i M_i / V_i^{k_i}.
    return square_free_partial_fractions(numerator, denominator).and_then([&](const auto& sf) -> Result<Out> {
        return antiderivative(to_bigratpoly(sf.polynomial_part)).and_then([&](auto whole) -> Result<Out> {
            Frac g{.num = std::move(whole), .den = one_poly()};  // the integrated part
            Frac h{.num = Poly{}, .den = one_poly()};             // the square-free integrand

            return try_for_each(sf.towers, [&](const auto& tower) -> Result<void> {
                const Poly v = to_bigratpoly(tower.base);
                const Poly slope = v.derivative();
                return derivative_cofactor(v).and_then([&](const auto& tau) -> Result<void> {
                    std::vector<Poly> powers{one_poly()};  // v^0 .. v^(k-1)
                    for (std::int64_t k = 1; k < tower.exponent; ++k) {
                        powers.push_back(powers.back().multiply(v));
                    }
                    Poly m = to_bigratpoly(tower.numerator);
                    std::int64_t k = tower.exponent;
                    return try_repeat([&] { return k >= 2; }, [&]() -> Result<void> {
                        // T = (M tau) mod V and S = (M - T V') / V, exactly.
                        return m.multiply(tau).divide(v).and_then([&](const auto& t) -> Result<void> {
                            auto s = m.subtract(t.remainder.multiply(slope)).divide(v);
                            auto below = BigRational::from_int(k - 1).reciprocal();
                            if (!s || !below) {
                                return make_error<void>(MathError::domain_error);
                            }
                            // int M/V^k = -T / ((k-1) V^(k-1)) + int (S + T'/(k-1)) / V^(k-1).
                            return add(g, Frac{.num = t.remainder.scale(below->negate()),
                                                    .den = powers.back()}).transform([&](auto next) {
                                g = std::move(next);
                                powers.pop_back();
                                m = s->quotient.add(t.remainder.derivative().scale(*below));
                                --k;
                            });
                        });
                    }).and_then([&] { return add(h, Frac{.num = std::move(m), .den = v}); }).transform(assign_to(h));
                });
            }).and_then([&]() -> Result<Out> {

                auto gn = to_ratpoly(g.num);
                auto gd = to_ratpoly(g.den);
                auto hn = to_ratpoly(h.num);
                auto hd = to_ratpoly(h.den);
                if (!gn || !gd || !hn || !hd) {
                    return make_error<Out>(MathError::overflow);
                }
                return Out{.rational_num = *std::move(gn),
                           .rational_den = *std::move(gd),
                           .integrand_num = *std::move(hn),
                           .integrand_den = *std::move(hd)};
            });
        });
    });
}

}  // namespace nimblecas
