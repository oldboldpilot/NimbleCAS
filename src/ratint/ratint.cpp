// Hermite reduction -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ratint;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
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
    auto g = num.gcd(den);
    if (!g) {
        return make_error<Frac>(g.error());
    }
    auto n = num.divide(*g);
    auto d = den.divide(*g);
    if (!n || !d) {
        return make_error<Frac>(MathError::domain_error);
    }
    return Frac{.num = std::move(n->quotient), .den = std::move(d->quotient)};
}

// The antiderivative with constant term 0.
[[nodiscard]] auto antiderivative(const Poly& p) -> Result<Poly> {
    std::vector<BigRational> out{BigRational{}};
    std::int64_t power = 0;
    for (const BigRational& c : p.coefficients()) {
        auto term = c.divide(BigRational::from_int(++power));
        if (!term) {
            return make_error<Poly>(term.error());
        }
        out.push_back(*std::move(term));
    }
    return Poly::from_coeffs(std::move(out));
}

// tau with v sigma + v' tau == 1, for a square-free v: the cofactor of v' in Euclid.
[[nodiscard]] auto derivative_cofactor(const Poly& v) -> Result<Poly> {
    Poly old_r = v;
    Poly r = v.derivative();
    Poly old_t;
    Poly t = one_poly();
    while (!r.is_zero()) {
        auto dm = old_r.divide(r);
        if (!dm) {
            return make_error<Poly>(dm.error());
        }
        old_r = std::exchange(r, std::move(dm->remainder));
        Poly next = old_t.subtract(dm->quotient.multiply(t));
        old_t = std::exchange(t, std::move(next));
    }
    auto unit = old_r.coefficient(0).reciprocal();
    if (!unit) {
        return make_error<Poly>(unit.error());
    }
    return old_t.scale(*unit);
}

}  // namespace

auto hermite_reduce(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<HermiteReduction> {
    using Out = HermiteReduction;
    // A/B = P + sum_i M_i / V_i^{k_i}.
    auto sf = square_free_partial_fractions(numerator, denominator);
    if (!sf) {
        return make_error<Out>(sf.error());
    }
    auto whole = antiderivative(Poly::from_ratpoly(sf->polynomial_part));
    if (!whole) {
        return make_error<Out>(whole.error());
    }
    Frac g{.num = *std::move(whole), .den = one_poly()};  // the integrated part
    Frac h{.num = Poly{}, .den = one_poly()};             // the square-free integrand

    for (const auto& tower : sf->towers) {
        const Poly v = Poly::from_ratpoly(tower.base);
        const Poly slope = v.derivative();
        auto tau = derivative_cofactor(v);
        if (!tau) {
            return make_error<Out>(tau.error());
        }
        std::vector<Poly> powers{one_poly()};  // v^0 .. v^(k-1)
        for (std::int64_t k = 1; k < tower.exponent; ++k) {
            powers.push_back(powers.back().multiply(v));
        }
        Poly m = Poly::from_ratpoly(tower.numerator);
        for (std::int64_t k = tower.exponent; k >= 2; --k) {
            // T = (M tau) mod V and S = (M - T V') / V, exactly.
            auto t = m.multiply(*tau).divide(v);
            if (!t) {
                return make_error<Out>(t.error());
            }
            auto s = m.subtract(t->remainder.multiply(slope)).divide(v);
            auto below = BigRational::from_int(k - 1).reciprocal();
            if (!s || !below) {
                return make_error<Out>(MathError::domain_error);
            }
            // int M/V^k = -T / ((k-1) V^(k-1)) + int (S + T'/(k-1)) / V^(k-1).
            auto next = add(g, Frac{.num = t->remainder.scale(below->negate()),
                                    .den = powers.back()});
            if (!next) {
                return make_error<Out>(next.error());
            }
            g = *std::move(next);
            powers.pop_back();
            m = s->quotient.add(t->remainder.derivative().scale(*below));
        }
        auto next = add(h, Frac{.num = std::move(m), .den = v});
        if (!next) {
            return make_error<Out>(next.error());
        }
        h = *std::move(next);
    }

    auto gn = g.num.to_ratpoly();
    auto gd = g.den.to_ratpoly();
    auto hn = h.num.to_ratpoly();
    auto hd = h.den.to_ratpoly();
    if (!gn || !gd || !hn || !hd) {
        return make_error<Out>(MathError::overflow);
    }
    return Out{.rational_num = *std::move(gn),
               .rational_den = *std::move(gd),
               .integrand_num = *std::move(hn),
               .integrand_den = *std::move(hd)};
}

}  // namespace nimblecas
