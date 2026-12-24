// Implementation of nimblecas.painleve_rational.
// @author Olumuyiwa Oluwasanmi

module nimblecas.painleve_rational;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

using Poly = BigRationalPoly;

auto number(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto one() -> Poly { return Poly::constant(number(1)); }
// c z^degree
auto term(std::int64_t c, std::size_t degree) -> Poly { return Poly::monomial(number(c), degree); }

auto refusal(std::int64_t n) -> std::optional<MathError> {
    return n < 0 ? std::optional{MathError::domain_error} : n > kMaxPainleveIndex ? std::optional{MathError::not_implemented} : std::nullopt;
}
auto refusal(std::int64_t m, std::int64_t n, std::int64_t degree) -> std::optional<MathError> {
    return refusal(m).or_else([n] { return refusal(n); }).or_else([degree] { return degree > kMaxPainleveDegree ? std::optional{MathError::not_implemented} : std::nullopt; });
}
auto okamoto_degree(std::int64_t m, std::int64_t n) -> std::int64_t { return m * m + n * n + m * n - m - n; }

// The quotient of a division that the theory of these polynomials shows to be exact.
auto divided(const Poly& a, const Poly& b) -> Result<Poly> {
    return a.divide(b).transform([](const BigRatPolyDivMod& d) { return d.quotient; });
}
// f f'' - f'^2
auto hirota(const Poly& f) -> Poly {
    const Poly slope = f.derivative();
    return f.multiply(slope.derivative()).subtract(slope.multiply(slope));
}

// The element `n` of a sequence with p_(k+1) p_(k-1) = step(k, p_k) for k = 1, 2, ..
template <class Step>
auto sequence(Poly before, Poly current, std::int64_t n, Step step) -> Result<Poly> {
    if (n == 0) {
        return before;
    }
    Result<Poly> result = std::move(current);
    for (std::int64_t k = 1; k < n; ++k) {
        result = result.and_then([&](const Poly& now) {
            return step(k, now).and_then([&](const Poly& product) { return divided(product, before); }).transform([&](Poly next) {
                before = now;
                return next;
            });
        });
    }
    return result;
}

auto hermite(std::int64_t m, std::int64_t n) -> Result<Poly> {
    if (const auto e = refusal(m, n, std::min(m, kMaxPainleveIndex) * std::min(n, kMaxPainleveIndex))) {
        return make_error<Poly>(*e);
    }
    if (m == 0 || n == 0) {
        return one();
    }
    // 2k p_(k+1) p_(k-1) = +-(p p'' - p'^2) + 2k p^2
    const auto step = [](bool negative) {
        return [negative](std::int64_t k, const Poly& p) -> Result<Poly> {
            const Poly bilinear = hirota(p);
            const Poly square = p.multiply(p).scale(number(2 * k));
            return number(2 * k).reciprocal().transform([&](const BigRational& inverse) { return square.add(negative ? bilinear.negate() : bilinear).scale(inverse); });
        };
    };
    return sequence(one(), term(2, 1), n, step(true)).and_then([&](const Poly& first) { return sequence(one(), first, m, step(false)); });
}

auto okamoto(std::int64_t m, std::int64_t n) -> Result<Poly> {
    if (const auto e = refusal(m, n, okamoto_degree(std::clamp<std::int64_t>(m, 0, kMaxPainleveIndex), std::clamp<std::int64_t>(n, 0, kMaxPainleveIndex)))) {
        return make_error<Poly>(*e);
    }
    // With the other index fixed: p_(k+1) p_(k-1) = 9/2 (p p'' - p'^2) + (2 z^2 + 3 c(k)) p^2, divided by the leading
    // coefficient 2, so that all are monic.
    const auto monic_step = [](auto constant) {
        return [constant](std::int64_t k, const Poly& p) -> Result<Poly> {
            const Poly factor = term(2, 2).add(term(3 * constant(k), 0));
            return hirota(p).scale(number(9)).add(factor.multiply(p).multiply(p).scale(number(2))).monic();
        };
    };
    const auto in_n = [&](std::int64_t fixed, const Poly& first) { return sequence(one(), first, n, monic_step([fixed](std::int64_t k) { return 1 - fixed - 2 * k; })); };
    if (m == 0) {
        return in_n(0, one());
    }
    return in_n(1, term(1, 1)).and_then([&](const Poly& first) {
        return m == 1 ? Result<Poly>{first} : in_n(0, one()).and_then([&](const Poly& zeroth) { return sequence(zeroth, first, m, monic_step([n](std::int64_t k) { return 2 * k + n - 1; })); });
    });
}

// line + (upper' / upper - lower' / lower), where upper and lower have simple zeros and none in common.
auto from_tau(BigRational alpha, BigRational beta, const Poly& line, const Poly& upper, const Poly& lower) -> Result<RationalPainleveSolution> {
    const Poly under = upper.multiply(lower);
    const Poly over = line.multiply(under).add(upper.derivative().multiply(lower)).subtract(upper.multiply(lower.derivative()));
    return under.leading_coefficient().reciprocal().transform([&](const BigRational& inverse) {
        return RationalPainleveSolution{std::move(alpha), std::move(beta), over.scale(inverse), under.scale(inverse)};
    });
}

// -2 (v / 3)^2
auto beta_of(std::int64_t v) -> Result<BigRational> { return BigRational::make(BigInt::from_i64(-2 * v * v), BigInt::from_i64(9)); }

}  // namespace

auto yablonskii_vorobev_polynomial(std::int64_t n) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    return sequence(one(), term(1, 1), n, [](std::int64_t, const Poly& q) -> Result<Poly> { return term(1, 1).multiply(q).multiply(q).subtract(hirota(q).scale(number(4))); });
}

auto generalized_hermite_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly> {
    return hermite(m, n);
}

auto generalized_okamoto_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly> {
    return okamoto(m, n);
}

auto painleve2_rational(std::int64_t n) -> Result<RationalPainleveSolution> {
    if (n < -kMaxPainleveIndex || n > kMaxPainleveIndex) {
        return make_error<RationalPainleveSolution>(MathError::not_implemented);
    }
    if (n == 0) {
        return RationalPainleveSolution{number(0), number(0), Poly{}, one()};
    }
    const std::int64_t size = n < 0 ? -n : n;
    return zip_results(yablonskii_vorobev_polynomial(size - 1), yablonskii_vorobev_polynomial(size)).and_then([n](const auto& q) {
        const auto& [below, here] = q;
        return n > 0 ? from_tau(number(n), number(0), Poly{}, below, here) : from_tau(number(n), number(0), Poly{}, here, below);
    });
}

auto painleve4_rational(PainleveFourFamily family, std::int64_t m, std::int64_t n) -> Result<RationalPainleveSolution> {
    if (const auto e = refusal(m, n, 0)) {
        return make_error<RationalPainleveSolution>(*e);
    }
    const Poly twice = term(-2, 1);
    const auto third = BigRational::make(BigInt::from_i64(-2), BigInt::from_i64(3)).transform([](const BigRational& c) { return Poly::monomial(c, 1); });
    const auto joined = [](std::int64_t alpha, const Result<BigRational>& beta, const Result<Poly>& line, const Result<Poly>& upper, const Result<Poly>& lower) {
        return zip_results(beta, line, upper, lower).and_then([alpha](const auto& v) { return from_tau(number(alpha), std::get<0>(v), std::get<1>(v), std::get<2>(v), std::get<3>(v)); });
    };
    switch (family) {
        // For n = 0 or m = 0 the first two are w = 0, where the equation is singular.
        case PainleveFourFamily::hermite_first:
            return n == 0 ? make_error<RationalPainleveSolution>(MathError::domain_error) : joined(2 * m + n + 1, number(-2 * n * n), Poly{}, hermite(m + 1, n), hermite(m, n));
        case PainleveFourFamily::hermite_second:
            return m == 0 ? make_error<RationalPainleveSolution>(MathError::domain_error) : joined(-(m + 2 * n + 1), number(-2 * m * m), Poly{}, hermite(m, n), hermite(m, n + 1));
        case PainleveFourFamily::hermite_third: return joined(n - m, number(-2 * (m + n + 1) * (m + n + 1)), twice, hermite(m, n + 1), hermite(m + 1, n));
        case PainleveFourFamily::okamoto_first: return joined(2 * m + n, beta_of(3 * n - 1), third, okamoto(m + 1, n), okamoto(m, n));
        case PainleveFourFamily::okamoto_second: return joined(-(m + 2 * n), beta_of(3 * m - 1), third, okamoto(m, n), okamoto(m, n + 1));
        case PainleveFourFamily::okamoto_third: return joined(n - m, beta_of(3 * (m + n) + 1), third, okamoto(m, n + 1), okamoto(m + 1, n));
    }
    return make_error<RationalPainleveSolution>(MathError::domain_error);
}

}  // namespace nimblecas
