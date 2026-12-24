// Implementation of nimblecas.bernoulli_polynomials.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bernoulli_polynomials;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;
import nimblecas.diophantine;

namespace nimblecas {
namespace {

using Q = BigRational;
using Poly = BigRationalPoly;

constexpr std::int64_t kMostOrder = 400;
constexpr std::int64_t kMostGeneralizedOrder = 150;
constexpr std::int64_t kMostPower = 100;

auto num(std::int64_t v) -> Q { return Q::from_int(v); }
auto over(std::int64_t v) -> Q { return num(v).reciprocal().value_or(Q{}); }
auto refusal(std::int64_t n, std::int64_t most) -> std::optional<MathError> {
    return n < 0 ? std::optional{MathError::domain_error} : n > most ? std::optional{MathError::not_implemented} : std::nullopt;
}

// B_0 .. B_n from the tangent numbers T_(2k - 1) (R. Brent and D. Harvey 2013, Algorithm TangentNumbers).
auto tangent_numbers(std::int64_t count) -> std::vector<BigInt> {
    std::vector<BigInt> t{BigInt::from_i64(1)};
    for (std::int64_t k = 1; k < count; ++k) {
        t.push_back(t.back() * BigInt::from_i64(k));
    }
    for (std::int64_t k = 1; k < count; ++k) {
        // t_j = (j - k) t_(j-1) + (j - k + 2) t_j for j = k .. count - 1.
        BigInt before;
        for (auto&& [i, v] : t | std::views::drop(k) | std::views::enumerate) {
            const BigInt& left = i == 0 ? v : before;
            v = (i == 0 ? BigInt{} : left * BigInt::from_i64(i)) + v * BigInt::from_i64(i + 2);
            before = v;
        }
    }
    return t;
}
auto all_bernoulli(std::int64_t n) -> std::vector<Q> {
    std::vector<Q> out{num(1), over(-2)};
    if (n >= 2) {
        BigInt power = BigInt::from_i64(1);  // 4^k
        for (const auto& [i, t] : tangent_numbers(n / 2) | std::views::enumerate) {
            // B_(2k) = (-1)^(k-1) 2k T_(2k-1) / (4^k (4^k - 1)).
            const std::int64_t k = i + 1;
            power = power * BigInt::from_i64(4);
            const BigInt top = t * BigInt::from_i64(k % 2 == 1 ? 2 * k : -2 * k);
            out.push_back(Q::make(top, power * (power - BigInt::from_i64(1))).value_or(Q{}));
            out.push_back(num(0));
        }
    }
    return out;
}
auto two_power(std::int64_t n) -> BigInt { return BigInt::from_i64(2).pow(static_cast<std::uint64_t>(n)); }

// sum over k of binomial(n, k) a_k x^(n - k)
auto appell_polynomial(std::int64_t n, const std::vector<Q>& a) -> Poly {
    std::vector<Q> out;
    Q binomial = num(1);
    for (const auto& [k, v] : a | std::views::take(n + 1) | std::views::enumerate) {
        out.push_back(binomial.multiply(v));
        binomial = binomial.multiply(num(n - k)).multiply(over(k + 1));
    }
    std::ranges::reverse(out);
    return Poly::from_coeffs(std::move(out));
}

// n! times the coefficients of f(t)^l, l of either sign, where f(0) = 1.
auto power_numbers(const std::vector<Q>& f, std::int64_t l) -> Result<std::vector<Q>> {
    return BigPowerSeries::from_coeffs(f, f.size())
        .and_then([&](const BigPowerSeries& s) { return l < 0 ? s.inverse() : Result<BigPowerSeries>{s}; })
        .and_then([&](const BigPowerSeries& s) {
            Result<BigPowerSeries> out = BigPowerSeries::one(s.order());
            Result<BigPowerSeries> square = s;
            for (std::int64_t e = std::abs(l); e > 0 && out && square; e /= 2) {
                if (e % 2 != 0) {
                    out = out->multiply(*square);
                }
                square = square->multiply(*square);
            }
            return out;
        })
        .transform([](const BigPowerSeries& s) {
            std::vector<Q> v = s.coefficients() | std::ranges::to<std::vector>();
            Q factorial = num(1);
            for (auto&& [k, c] : v | std::views::enumerate) {
                factorial = factorial.multiply(num(std::max<std::int64_t>(k, 1)));
                c = c.multiply(factorial);
            }
            return v;
        });
}
auto generalized(std::int64_t n, std::int64_t l, bool euler) -> Result<Poly> {
    if (const auto e = refusal(n, kMostGeneralizedOrder)) {
        return make_error<Poly>(*e);
    }
    if (l > kMostPower || l < -kMostPower) {
        return make_error<Poly>(MathError::not_implemented);
    }
    // (e^t - 1) / t = sum t^k / (k + 1)!, (e^t + 1) / 2 = 1 + sum t^k / (2 k!), to the power -l.
    std::vector<Q> f;
    Q inverse = num(1);
    for (std::int64_t k = 0; k <= n; ++k) {
        inverse = inverse.multiply(over(std::max<std::int64_t>(k, 1)));
        f.push_back(euler ? (k == 0 ? num(1) : inverse.multiply(over(2))) : inverse.multiply(over(k + 1)));
    }
    return power_numbers(f, -l).transform([&](const std::vector<Q>& a) { return appell_polynomial(n, a); });
}

struct Split {
    Q fraction;  // in [0, 1)
    bool odd;    // whether floor(x) is odd
};
auto split(const Q& x) -> Split {
    const auto parts = x.numerator().divmod(x.denominator());
    BigInt whole = parts.transform([](const auto& p) { return p.first; }).value_or(BigInt{});
    if (Q::from_bigint(whole) > x) {
        whole = whole - BigInt::from_i64(1);
    }
    const BigInt rest = whole.abs().mod(BigInt::from_i64(2)).value_or(BigInt{});
    return {x.subtract(Q::from_bigint(whole)), !rest.is_zero()};
}

}  // namespace

auto bernoulli_number(std::int64_t n) -> Result<BigRational> {
    if (const auto e = refusal(n, kMostOrder)) {
        return make_error<Q>(*e);
    }
    return n > 1 && n % 2 == 1 ? num(0) : *std::ranges::next(all_bernoulli(n).begin(), n);
}
auto bernoulli_numbers(std::int64_t n) -> Result<std::vector<BigRational>> {
    if (const auto e = refusal(n, 5000)) {
        return make_error<std::vector<BigRational>>(*e);
    }
    std::vector<Q> out = all_bernoulli(n);
    out.resize(static_cast<std::size_t>(n) + 1);
    return out;
}
auto bernoulli_polynomial(std::int64_t n) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n, kMostOrder)) {
        return make_error<Poly>(*e);
    }
    return appell_polynomial(n, all_bernoulli(n));
}
auto euler_polynomial(std::int64_t n) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n, kMostOrder)) {
        return make_error<Poly>(*e);
    }
    // E_n(0) = 2 (1 - 2^(n+1)) B_(n+1) / (n + 1).
    std::vector<Q> at_zero;
    BigInt power = BigInt::from_i64(1);
    for (const auto& [k, b] : all_bernoulli(n + 1) | std::views::drop(1) | std::views::take(n + 1) | std::views::enumerate) {
        power = power * BigInt::from_i64(2);
        at_zero.push_back(b.multiply(Q::from_bigint((BigInt::from_i64(1) - power) * BigInt::from_i64(2))).multiply(over(k + 1)));
    }
    return appell_polynomial(n, at_zero);
}
auto generalized_bernoulli_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly> { return generalized(n, l, false); }
auto generalized_euler_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly> { return generalized(n, l, true); }

auto periodic_bernoulli(std::int64_t n, const BigRational& x) -> Result<BigRational> {
    return bernoulli_polynomial(n).and_then([&](const Poly& p) { return p.evaluate(split(x).fraction); });
}
auto periodic_euler(std::int64_t n, const BigRational& x) -> Result<BigRational> {
    const Split s = split(x);
    return euler_polynomial(n).and_then([&](const Poly& p) { return p.evaluate(s.fraction); }).transform([&](const Q& v) { return s.odd ? v.negate() : v; });
}

auto genocchi_number(std::int64_t n) -> Result<BigInt> {
    return bernoulli_number(n).transform([&](const Q& b) { return b.multiply(Q::from_bigint((BigInt::from_i64(1) - two_power(n)) * BigInt::from_i64(2))).numerator(); });
}
auto tangent_number(std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostOrder)) {
        return make_error<BigInt>(*e);
    }
    return n % 2 == 0 ? BigInt{} : tangent_numbers((n + 1) / 2).back();
}

auto power_sum_polynomial(std::int64_t n) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n, kMostOrder - 1)) {
        return make_error<Poly>(*e);
    }
    // (B_(n+1)(m + 1) - B_(n+1)) / (n + 1), and B_(n+1)(m + 1) = B_(n+1)(m) + (n + 1) m^n; at n = 0 the sum starts at k = 1.
    return bernoulli_polynomial(n + 1).transform([&](const Poly& b) {
        const Poly rest = b.subtract(Poly::constant(b.coefficient(0))).scale(over(n + 1));
        return rest.add(Poly::monomial(num(1), static_cast<std::size_t>(n))).subtract(Poly::constant(num(n == 0 ? 1 : 0)));
    });
}

auto character_bernoulli_number(std::int64_t n, const diophantine::DirichletCharacter& chi) -> Result<CyclotomicRational> {
    const std::uint64_t f = chi.modulus;
    if (f == 0 || chi.root_order == 0 || chi.exponents.size() != f || chi.root_order > 5000 || f > 5000) {
        return make_error<CyclotomicRational>(MathError::domain_error);
    }
    return bernoulli_polynomial(n).and_then([&](const Poly& p) -> Result<CyclotomicRational> {
        // The values f^(n-1) B_n(a / f) by the power of the root of unity.
        std::vector<Q> sums(static_cast<std::size_t>(chi.root_order));
        const auto modulus = static_cast<std::int64_t>(f);
        // f^n B_n(a / f) = sum c_k a^k f^(n-k)
        std::vector<Q> scaled;
        BigInt power = BigInt::from_i64(1);
        for (std::int64_t k = n; k >= 0; --k) {
            scaled.push_back(p.coefficient(static_cast<std::size_t>(k)).multiply(Q::from_bigint(power)));
            power = power * BigInt::from_i64(modulus);
        }
        std::ranges::reverse(scaled);
        const Poly whole = Poly::from_coeffs(std::move(scaled));
        for (std::int64_t a = 1; a <= modulus; ++a) {
            const auto& exponent = chi.exponents.at(static_cast<std::size_t>(a % modulus));
            if (!exponent) {
                continue;
            }
            if (*exponent >= chi.root_order) {
                return make_error<CyclotomicRational>(MathError::domain_error);
            }
            const auto v = whole.evaluate(num(a));
            Q& sum = sums.at(static_cast<std::size_t>(*exponent));
            sum = sum.add(v.value_or(Q{}).multiply(over(modulus)));
        }
        BigInt common = BigInt::from_i64(1);
        for (const Q& v : sums) {
            common = (common * v.denominator()).divide(BigInt::gcd(common, v.denominator())).value_or(BigInt::from_i64(1));
        }
        const auto numerators = sums | std::views::transform([&](const Q& v) { return v.multiply(Q::from_bigint(common)).numerator(); }) | std::ranges::to<std::vector>();
        return diophantine::cyclotomic_reduce(chi.root_order, numerators).transform([&](diophantine::CyclotomicInteger z) {
            const BigInt shared = std::ranges::fold_left(z.coefficients, common, [](const BigInt& g, const BigInt& c) { return BigInt::gcd(g, c); });
            std::ranges::for_each(z.coefficients, [&](BigInt& c) { c = c.divide(shared).value_or(c); });
            return CyclotomicRational{std::move(z), common.divide(shared).value_or(common)};
        });
    });
}

}  // namespace nimblecas
