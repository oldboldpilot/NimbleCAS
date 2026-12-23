// Implementation of nimblecas.arithmetic_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.arithmetic_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.integers;
import nimblecas.bernoulli_polynomials;

namespace nimblecas {
namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto one() -> BigInt { return big(1); }
auto exact_quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }

auto complete_factors(const BigInt& n) -> Result<std::vector<integers::PrimePower>> {
    if (n < one()) {
        return make_error<std::vector<integers::PrimePower>>(MathError::domain_error);
    }
    return integers::factor(n).and_then([](integers::Factorization f) -> Result<std::vector<integers::PrimePower>> {
        return f.complete() ? Result<std::vector<integers::PrimePower>>{std::move(f.primes)} : make_error<std::vector<integers::PrimePower>>(MathError::not_converged);
    });
}
// A multiplicative function from its values at prime powers.
template <class F>
auto multiplicative(const BigInt& n, F value) -> Result<BigInt> {
    return complete_factors(n).transform([&](const std::vector<integers::PrimePower>& factors) {
        return std::ranges::fold_left(factors, one(), [&](const BigInt& product, const integers::PrimePower& p) { return product * value(p); });
    });
}

}  // namespace

auto jordan_totient(std::int64_t k, const BigInt& n) -> Result<BigInt> {
    if (k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > 1000) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    if (k > 0 && n.to_string().size() > std::size_t{300'000} / static_cast<std::size_t>(k)) {
        return make_error<BigInt>(MathError::overflow);
    }
    const auto power = static_cast<std::uint64_t>(k);
    return multiplicative(n, [&](const integers::PrimePower& p) {
        const BigInt q = p.prime.pow(power);
        return q.pow(static_cast<std::uint64_t>(p.exponent) - 1) * (q - one());
    });
}
auto coprime_power_sum(std::int64_t k, const BigInt& n) -> Result<BigInt> {
    if (k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > 100) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    // sum over d | n of mu(d) d^k S(n / d), with S(m) = 1^k + .. + m^k = sum c_j m^j: a term is multiplicative in d.
    return complete_factors(n).and_then([&](const std::vector<integers::PrimePower>& factors) {
        return power_sum_polynomial(k).transform([&](const BigRationalPoly& s) {
            BigRational sum;
            BigInt power = one();  // n^j
            for (const auto& [j, c] : s.coefficients() | std::views::enumerate) {
                BigRational term = c.multiply(BigRational::from_bigint(power));
                for (const integers::PrimePower& p : factors) {
                    // 1 - p^(k - j)
                    const BigInt q = p.prime.pow(static_cast<std::uint64_t>(j > k ? j - k : k - j));
                    const BigRational ratio = j > k ? BigRational::make(one(), q).value_or(BigRational{}) : BigRational::from_bigint(q);
                    term = term.multiply(BigRational::from_int(1).subtract(ratio));
                }
                sum = sum.add(term);
                power = power * n;
            }
            return sum.numerator();
        });
    });
}
auto ordered_factor_count(std::int64_t k, const BigInt& n) -> Result<BigInt> {
    if (k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > 1'000'000) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    return multiplicative(n, [&](const integers::PrimePower& p) {
        // binomial(e + k - 1, e)
        BigInt out = one();
        for (std::int64_t i = 1; i <= static_cast<std::int64_t>(p.exponent); ++i) {
            out = exact_quotient(out * big(k + i - 1), big(i));
        }
        return out;
    });
}
auto mangoldt_base(const BigInt& n) -> Result<BigInt> {
    return complete_factors(n).transform([](const std::vector<integers::PrimePower>& f) { return f.size() == 1 ? f.front().prime : one(); });
}
auto prime_factor_count(const BigInt& n) -> Result<PrimeFactorCount> {
    return complete_factors(n).transform([](const std::vector<integers::PrimePower>& f) {
        PrimeFactorCount out{std::ssize(f), 0};
        for (const integers::PrimePower& p : f) {
            out.with_multiplicity += static_cast<std::int64_t>(p.exponent);
        }
        return out;
    });
}

auto squares_representation_count(std::int64_t k, std::int64_t n) -> Result<BigInt> {
    if (k < 0 || n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > 1000 || n > 10'000) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    // a_m of f^k for f = 1 + 2 sum q^(j^2): m a_m = 2 sum over j of (k j^2 - (m - j^2)) a_(m - j^2), from f (f^k)' = k f' f^k.
    std::vector<BigInt> a{one()};
    for (std::int64_t m = 1; m <= n; ++m) {
        BigInt sum;
        for (std::int64_t j = 1; j * j <= m; ++j) {
            const std::int64_t square = j * j;
            sum = sum + *std::ranges::prev(a.end(), square) * big(2 * ((k + 1) * square - m));
        }
        a.push_back(exact_quotient(sum, big(m)));
    }
    return a.back();
}
auto ramanujan_tau(std::int64_t n) -> Result<BigInt> {
    if (n < 1) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > 1'000'000) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    // tau(p^(e+1)) = tau(p) tau(p^e) - p^11 tau(p^(e-1)), and D. Niebur's formula (1975) at a prime p:
    // tau(p) = p^4 sigma(p) - 24 sum over i < p of i^2 (35 i^2 - 52 i p + 18 p^2) sigma(i) sigma(p - i).
    return multiplicative(big(n), [n](const integers::PrimePower& power) {
        // The prime as a machine number: it divides n.
        std::int64_t p = 2;
        while (p < n && big(p) != power.prime) {
            ++p;
        }
        std::vector<std::int64_t> sigma(static_cast<std::size_t>(p));
        for (std::int64_t d = 1; d < p; ++d) {
            for (std::int64_t& v : sigma | std::views::drop(d) | std::views::stride(d)) {
                v += d;
            }
        }
        BigInt sum;
        const auto inner = sigma | std::views::drop(1);
        for (const auto& [index, pair] : std::views::zip(inner, inner | std::views::reverse) | std::views::enumerate) {
            const std::int64_t i = index + 1;
            const auto& [left, right] = pair;
            sum = sum + big(35 * i * i - 52 * i * p + 18 * p * p) * big(i * i) * big(left * right);
        }
        const BigInt prime = big(p).pow(4) * big(p + 1) - sum * big(24);
        const BigInt eleventh = big(p).pow(11);
        BigInt before;
        BigInt now = one();
        for (std::uint64_t e = 0; e < static_cast<std::uint64_t>(power.exponent); ++e) {
            before = std::exchange(now, prime * now - eleventh * before);
        }
        return now;
    });
}
auto dedekind_sum(const BigInt& h, const BigInt& k) -> Result<BigRational> {
    if (k < one()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    // s(h, k) depends on h mod k and on h / k in lowest terms, and s(h, k) + s(k, h) = (h/k + k/h + 1/(h k)) / 12 - 1/4.
    const BigInt shared = BigInt::gcd(h, k);
    BigInt b = exact_quotient(k, shared);
    BigInt a = exact_quotient(h, shared).mod(b).value_or(BigInt{});
    if (a.is_negative()) {
        a = a + b;
    }
    BigRational sum;
    bool plus = true;
    while (!a.is_zero()) {
        const BigRational part = BigRational::make(a * a + b * b + one() - big(3) * a * b, big(12) * a * b).value_or(BigRational{});
        sum = plus ? sum.add(part) : sum.subtract(part);
        plus = !plus;
        const BigInt rest = b.mod(a).value_or(BigInt{});
        b = std::exchange(a, rest);
    }
    return sum;
}

}  // namespace nimblecas
