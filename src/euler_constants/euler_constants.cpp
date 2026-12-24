// Products over all primes with a bound of the error: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.euler_constants;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bernoulli_polynomials;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;

namespace nimblecas {
namespace {

using balls::Ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::Radius;
using balls::whole;

constexpr std::int64_t kMostPrecision = 4000;

auto primes_to(std::int64_t limit) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> out;
    for (std::int64_t n = 2; n <= limit; ++n) {
        if (std::ranges::none_of(out | std::views::take_while([&](std::int64_t p) { return p * p <= n; }), [&](std::int64_t p) { return n % p == 0; })) {
            out.push_back(n);
        }
    }
    return out;
}
auto moebius(std::int64_t n) -> std::int64_t {
    std::int64_t sign = 1;
    for (std::int64_t p = 2; p * p <= n; ++p) {
        if (n % p == 0) {
            n /= p;
            sign = -sign;
            if (n % p == 0) {
                return 0;
            }
        }
    }
    return n > 1 ? -sign : sign;
}
auto log2_of(std::int64_t v) -> double { return std::log2(static_cast<double>(v)); }  // to choose parameters only

// B^(1 - x) / (x - 1) >= the sum of m^-x over m > B, for x > 1. An upper bound of P_B(x) and of log zeta_B(x).
auto tail_bound(std::int64_t b, const Ball& x) -> Radius {
    const balls::Arithmetic a{64};
    const Ball rest = a.subtract(x, whole(1));
    return upper_bound(a.divide(a.exp(-a.multiply(rest, a.log(whole(b)))), rest));
}

// log zeta_B(x) for x > 1.
auto log_zeta_beyond(const ComplexArithmetic& a, const Ball& x, const std::vector<std::int64_t>& primes, std::int64_t b) -> Ball {
    const auto& r = a.real();
    const auto factor = [&](std::int64_t p) { return r.log1p(-r.exp(-r.multiply(x, r.log(whole(p))))); };
    // For a large x a few more primes are enough.
    const double size = to_bigfloat(x).transform([](const balls::Bounded& v) { return v.middle.to_double(); }).value_or(0.0);
    if (size * 11.0 > static_cast<double>(a.bits())) {
        constexpr std::int64_t kFar = 2048;
        Ball sum;
        for (const std::int64_t p : primes_to(kFar) | std::views::drop_while([&](std::int64_t v) { return v <= b; })) {
            sum = r.subtract(sum, factor(p));
        }
        return widened(sum, tail_bound(kFar, x));
    }
    Ball sum = r.log(balls::zeta(a, balls::real_ball(x)).re);
    for (const std::int64_t p : primes) {
        sum = r.add(sum, factor(p));
    }
    return sum;
}

// log zeta_B(m) for m = 0, 1, .., those from 2 on.
struct Logarithms {
    std::int64_t bound = 0;  // B
    std::vector<std::int64_t> primes;
    std::vector<Ball> values;
};
auto logarithms(const ComplexArithmetic& a, std::int64_t b) -> Logarithms {
    Logarithms out{b, primes_to(b), {Ball{}, Ball{}}};
    const auto last = static_cast<std::int64_t>(std::ceil(static_cast<double>(a.bits()) / log2_of(b))) + 2;
    for (std::int64_t m = 2; m <= last; ++m) {
        out.values.push_back(log_zeta_beyond(a, whole(m), out.primes, b));
    }
    return out;
}
// P_B(k) from them.
auto prime_sum(const ComplexArithmetic& a, const Logarithms& l, std::int64_t k) -> Ball {
    Ball sum;
    std::int64_t n = 1;
    for (std::size_t at = static_cast<std::size_t>(k); at < l.values.size(); at += static_cast<std::size_t>(k)) {
        if (const std::int64_t mu = moebius(n); mu != 0) {
            sum = a.real().add(sum, a.real().divide(l.values[at], whole(mu * n)));
        }
        ++n;
    }
    // The other terms fall by a factor of B^k at least.
    return widened(sum, tail_bound(l.bound, whole(n * k)) * Radius{2, 0});
}

// The sums of the k-th powers of the reciprocal zeros, for k = 0 .. last, by the identities of Newton.
auto power_sums(const std::vector<BigInt>& p, std::int64_t last) -> std::vector<BigInt> {
    std::vector<BigInt> s{BigInt{}};
    for (std::int64_t k = 1; k <= last; ++k) {
        BigInt v = k < std::ssize(p) ? p[static_cast<std::size_t>(k)] * BigInt::from_i64(-k) : BigInt{};
        auto before = s.rbegin();
        for (const BigInt& c : p | std::views::drop(1) | std::views::take(k - 1)) {
            v = v - c * *before++;
        }
        s.push_back(v);
    }
    return s;
}
// All reciprocal zeros are below 1 + the largest coefficient (Cauchy).
auto zero_bound(const std::vector<BigInt>& p) -> std::int64_t {
    return std::ranges::fold_left(p, std::int64_t{1}, [](std::int64_t v, const BigInt& c) { return std::max(v, 1 + c.abs().to_i64().value_or(0)); });
}
auto at(const ComplexArithmetic& a, const std::vector<BigInt>& p, std::int64_t prime) -> Ball {
    // p(1/q) q^n, exactly.
    const BigInt q = BigInt::from_i64(prime);
    const BigInt sum = std::ranges::fold_left(p, BigInt{}, [&](const BigInt& v, const BigInt& c) { return v * q + c; });
    return a.real().divide(whole(sum), whole(q.pow(static_cast<std::uint64_t>(p.size() - 1))));
}
auto vanishes_at(const std::vector<BigInt>& p, std::int64_t prime) -> bool {
    return std::ranges::fold_left(p, BigInt{}, [&](const BigInt& v, const BigInt& c) { return v * BigInt::from_i64(prime) + c; }).is_zero();
}

auto checked(const EulerFactor& f, std::int64_t first) -> std::optional<MathError> {
    const auto one = BigInt::from_i64(1);
    const auto slope = [](const std::vector<BigInt>& p) { return p.size() > 1 ? p[1] : BigInt{}; };
    if (f.numerator.empty() || f.denominator.empty() || f.numerator.front() != one || f.denominator.front() != one || slope(f.numerator) != slope(f.denominator)) {
        return MathError::domain_error;
    }
    const auto large = [](const std::vector<BigInt>& p) { return p.size() > 65 || std::ranges::any_of(p, [](const BigInt& c) { return c.abs() > BigInt::from_i64(1'000'000); }); };
    if (large(f.numerator) || large(f.denominator) || first > 1'000'000) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

auto product_ball(const ComplexArithmetic& outer, const EulerFactor& f, std::int64_t first) -> Ball {
    const std::int64_t rho = std::max(zero_bound(f.numerator), zero_bound(f.denominator));
    const std::int64_t b = std::max<std::int64_t>({64, 8 * rho, first});
    // (rho / B)^k below the last bit; the coefficients grow as rho^k, which costs bits.
    const auto last = static_cast<std::int64_t>(std::ceil(static_cast<double>(outer.bits() + 16) / log2_of(b / rho))) + 4;
    const ComplexArithmetic a{outer.bits() + 64 + static_cast<std::int64_t>(std::ceil(static_cast<double>(last) * log2_of(rho)))};
    const Logarithms l = logarithms(a, b);
    Ball value = whole(1);
    for (const std::int64_t p : l.primes | std::views::filter([&](std::int64_t v) { return v >= first; })) {
        value = a.real().multiply(value, a.real().divide(at(a, f.numerator, p), at(a, f.denominator, p)));
    }
    const auto above = power_sums(f.numerator, last);
    const auto below = power_sums(f.denominator, last);
    Ball sum;
    for (std::int64_t k = 2; k <= last; ++k) {
        const BigInt c = below[static_cast<std::size_t>(k)] - above[static_cast<std::size_t>(k)];  // k c_k
        if (!c.is_zero()) {
            sum = a.real().add(sum, a.real().multiply(prime_sum(a, l, k), a.real().divide(whole(c), whole(k))));
        }
    }
    // |c_k| <= (number of zeros) rho^k and P_B(k) <= B^(1 - k), a geometric series with a ratio of 1/8 at most.
    const auto zeros = static_cast<std::int64_t>(f.numerator.size() + f.denominator.size());
    const balls::Arithmetic low{64};
    const ComplexArithmetic low_power{64};
    const Ball left = low.multiply(low_power.power(balls::real_ball(low.divide(whole(rho), whole(b))), last + 1).re, whole(2 * zeros * b));
    return outer.real().multiply(value, a.real().exp(widened(sum, upper_bound(left))));
}

auto real_result(const std::function<Ball(const ComplexArithmetic&)>& f, std::int64_t prec) -> Result<balls::Bounded> {
    if (prec > kMostPrecision) {
        return make_error<balls::Bounded>(MathError::not_implemented);
    }
    return to_precision([&](const ComplexArithmetic& a) { return balls::real_ball(f(a)); }, prec).transform([](const balls::ComplexBounded& v) { return balls::Bounded{v.re, v.radius}; });
}

// gamma + the sum of log(1 - 1/p) + 1/p over all primes.
auto mertens_ball(const ComplexArithmetic& outer) -> Ball {
    const ComplexArithmetic a{outer.bits() + 64};
    const auto& r = a.real();
    const Logarithms l = logarithms(a, 64);
    // The constant of Euler as -psi(1). Beyond B the sum is that of mu(n)/n log zeta_B(n) for n >= 2.
    Ball sum = -balls::polygamma(a, 0, balls::complex_ball(1)).re;
    for (const std::int64_t p : l.primes) {
        sum = r.add(sum, r.add(r.log1p(r.divide(whole(-1), whole(p))), r.divide(whole(1), whole(p))));
    }
    for (std::int64_t n = 2; n < std::ssize(l.values); ++n) {
        if (const std::int64_t mu = moebius(n); mu != 0) {
            sum = r.add(sum, r.divide(l.values[static_cast<std::size_t>(n)], whole(mu * n)));
        }
    }
    return widened(sum, tail_bound(64, whole(std::ssize(l.values))) * Radius{2, 0});
}

// With f(s) the product of 1 / (1 - p^-s) over the primes 3 modulo 4: (1 - 2^-s) zeta(s) / beta(s) = f(s)^2 / f(2 s), so that f(2) is the product of
// the roots of the order 2^n of that at s = 2^n, and the constant is sqrt(f(2) / 2) (P. Flajolet and I. Vardi).
auto landau_ramanujan_ball(const ComplexArithmetic& outer) -> Ball {
    const ComplexArithmetic a{outer.bits() + 32};
    const auto& r = a.real();
    Ball sum;
    std::int64_t n = 1;
    std::int64_t s = 2;
    for (; s < 2 * a.bits(); ++n, s *= 2) {
        const Ball odd = r.multiply(r.subtract(whole(1), balls::scaled(whole(1), -s)), balls::zeta(a, balls::complex_ball(s)).re);
        sum = r.add(sum, balls::scaled(r.log(r.divide(odd, balls::dirichlet_beta(a, balls::complex_ball(s)).re)), -n));
    }
    // What is left is log f(s) / 2^(n - 1) for the next s, below 2^(2 - s).
    return balls::with_sign(r.exp(balls::scaled(r.subtract(widened(sum, balls::power_of_two(2 - s)), r.ln2()), -1)), false);
}

auto polynomial(const std::vector<std::int64_t>& c) -> std::vector<BigInt> { return c | std::views::transform([](std::int64_t v) { return BigInt::from_i64(v); }) | std::ranges::to<std::vector>(); }
struct Named {
    std::string_view name;
    std::vector<std::int64_t> numerator;
    std::vector<std::int64_t> denominator;
    std::int64_t first = 2;
};
auto named(PrimeConstant c) -> Named {
    switch (c) {
        case PrimeConstant::artin: return {"artin", {1, -1, -1}, {1, -1}};
        case PrimeConstant::twin_primes: return {"twin_primes", {1, -2}, {1, -2, 1}, 3};
        case PrimeConstant::stephens: return {"stephens", {1, 0, -1, -1}, {1, 0, 0, -1}};
        case PrimeConstant::feller_tornier: return {"feller_tornier", {1, 0, -2}, {1}};
        case PrimeConstant::totient: return {"totient", {1, -1, 1}, {1, -1}};
        case PrimeConstant::murata: return {"murata", {1, -2, 2}, {1, -2, 1}};
        case PrimeConstant::taniguchi: return {"taniguchi", {1, 0, 0, -3, 2, 1, -1}, {1}};
        case PrimeConstant::quadratic_class: return {"quadratic_class", {1, 1, 0, -1}, {1, 1}};
        case PrimeConstant::carefree: return {"carefree", {1, 0, -2, 1}, {1}};
        case PrimeConstant::strongly_carefree: return {"strongly_carefree", {1, 0, -3, 2}, {1}};
        case PrimeConstant::mertens: return {"mertens", {}, {}};
        case PrimeConstant::landau_ramanujan: return {"landau_ramanujan", {}, {}};
    }
    return {"unknown", {}, {}};
}

}  // namespace

auto prime_product(const EulerFactor& f, std::int64_t first, std::int64_t prec) -> Result<balls::Bounded> {
    if (const auto e = checked(f, first)) {
        return make_error<balls::Bounded>(*e);
    }
    // No zero and no pole is at a prime above the bound of the reciprocal zeros.
    const auto near = primes_to(std::max(zero_bound(f.numerator), zero_bound(f.denominator)));
    const auto some = [&](const std::vector<BigInt>& p) { return std::ranges::any_of(near, [&](std::int64_t q) { return q >= first && vanishes_at(p, q); }); };
    if (some(f.denominator)) {
        return make_error<balls::Bounded>(MathError::division_by_zero);
    }
    const bool zero = some(f.numerator);
    return real_result([&](const ComplexArithmetic& a) { return zero ? Ball{} : product_ball(a, f, first); }, prec);
}

auto big_prime_zeta(const BigRational& s, std::int64_t prec) -> Result<balls::Bounded> {
    const auto least = BigRational::make(BigInt::from_i64(1001), BigInt::from_i64(1000)).value_or(BigRational{});
    if (s <= BigRational::from_int(1)) {
        return make_error<balls::Bounded>(MathError::domain_error);
    }
    if (s < least || s > BigRational::from_int(100'000)) {
        return make_error<balls::Bounded>(MathError::not_implemented);
    }
    return real_result([&](const ComplexArithmetic& outer) {
        const std::int64_t b = 64;
        const auto primes = primes_to(b);
        // Relative accuracy for a sum as small as 2^-s.
        const ComplexArithmetic a{outer.bits() + 64};
        const auto& r = a.real();
        const Ball x = a.rational(s);
        Ball sum;
        for (const std::int64_t p : primes) {
            sum = r.add(sum, r.exp(-r.multiply(x, r.log(whole(p)))));
        }
        std::int64_t n = 1;
        for (; static_cast<double>(n) * s.to_double() * 6.0 < static_cast<double>(a.bits()) + s.to_double(); ++n) {
            if (const std::int64_t mu = moebius(n); mu != 0) {
                sum = r.add(sum, r.divide(log_zeta_beyond(a, r.multiply(x, whole(n)), primes, b), whole(mu * n)));
            }
        }
        return widened(sum, tail_bound(b, r.multiply(x, whole(n))) * Radius{2, 0});
    }, prec);
}

auto to_string_view(PrimeConstant c) -> std::string_view { return named(c).name; }

auto prime_constant(PrimeConstant c, std::int64_t prec) -> Result<balls::Bounded> {
    if (c == PrimeConstant::mertens) {
        return real_result(mertens_ball, prec);
    }
    if (c == PrimeConstant::landau_ramanujan) {
        return real_result(landau_ramanujan_ball, prec);
    }
    const Named n = named(c);
    if (n.numerator.empty()) {
        return make_error<balls::Bounded>(MathError::domain_error);
    }
    const EulerFactor f{polynomial(n.numerator), polynomial(n.denominator)};
    if (c == PrimeConstant::feller_tornier) {
        return real_result([&](const ComplexArithmetic& a) { return balls::scaled(a.real().add(whole(1), product_ball(a, f, n.first)), -1); }, prec);
    }
    return prime_product(f, n.first, prec);
}

auto bendersky_constant(std::int64_t k, std::int64_t prec) -> Result<balls::Bounded> {
    if (k < 0) {
        return make_error<balls::Bounded>(MathError::domain_error);
    }
    if (k > 200) {
        return make_error<balls::Bounded>(MathError::not_implemented);
    }
    BigRational harmonic;
    for (std::int64_t j = 1; j <= k; ++j) {
        harmonic = harmonic.add(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(j)).value_or(BigRational{}));
    }
    return bernoulli_number(k + 1).and_then([&](const BigRational& b) { return harmonic.multiply(b).divide(BigRational::from_int(k + 1)); }).and_then([&](const BigRational& first) {
        return real_result([&](const ComplexArithmetic& outer) {
            const ComplexArithmetic a{outer.bits() + 32};
            const Ball derivative = balls::hurwitz_zeta_series(a, balls::complex_ball(-k), balls::complex_ball(1), 1).back().re;
            return outer.real().exp(a.real().subtract(a.rational(first), derivative));
        }, prec);
    });
}

}  // namespace nimblecas
