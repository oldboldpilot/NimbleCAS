// Fuzz tests for nimblecas.euler_constants (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Products are compared with the plain product over the primes below 200000 in double precision, multiplied with each other, and those of
// 1 - p^-k with zeta(k). More bits have to give a number in the same bounds.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.euler_products;
import nimblecas.fuzz;
import nimblecas.euler_constants;

using namespace nimblecas;
using balls::Ball;

namespace {

using Ints = std::vector<std::int64_t>;
const balls::Arithmetic kA{600};

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(const Ints& c) -> std::vector<BigInt> { return c | std::views::transform([](std::int64_t v) { return BigInt::from_i64(v); }) | std::ranges::to<std::vector>(); }
auto ball(const Result<balls::Bounded>& v) -> Ball {
    return v.transform([](const balls::Bounded& b) { return widened(balls::from_bigfloat(b.middle), upper_bound(balls::from_bigfloat(b.radius))); }).value_or(balls::fails(MathError::not_converged));
}
auto meet(const Ball& a, const Ball& b) -> bool { return balls::overlap(balls::real_ball(a), balls::real_ball(b)); }
auto product_of(const std::vector<BigInt>& a, const std::vector<BigInt>& b) -> std::vector<BigInt> {
    std::vector<BigInt> out(a.size() + b.size() - 1);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (const auto& [to, c] : std::views::zip(std::span{out}.subspan(i), b)) {
            to = to + a[i] * c;
        }
    }
    return out;
}
auto primes() -> const std::vector<std::int64_t>& {
    static const std::vector<std::int64_t> all = [] {
        std::vector<bool> composite(200'000);
        std::vector<std::int64_t> out;
        for (std::size_t n = 2; n < composite.size(); ++n) {
            if (!composite[n]) {
                out.push_back(static_cast<std::int64_t>(n));
                for (std::size_t k = 2 * n; k < composite.size(); k += n) {
                    composite[k] = true;
                }
            }
        }
        return out;
    }();
    return all;
}
auto value(const Ints& c, double u) -> double { return std::ranges::fold_left(c | std::views::reverse, 0.0, [&](double v, std::int64_t a) { return v * u + static_cast<double>(a); }); }

struct Case {
    Ints numerator{1};
    Ints denominator{1};
    std::int64_t first = 2;
    std::int64_t prec = 60;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[{} / {}, from {}, {} bits]", fuzz::show(numerator), fuzz::show(denominator), first, prec); }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        Case c;
        const auto slope = static_cast<std::int64_t>(s.below(5)) - 2;
        const auto polynomial = [&] {
            Ints out{1, slope};
            const std::uint64_t more = s.below(4);
            for (std::uint64_t k = 0; k < more; ++k) {
                out.push_back(static_cast<std::int64_t>(s.below(7)) - 3);
            }
            return out;
        };
        c.numerator = polynomial();
        c.denominator = polynomial();
        c.first = static_cast<std::int64_t>(s.below(12));
        c.prec = static_cast<std::int64_t>(s.below(120)) + 20;
        return c;
    }};
}

auto products(const Case& c) -> fuzz::Verdict {
    const EulerFactor f{big(c.numerator), big(c.denominator)};
    const auto got = prime_product(f, c.first, c.prec);
    // By hand, as far as double precision goes. What is left out is about the sum of c_2 / p^2.
    double plain = 1.0;
    bool zero = false;
    bool pole = false;
    for (const std::int64_t p : primes() | std::views::filter([&](std::int64_t q) { return q >= c.first; })) {
        const double u = 1.0 / static_cast<double>(p);
        const auto vanishes = [&](const Ints& a) {
            const auto sum = std::ranges::fold_left(a, std::int64_t{0}, [&](std::int64_t v, std::int64_t k) { return v * p + k; });
            return p < 100 && sum == 0;
        };
        pole = pole || vanishes(c.denominator);
        zero = zero || vanishes(c.numerator);
        plain *= value(c.numerator, u) / value(c.denominator, u);
    }
    if (pole) {
        return holds(got == std::unexpected(MathError::division_by_zero), "a pole");
    }
    if (zero) {
        return holds(got.transform([](const balls::Bounded& b) { return b.middle.is_zero() && b.radius.is_zero(); }) == true, "a factor 0");
    }
    const Ball v = ball(got);
    if (!v.usable() || std::abs(to_bigfloat(v).transform([](const balls::Bounded& b) { return b.middle.to_double(); }).value_or(0.0) - plain) > 1e-5 * std::abs(plain) + 1e-12) {
        return "not the plain product";
    }
    if (!meet(v, ball(prime_product(f, c.first, c.prec + 150)))) {
        return "more bits leave the bounds";
    }
    if (got.transform([&](const balls::Bounded& b) { return balls::from_bigfloat(b.radius).top() <= balls::from_bigfloat(b.middle).top() - c.prec; }) != true) {
        return "the bound is not kept";
    }
    // With 1 - u^2 and 1 - u^3 beside it, which give the zeta function.
    const EulerFactor g{product_of(f.numerator, big({1, 0, -1})), product_of(f.denominator, big({1, 0, 0, -1}))};
    const auto zeta = [&](std::int64_t k) {
        Ball z = balls::zeta(balls::ComplexArithmetic{300}, balls::complex_ball(k)).re;
        for (const std::int64_t p : primes() | std::views::take_while([&](std::int64_t q) { return q < c.first; })) {
            z = kA.multiply(z, kA.subtract(balls::whole(1), kA.divide(balls::whole(1), balls::whole(BigInt::from_i64(p).pow(static_cast<std::uint64_t>(k))))));
        }
        return z;
    };
    return holds(meet(kA.multiply(ball(prime_product(g, c.first, 150)), zeta(2)), kA.multiply(ball(prime_product(f, c.first, 150)), zeta(3))), "the product with zeta(3) / zeta(2)");
}

auto prime_zetas(std::int64_t n, std::int64_t d, std::int64_t prec) -> fuzz::Verdict {
    const auto s = BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
    const auto got = big_prime_zeta(s, prec);
    if (n <= d) {
        return holds(got == std::unexpected(MathError::domain_error), "s <= 1");
    }
    const double plain = prime_zeta(s.to_double()).value_or(-1.0);
    if (got.transform([&](const balls::Bounded& b) { return std::abs(b.middle.to_double() - plain) < 1e-9 * plain; }) != true) {
        return "nimblecas.euler_products";
    }
    return holds(meet(ball(got), ball(big_prime_zeta(s, prec + 200))), "more bits leave the bounds");
}

auto constants(std::int64_t index, std::int64_t prec) -> fuzz::Verdict {
    const auto c = static_cast<PrimeConstant>(index);
    const auto got = prime_constant(c, prec);
    if (!meet(ball(got), ball(prime_constant(c, prec + 100)))) {
        return "more bits leave the bounds";
    }
    const double v = got.transform([](const balls::Bounded& b) { return b.middle.to_double(); }).value_or(0.0);
    const std::map<PrimeConstant, double> known{{PrimeConstant::artin, artin_constant()}, {PrimeConstant::twin_primes, twin_prime_constant()}, {PrimeConstant::mertens, mertens_constant()}, {PrimeConstant::landau_ramanujan, landau_ramanujan_constant()}};
    const auto at = known.find(c);
    return holds((at == known.end() || std::abs(at->second - v) < 1e-6) && v > 0.1 && v < 3.0 && to_string_view(c) != "unknown", "nimblecas.euler_products");
}

// For an even k > 0: log A_k = (-1)^(k/2 + 1) k! zeta(k + 1) / (2 (2 pi)^k), by the functional equation.
auto bendersky(std::int64_t half, std::int64_t prec) -> fuzz::Verdict {
    const std::int64_t k = 2 * half;
    const balls::ComplexArithmetic a{prec + 100};
    const Ball log = kA.log(ball(bendersky_constant(k, prec)));
    const Ball factorial = balls::gamma(a, balls::complex_ball(k + 1)).re;
    const Ball power = a.power(balls::real_ball(balls::scaled(a.real().pi(), 1)), k).re;
    const Ball wanted = a.real().divide(a.real().multiply(factorial, balls::zeta(a, balls::complex_ball(k + 1)).re), balls::scaled(power, 1));
    return holds(meet(log, half % 2 == 1 ? wanted : -wanted) && meet(ball(bendersky_constant(k + 1, prec)), ball(bendersky_constant(k + 1, prec + 60))), "A_k");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.euler_constants", 20)
        .law("prime_product", products, cases())
        .law("big_prime_zeta", prime_zetas, fuzz::integers(1, 40), fuzz::integers(1, 6), fuzz::integers(20, 150))
        .law("prime_constant", constants, fuzz::integers(0, 11), fuzz::integers(20, 150))
        .law("bendersky_constant", bendersky, fuzz::integers(1, 8), fuzz::integers(20, 200))
        .excluded("to_string_view", "in the law prime_constant")
        .run();
}
