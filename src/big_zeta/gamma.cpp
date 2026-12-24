// Gamma and polygamma functions with a bound of the error.
// @author Olumuyiwa Oluwasanmi

module nimblecas.big_zeta;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bernoulli_polynomials;
import nimblecas.big_ball;
import nimblecas.big_complex;

namespace nimblecas::balls {

// B_(2n) for n >= 1, kept with the most that were asked for. An error above the limit of bernoulli_numbers.
auto even_bernoulli(std::int64_t n) -> Result<BigRational> {
    thread_local std::vector<BigRational> known;
    const auto at = static_cast<std::size_t>(2 * n);
    if (at < known.size()) {
        return known[at];
    }
    const std::int64_t wanted = std::max<std::int64_t>(std::min<std::int64_t>(4 * n, 4000), 2 * n);
    return bernoulli_numbers(std::max<std::int64_t>(wanted, 128)).transform([&](std::vector<BigRational> numbers) {
        known = std::move(numbers);
        return known[at];
    });
}

namespace {

constexpr std::int64_t kMostShift = 20'000;
constexpr std::int64_t kMostBits = 13'000;

auto lost_complex() -> ComplexBall {
    ComplexBall z;
    z.re.lost = true;
    z.im.lost = true;
    return z;
}
// About the middle, to choose parameters only: no bound depends on it.
auto rough(const Ball& a) -> double {
    return to_bigfloat(a).transform([](const Bounded& b) { return std::clamp(b.middle.to_double(), -1e18, 1e18); }).value_or(0.0);
}
// Whether z is exactly 0, -1, -2, ..
auto is_pole(const ComplexBall& z) -> bool { return z.usable() && z.is_real() && z.re.r.is_zero() && (z.re.m.is_zero() || (z.re.m.is_negative() && z.re.e + z.re.m.trailing_zeros() >= 0)); }

// 1 + sqrt(pi N), rounded up.
auto remainder_factor(std::int64_t n) -> Radius {
    std::uint64_t c = 2;
    while (c * c < 4 * static_cast<std::uint64_t>(n)) {
        ++c;
    }
    return Radius{c + 1, 0};
}

// Steps to the right until Re z >= 0 and |z| is large enough for Stirling's series with this number of bits.
auto shift_for(const ComplexBall& z, std::int64_t bits, std::int64_t extra) -> std::int64_t {
    const double x = rough(z.re);
    const double y = std::abs(rough(z.im));
    const double wanted = 0.18 * static_cast<double>(bits) + 8.0 + static_cast<double>(extra);
    const double target = y >= wanted ? 1.0 : std::max(1.0, std::sqrt(wanted * wanted - y * y));
    return x >= target ? 0 : static_cast<std::int64_t>(std::ceil(target - x));
}
auto refusal(const ComplexArithmetic& a, const ComplexBall& z) -> std::optional<ComplexBall> {
    if (!z.usable()) {
        return z;
    }
    if (is_pole(z)) {
        return complex_failure(MathError::domain_error);
    }
    return a.bits() > kMostBits ? std::optional{complex_failure(MathError::not_implemented)} : std::nullopt;
}

// The sum of term(n) for n = 1, 2, .. until one is below 2^-bits, or they grow; then the remainder is within `factor` times the term left out.
auto asymptotic_sum(const ComplexArithmetic& a, const std::function<ComplexBall(std::int64_t)>& term, std::int64_t extra) -> ComplexBall {
    ComplexBall sum;
    std::int64_t before = std::numeric_limits<std::int64_t>::max();
    for (std::int64_t n = 1;; ++n) {
        const ComplexBall t = term(n);
        if (!t.usable()) {
            return t;
        }
        const Radius size = upper_bound(t);
        if (size.top() < -a.bits() - 8 || size.top() > before) {
            return widened(sum, size * remainder_factor(n + extra));
        }
        before = size.top();
        sum = a.add(sum, t);
    }
}

// The logarithm of z (z + 1) .. (z + r - 1), the sum of the principal ones.
auto log_rising(const ComplexArithmetic& a, const ComplexBall& z, std::int64_t r) -> ComplexBall {
    const ComplexArithmetic low{96};
    ComplexBall product = complex_ball(1);
    Ball turn;
    for (std::int64_t k = 0; k < r; ++k) {
        const ComplexBall factor = a.add(z, complex_ball(k));
        product = a.multiply(product, factor);
        turn = low.real().add(turn, low.argument(factor));
    }
    if (!turn.usable() || turn.r.top() > -1) {
        return turn.failure ? ComplexBall{turn, turn} : lost_complex();
    }
    // The product turned back by about its argument is near the positive axis.
    const Ball about{turn.m, turn.e, {}};
    const ComplexBall back = a.multiply(product, a.exp({Ball{}, -about}));
    return {a.real().log(a.modulus(product)), a.real().add(about, a.argument(back))};
}

// log gamma(w) for Re w > 0.
auto stirling(const ComplexArithmetic& a, const ComplexBall& w) -> ComplexBall {
    const ComplexBall inverse = a.divide(complex_ball(1), w);
    const ComplexBall square = a.multiply(inverse, inverse);
    ComplexBall power = inverse;  // w^(1 - 2n)
    const ComplexBall sum = asymptotic_sum(a, [&](std::int64_t n) {
        const auto number = even_bernoulli(n).transform([&](const BigRational& b) { return a.real().divide(a.rational(b), whole(2 * n * (2 * n - 1))); }).value_or(fails(MathError::not_implemented));
        const ComplexBall t = a.multiply(power, number);
        power = a.multiply(power, square);
        return t;
    }, 0);
    const ComplexBall half = a.divide(complex_ball(-1), whole(2));
    const Ball constant = scaled(a.real().log(scaled(a.real().pi(), 1)), -1);
    return a.add(a.add(a.subtract(a.multiply(a.add(w, half), a.log(w)), w), real_ball(constant)), sum);
}

}  // namespace

auto log_gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall {
    if (const auto no = refusal(a, z)) {
        return *no;
    }
    const ComplexArithmetic more{a.bits() + 48};
    const std::int64_t r = shift_for(z, more.bits(), 0);
    if (r > kMostShift) {
        return complex_failure(MathError::not_implemented);
    }
    const ComplexBall w = more.add(z, complex_ball(r));
    if (!w.re.has_sign() || w.re.negative()) {
        return lost_complex();
    }
    const ComplexBall value = stirling(more, w);
    return a.add(r == 0 ? value : more.subtract(value, log_rising(more, z, r)), ComplexBall{});
}

auto reciprocal_gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall {
    if (is_pole(z)) {
        return ComplexBall{};
    }
    if (const auto no = refusal(a, z)) {
        return *no;
    }
    const ComplexArithmetic more{a.bits() + 64};
    if (rough(z.re) < 0.0) {
        // 1 / gamma(z) = gamma(1 - z) sin(pi z) / pi.
        const ComplexBall other = more.exp(log_gamma(more, more.subtract(complex_ball(1), z)));
        return a.add(more.divide(more.multiply(other, more.sin_pi(z)), more.real().pi()), ComplexBall{});
    }
    return a.add(more.exp(-log_gamma(more, z)), ComplexBall{});
}
auto gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall {
    if (const auto no = refusal(a, z)) {
        return *no;
    }
    const ComplexArithmetic more{a.bits() + 64};
    return a.add(rough(z.re) < 0.0 ? more.divide(complex_ball(1), reciprocal_gamma(more, z)) : more.exp(log_gamma(more, z)), ComplexBall{});
}

auto polygamma(const ComplexArithmetic& a, std::int64_t m, const ComplexBall& z) -> ComplexBall {
    if (m < 0) {
        return complex_failure(MathError::domain_error);
    }
    if (m > 1000) {
        return complex_failure(MathError::not_implemented);
    }
    if (const auto no = refusal(a, z)) {
        return *no;
    }
    const ComplexArithmetic more{a.bits() + 64};
    const std::int64_t r = shift_for(z, more.bits(), m);
    if (r > kMostShift) {
        return complex_failure(MathError::not_implemented);
    }
    const ComplexBall w = more.add(z, complex_ball(r));
    if (!w.re.has_sign() || w.re.negative()) {
        return lost_complex();
    }
    // The derivative of the order n = m + 1 of Stirling's series, without its sign (-1)^n.
    const std::int64_t n = m + 1;
    const ComplexBall inverse = more.divide(complex_ball(1), w);
    const ComplexBall square = more.multiply(inverse, inverse);
    const BigInt factorial = std::ranges::fold_left(std::views::iota(std::int64_t{1}, n), BigInt::from_i64(1), [](const BigInt& v, std::int64_t k) { return v * BigInt::from_i64(k); });  // m!
    const ComplexBall highest = more.power(inverse, m);
    // m = 0: -(log w - 1 / (2 w)); else (m - 1)! w^-m + m! w^-(m + 1) / 2.
    const ComplexBall tail = more.multiply(more.multiply(highest, inverse), scaled(whole(factorial), -1));
    const ComplexBall head = m == 0 ? more.subtract(tail, more.log(w)) : more.add(more.divide(more.multiply(highest, whole(factorial)), whole(m)), tail);
    // B_(2j) (2j + n - 2)! / (2j)! w^(1 - 2j - n); the quotient of factorials starts with n! / 2 for j = 1.
    ComplexBall power = more.multiply(highest, square);
    BigInt top = factorial * BigInt::from_i64(n);
    BigInt below = BigInt::from_i64(2);
    const ComplexBall sum = asymptotic_sum(more, [&](std::int64_t j) {
        const auto number = even_bernoulli(j).transform([&](const BigRational& b) { return more.real().divide(more.real().multiply(more.rational(b), whole(top)), whole(below)); }).value_or(fails(MathError::not_implemented));
        const ComplexBall t = more.multiply(power, number);
        power = more.multiply(power, square);
        top = top * BigInt::from_i64((2 * j + n - 1) * (2 * j + n));
        below = below * BigInt::from_i64((2 * j + 1) * (2 * j + 2));
        return t;
    }, n);
    // psi^(m)(z) = psi^(m)(z + r) - (-1)^m m! sum of (z + k)^-(m + 1), and (-1)^n = -(-1)^m.
    ComplexBall steps;
    for (std::int64_t k = 0; k < r; ++k) {
        steps = more.add(steps, more.power(more.add(z, complex_ball(k)), -n));
    }
    const ComplexBall value = more.add(more.add(head, sum), more.multiply(steps, whole(factorial)));
    return a.add(n % 2 == 0 ? value : -value, ComplexBall{});
}

}  // namespace nimblecas::balls
