// Zeta functions with a bound of the error, and the repetition with more bits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.big_zeta;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.diophantine;

namespace nimblecas::balls {

auto even_bernoulli(std::int64_t n) -> Result<BigRational>;

namespace {

using Series = std::vector<ComplexBall>;  // coefficients of x^0, x^1, ..

constexpr std::int64_t kMostBits = 13'000;
constexpr std::int64_t kMostTerms = 100'000;

auto rough(const Ball& a) -> double {
    return to_bigfloat(a).transform([](const Bounded& b) { return std::clamp(b.middle.to_double(), -1e18, 1e18); }).value_or(0.0);
}
auto refused(std::int64_t order, const ComplexBall& why) -> Series { return Series(static_cast<std::size_t>(std::clamp<std::int64_t>(order, 0, 200)) + 1, why); }
auto lost_complex() -> ComplexBall {
    ComplexBall z;
    z.re.lost = true;
    z.im.lost = true;
    return z;
}
auto is_exactly(const ComplexBall& z, std::int64_t n) -> bool {
    return z.usable() && z.is_real() && z.re.r.is_zero() && Arithmetic{z.re.m.bit_length() + 80}.subtract(z.re, whole(n)).exact_zero();
}
auto is_pole(const ComplexBall& z) -> bool { return z.usable() && z.is_real() && z.re.r.is_zero() && (z.re.m.is_zero() || (z.re.m.is_negative() && z.re.e + z.re.m.trailing_zeros() >= 0)); }
// The number, when z is exactly a whole one of modest size.
auto small_whole(const ComplexBall& z) -> std::optional<std::int64_t> {
    const bool whole_number = z.usable() && z.is_real() && z.re.r.is_zero() && (z.re.m.is_zero() || (z.re.e + z.re.m.trailing_zeros() >= 0 && z.re.top() < 14));
    if (!whole_number) {
        return std::nullopt;
    }
    return z.re.e >= 0 ? z.re.m.shifted_left(static_cast<std::uint64_t>(z.re.e)).to_i64() : (z.re.m.is_negative() ? z.re.m.abs().shifted_right(static_cast<std::uint64_t>(-z.re.e)).negate() : z.re.m.shifted_right(static_cast<std::uint64_t>(-z.re.e))).to_i64();
}
// Whether z is exactly an even whole number.
auto is_even(const ComplexBall& z) -> bool { return z.usable() && z.is_real() && z.re.r.is_zero() && (z.re.m.is_zero() || z.re.e + z.re.m.trailing_zeros() >= 1); }

// --- Series -------------------------------------------------------------------------------------------

auto times_linear(const ComplexArithmetic& a, const Series& p, const ComplexBall& c) -> Series {  // (c + x) p
    Series out;
    ComplexBall before;
    for (const ComplexBall& v : p) {
        out.push_back(a.add(a.multiply(v, c), before));
        before = v;
    }
    return out;
}
auto product(const ComplexArithmetic& a, const Series& p, const Series& q) -> Series {
    Series out;
    for (std::size_t n = 1; n <= p.size(); ++n) {
        ComplexBall sum;
        auto from = q.begin() + static_cast<std::ptrdiff_t>(n);
        for (const ComplexBall& v : p | std::views::take(static_cast<std::ptrdiff_t>(n))) {
            sum = a.add(sum, a.multiply(v, *--from));
        }
        out.push_back(sum);
    }
    return out;
}
auto add_to(const ComplexArithmetic& a, Series& p, const Series& q) -> void {
    std::ranges::transform(p, q, p.begin(), [&](const ComplexBall& u, const ComplexBall& v) { return a.add(u, v); });
}
auto scaled_series(const ComplexArithmetic& a, Series p, const ComplexBall& c) -> Series {
    std::ranges::transform(p, p.begin(), [&](const ComplexBall& v) { return a.multiply(v, c); });
    return p;
}
// first exp(-x logarithm)
auto exponential(const ComplexArithmetic& a, const ComplexBall& first, const ComplexBall& logarithm, std::size_t size) -> Series {
    Series out{first};
    while (out.size() < size) {
        out.push_back(a.divide(a.multiply(out.back(), -logarithm), whole(static_cast<std::int64_t>(out.size()))));
    }
    return out;
}

// --- Euler and Maclaurin ------------------------------------------------------------------------------

struct Plan {
    std::int64_t direct = 0;   // N
    std::int64_t numbers = 0;  // M
};
auto plan_for(std::int64_t bits, const ComplexBall& s, const ComplexBall& q) -> Plan {
    const double size = std::abs(rough(s.re)) + std::abs(rough(s.im));
    const double m = 0.14 * static_cast<double>(bits) + 4.0 + std::max(0.0, -rough(s.re));
    const double n = 4.0 * m + size - std::min(rough(q.re), 0.0) + std::abs(rough(q.im));
    return {static_cast<std::int64_t>(std::min(n, 1e15)), static_cast<std::int64_t>(std::min(m, 1e15))};
}

// The bounds of Theorem 1 for each coefficient, from |(s + x)_(2M)|. Nothing where its conditions are not certain.
auto remainder_bounds(const ComplexBall& s, const ComplexBall& edge, const Series& rising, std::int64_t m) -> std::optional<std::vector<Radius>> {
    const Arithmetic a{64};
    const Ball shifted = a.add(s.re, whole(2 * m - 1));  // sigma + 2M - 1 > 0
    if (!shifted.has_sign() || shifted.negative() || shifted.exact_zero() || !a.subtract(edge.re, whole(1)).has_sign() || a.subtract(edge.re, whole(1)).negative()) {
        return std::nullopt;
    }
    // Upper bounds: C <= |beta| / A + (beta / A)^2, K <= exp(|tau beta| / A).
    const auto above = [](const Radius& r) { return Ball{BigInt::from_u64(r.m), r.e, {}}; };
    const Ball slope = a.divide(above(upper_bound(edge.im)), edge.re);
    const Ball c = a.add(slope, a.square(slope));
    const Ball k = a.exp(a.multiply(above(upper_bound(s.im)), slope));
    const Ball logarithm = a.log(edge.re);
    const Ball d = a.multiply(shifted, a.add(c, logarithm));
    // 4 K / ((2 pi)^(2M) A^(B - 1)), and then L_k / (k! (B - 1)^(k + 1)).
    const Ball small = a.exp(-a.add(a.multiply(whole(2 * m), a.log(scaled(a.pi(), 1))), a.multiply(shifted, logarithm)));
    Ball front = a.divide(a.multiply(scaled(k, 2), small), shifted);
    Ball l = whole(1);
    Ball power = whole(1);
    std::vector<Radius> integrals;
    for (std::size_t j = 0; j < rising.size(); ++j) {
        const Ball value = a.multiply(front, l);
        if (!value.usable()) {
            return std::nullopt;
        }
        integrals.push_back(upper_bound(value));
        const auto next = static_cast<std::int64_t>(j) + 1;
        power = a.multiply(power, d);
        l = a.add(a.multiply(l, whole(next)), power);
        front = a.divide(front, a.multiply(shifted, whole(next)));
    }
    std::vector<Radius> out;
    for (std::size_t n = 1; n <= rising.size(); ++n) {
        Radius sum;
        auto from = integrals.begin() + static_cast<std::ptrdiff_t>(n);
        for (const ComplexBall& v : rising | std::views::take(static_cast<std::ptrdiff_t>(n))) {
            sum = sum + upper_bound(v) * *--from;
        }
        out.push_back(sum);
    }
    return out;
}

// The sum of (q + k)^-(s + x) for k < n.
auto direct_sum(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& q, std::int64_t n, std::size_t size) -> Series {
    Series sum(size);
    const auto exponent = small_whole(s);
    if (size == 1 && is_exactly(q, 1)) {
        // k^-s is multiplicative: exponentials for the primes only.
        std::vector<ComplexBall> powers(static_cast<std::size_t>(n) + 1);
        std::vector<std::int64_t> least(static_cast<std::size_t>(n) + 1, 0);
        sum.front() = complex_ball(1);
        for (std::int64_t k = 2; k <= n; ++k) {
            const auto at = static_cast<std::size_t>(k);
            if (least[at] == 0) {
                for (std::int64_t j = k; j <= n; j += k) {
                    std::int64_t& p = least[static_cast<std::size_t>(j)];
                    p = p == 0 ? k : p;
                }
                powers[at] = exponent ? a.power(complex_ball(k), -*exponent) : a.exp(-a.multiply(s, a.real().log(whole(k))));
            } else {
                powers[at] = a.multiply(powers[static_cast<std::size_t>(least[at])], powers[static_cast<std::size_t>(k / least[at])]);
            }
            sum.front() = a.add(sum.front(), powers[at]);
        }
        return n == 0 ? Series(size) : sum;
    }
    if (size == 1 && exponent) {
        for (std::int64_t k = 0; k < n; ++k) {
            sum.front() = a.add(sum.front(), a.power(a.add(q, complex_ball(k)), -*exponent));
        }
        return sum;
    }
    for (std::int64_t k = 0; k < n; ++k) {
        const ComplexBall logarithm = a.log(a.add(q, complex_ball(k)));
        add_to(a, sum, exponential(a, a.exp(-a.multiply(s, logarithm)), logarithm, size));
    }
    return sum;
}

auto summation(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& q, std::int64_t order, bool finite_part) -> Series {
    const auto size = static_cast<std::size_t>(order) + 1;
    const Plan plan = plan_for(a.bits(), s, q);
    if (plan.direct > kMostTerms || plan.numbers > 2000) {
        return refused(order, complex_failure(MathError::not_implemented));
    }
    const ComplexBall edge = a.add(q, complex_ball(plan.direct));
    const ComplexBall logarithm = a.log(edge);
    const Series powers = exponential(a, a.exp(-a.multiply(s, logarithm)), logarithm, size);  // (q + N)^-(s + x)
    Series out = direct_sum(a, s, q, plan.direct, size);
    // The integral, (q + N)^(1 - s - x) / (s - 1 + x).
    const ComplexBall gap = a.subtract(s, complex_ball(1));
    if (finite_part && is_exactly(s, 1)) {
        // (exp(-x L) - 1) / x
        ComplexBall term = -logarithm;
        Series integral;
        for (std::size_t j = 0; j < size; ++j) {
            integral.push_back(term);
            term = a.divide(a.multiply(term, -logarithm), whole(static_cast<std::int64_t>(j) + 2));
        }
        add_to(a, out, integral);
    } else {
        Series inverse{a.divide(complex_ball(1), gap)};
        const ComplexBall first = inverse.front();
        while (inverse.size() < size) {
            inverse.push_back(-a.multiply(inverse.back(), first));
        }
        add_to(a, out, product(a, scaled_series(a, powers, edge), inverse));
        if (finite_part) {
            add_to(a, out, scaled_series(a, inverse, complex_ball(-1)));
        }
    }
    // (q + N)^-(s + x) (1/2 + the sum of B_2k / (2k)! (s + x)_(2k - 1) / (q + N)^(2k - 1)).
    const ComplexBall inverse = a.divide(complex_ball(1), edge);
    const ComplexBall square = a.multiply(inverse, inverse);
    ComplexBall power = inverse;
    Series bracket(size);
    bracket.front() = real_ball(scaled(whole(1), -1));
    Series rising(size);
    rising.front() = complex_ball(1);
    rising = times_linear(a, rising, s);  // (s + x)_(2k - 1)
    BigInt factorial = BigInt::from_i64(2);
    for (std::int64_t k = 1; k <= plan.numbers; ++k) {
        const Ball number = even_bernoulli(k).transform([&](const BigRational& b) { return a.real().divide(a.rational(b), whole(factorial)); }).value_or(fails(MathError::not_implemented));
        add_to(a, bracket, scaled_series(a, rising, a.multiply(power, number)));
        power = a.multiply(power, square);
        factorial = factorial * BigInt::from_i64((2 * k + 1) * (2 * k + 2));
        rising = times_linear(a, rising, a.add(s, complex_ball(2 * k - 1)));
        if (k < plan.numbers) {
            rising = times_linear(a, rising, a.add(s, complex_ball(2 * k)));
        }
    }
    add_to(a, out, product(a, powers, bracket));
    const auto bounds = remainder_bounds(s, edge, rising, plan.numbers);
    if (!bounds) {
        return refused(order, lost_complex());
    }
    std::ranges::transform(out, *bounds, out.begin(), [](const ComplexBall& v, const Radius& r) { return widened(v, r); });
    return out;
}

}  // namespace

auto hurwitz_zeta_series(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& q, std::int64_t order, bool finite_part) -> std::vector<ComplexBall> {
    if (order < 0) {
        return {complex_failure(MathError::domain_error)};
    }
    if (!s.usable() || !q.usable()) {
        return refused(order, s.usable() ? q : s);
    }
    if (is_pole(q) || (!finite_part && is_exactly(s, 1))) {
        return refused(order, complex_failure(MathError::domain_error));
    }
    if (order > 200 || a.bits() > kMostBits) {
        return refused(order, complex_failure(MathError::not_implemented));
    }
    return summation(ComplexArithmetic{a.bits() + 64}, s, q, order, finite_part);
}

auto zeta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall {
    if (rough(s.re) < 0.0 && s.usable() && a.bits() <= kMostBits) {
        // zeta(s) = 2 (2 pi)^(s - 1) sin(pi s / 2) gamma(1 - s) zeta(1 - s)
        if (is_even(s)) {
            return ComplexBall{};
        }
        const ComplexArithmetic more{a.bits() + 64};
        const ComplexBall other = more.subtract(complex_ball(1), s);
        const ComplexBall factor = more.pow(real_ball(scaled(more.real().pi(), 1)), -other);
        const ComplexBall sine = more.sin_pi({scaled(s.re, -1), scaled(s.im, -1)});
        const ComplexBall rest = more.multiply(more.multiply(factor, sine), more.multiply(gamma(more, other), zeta(more, other)));
        return a.add(more.multiply(rest, whole(2)), ComplexBall{});
    }
    return hurwitz_zeta_series(a, s, complex_ball(1), 0).front();
}
auto dirichlet_eta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall {
    if (is_exactly(s, 1)) {
        return real_ball(a.real().ln2());
    }
    const ComplexArithmetic more{a.bits() + 32};
    return a.multiply(more.subtract(complex_ball(1), more.pow(complex_ball(2), more.subtract(complex_ball(1), s))), zeta(more, s));
}
auto dirichlet_beta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall {
    if (is_exactly(s, 1)) {
        return real_ball(scaled(a.real().pi(), -2));
    }
    const ComplexArithmetic more{a.bits() + 32};
    const auto part = [&](std::int64_t k) { return hurwitz_zeta_series(more, s, real_ball(scaled(whole(k), -2)), 0).front(); };
    return a.multiply(more.pow(complex_ball(4), -s), more.subtract(part(1), part(3)));
}
auto dirichlet_l(const ComplexArithmetic& a, const ComplexBall& s, const diophantine::DirichletCharacter& chi) -> ComplexBall {
    const auto q = static_cast<std::int64_t>(std::min<std::uint64_t>(chi.modulus, 1'000'000));
    const auto n = static_cast<std::int64_t>(std::min<std::uint64_t>(chi.root_order, 1'000'000));
    if (q < 1 || q > 5000 || n < 1 || n > 5000 || std::ssize(chi.exponents) != q) {
        return complex_failure(MathError::domain_error);
    }
    const bool principal = std::ranges::all_of(chi.exponents, [&](const std::optional<std::uint64_t>& e) { return !e || *e % chi.root_order == 0; });
    const bool at_one = is_exactly(s, 1);
    if (at_one && principal) {
        return complex_failure(MathError::domain_error);
    }
    // q^-s times the sum of chi(r) zeta(s, r / q); at s = 1 the poles cancel, and -psi(r / q) takes their place.
    const ComplexArithmetic more{a.bits() + 32};
    ComplexBall sum;
    std::int64_t residue = -1;
    for (const auto& exponent : chi.exponents) {
        ++residue;
        if (!exponent) {
            continue;
        }
        // The residue 0, which counts for the modulus 1 only, stands for r = q.
        const ComplexBall at = real_ball(more.real().divide(whole(residue == 0 ? q : residue), whole(q)));
        const ComplexBall part = at_one ? -polygamma(more, 0, at) : hurwitz_zeta_series(more, s, at, 0).front();
        sum = more.add(sum, more.multiply(part, more.root_of_unity(static_cast<std::int64_t>(*exponent % chi.root_order), n)));
    }
    return a.multiply(more.pow(complex_ball(q), -s), sum);
}

}  // namespace nimblecas::balls

namespace nimblecas {

using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::ComplexBounded;

auto to_precision(const BallFunction& f, std::int64_t prec) -> Result<ComplexBounded> {
    if (prec < 2) {
        return make_error<ComplexBounded>(MathError::domain_error);
    }
    if (prec > 10'000 || !f) {
        return make_error<ComplexBounded>(MathError::not_implemented);
    }
    for (std::int64_t bits = prec + 40; bits <= 4 * prec + 1000; bits += bits / 2) {
        const ComplexBall v = f(ComplexArithmetic{bits});
        if (const auto e = v.failure()) {
            return make_error<ComplexBounded>(*e);
        }
        // |v| >= 2^(top - 3) for the bound of its parts, unless the radius is as large.
        if (v.usable() && balls::Radius{v.re.r + v.im.r}.top() <= std::max(upper_bound(v).top() - 3 - prec, -2 * prec)) {
            return to_bounded(v);
        }
    }
    return make_error<ComplexBounded>(MathError::not_converged);
}

auto big_log_gamma(const ComplexBall& z, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::log_gamma(a, z); }, prec);
}
auto big_gamma(const ComplexBall& z, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::gamma(a, z); }, prec);
}
auto big_polygamma(std::int64_t m, const ComplexBall& z, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::polygamma(a, m, z); }, prec);
}
namespace {
// n! times the coefficient of x^n.
auto derivative_of(const ComplexArithmetic& a, const std::vector<ComplexBall>& series) -> ComplexBall {
    ComplexBall v = series.back();
    for (std::int64_t k = 2; k < std::ssize(series); ++k) {
        v = a.multiply(v, balls::whole(k));
    }
    return v;
}
}  // namespace
auto big_hurwitz_zeta(const ComplexBall& s, const ComplexBall& q, std::int64_t order, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return derivative_of(a, balls::hurwitz_zeta_series(a, s, q, order)); }, prec);
}
auto big_zeta(const ComplexBall& s, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::zeta(a, s); }, prec);
}
auto big_dirichlet_eta(const ComplexBall& s, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::dirichlet_eta(a, s); }, prec);
}
auto big_dirichlet_beta(const ComplexBall& s, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::dirichlet_beta(a, s); }, prec);
}
auto big_dirichlet_l(const ComplexBall& s, const diophantine::DirichletCharacter& chi, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::dirichlet_l(a, s, chi); }, prec);
}
auto big_stieltjes(std::int64_t n, const ComplexBall& q, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) {
        const ComplexBall v = derivative_of(a, balls::hurwitz_zeta_series(a, balls::complex_ball(1), q, n, true));
        return n % 2 == 0 ? v : -v;
    }, prec);
}

}  // namespace nimblecas
