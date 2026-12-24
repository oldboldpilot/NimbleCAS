// The functions of Barnes with a bound of the error: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.barnes_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bernoulli_polynomials;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;

namespace nimblecas::balls {
namespace {

constexpr std::size_t kMostPeriods = 8;
constexpr std::int64_t kMostBits = 6000;
constexpr double kMostWork = 3e5;
constexpr std::int64_t kReachHalves = 11;  // the radius R of the expansion is 11/2 of the inverse of the largest period
constexpr std::int64_t kFactorBound = 12;  // above |x / (1 - exp(-x))| for |x| <= 11/2, which is 11.42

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
// n when z is exactly -n for a whole n >= 0 below 2000.
auto whole_below(const ComplexBall& z) -> std::optional<std::int64_t> {
    if (!z.usable() || !z.is_real() || !z.re.r.is_zero()) {
        return std::nullopt;
    }
    if (z.re.m.is_zero()) {
        return 0;
    }
    if (!z.re.m.is_negative() || z.re.e + z.re.m.trailing_zeros() < 0 || z.re.top() > 10) {
        return std::nullopt;
    }
    const BigInt size = z.re.m.abs();
    return (z.re.e >= 0 ? size.shifted_left(static_cast<std::uint64_t>(z.re.e)) : size.shifted_right(static_cast<std::uint64_t>(-z.re.e))).to_i64();
}

// The first of the periods, in ascending order, with what the series of zeta_j for them need, j = 0 .. r.
struct Expansion {
    std::vector<Ball> periods;
    std::vector<Ball> volumes;              // p_1 .. p_j
    std::vector<std::vector<Ball>> taylor;  // of the product of p_i t / (1 - exp(-p_i t)) for i <= j, K of them
    std::int64_t terms = 0;                 // K
    double reach = 0.0;                     // Re w has to be this many times the largest period
};

auto check(const ComplexArithmetic& a, const ComplexBall& w, const std::vector<Ball>& periods) -> std::optional<ComplexBall> {
    if (periods.empty()) {
        return complex_failure(MathError::domain_error);
    }
    if (periods.size() > kMostPeriods || a.bits() > kMostBits) {
        return complex_failure(MathError::not_implemented);
    }
    for (const Ball& p : periods) {
        if (!p.usable()) {
            return ComplexBall{p, p};
        }
        if (!p.has_sign()) {
            return lost_complex();
        }
        if (p.negative() || p.exact_zero()) {
            return complex_failure(MathError::domain_error);
        }
    }
    return w.usable() ? std::nullopt : std::optional{w};
}

auto expansion_for(const ComplexArithmetic& a, std::vector<Ball> periods, std::int64_t terms, double reach) -> std::optional<Expansion> {
    std::ranges::stable_sort(periods, {}, [](const Ball& p) { return rough(p); });
    const auto numbers = bernoulli_numbers(terms);
    if (!numbers) {
        return std::nullopt;
    }
    const auto& r = a.real();
    // x / (1 - exp(-x)) = the sum of B_k x^k / k!, but for the sign of B_1.
    std::vector<Ball> single;
    BigInt factorial = BigInt::from_i64(1);
    static_cast<void>(numbers.transform([&](const std::vector<BigRational>& b) {
        for (const BigRational& v : b | std::views::take(terms)) {
            const auto k = std::ssize(single);
            factorial = k == 0 ? factorial : factorial * BigInt::from_i64(k);
            const Ball c = r.divide(a.rational(v), whole(factorial));
            single.push_back(k == 1 ? -c : c);
        }
        return true;
    }));
    Expansion out{periods, {whole(1)}, {std::vector<Ball>(static_cast<std::size_t>(terms))}, terms, reach};
    out.taylor.front().front() = whole(1);
    for (const Ball& p : periods) {
        std::vector<Ball> factor;
        Ball power = whole(1);
        for (const Ball& c : single) {
            factor.push_back(c.exact_zero() ? Ball{} : r.multiply(c, power));
            power = r.multiply(power, p);
        }
        std::vector<Ball> product;
        const std::vector<Ball>& before = out.taylor.back();
        for (std::ptrdiff_t k = 1; k <= std::ssize(factor); ++k) {
            Ball sum;
            auto from = factor.begin() + k;
            for (const Ball& c : before | std::views::take(k)) {
                --from;
                if (!c.exact_zero() && !from->exact_zero()) {
                    sum = r.add(sum, r.multiply(c, *from));
                }
            }
            product.push_back(sum);
        }
        out.volumes.push_back(r.multiply(out.volumes.back(), p));
        out.taylor.push_back(std::move(product));
    }
    return out;
}

// p_j; level is j, from 1 to r.
auto largest(const Expansion& x, std::size_t level) -> const Ball& { return std::span{x.periods}.first(level).back(); }

// A bound of 1 / (p_1 .. p_j) times the integral of |t^(sigma - 1 - j) (G(t) - its first K terms) exp(-w t)| over t > 0. Nothing where Re w > 0 or
// sigma + K - j > 0 is not certain.
auto remainder(const Expansion& x, std::size_t level, const ComplexBall& w, const Ball& sigma) -> std::optional<Radius> {
    const ComplexArithmetic low{64};
    const auto& r = low.real();
    const auto j = static_cast<std::int64_t>(level);
    const Ball exponent = r.add(sigma, whole(x.terms - j));
    const auto positive = [](const Ball& v) { return v.has_sign() && !v.negative() && !v.exact_zero(); };
    if (!positive(w.re) || !positive(exponent)) {
        return std::nullopt;
    }
    // (K + 1) 12^j R^-K Gamma(sigma + K - j) (Re w)^-(sigma + K - j), by logarithms.
    // The factors K + 1 and 12^j belong to the proof; the true remainder is so much smaller that no example shows them.
    const Ball radius = r.divide(scaled(whole(kReachHalves), -1), largest(x, level));
    Ball sum = r.add(r.log(whole(x.terms + 1)), r.multiply(whole(j), r.log(whole(kFactorBound))));
    sum = r.subtract(sum, r.multiply(whole(x.terms), r.log(radius)));
    sum = r.add(sum, log_gamma(low, real_ball(exponent)).re);
    sum = r.subtract(sum, r.multiply(exponent, r.log(w.re)));
    const Ball bound = r.divide(r.exp(sum), x.volumes[level]);
    return bound.usable() ? std::optional{upper_bound(bound)} : std::nullopt;
}

using Values = std::function<ComplexBall(std::size_t, const ComplexBall&)>;
// The value for the first `level` periods at w: steps of the largest of them, each with the value for one period less, and the series beyond.
auto moved(const ComplexArithmetic& a, const Expansion& x, std::size_t level, const ComplexBall& w, const Values& lower, const Values& far) -> ComplexBall {
    const Ball& period = largest(x, level);
    const double steps = std::ceil(x.reach - rough(w.re) / rough(period));
    if (steps > kMostWork) {
        return complex_failure(MathError::not_implemented);
    }
    ComplexBall sum;
    ComplexBall at = w;
    for (std::int64_t n = 0; n < static_cast<std::int64_t>(steps); ++n) {
        const ComplexBall v = lower(level - 1, at);
        if (!v.usable()) {
            return v;
        }
        sum = a.add(sum, v);
        at.re = a.real().add(at.re, period);
    }
    return a.add(sum, far(level, at));
}
// The points w + n_1 p_1 + .. that are taken one by one fill a simplex.
auto too_much(double reach, const ComplexBall& w, const std::vector<Ball>& periods, std::size_t dimensions) -> bool {
    double work = 1.0;
    std::vector<double> sizes;
    std::ranges::transform(periods, std::back_inserter(sizes), rough);
    std::ranges::sort(sizes, std::greater{});
    double k = 0.0;
    for (const double p : sizes | std::views::take(static_cast<std::ptrdiff_t>(dimensions))) {
        k += 1.0;
        work *= std::max(1.0, (reach - rough(w.re) / p + k) / k);
    }
    return work > kMostWork;
}

// The derivative at s = 0 of the series: 1 / (p_1 .. p_j) times the sum over k of g_k times
// (-1)^m w^m (H_m - log w) / m! for m = j - k >= 0, and (k - j - 1)! w^(j - k) for k > j.
auto gamma_series(const ComplexArithmetic& a, const Expansion& x, std::size_t level, const ComplexBall& w) -> ComplexBall {
    const auto bound = remainder(x, level, w, Ball{});
    if (!bound) {
        return lost_complex();
    }
    const auto& g = x.taylor[level];
    const auto j = static_cast<std::ptrdiff_t>(level);
    const ComplexBall logarithm = a.log(w);
    ComplexBall sum;
    ComplexBall power = complex_ball(1);  // (-w)^m / m!
    Ball harmonic;
    std::int64_t m = 0;
    for (const Ball& c : g | std::views::take(j + 1) | std::views::reverse) {
        sum = a.add(sum, a.multiply(a.multiply(power, a.subtract(real_ball(harmonic), logarithm)), c));
        ++m;
        power = a.divide(a.multiply(power, -w), whole(m));
        harmonic = a.real().add(harmonic, a.real().divide(whole(1), whole(m)));
    }
    const ComplexBall inverse = a.divide(complex_ball(1), w);
    power = inverse;  // (m - 1)! w^-m
    m = 1;
    for (const Ball& c : g | std::views::drop(j + 1)) {
        sum = c.exact_zero() ? sum : a.add(sum, a.multiply(power, c));
        power = a.multiply(a.multiply(power, inverse), whole(m));
        ++m;
    }
    return widened(a.divide(sum, x.volumes[level]), *bound);
}

// The series of zeta_j itself: 1 / (p_1 .. p_j) times the sum over k of g_k Gamma(s + k - j) / Gamma(s) w^(j - k - s).
auto zeta_series(const ComplexArithmetic& a, const Expansion& x, std::size_t level, const ComplexBall& s, const ComplexBall& w) -> ComplexBall {
    const auto& g = x.taylor[level];
    const auto j = static_cast<std::ptrdiff_t>(level);
    const ComplexBall inverse = a.divide(complex_ball(1), w);
    const ComplexBall middle = a.pow(w, -s);  // w^-s
    ComplexBall sum;
    ComplexBall term = middle;
    std::int64_t m = 0;
    for (const Ball& c : g | std::views::take(j + 1) | std::views::reverse) {
        sum = a.add(sum, a.multiply(term, c));
        ++m;
        term = a.multiply(a.divide(term, a.subtract(s, complex_ball(m))), w);  // the last one is not used
    }
    term = middle;
    m = 0;
    for (const Ball& c : g | std::views::drop(j + 1)) {
        term = a.multiply(term, a.multiply(a.add(s, complex_ball(m)), inverse));
        sum = c.exact_zero() ? sum : a.add(sum, a.multiply(term, c));
        ++m;
    }
    const auto bound = remainder(x, level, w, s.re);
    return bound ? widened(a.divide(sum, x.volumes[level]), *bound * upper_bound(reciprocal_gamma(ComplexArithmetic{64}, s))) : lost_complex();
}

// zeta_r(-n, w), a polynomial in w: 1 / (p_1 .. p_r) times the sum over k of g_k c_k w^(r + n - k), where c_k is Gamma(k - n - r) / Gamma(-n) as a limit.
auto zeta_polynomial(const ComplexArithmetic& a, const Expansion& x, std::int64_t n, const ComplexBall& w) -> ComplexBall {
    const auto& g = x.taylor.back();
    const std::int64_t r = std::ssize(x.periods);
    // c_0 = 1 / ((-n - 1) .. (-n - r)), and c_(k + 1) = (k - n - r) c_k.
    Ball c = whole(1);
    for (std::int64_t m = 1; m <= r; ++m) {
        c = a.real().divide(c, whole(-n - m));
    }
    ComplexBall sum;
    std::int64_t k = 0;
    for (const Ball& v : g) {
        sum = a.add(a.multiply(sum, w), real_ball(v.exact_zero() ? Ball{} : a.real().multiply(v, c)));
        c = a.real().multiply(c, whole(k - n - r));
        ++k;
    }
    return a.divide(sum, x.volumes.back());
}

}  // namespace

auto log_multiple_gamma(const ComplexArithmetic& outer, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall {
    if (const auto no = check(outer, w, periods)) {
        return *no;
    }
    const auto r = static_cast<double>(periods.size());
    // The series are cut for an error of about 2^-(the bits asked for), and all else has 64 more: the radius is mostly the bound of the remainder.
    const ComplexArithmetic a{outer.bits() + 64};
    const double reach = 0.127 * static_cast<double>(outer.bits()) + r + 2.0;
    if (too_much(reach, w, periods, periods.size() - 1)) {
        return complex_failure(MathError::not_implemented);
    }
    const auto terms = static_cast<std::int64_t>(5.5 * reach + r) + 1;
    const auto x = expansion_for(a, periods, periods.size() == 1 ? 1 : terms, reach);
    if (!x) {
        return complex_failure(MathError::not_implemented);
    }
    // Gamma_1(w | p) = p^(w / p - 1/2) gamma(w / p) / sqrt(2 pi)
    const Ball& smallest = x->periods.front();
    const Ball logarithm = a.real().log(smallest);
    const Ball half = scaled(a.real().log(scaled(a.real().pi(), 1)), -1);
    const auto first = [&](const ComplexBall& at) {
        const ComplexBall ratio = a.divide(at, smallest);
        const ComplexBall shifted{a.real().subtract(ratio.re, scaled(whole(1), -1)), ratio.im};
        return a.subtract(a.add(a.multiply(shifted, logarithm), log_gamma(a, ratio)), real_ball(half));
    };
    const Values far = [&](std::size_t level, const ComplexBall& at) { return gamma_series(a, *x, level, at); };
    const auto value = [&](this const auto& self, std::size_t level, const ComplexBall& at) -> ComplexBall {
        return level == 1 ? first(at) : moved(a, *x, level, at, [&](std::size_t below, const ComplexBall& v) { return self(below, v); }, far);
    };
    return value(periods.size(), w);
}

auto multiple_zeta(const ComplexArithmetic& outer, const ComplexBall& s, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall {
    if (const auto no = check(outer, w, periods)) {
        return *no;
    }
    if (!s.usable()) {
        return s;
    }
    const ComplexArithmetic a{outer.bits() + 64};
    const auto r = static_cast<std::int64_t>(periods.size());
    for (std::int64_t k = 1; k <= r; ++k) {
        if (a.subtract(s, complex_ball(k)).exact_zero()) {
            return complex_failure(MathError::domain_error);
        }
    }
    const auto polynomial = whole_below(s);
    if (polynomial) {
        const auto x = expansion_for(a, periods, r + *polynomial + 1, 0.0);
        return x ? outer.add(zeta_polynomial(a, *x, *polynomial, w), ComplexBall{}) : complex_failure(MathError::not_implemented);
    }
    const double size = std::abs(rough(s.re)) + 2.0 * std::abs(rough(s.im));
    const double reach = 0.127 * static_cast<double>(outer.bits()) + static_cast<double>(r) + 2.0 + 0.4 * size;
    if (too_much(reach, w, periods, periods.size())) {
        return complex_failure(MathError::not_implemented);
    }
    const auto terms = static_cast<std::int64_t>(5.5 * reach + static_cast<double>(r) + std::abs(rough(s.re))) + 1;
    const auto x = expansion_for(a, periods, terms, reach);
    if (!x) {
        return complex_failure(MathError::not_implemented);
    }
    const Values far = [&](std::size_t level, const ComplexBall& at) { return zeta_series(a, *x, level, s, at); };
    const auto value = [&](this const auto& self, std::size_t level, const ComplexBall& at) -> ComplexBall {
        return level == 0 ? a.pow(at, -s) : moved(a, *x, level, at, [&](std::size_t below, const ComplexBall& v) { return self(below, v); }, far);
    };
    return value(periods.size(), w);
}

auto multiple_sine(const ComplexArithmetic& outer, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall {
    if (const auto no = check(outer, w, periods)) {
        return *no;
    }
    const ComplexArithmetic a{outer.bits() + 32};
    const Ball sum = std::ranges::fold_left(periods, Ball{}, [&](const Ball& v, const Ball& p) { return a.real().add(v, p); });
    const ComplexBall other = log_multiple_gamma(a, a.subtract(real_ball(sum), w), periods);
    return outer.add(a.exp(a.subtract(periods.size() % 2 == 0 ? other : -other, log_multiple_gamma(a, w, periods))), ComplexBall{});
}

}  // namespace nimblecas::balls

namespace nimblecas {

using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::ComplexBounded;
using Periods = std::vector<balls::Ball>;

auto big_log_multiple_gamma(const ComplexBall& w, const Periods& periods, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::log_multiple_gamma(a, w, periods); }, prec);
}
auto big_multiple_gamma(const ComplexBall& w, const Periods& periods, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return a.exp(balls::log_multiple_gamma(a, w, periods)); }, prec);
}
auto big_multiple_zeta(const ComplexBall& s, const ComplexBall& w, const Periods& periods, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::multiple_zeta(a, s, w, periods); }, prec);
}
auto big_multiple_sine(const ComplexBall& w, const Periods& periods, std::int64_t prec) -> Result<ComplexBounded> {
    return to_precision([&](const ComplexArithmetic& a) { return balls::multiple_sine(a, w, periods); }, prec);
}

}  // namespace nimblecas
