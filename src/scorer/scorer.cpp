// Implementation of nimblecas.scorer.
// @author Olumuyiwa Oluwasanmi

module nimblecas.scorer;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto ratio(std::int64_t n, std::int64_t d) -> WideComplex { return WideComplex{WideReal::ratio(n, d)}; }
auto of_rounded(const WideBall& v, const WideComplex& argument) -> WideBall {
    return v.failure() ? v : v.widened(v.exponent() + 2 * std::max<std::int64_t>(argument.exponent(), 0) - 480);
}
// exp(pi i n / 6).
auto turn(int n) -> WideComplex {
    const WideSinCos v = wide_sincos_pi(WideReal::ratio(n, 6));
    return {v.cos, v.sin};
}
auto turn_ball(int n) -> WideBall { return WideBall{turn(n), -480}; }
auto root_pi() -> WideBall { return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500}; }

// A hypergeometric series with parameters that are thirds.
auto sum(const std::vector<WideComplex>& above, const std::vector<WideComplex>& below, const WideComplex& x) -> WideBall {
    // The rounding of the parameters is less than 2^-480 in the largest term, whose size the bound of the sum has.
    const WideBall v = ball_pfq(above, below, x);
    return v.failure() ? v : v.widened(v.error() + 24);
}

// Hi for (scale, sign) = (1, 1) and Gi for (1/2, -1): the values at 0 and the particular solution.
auto from_series(const WideComplex& z, int halvings, int sign, bool derivative) -> WideBall {
    const WideComplex x = z * z * z / number(9.0);
    const WideComplex third = ratio(1, 3);
    const WideComplex two_thirds = ratio(2, 3);
    const auto root = [&](const WideComplex& power) { return of_rounded(ball_pow(number(3.0), -power), {}); };
    const WideBall value = of_rounded(root(two_thirds) * ball_gamma(third), {}).scaled(-halvings);
    const WideBall slope = of_rounded(root(third) * ball_gamma(two_thirds), {}).scaled(-halvings);
    const WideBall particular = derivative ? WideBall{z} * sum({number(1.0)}, {two_thirds, ratio(4, 3)}, x)
                                           : WideBall{(z * z).scaled(-1)} * sum({number(1.0)}, {ratio(4, 3), ratio(5, 3)}, x);
    const WideBall even = derivative ? WideBall{(z * z).scaled(-1)} * sum({}, {ratio(5, 3)}, x) : sum({}, {two_thirds}, x);
    const WideBall odd = derivative ? sum({}, {third}, x) : WideBall{z} * sum({}, {ratio(4, 3)}, x);
    return (value * even + slope * odd + (sign > 0 ? particular : -particular)) / ball_pi();
}

// Ai and Ai' for large |z| up to the phases +-2 pi / 3 (9.7.5, 9.7.6).
auto airy(const WideComplex& z, bool derivative) -> WideBall {
    const WideComplex root = wide_sqrt(z);
    const WideComplex exponent = z * root * ratio(2, 3);
    const std::vector<WideComplex> above{ratio(derivative ? -1 : 1, 6), ratio(derivative ? 7 : 5, 6)};
    const WideBall series = ball_asymptotic(above, -(number(0.5) / exponent));
    const WideComplex fourth = wide_sqrt(root);
    const WideBall size = WideBall{derivative ? -fourth : number(1.0) / fourth};
    return of_rounded(size * ball_exp(-exponent) * series / root_pi().scaled(1), exponent);
}
auto is_small(const WideComplex& z) -> bool { return z.norm() < WideReal{1225.0}; }

// 9.12.27 and its derivative, for phases up to pi / 3 from the negative axis, where the error is as small as
// exp(-2/3 |z|^(3/2)).
auto hi_asymptotic(const WideComplex& z, bool derivative) -> WideBall {
    const std::vector<WideComplex> above{number(1.0), ratio(2, 3), ratio(derivative ? 4 : 1, 3)};
    const WideBall series = ball_asymptotic(above, number(9.0) / (z * z * z));
    return (derivative ? WideBall{number(1.0) / (z * z)} : WideBall{number(-1.0) / z}) * series / ball_pi();
}
auto hi(const WideComplex& z, bool derivative) -> WideBall {
    if (is_small(z)) {
        return from_series(z, 0, 1, derivative);
    }
    // The phase is within pi / 3 of the negative axis.
    if (z.re.negative() && z.im.abs() <= -z.re * wide_sqrt(WideReal{3.0})) {
        return hi_asymptotic(z, derivative);
    }
    // 9.12.14 with the sign that turns z into the sector above.
    const int s = z.im.negative() ? -1 : 1;
    const WideComplex forward = z * turn(4 * s);
    const WideComplex back = z * turn(-4 * s);
    return turn_ball(derivative ? 8 * s : 4 * s) * of_rounded(hi_asymptotic(forward, derivative), z) + turn_ball(derivative ? -5 * s : -s) * airy(back, derivative).scaled(1);
}
auto gi(const WideComplex& z, bool derivative) -> WideBall {
    if (is_small(z)) {
        return from_series(z, 1, -1, derivative);
    }
    // 9.12.12: -(exp(2 pi i / 3) Hi(z exp(2 pi i / 3)) + exp(-2 pi i / 3) Hi(z exp(-2 pi i / 3))) / 2.
    const auto part = [&](int s) { return turn_ball(derivative ? 8 * s : 4 * s) * of_rounded(hi(z * turn(4 * s), derivative), z); };
    return -(part(1) + part(-1)).scaled(-1);
}

template <class F>
auto evaluated(F f, Complex z, bool derivative) -> Result<Complex> {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f(WideComplex{z}, derivative).rounded();
}

}  // namespace

auto scorer_gi(Complex z) -> Result<Complex> { return evaluated(gi, z, false); }
auto scorer_gi_prime(Complex z) -> Result<Complex> { return evaluated(gi, z, true); }
auto scorer_hi(Complex z) -> Result<Complex> { return evaluated(hi, z, false); }
auto scorer_hi_prime(Complex z) -> Result<Complex> { return evaluated(hi, z, true); }

}  // namespace nimblecas
