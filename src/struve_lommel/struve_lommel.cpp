// Implementation of nimblecas.struve_lommel.
// @author Olumuyiwa Oluwasanmi

module nimblecas.struve_lommel;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.bessel_complex_order;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
// i z for sign 1, -i z for sign -1.
auto turned(const WideComplex& z, int sign) -> WideComplex { return sign > 0 ? WideComplex{-z.im, z.re} : WideComplex{z.im, -z.re}; }
// exp(sign i pi a / 2).
auto quarter(const WideComplex& a, int sign) -> WideBall {
    const WideComplex exponent = (turned(a, sign) * WideComplex{wide_pi()}).scaled(-1);
    const WideBall v = ball_exp(exponent);
    return v.failure() ? v : v.widened(v.exponent() + 2 * std::max<std::int64_t>(exponent.exponent(), 0) - 480);
}
// exp(sign i pi a): the factor of z^a for z turned by a half circle.
auto half_turn(const WideComplex& a, int sign) -> WideBall { return quarter(a.scaled(1), sign); }
auto root_pi() -> WideBall { return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500}; }

// Up to here the cancellation in the power series leaves enough of the 512 bits, and from here on the
// asymptotic series are exact to about exp(-|z|) in the right half plane.
auto is_small(const WideComplex& z) -> bool { return z.norm() < WideReal{62500.0}; }
// The sign s with z = exp(s pi i) (-z) for the principal phases of a z in the left half plane.
auto side(const WideComplex& z) -> int { return z.im.negative() ? -1 : 1; }

// 11.2.1 for sign -1 and 11.2.2 for sign 1.
auto struve_series(const WideComplex& nu, const WideComplex& z, int sign) -> WideBall {
    const WideComplex square = (z * z).scaled(-2);
    const std::vector<WideComplex> above{number(1.0)};
    const std::vector<WideComplex> below{number(1.5)};
    return ball_pow(z.scaled(-1), nu + number(1.0)) * ball_regularized_pfq(above, below, nu + number(1.5), sign > 0 ? square : -square) / root_pi().scaled(-1);
}

auto ball_struve_k(const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    if (is_small(z)) {
        return struve_series(nu, z, -1) - ball_bessel_y(nu, z);
    }
    if (z.re.negative()) {
        // H_nu(-z) is a multiple of H_nu(z).
        return half_turn(nu + number(1.0), side(z)) * (ball_struve_k(nu, -z) + ball_bessel_y(nu, -z)) - ball_bessel_y(nu, z);
    }
    // 11.6.1.
    const std::vector<WideComplex> above{number(1.0), number(0.5), number(0.5) - nu};
    return ball_pow(z.scaled(-1), nu - number(1.0)) * ball_reciprocal_gamma(nu + number(0.5)) / root_pi() * ball_asymptotic(above, -(number(4.0) / (z * z)));
}
auto ball_struve_m(const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (is_small(z)) {
        return struve_series(nu, z, 1) - ball_bessel_i(nu, z);
    }
    // With w = exp(s pi i / 2) z: L_nu = exp(-s pi i (nu + 1) / 2) H_nu(w) and I_nu = exp(-s pi i nu / 2) J_nu(w), so
    // the difference has H^(1) or H^(2) at w, which is as small as exp(-z).
    const int s = z.im.negative() ? 1 : -1;
    const WideComplex w = turned(z, s);
    const WideBall unit{turned(number(1.0), -s)};
    const WideBall hankel = s > 0 ? ball_hankel_1(nu, w) : ball_hankel_2(nu, w);
    return unit * quarter(nu, -s) * (ball_struve_k(nu, w) + unit * hankel);
}

auto odd_negative(const WideComplex& a) -> bool {
    const WideComplex half = (a + number(1.0)).scaled(-1);
    return half.im.is_zero() && !(WideReal{} < half.re) && (half.re - half.re.nearest_integer()).is_zero();
}

// S - s of 11.9.5.
auto lommel_difference(const WideComplex& mu, const WideComplex& nu, const WideComplex& z) -> WideBall {
    const WideComplex sum = (mu + nu + number(1.0)).scaled(-1);
    const WideComplex difference = (mu - nu + number(1.0)).scaled(-1);
    const WideComplex angle = (mu - nu).scaled(-1);
    return ball_pow(number(2.0), mu - number(1.0)) * ball_gamma(sum) * ball_gamma(difference) *
           (ball_sin_pi(angle) * ball_bessel_j(nu, z) - ball_sin_pi(angle + number(0.5)) * ball_bessel_y(nu, z));
}
// 11.9.9, for z in the right half plane.
auto lommel_asymptotic(const WideComplex& mu, const WideComplex& nu, const WideComplex& z) -> WideBall {
    const std::vector<WideComplex> above{number(1.0), (number(1.0) - mu - nu).scaled(-1), (number(1.0) - mu + nu).scaled(-1)};
    return ball_pow(z, mu - number(1.0)) * ball_asymptotic(above, -(number(4.0) / (z * z)));
}
auto ball_lommel_s(const WideComplex& mu, const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (odd_negative(mu + nu) || odd_negative(mu - nu)) {
        return WideBall{MathError::domain_error};
    }
    if (is_small(z)) {
        const WideComplex sum = mu + nu + number(1.0);
        const WideComplex difference = mu - nu + number(1.0);
        const std::vector<WideComplex> above{number(1.0)};
        const std::vector<WideComplex> below{sum.scaled(-1) + number(1.0), difference.scaled(-1) + number(1.0)};
        return ball_pow(z, mu + number(1.0)) / WideBall{sum * difference} * ball_pfq(above, below, -(z * z).scaled(-2));
    }
    if (z.re.negative()) {
        return half_turn(mu + number(1.0), side(z)) * ball_lommel_s(mu, nu, -z);
    }
    return lommel_asymptotic(mu, nu, z) - lommel_difference(mu, nu, z);
}
auto ball_lommel_second(const WideComplex& mu, const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    // From |z| = 80 on the asymptotic series can have enough bits where the terms below cancel.
    if (!z.re.negative() && !(z.norm() < WideReal{6400.0})) {
        if (const WideBall v = lommel_asymptotic(mu, nu, z); !is_small(z) || v.bits() > 64) {
            return v;
        }
    }
    const auto formula = [&](const WideComplex& d) { return ball_lommel_s(mu + d, nu, z) + lommel_difference(mu + d, nu, z); };
    return odd_negative(mu + nu) || odd_negative(mu - nu) ? ball_limit(formula) : formula({});
}

template <class F, class... A>
auto rounded(F f, A... arguments) -> Result<Complex> {
    if (!(... && (std::isfinite(arguments.real()) && std::isfinite(arguments.imag())))) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f(WideComplex{arguments}...).rounded();
}

}  // namespace

auto struve_k(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_struve_k, nu, z); }
auto struve_m(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_struve_m, nu, z); }
auto lommel_s(Complex mu, Complex nu, Complex z) -> Result<Complex> { return rounded(ball_lommel_s, mu, nu, z); }
auto lommel_second(Complex mu, Complex nu, Complex z) -> Result<Complex> { return rounded(ball_lommel_second, mu, nu, z); }
auto anger_weber_a(Complex nu, Complex z) -> Result<Complex> {
    return rounded(
        [](const WideComplex& order, const WideComplex& x) {
            if (x.is_zero()) {
                return WideReal{} < order.re ? WideBall{1.0} / (ball_pi() * WideBall{order}) : WideBall{MathError::domain_error};
            }
            // The integrals of cosh(nu t) and sinh(nu t) times exp(-z sinh t) are S_(0, nu) and nu S_(-1, nu).
            return (ball_lommel_second({}, order, x) - WideBall{order} * ball_lommel_second(number(-1.0), order, x)) / ball_pi();
        },
        nu, z);
}

}  // namespace nimblecas
