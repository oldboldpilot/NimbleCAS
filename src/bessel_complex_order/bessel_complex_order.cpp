// Implementation of nimblecas.bessel_complex_order.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bessel_complex_order;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
// i z for sign 1, -i z for sign -1.
auto turned(const WideComplex& z, int sign) -> WideComplex { return sign > 0 ? WideComplex{-z.im, z.re} : WideComplex{z.im, -z.re}; }
auto of_rounded(const WideBall& v, const WideComplex& argument) -> WideBall {
    return v.failure() ? v : v.widened(v.exponent() + 2 * std::max<std::int64_t>(argument.exponent(), 0) - 480);
}
// exp(sign i pi a / 2).
auto quarter(const WideComplex& a, int sign) -> WideBall {
    const WideComplex exponent = (turned(a, sign) * WideComplex{wide_pi()}).scaled(-1);
    return of_rounded(ball_exp(exponent), exponent);
}

// 10.2.2 for sign -1 and 10.25.2 for sign 1.
auto power_series(const WideComplex& nu, const WideComplex& z, int sign) -> WideBall {
    if (nu.im.is_zero() && nu.re.negative() && (nu.re - nu.re.nearest_integer()).is_zero()) {
        // I_-n = I_n and J_-n = (-1)^n J_n, without the pole of the power at 0.
        const bool odd = !(nu.re.scaled(-1) - nu.re.scaled(-1).nearest_integer()).is_zero();
        const WideBall v = power_series(-nu, z, sign);
        return sign < 0 && odd ? -v : v;
    }
    const WideComplex square = (z * z).scaled(-2);
    return ball_pow(z.scaled(-1), nu) * ball_regularized_pfq({}, {}, nu + number(1.0), sign > 0 ? square : -square);
}
// Up to here the cancellation of the terms leaves enough of the 512 bits.
auto series_reaches(const WideComplex& z) -> bool { return z.norm() < WideReal{62500.0}; }

// H^(1) for sign 1 and H^(2) for sign -1.
auto hankel(const WideComplex& nu, const WideComplex& z, int sign) -> WideBall {
    if (z.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    // 10.27.8, with K at w = -+i z.
    const WideComplex w = turned(z, -sign);
    WideBall k = ball_bessel_k(nu, w);
    // The phase of the product is at or below -pi for H^(1) in the third quadrant and on the negative
    // imaginary axis, and above pi for H^(2) in the second quadrant and on the negative axis: 10.34.2.
    const bool left = z.re.negative();
    const bool beyond = sign > 0 ? z.im.negative() && (left || z.re.is_zero()) : left && !z.im.negative();
    if (beyond) {
        const WideBall turn = quarter(nu.scaled(1), sign);
        const WideBall cosine = ball_sin_pi(nu + number(0.5));
        k = turn * turn * k + WideBall{turned(number(2.0), sign)} * ball_pi() * cosine * ball_bessel_i(nu, w);
    }
    return WideBall{turned(number(2.0), -sign)} / ball_pi() * quarter(nu, -sign) * k;
}

template <class F>
auto rounded(F f, Complex nu, Complex z) -> Result<Complex> {
    if (!std::isfinite(nu.real()) || !std::isfinite(nu.imag()) || !std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f(WideComplex{nu}, WideComplex{z}).rounded();
}

struct Part {
    bool imaginary;
    [[nodiscard]] auto operator()(const WideBall& v) const -> Result<double> { return (imaginary ? ball_imag(v) : v).rounded_real(); }
};
auto kelvin(double nu, double x, bool second, Part part) -> Result<double> {
    if (!std::isfinite(nu) || !std::isfinite(x) || x < 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    const WideReal side = WideReal{x} * wide_sqrt(WideReal{0.5});
    const WideComplex order = number(nu);
    if (second) {
        const WideComplex z{side, side};
        return part(quarter(order, -1) * of_rounded(ball_bessel_k(order, z), z));
    }
    const WideComplex z{-side, side};
    return part(of_rounded(ball_bessel_j(order, z), z));
}

}  // namespace

auto ball_bessel_j(const WideComplex& nu, const WideComplex& z) -> WideBall {
    return series_reaches(z) ? power_series(nu, z, -1) : (ball_hankel_1(nu, z) + ball_hankel_2(nu, z)).scaled(-1);
}
auto ball_bessel_y(const WideComplex& nu, const WideComplex& z) -> WideBall {
    return ((ball_hankel_2(nu, z) - ball_hankel_1(nu, z)) * WideBall{turned(number(1.0), 1)}).scaled(-1);
}
auto ball_bessel_i(const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (series_reaches(z)) {
        return power_series(nu, z, 1);
    }
    // 10.27.6, for the half plane in which the phase of the product stays principal.
    const int sign = z.im.negative() ? 1 : -1;
    return quarter(nu, -sign) * ball_bessel_j(nu, turned(z, sign));
}
auto ball_bessel_k(const WideComplex& nu, const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    // 10.39.6.
    const WideComplex twice = z.scaled(1);
    return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500} * ball_pow(twice, nu) * ball_exp(-z) * ball_tricomi_u(nu + number(0.5), nu.scaled(1) + number(1.0), twice);
}
auto ball_hankel_1(const WideComplex& nu, const WideComplex& z) -> WideBall { return hankel(nu, z, 1); }
auto ball_hankel_2(const WideComplex& nu, const WideComplex& z) -> WideBall { return hankel(nu, z, -1); }

auto bessel_j_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_bessel_j, nu, z); }
auto bessel_y_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_bessel_y, nu, z); }
auto bessel_i_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_bessel_i, nu, z); }
auto bessel_k_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_bessel_k, nu, z); }
auto hankel_1_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_hankel_1, nu, z); }
auto hankel_2_of_order(Complex nu, Complex z) -> Result<Complex> { return rounded(ball_hankel_2, nu, z); }

auto spherical_bessel_i2(std::int64_t n, Complex z) -> Result<Complex> {
    if (n < 0) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (n > 100'000) {
        return make_error<Complex>(MathError::not_implemented);
    }
    return rounded(
        [](const WideComplex& order, const WideComplex& x) {
            return WideBall{WideComplex{wide_sqrt(wide_pi().scaled(-1))}, -500} * ball_pow(x, number(-0.5)) * ball_bessel_i(order, x);
        },
        -0.5 - static_cast<double>(n), z);
}

auto kelvin_ber_of_order(double nu, double x) -> Result<double> { return kelvin(nu, x, false, {false}); }
auto kelvin_bei_of_order(double nu, double x) -> Result<double> { return kelvin(nu, x, false, {true}); }
auto kelvin_ker_of_order(double nu, double x) -> Result<double> { return kelvin(nu, x, true, {false}); }
auto kelvin_kei_of_order(double nu, double x) -> Result<double> { return kelvin(nu, x, true, {true}); }

}  // namespace nimblecas
