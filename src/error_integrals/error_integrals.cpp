// Implementation of nimblecas.error_integrals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.error_integrals;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto invalid() -> Result<Complex> { return make_error<Complex>(MathError::domain_error); }
auto unit(int sign) -> WideComplex { return WideComplex{Complex{0.0, static_cast<double>(sign)}}; }

// The error that a rounding of the argument in its last bits gives to a value.
auto of_rounded(const WideBall& v, const WideComplex& argument) -> WideBall {
    return v.failure() ? v : v.widened(v.exponent() + 2 * std::max<std::int64_t>(argument.exponent(), 0) - 480);
}
auto root_pi() -> WideBall { return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500}; }

// exp(w^2) i^n erfc(w): 7.18.10 in the right half plane, where nothing cancels, and 7.18.9 elsewhere.
auto scaled_repeated_erfc(std::int64_t n, const WideComplex& w) -> WideBall {
    const WideComplex half = number(static_cast<double>(n)).scaled(-1);
    const WideComplex square = w * w;
    if (WideReal{} < w.re) {
        return of_rounded(ball_tricomi_u(half + number(0.5), number(0.5), square), square).scaled(-n) / root_pi();
    }
    // The factors Gamma(1/2) and Gamma(3/2) of Olver's M.
    const WideBall even = ball_olver_m(half + number(0.5), number(0.5), square) * ball_reciprocal_gamma(half + number(1.0));
    const WideBall odd = ball_olver_m(half + number(1.0), number(1.5), square) * ball_reciprocal_gamma(half + number(0.5));
    return of_rounded(root_pi() * (even - WideBall{w} * odd), square).scaled(-n);
}

// exp(-+pi i z^2 / 2) times the integral of exp(+-pi i t^2 / 2) from z to infinity (7.5.10): erfc(w) with
// w = sqrt(pi) (1 -+ i) z / 2.
auto scaled_fresnel(const WideComplex& z, int sign) -> WideBall {
    const WideComplex w = z * WideComplex{Complex{0.5, -0.5 * sign}} * WideComplex{wide_sqrt(wide_pi())};
    return WideBall{WideComplex{Complex{0.5, 0.5 * sign}}} * scaled_repeated_erfc(0, w);
}

// U + i V = exp(w^2) erfc(w) sqrt(pi / (4 t)) for w = (1 - i x) / (2 sqrt(t)) (7.19.3).
auto voigt(double x, double t) -> WideBall {
    const WideComplex top{Complex{1.0, -x}};
    if (t == 0.0) {
        return WideBall{1.0} / WideBall{top};
    }
    const WideComplex square = top * top / number(t).scaled(2);
    return of_rounded(ball_tricomi_u(number(0.5), number(0.5), square), square) / WideBall{WideComplex{wide_sqrt(WideReal{t})}, WideReal{t}.exponent() / 2 - 480}.scaled(1);
}

}  // namespace

auto repeated_erfc(std::int64_t n, Complex z) -> Result<Complex> {
    if (n < -1 || !finite(z)) {
        return invalid();
    }
    if (n > 100'000) {
        return make_error<Complex>(MathError::not_implemented);
    }
    const WideComplex w{z};
    return (ball_exp(-(w * w)) * scaled_repeated_erfc(n, w)).rounded();
}

auto fresnel_f(Complex z) -> Result<Complex> {
    if (!finite(z)) {
        return invalid();
    }
    const WideComplex w{z};
    const WideComplex phase = (w * w * WideComplex{WideReal{}, wide_pi()}).scaled(-1);
    return (of_rounded(ball_exp(phase), phase) * scaled_fresnel(w, 1)).rounded();
}
// 7.5.3 and 7.5.4: g + i f = exp(-pi i z^2 / 2) F(z), and g - i f with -i for i.
auto fresnel_auxiliary_f(Complex z) -> Result<Complex> {
    return finite(z) ? ((scaled_fresnel(WideComplex{z}, -1) - scaled_fresnel(WideComplex{z}, 1)) * WideBall{unit(1)}).scaled(-1).rounded() : invalid();
}
auto fresnel_auxiliary_g(Complex z) -> Result<Complex> {
    return finite(z) ? (scaled_fresnel(WideComplex{z}, 1) + scaled_fresnel(WideComplex{z}, -1)).scaled(-1).rounded() : invalid();
}

auto goodwin_staton(Complex z) -> Result<Complex> {
    if (!finite(z) || z == Complex{}) {
        return invalid();
    }
    // 1 / (t + z) = t / (t^2 - z^2) - z / (t^2 - z^2) gives U(1, 1, -z^2) / 2 - z sqrt(pi) U(1/2, 1/2, -z^2) / (2 w)
    // with w = sqrt(-z^2), which is -i z above the real axis and i z below. On the real axis -z^2 is on the
    // cut of U, whose values from above belong to z - i 0 for z > 0 and to z + i 0 for z < 0.
    const WideComplex w{z};
    const WideComplex square = -(w * w);
    const bool above = z.imag() > 0.0 || (z.imag() == 0.0 && z.real() < 0.0);
    const WideBall sum = ball_tricomi_u(number(1.0), number(1.0), square) - WideBall{unit(above ? 1 : -1)} * root_pi() * ball_tricomi_u(number(0.5), number(0.5), square);
    return (z.imag() == 0.0 && z.real() > 0.0 ? ball_real(sum) : sum).scaled(-1).rounded();
}

auto voigt_u(double x, double t) -> Result<double> {
    return std::isfinite(x) && std::isfinite(t) && t >= 0.0 ? voigt(x, t).rounded_real() : make_error<double>(MathError::domain_error);
}
auto voigt_v(double x, double t) -> Result<double> {
    return std::isfinite(x) && std::isfinite(t) && t >= 0.0 ? (voigt(x, t) * WideBall{unit(-1)}).rounded_real() : make_error<double>(MathError::domain_error);
}

}  // namespace nimblecas
