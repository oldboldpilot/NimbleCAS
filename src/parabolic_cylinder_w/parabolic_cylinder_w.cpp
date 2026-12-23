// Implementation of nimblecas.parabolic_cylinder_w.
// @author Olumuyiwa Oluwasanmi

module nimblecas.parabolic_cylinder_w;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto root_pi() -> WideBall { return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500}; }
auto ready(double a, double x) -> bool { return std::isfinite(a) && std::isfinite(x); }

// The square root of a positive number with an error.
auto root(const WideBall& v) -> WideBall {
    if (v.failure()) {
        return v;
    }
    const WideComplex r{wide_sqrt(v.value().re)};
    return WideBall{r, std::max(v.error() - r.exponent() + 1, r.exponent() - 500)};
}

// The even and the odd solution of w'' = (x^2 / 4 + b) w and their derivatives, from
// `half` = x^2 / 2 (12.7.12, 12.7.13); with b = -i a and half = i x^2 / 2 the solutions of 12.14.
struct Pair {
    WideBall even;
    WideBall odd;
};
auto solutions(const WideComplex& b, const WideComplex& half, const WideBall& x) -> Pair {
    const WideComplex p = b.scaled(-1) + number(0.25);
    const WideBall decay = ball_exp(-half.scaled(-1));
    // The factors Gamma(1/2) and Gamma(3/2) of Olver's M.
    return {decay * root_pi() * ball_olver_m(p, number(0.5), half), x * decay * root_pi().scaled(-1) * ball_olver_m(p + number(0.5), number(1.5), half)};
}
// The derivatives in x for half = i x^2 / 2.
auto slopes(const WideComplex& b, const WideComplex& half, const WideBall& x) -> Pair {
    const WideComplex p = b.scaled(-1) + number(0.25);
    const WideBall decay = ball_exp(-half.scaled(-1));
    const auto m = [&](const WideComplex& q, double c, double factorial) { return ball_olver_m(q, number(c), half) * root_pi().scaled(-1) * WideBall{factorial}; };
    const WideBall even = WideBall{WideComplex{std::complex<double>{0.0, 1.0}}} * x * decay * (WideBall{p.scaled(1)} * m(p + number(1.0), 1.5, 1.0) - m(p, 0.5, 2.0).scaled(-1));
    const WideBall inner = WideBall{(p + number(0.5)).scaled(1)} * WideBall{half} * m(p + number(1.5), 2.5, 1.0) - WideBall{half} * m(p + number(0.5), 1.5, 1.0);
    return {even, decay * (m(p + number(0.5), 1.5, 1.0) + inner)};
}

auto w_function(double a, double x, bool derivative) -> WideBall {
    const WideComplex order{WideReal{}, WideReal{-a}};
    const WideComplex half{WideReal{}, (WideReal{x} * WideReal{x}).scaled(-1)};
    const auto modulus = [&](double q) { return ball_reciprocal_gamma(WideComplex{WideReal{q}, WideReal{a}.scaled(-1)}); };
    // |Gamma(1/4 + ia/2) / Gamma(3/4 + ia/2)| from |z|^2 = z conj(z).
    const WideBall quotient = modulus(0.75) / modulus(0.25);
    if (quotient.failure()) {
        return quotient;
    }
    const WideBall square{WideComplex{quotient.value().norm()}, quotient.exponent() + quotient.error() + 3};
    const WideBall size = root(root(square));  // |..|^(1/2)
    const WideBall value = size * ball_pow(number(2.0), number(-0.75));
    const WideBall slope = -(WideBall{1.0} / size * ball_pow(number(2.0), number(-0.25)));
    // e^(-i x^2 / 4) M(1/4 - i a / 2, 1/2, i x^2 / 2) is real, and so are the others.
    const Pair s = derivative ? slopes(order, half, WideBall{number(x)}) : solutions(order, half, WideBall{number(x)});
    return value * ball_real(s.even) + slope * ball_real(s.odd);
}

}  // namespace

auto parabolic_cylinder_w(double a, double x) -> Result<double> { return ready(a, x) ? w_function(a, x, false).rounded_real() : make_error<double>(MathError::domain_error); }
auto parabolic_cylinder_w_prime(double a, double x) -> Result<double> {
    return ready(a, x) ? w_function(a, x, true).rounded_real() : make_error<double>(MathError::domain_error);
}
auto parabolic_cylinder_u_bar(double a, double x) -> Result<double> {
    if (!ready(a, x) || (a > 0.0 && a - 0.5 == std::round(a - 0.5))) {
        return make_error<double>(MathError::domain_error);
    }
    // V(a, 0) and V'(a, 0) (12.2.8, 12.2.9) with the even and the odd solution.
    const WideComplex p = number(a).scaled(-1);
    const auto start = [&](double quarters, double power) {
        const WideComplex q = number(quarters) - p;
        return ball_pow(number(2.0), p + number(power)) * ball_sin_pi(q) * ball_reciprocal_gamma(q);
    };
    const Pair s = solutions(number(a), WideComplex{(WideReal{x} * WideReal{x}).scaled(-1)}, WideBall{number(x)});
    return (ball_gamma(number(0.5) - number(a)) * (start(0.75, 0.25) * s.even + start(0.25, 0.75) * s.odd)).rounded_real();
}

}  // namespace nimblecas
