// Implementation of nimblecas.legendre_general.
// @author Olumuyiwa Oluwasanmi

module nimblecas.legendre_general;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto root_pi() -> WideBall { return WideBall{WideComplex{wide_sqrt(wide_pi())}, -500}; }
auto invalid() -> Result<Complex> { return make_error<Complex>(MathError::domain_error); }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto negative_integer(const WideComplex& z) -> bool { return z.im.is_zero() && z.re.negative() && (z.re - z.re.nearest_integer()).is_zero(); }

// 14.3.1 for sign 1 and -1 < z < 1, and 14.3.6 for sign -1.
auto first_kind(const WideComplex& nu, const WideComplex& mu, const WideComplex& z, int sign) -> WideBall {
    const WideComplex one = number(1.0);
    const WideComplex half = mu.scaled(-1);
    const WideBall power = ball_pow(z + one, half) * ball_pow(sign > 0 ? one - z : z - one, -half);
    return power * ball_olver_f(nu + one, -nu, one - mu, (one - z).scaled(-1));
}

// 14.3.12 with 14.3.13 and 14.3.14.
auto ferrers_second(const WideComplex& nu, const WideComplex& mu, const WideComplex& x) -> WideBall {
    if (negative_integer(nu + mu)) {
        return WideBall{MathError::domain_error};
    }
    const WideComplex half = number(0.5);
    const WideComplex sum = (nu + mu).scaled(-1);
    const WideComplex difference = (nu - mu).scaled(-1);
    const WideComplex square = x * x;
    const WideBall w1 = ball_sin_pi(sum) * ball_gamma(sum + half) * ball_reciprocal_gamma(difference + number(1.0)) * ball_olver_f(-sum, difference + half, half, square);
    const WideBall w2 = ball_sin_pi(sum + half) * ball_gamma(sum + number(1.0)) * ball_reciprocal_gamma(difference + half) * WideBall{x} *
                        ball_olver_f(half - sum, difference + number(1.0), number(1.5), square);
    return (ball_pi() * ball_pow(number(2.0), mu) * ball_pow(number(1.0) - square, -mu.scaled(-1)) * (w2 - w1)).scaled(-1);
}

// 14.3.7 and 14.3.10.
auto second_kind(const WideComplex& nu, const WideComplex& mu, const WideComplex& z) -> WideBall {
    const WideComplex one = number(1.0);
    const WideComplex half = mu.scaled(-1);
    const WideComplex sum = (nu + mu).scaled(-1);
    const WideComplex inverse = one / (z * z);
    // The argument 1 / z^2 is rounded; near 1 the function is as sensitive as its logarithm or power.
    WideBall f = ball_olver_f(sum + one, sum + number(0.5), nu + number(1.5), inverse);
    f = f.failure() ? f : f.widened(f.exponent() - 380);
    return root_pi() * ball_pow(number(2.0), -(nu + one)) * ball_pow(z - one, half) * ball_pow(z + one, half) * ball_pow(z, -(nu + mu + one)) * f;
}

template <class F>
auto off_cut(F f, Complex nu, Complex mu, Complex z) -> Result<Complex> {
    if (!finite(nu) || !finite(mu) || !finite(z) || (z.imag() == 0.0 && z.real() <= 1.0)) {
        return invalid();
    }
    return f(WideComplex{nu}, WideComplex{mu}, WideComplex{z}).rounded();
}
template <class F>
auto between(F f, Complex nu, Complex mu, double x) -> Result<Complex> {
    return finite(nu) && finite(mu) && std::abs(x) < 1.0 ? f(WideComplex{nu}, WideComplex{mu}, number(x)).rounded() : invalid();
}
auto conical_degree(double tau) -> WideComplex { return WideComplex{Complex{-0.5, tau}}; }

}  // namespace

auto ferrers_p(Complex nu, Complex mu, double x) -> Result<Complex> {
    return between([](const WideComplex& n, const WideComplex& m, const WideComplex& y) { return first_kind(n, m, y, 1); }, nu, mu, x);
}
auto ferrers_q(Complex nu, Complex mu, double x) -> Result<Complex> { return between(ferrers_second, nu, mu, x); }
auto legendre_p_general(Complex nu, Complex mu, Complex z) -> Result<Complex> {
    return off_cut([](const WideComplex& n, const WideComplex& m, const WideComplex& y) { return first_kind(n, m, y, -1); }, nu, mu, z);
}
auto legendre_q_olver(Complex nu, Complex mu, Complex z) -> Result<Complex> { return off_cut(second_kind, nu, mu, z); }
auto legendre_q_general(Complex nu, Complex mu, Complex z) -> Result<Complex> {
    return off_cut(
        [](const WideComplex& n, const WideComplex& m, const WideComplex& y) {
            const WideComplex angle{-(m.im * wide_pi()), m.re * wide_pi()};
            const WideBall phase = ball_exp(angle);
            return (phase.failure() ? phase : phase.widened(phase.exponent() - 460)) * ball_gamma(n + m + number(1.0)) * second_kind(n, m, y);
        },
        nu, mu, z);
}

auto conical_p(double mu, double tau, double x) -> Result<double> {
    if (!std::isfinite(mu) || !std::isfinite(tau) || !std::isfinite(x) || x <= -1.0) {
        return make_error<double>(MathError::domain_error);
    }
    if (x == 1.0) {
        return mu == 0.0 ? Result<double>{1.0} : mu > 0.0 || mu == std::round(mu) ? Result<double>{0.0} : make_error<double>(MathError::domain_error);
    }
    return first_kind(conical_degree(tau), number(-mu), number(x), x < 1.0 ? 1 : -1).rounded_real();
}
auto conical_q(double mu, double tau, double x) -> Result<double> {
    if (!std::isfinite(mu) || !std::isfinite(tau) || !(std::abs(x) < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const WideComplex degree = conical_degree(tau);
    const WideComplex order = number(-mu);
    const WideBall phase = ball_sin_pi(number(mu) + number(0.5)) + WideBall{WideComplex{Complex{0.0, 1.0}}} * ball_sin_pi(number(mu));
    const WideBall second = phase * ferrers_second(degree, order, number(x));
    return (ball_real(second) - (ball_pi() * ball_sin_pi(number(mu)) * first_kind(degree, order, number(x), 1)).scaled(-1)).rounded_real();
}

}  // namespace nimblecas
