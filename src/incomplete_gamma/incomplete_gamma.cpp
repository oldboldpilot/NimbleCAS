// Implementation of nimblecas.incomplete_gamma.
// @author Olumuyiwa Oluwasanmi

module nimblecas.incomplete_gamma;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto integer(const WideComplex& z) -> bool { return z.im.is_zero() && (z.re - z.re.nearest_integer()).is_zero(); }
// i z for sign 1, -i z for sign -1.
auto turned(const WideComplex& z, int sign) -> WideComplex { return sign > 0 ? WideComplex{-z.im, z.re} : WideComplex{z.im, -z.re}; }
// A value of an argument that is rounded in its last bits.
auto of_rounded(const WideBall& v, const WideComplex& argument) -> WideBall {
    return v.failure() ? v : v.widened(v.exponent() + 2 * std::max<std::int64_t>(argument.exponent(), 0) - 480);
}
// exp(sign i pi a / 2).
auto quarter(const WideComplex& a, int sign) -> WideBall {
    const WideComplex exponent = turned(a, sign) * WideComplex{wide_pi()};
    return of_rounded(ball_exp(exponent.scaled(-1)), exponent);
}

template <class F, class... A>
auto rounded(F f, A... arguments) -> Result<Complex> {
    if (!(... && (std::isfinite(arguments.real()) && std::isfinite(arguments.imag())))) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f(WideComplex{arguments}...).rounded();
}

auto star(const WideComplex& a, const WideComplex& z) -> WideBall {
    // 8.5.1.
    return ball_exp(-z) * ball_olver_m(number(1.0), a + number(1.0), z);
}

// Gamma(a, z exp(-+i pi / 2)) for the phase of the product itself, which passes the cut where the phase of z
// is beyond a right angle on that side.
auto turned_gamma(const WideComplex& a, const WideComplex& z, int sign) -> WideBall {
    const WideBall principal = ball_upper_gamma(a, turned(z, sign));
    // For sign 1 the phase of i z is above pi for z in the second quadrant and on the negative axis; for sign
    // -1 that of -i z is at or below -pi in the third quadrant and on the negative imaginary axis.
    const bool negative = z.re.negative();
    const bool beyond = sign > 0 ? negative && !z.im.negative() : z.im.negative() && (negative || z.re.is_zero());
    if (!beyond) {
        return principal;
    }
    // 8.2.10, with Gamma(a) (1 - exp(+-2 pi i a)) = -+2 pi i exp(+-pi i a) / Gamma(1 - a).
    const WideBall turn = quarter(a.scaled(1), sign);
    return turn * turn * principal - WideBall{turned(number(2.0), sign)} * ball_pi() * turn * ball_reciprocal_gamma(number(1.0) - a);
}

struct Pair {
    WideBall plus;   // C + i S
    WideBall minus;  // C - i S
    [[nodiscard]] auto cosine() const -> WideBall { return (plus + minus).scaled(-1); }
    [[nodiscard]] auto sine() const -> WideBall { return ((minus - plus) * WideBall{WideComplex{Complex{0.0, 1.0}}}).scaled(-1); }
};
// 8.21.1 and 8.21.2: the integrals from z to infinity.
auto tails(const WideComplex& a, const WideComplex& z) -> Pair { return {quarter(a, 1) * turned_gamma(a, z, -1), quarter(a, -1) * turned_gamma(a, z, 1)}; }

// z^a / (a + shift) pFq from the series 8.21.14 and 8.21.15 while |z| allows it, otherwise 8.21.8 and 8.21.9.
auto from_zero(const WideComplex& a, const WideComplex& z, bool sine) -> WideBall {
    const WideComplex shift = a + number(sine ? 1.0 : 0.0);
    if (integer(shift.scaled(-1)) && !(WideReal{} < shift.re)) {
        return WideBall{MathError::domain_error};
    }
    if (z.norm() < WideReal{900.0}) {
        const WideComplex half = shift.scaled(-1);
        const std::vector<WideComplex> above{half};
        const std::vector<WideComplex> below{half + number(1.0), number(sine ? 1.5 : 0.5)};
        return ball_pow(z, shift) / WideBall{shift} * ball_pfq(above, below, -(z * z).scaled(-2));
    }
    // Gamma(a) sin(pi a / 2) or cos: finite at the poles of Gamma where the factor is 0.
    const auto whole = [&](const WideComplex& d) {
        const WideComplex s = a + d;
        return ball_gamma(s) * ball_sin_pi(sine ? s.scaled(-1) : s.scaled(-1) + number(0.5));
    };
    const bool pole = integer(a) && !(WideReal{} < a.re);
    const Pair rest = tails(a, z);
    return (pole ? ball_limit(whole) : whole({})) - (sine ? rest.sine() : rest.cosine());
}

// -ci(0, z), the cosine integral, for Re z >= 0.
auto cosine_integral(const WideComplex& z) -> WideBall { return -tails({}, z).cosine(); }

}  // namespace

auto ball_upper_gamma(const WideComplex& a, const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        return WideReal{} < a.re ? ball_gamma(a) : WideBall{MathError::domain_error};
    }
    // 8.5.3.
    return ball_exp(-z) * ball_tricomi_u(number(1.0) - a, number(1.0) - a, z);
}

auto lower_incomplete_gamma(Complex a, Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& p, const WideComplex& x) { return ball_gamma(p) * ball_pow(x, p) * star(p, x); }, a, z);
}
auto upper_incomplete_gamma(Complex a, Complex z) -> Result<Complex> { return rounded(ball_upper_gamma, a, z); }
auto incomplete_gamma_star(Complex a, Complex z) -> Result<Complex> { return rounded(star, a, z); }
auto incomplete_beta(Complex a, Complex b, Complex x) -> Result<Complex> {
    return rounded(
        [](const WideComplex& p, const WideComplex& q, const WideComplex& z) {
            // 8.17.7.
            return ball_gamma(p) * ball_pow(z, p) * ball_olver_f(p, number(1.0) - q, p + number(1.0), z);
        },
        a, b, x);
}
auto generalized_exponential_integral(Complex p, Complex z) -> Result<Complex> {
    // 8.19.2 after Kummer's transformation of U.
    return rounded([](const WideComplex& q, const WideComplex& x) { return ball_exp(-x) * ball_tricomi_u(number(1.0), number(2.0) - q, x); }, p, z);
}

auto generalized_sine_integral(Complex a, Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& p, const WideComplex& x) { return from_zero(p, x, true); }, a, z);
}
auto generalized_cosine_integral(Complex a, Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& p, const WideComplex& x) { return from_zero(p, x, false); }, a, z);
}
auto sine_integral_tail(Complex a, Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& p, const WideComplex& x) { return tails(p, x).sine(); }, a, z);
}
auto cosine_integral_tail(Complex a, Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& p, const WideComplex& x) { return tails(p, x).cosine(); }, a, z);
}

auto entire_exponential_integral(Complex z) -> Result<Complex> {
    return rounded(
        [](const WideComplex& x) {
            if (x.norm() < WideReal{900.0}) {
                const std::vector<WideComplex> above{number(1.0), number(1.0)};
                const std::vector<WideComplex> below{number(2.0), number(2.0)};
                return WideBall{x} * ball_pfq(above, below, -x);
            }
            // 6.2.4.
            return ball_upper_gamma({}, x) + ball_log(x) + WideBall{WideComplex{wide_euler_gamma()}, -500};
        },
        z);
}
auto entire_cosine_integral(Complex z) -> Result<Complex> {
    return rounded(
        [](const WideComplex& x) {
            const WideComplex square = x * x;
            if (x.norm() < WideReal{900.0}) {
                const std::vector<WideComplex> above{number(1.0), number(1.0)};
                const std::vector<WideComplex> below{number(2.0), number(2.0), number(1.5)};
                return WideBall{square.scaled(-2)} * ball_pfq(above, below, -square.scaled(-2));
            }
            // 6.2.13, for the one of z and -z in the right half plane.
            const WideComplex right = x.re.negative() ? -x : x;
            return ball_log(right) + WideBall{WideComplex{wide_euler_gamma()}, -500} - cosine_integral(right);
        },
        z);
}
auto shifted_sine_integral(Complex z) -> Result<Complex> {
    return rounded(
        [](const WideComplex& x) {
            // si(z) = -si(0, z), and si(z) + si(-z) = -pi.
            if (x.is_zero()) {
                return -ball_pi().scaled(-1);
            }
            return x.re.negative() ? tails({}, -x).sine() - ball_pi() : -tails({}, x).sine();
        },
        z);
}

namespace {

// g +- i f = exp(-+iz) E_1(-+iz), by 6.7.13.
auto auxiliary(const WideComplex& z) -> Pair { return {ball_exp(turned(z, -1)) * turned_gamma({}, z, -1), ball_exp(turned(z, 1)) * turned_gamma({}, z, 1)}; }

}  // namespace

auto sine_integral_f(Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& x) { return auxiliary(x).sine(); }, z);
}
auto sine_integral_g(Complex z) -> Result<Complex> {
    return rounded([](const WideComplex& x) { return auxiliary(x).cosine(); }, z);
}

}  // namespace nimblecas
