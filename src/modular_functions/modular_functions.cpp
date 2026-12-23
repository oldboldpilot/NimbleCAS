// Implementation of nimblecas.modular_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.modular_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.theta_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto checked(Complex tau) -> Result<WideComplex> {
    if (!std::isfinite(tau.real()) || !std::isfinite(tau.imag()) || !(tau.imag() > 0.0)) {
        return make_error<WideComplex>(MathError::domain_error);
    }
    if (std::abs(tau) > 1e15 || tau.imag() < 1e-15) {
        return make_error<WideComplex>(MathError::not_implemented);
    }
    return WideComplex{tau};
}

auto fourth_power(int j, const WideComplex& tau) -> WideComplex { return wide_power(wide_theta(j, {}, tau, 0).front(), 4); }

// tau moved to |Re| <= 1/2, |tau| >= 1, and f in eta(tau) = f eta(moved).
struct Moved {
    WideComplex tau;
    WideComplex factor;
};
auto moved(WideComplex tau) -> Moved {
    WideComplex factor{1.0};
    for (int i = 0; i < 400; ++i) {
        const WideReal n = tau.re.nearest_integer();
        tau.re -= n;
        const WideSinCos turn = wide_sincos_pi(n / WideReal{12.0});
        factor *= WideComplex{turn.cos, turn.sin};
        if (!(tau.norm() < WideReal{1.0})) {
            break;
        }
        // 23.18.5: eta(-1 / tau) = (-i tau)^(1/2) eta(tau).
        factor /= wide_sqrt(WideComplex{WideReal{}, WideReal{-1.0}} * tau);
        tau = WideComplex{-1.0} / tau;
    }
    return {tau, factor};
}

}  // namespace

auto modular_lambda(Complex tau) -> Result<Complex> {
    return checked(tau).and_then([](const WideComplex& t) { return rounded_or_overflow(fourth_power(2, t) / fourth_power(3, t)); });
}

auto klein_invariant(Complex tau) -> Result<Complex> {
    return checked(tau).and_then([](const WideComplex& t) {
        // 23.15.7 with the fourth powers a : b = lambda : 1, at the moved point, since J is invariant.
        const WideComplex at = moved(t).tau;
        const WideComplex a = fourth_power(2, at);
        const WideComplex b = fourth_power(3, at);
        const WideComplex top = b * b - a * b + a * a;
        const WideComplex bottom = a * b * (b - a);
        return rounded_or_overflow(top * top * top * WideComplex{WideReal::ratio(4, 27)} / (bottom * bottom));
    });
}

auto dedekind_eta(Complex tau) -> Result<Complex> {
    return checked(tau).and_then([](const WideComplex& t) {
        const Moved m = moved(t);
        const WideComplex turn{WideReal{}, wide_pi()};
        // Euler: sum of (-1)^n q^(n (3n - 1) / 2) over all n, q = exp(2 i pi tau), |q| < 0.0044.
        const WideComplex q = wide_exp(turn * m.tau.scaled(1));
        WideComplex sum{1.0};
        for (std::int64_t n = 1; n < 12; ++n) {
            const WideComplex pair = wide_power(q, n * (3 * n - 1) / 2) + wide_power(q, n * (3 * n + 1) / 2);
            sum += n % 2 == 0 ? pair : -pair;
        }
        return rounded_or_overflow(m.factor * wide_exp(turn * m.tau * WideComplex{WideReal::ratio(1, 12)}) * sum);
    });
}

}  // namespace nimblecas
