// NimbleCAS Green functions of one quantum particle.
// @author Olumuyiwa Oluwasanmi

module nimblecas.particle_kernels;

import std;
import nimblecas.core;
import nimblecas.bessel_complex_order;
import nimblecas.hypergeometric_functions;
import nimblecas.railway;
import nimblecas.widefloat;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double c) { return std::isfinite(c); });
}

// 1 - exp(-s) for Re s >= 0, each part with a small relative error.
auto one_minus_exp(Z s) -> Z {
    const double size = std::exp(-s.real());
    const double half = std::sin(s.imag() / 2.0);
    return {-std::expm1(-s.real()) + 2.0 * size * half * half, 2.0 * size * half * std::cos(s.imag() / 2.0)};
}

auto wide(double v) -> WideComplex { return WideComplex{WideReal{v}}; }
auto wide(Z v) -> WideComplex { return WideComplex{WideReal{v.real()}, WideReal{v.imag()}}; }
auto wide_length(std::span<const double> v) -> WideReal {
    return wide_sqrt(std::ranges::fold_left(v, WideReal{0.0}, [](const WideReal& sum, double c) { return sum + WideReal{c} * WideReal{c}; }));
}

// kappa = sqrt(-2 m E) with Re kappa >= 0, which is -i k for E = k^2 / (2 m) + i 0, and lambda = charge m / kappa.
struct Energy {
    WideComplex kappa;
    WideComplex lambda;
};
auto energy_of(double charge, double mass, Z energy) -> Energy {
    WideComplex kappa = wide_sqrt(-(wide(2.0) * wide(mass) * wide(energy)));
    if (energy.imag() == 0.0 && energy.real() > 0.0 && kappa.im > WideReal{0.0}) {
        kappa = kappa.conj();
    }
    return {.kappa = kappa, .lambda = wide(charge) * wide(mass) / kappa};
}
// Gamma(n - lambda), and domain_error where only the rounding of the square root keeps it from a pole.
auto gamma_of(int n, const WideComplex& lambda) -> WideBall {
    const WideComplex a = wide(static_cast<double>(n)) - lambda;
    const double whole = std::round(a.re.to_double());
    if (whole <= 0.0 && std::abs(whole) < 1e15 && (a - wide(whole)).exponent() < -440) {
        return WideBall{MathError::domain_error};
    }
    return ball_gamma(a);
}

}  // namespace

auto mehler_kernel(double mass, double frequency, Z tau, std::span<const double> x, std::span<const double> y) -> Result<Z> {
    const Z s = frequency * tau;
    const Z q = one_minus_exp(2.0 * s);
    return require(mass > 0.0 && std::isfinite(mass) && frequency >= 0.0 && std::isfinite(frequency) && is_finite(tau) && tau.real() >= 0.0 && tau != 0.0 && is_finite(s))
        .and_then([&] { return require(!x.empty() && x.size() <= 100 && x.size() == y.size() && all_finite(x) && all_finite(y)); })
        .and_then([&] { return require(frequency == 0.0 || q != 0.0); })
        .and_then([&]() -> Result<Z> {
            const double n = static_cast<double>(x.size());
            const auto square = [&](double sign) {
                return std::transform_reduce(x.begin(), x.end(), y.begin(), 0.0, std::plus{}, [&](double a, double b) { return (a + sign * b) * (a + sign * b); });
            };
            const double both = std::transform_reduce(x.begin(), x.end(), y.begin(), 0.0, std::plus{}, [](double a, double b) { return a * a + b * b; });
            // The logarithm is continuous from tau = 0, since Re q >= 0: the square root does not jump in time.
            const Z log = [&] {
                if (frequency == 0.0) {
                    return n / 2.0 * (std::log(mass / (2.0 * kPi)) - std::log(tau)) - mass / 2.0 * square(-1.0) / tau;
                }
                const Z inverse_sinh = 2.0 * std::exp(-s) / q;
                const Z half = one_minus_exp(s);
                const Z tanh = half / (2.0 - half);
                // Near every other caustic it is x + y that is small.
                const Z action = std::cos(s.imag()) >= 0.0 ? square(-1.0) * inverse_sinh + both * tanh : both / tanh - square(1.0) * inverse_sinh;
                return n / 2.0 * (std::log(mass * frequency / kPi) - std::log(q) - s) - mass * frequency / 2.0 * action;
            }();
            const Z value = std::exp(log);
            return require(is_finite(value), MathError::overflow).transform([&] { return value; });
        });
}

auto coulomb_green(double charge, double mass, Z energy, const std::array<double, 3>& x, const std::array<double, 3>& y) -> Result<Z> {
    return require(std::isfinite(charge) && std::isfinite(mass) && mass > 0.0 && is_finite(energy) && all_finite(x) && all_finite(y) && x != y).and_then([&] {
        const WideReal between = wide_sqrt(std::transform_reduce(x.begin(), x.end(), y.begin(), WideReal{0.0}, std::plus{}, [](double a, double b) {
            const WideReal d = WideReal{a} - WideReal{b};
            return d * d;
        }));
        const WideReal sum = wide_length(x) + wide_length(y);
        const WideComplex far{sum + between};
        // With the center between the two points it is 0 but for rounding, which must not make it negative.
        const WideReal rest = sum - between;
        const WideComplex near{rest > WideReal{0.0} ? rest : WideReal{0.0}};
        const WideBall front = -(WideBall{wide(mass)} / (WideBall{wide(2.0)} * ball_pi() * WideBall{WideComplex{between}}));
        if (energy == 0.0 && charge == 0.0) {
            return front.rounded();
        }
        if (energy == 0.0) {
            // w'' + (m charge / u) w = 0 in both variables: sqrt(u) times functions of Bessel of c sqrt(u).
            const WideReal c = WideReal{2.0} * wide_sqrt(WideReal{mass} * WideReal{std::abs(charge)});
            const WideComplex root_far{wide_sqrt(far.re)};
            const WideComplex root_near{wide_sqrt(near.re)};
            const WideComplex a = WideComplex{c} * root_far;
            const WideComplex b = WideComplex{c} * root_near;
            const WideComplex one = wide(1.0);
            const WideComplex zero = wide(0.0);
            const WideBall half{WideComplex{c} / wide(2.0)};
            if (charge > 0.0) {
                const WideBall waves = WideBall{root_far} * ball_hankel_1(one, a) * ball_bessel_j(zero, b) - ball_hankel_1(zero, a) * WideBall{root_near} * ball_bessel_j(one, b);
                return (front * ball_pi() * WideBall{wide(Z{0.0, 1.0})} * half * waves).rounded();
            }
            const WideBall waves = WideBall{root_far} * ball_bessel_k(one, a) * ball_bessel_i(zero, b) + ball_bessel_k(zero, a) * WideBall{root_near} * ball_bessel_i(one, b);
            return (front * WideBall{wide(2.0)} * half * waves).rounded();
        }
        const Energy e = energy_of(charge, mass, energy);
        const WideComplex a = wide(1.0) - e.lambda;
        const WideComplex next = a + wide(1.0);
        const WideComplex u = e.kappa * far;
        const WideComplex v = e.kappa * near;
        const auto slope_factor = [&](const WideComplex& z) { return WideBall{wide(1.0) - z / wide(2.0)}; };
        const WideBall m = ball_olver_m(a, wide(2.0), v);
        const WideBall w = ball_tricomi_u(a, wide(2.0), u);
        // Whittaker's M and W with the second index 1/2 and their derivatives, without the exponentials.
        const WideBall m_slope = slope_factor(v) * m + WideBall{v * a} * ball_olver_m(next, wide(3.0), v);
        const WideBall w_slope = slope_factor(u) * w - WideBall{u * a} * ball_tricomi_u(next, wide(3.0), u);
        return (front * gamma_of(1, e.lambda) * ball_exp(-(u + v) / wide(2.0)) * (WideBall{u} * w * m_slope - w_slope * WideBall{v} * m)).rounded();
    });
}

auto coulomb_radial_green(double charge, double mass, int l, Z energy, double r, double s) -> Result<Z> {
    return require(std::isfinite(charge) && std::isfinite(mass) && mass > 0.0 && l >= 0 && l <= 1000 && is_finite(energy) && r > 0.0 && std::isfinite(r) && s > 0.0 && std::isfinite(s)).and_then([&] {
        const WideReal low{std::min(r, s)};
        const WideReal high{std::max(r, s)};
        const double order = l;
        if (energy == 0.0 && charge == 0.0) {
            return (-(WideBall{wide(2.0) * wide(mass) / wide(2.0 * order + 1.0)} * ball_pow(WideComplex{low / high}, wide(order)) * WideBall{WideComplex{low}})).rounded();
        }
        if (energy == 0.0) {
            const WideReal c = wide_sqrt(WideReal{8.0} * WideReal{mass} * WideReal{std::abs(charge)});
            const WideComplex index = wide(2.0 * order + 1.0);
            const WideComplex a{c * wide_sqrt(low)};
            const WideComplex b{c * wide_sqrt(high)};
            const WideBall front{wide(mass) * WideComplex{wide_sqrt(low * high)}};
            return (charge > 0.0 ? front * ball_pi() * WideBall{wide(Z{0.0, -2.0})} * ball_bessel_j(index, a) * ball_hankel_1(index, b) : front * WideBall{wide(-4.0)} * ball_bessel_i(index, a) * ball_bessel_k(index, b)).rounded();
        }
        const Energy e = energy_of(charge, mass, energy);
        const WideComplex a = wide(order + 1.0) - e.lambda;
        const WideComplex b = wide(2.0 * order + 2.0);
        const WideComplex u = wide(2.0) * e.kappa * WideComplex{low};
        const WideComplex v = wide(2.0) * e.kappa * WideComplex{high};
        const WideBall powers = ball_pow(u, wide(order + 1.0)) * ball_pow(v, wide(order + 1.0));
        return (-(WideBall{wide(mass) / e.kappa} * gamma_of(l + 1, e.lambda) * ball_exp(-(u + v) / wide(2.0)) * powers * ball_olver_m(a, b, u) * ball_tricomi_u(a, b, v))).rounded();
    });
}

}  // namespace nimblecas::green
