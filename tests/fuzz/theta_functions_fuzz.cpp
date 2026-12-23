// Fuzz tests for nimblecas.theta_functions (Code Policy Rule 76).
// The laws are the infinite products, the quasi-periods, the addition theorems and Taylor's theorem; the
// implementation uses the sums and the modular transformations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.theta_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr double kPi = std::numbers::pi;
const Complex kI{0.0, 1.0};

auto close(Complex a, Complex b, double tolerance, double floor = 0.0) -> bool {
    return std::abs(a - b) <= tolerance * std::max({std::abs(a), std::abs(b), floor});
}
auto theta(int j, Complex z, Complex tau, int derivative = 0) -> Complex {
    return complex_theta(j, z, tau, derivative).value_or(Complex{std::nan("")});
}

// 20.5.1 - 20.5.4.
auto products(int j, Complex z, Complex tau) -> fuzz::Verdict {
    const Complex q = std::exp(kI * kPi * tau);
    Complex value = j == 1 ? 2.0 * std::exp(kI * kPi * tau / 4.0) * std::sin(z) : j == 2 ? 2.0 * std::exp(kI * kPi * tau / 4.0) * std::cos(z) : 1.0;
    const double sign = j == 1 || j == 4 ? -1.0 : 1.0;
    const Complex twice = 2.0 * std::cos(2.0 * z);
    Complex power = q;  // q^(2n - 1)
    for (int n = 1; n < 400; ++n) {
        const Complex even = power * q;
        const Complex p = j <= 2 ? even : power;
        value *= (1.0 - even) * (1.0 + p * (sign * twice + p));
        power = even * q;
    }
    // A factor near 0 loses digits.
    const double size = std::exp(2.0 * std::abs(z.imag())) * (1.0 + std::abs(value));
    return close(theta(j, z, tau), value, 1e-12, size) ? fuzz::pass() : fuzz::Verdict{"the infinite product"};
}
auto periods(int j, Complex z, Complex tau, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto shift = static_cast<double>(m);
    const Complex moved = z + static_cast<double>(n) * kPi + shift * kPi * tau;
    const double sign = ((j == 1 || j == 4) && m % 2 != 0) != (j <= 2 && n % 2 != 0) ? -1.0 : 1.0;
    // 20.2.6 - 20.2.9.
    const Complex exponent = -kI * (shift * shift * kPi * tau + 2.0 * shift * z);
    const Complex want = sign * std::exp(exponent) * theta(j, z, tau);
    // The change of theta_j for an error of moved.
    const double slope = std::abs(theta(j, moved, tau, 1)) * (std::abs(moved) + 1.0);
    if (!close(theta(j, moved, tau), want, 1e-14, slope + std::abs(want) * (1.0 + std::abs(exponent)))) {
        return "a quasi-period";
    }
    // tau + 1: 20.7.26 - 20.7.29, and tau + 8 is a period.
    const Complex eighth = j <= 2 ? std::polar(1.0, kPi / 4.0) : 1.0;
    return close(theta(j, z, tau + 1.0), eighth * theta(j == 3 ? 4 : j == 4 ? 3 : j, z, tau), 1e-13, 1.0 + slope) ? fuzz::pass()
                                                                                                                  : fuzz::Verdict{"tau + 1"};
}
auto identities(Complex z, Complex w, Complex tau) -> fuzz::Verdict {
    const auto at = [&](Complex v) { return std::array{Complex{}, theta(1, v, tau), theta(2, v, tau), theta(3, v, tau), theta(4, v, tau)}; };
    const auto o = at(0.0);
    const auto a = at(z);
    const auto b = at(w);
    const auto sum = at(z + w);
    const auto difference = at(z - w);
    const auto square = [](Complex v) { return v * v; };
    double size = 0.0;
    for (int i = 1; i < 5; ++i) {
        for (int k = 1; k < 5; ++k) {
            size = std::max(size, std::abs(square(a[i]) * square(b[k])));
        }
    }
    size *= 20.0 * (1.0 + std::abs(z) + std::abs(w));
    // 20.7.8 - 20.7.10: theta_4^2 theta_j(z + w) theta_j(z - w).
    if (!close(square(o[4]) * sum[1] * difference[1], square(a[3]) * square(b[2]) - square(a[2]) * square(b[3]), 1e-13, size) ||
        !close(square(o[4]) * sum[4] * difference[4], square(a[4]) * square(b[4]) - square(a[1]) * square(b[1]), 1e-13, size)) {
        return "an addition theorem";
    }
    // 20.7.5, 20.4.6 and the duplication 20.7.10.
    if (!close(square(square(o[3])), square(square(o[2])) + square(square(o[4])), 1e-13, 10.0 * std::norm(square(o[2]))) ||
        !close(theta(1, 0.0, tau, 1), o[2] * o[3] * o[4], 1e-13, 0.0)) {
        return "the values at 0";
    }
    const Complex left = theta(1, 2.0 * z, tau) * o[2] * o[3] * o[4];
    const Complex right = 2.0 * a[1] * a[2] * a[3] * a[4];
    return close(left, right, 1e-12, (1.0 + std::abs(z)) * std::exp(std::abs(z.imag()))) ? fuzz::pass() : fuzz::Verdict{"the duplication"};
}
// Taylor's theorem ties the derivatives to the function; the heat equation 20.13.1 ties them to tau.
auto derivatives(int j, Complex z, Complex tau, Complex step) -> fuzz::Verdict {
    const Complex h = step * 0.02;
    Complex sum;
    Complex power = 1.0;
    double size = 0.0;
    std::vector<double> sizes;
    for (int k = 0; k <= 12; ++k) {
        const Complex term = theta(j, z, tau, k) * power;
        sum += term;
        sizes.push_back(std::abs(term));
        size += sizes.back();
        power *= h / (k + 1.0);
    }
    // The terms from 13 on: the terms fall faster than the powers of the ratio that the last ones have on average.
    double ratio = 0.0;
    for (const auto& [k, term] : std::views::zip(std::views::iota(0, 13), sizes) | std::views::drop(9)) {
        ratio = std::max(ratio, std::pow(term / size, 1.0 / k));
    }
    if (ratio > 0.5) {
        return fuzz::skip();
    }
    if (!close(theta(j, z + h, tau), sum, 1e-13 + 2.0 * std::pow(ratio, 13), size)) {
        return "Taylor's theorem";
    }
    // d/dtau = (-i pi / 4) d^2/dz^2 turned: 4 dtheta/dtau = -i pi ... as theta(tau + e) to second order.
    const double e = 1e-4 * tau.imag();
    const Complex rate = (theta(j, z, tau + e) - theta(j, z, tau - e)) / (2.0 * e);
    const Complex want = -kI * kPi / 4.0 * theta(j, z, tau, 2);
    const double third = std::pow(kPi / 4.0, 3) * std::abs(theta(j, z, tau, 6)) * e * e + std::abs(theta(j, z, tau)) * 1e-11 / e;
    return std::abs(rate - want) <= third + 1e-6 * (1.0 + std::abs(want)) ? fuzz::pass() : fuzz::Verdict{"the heat equation"};
}
auto nome(int j, Complex z, Complex q, int derivative) -> fuzz::Verdict {
    const auto v = complex_theta_nome(j, z, q, derivative);
    if (q == Complex{} || std::abs(q) >= 1.0) {
        return v.has_value() == (std::abs(q) < 1.0) ? fuzz::pass() : fuzz::Verdict{"the domain of q"};
    }
    // The cut belongs to the upper half plane, for -0.0 too.
    const Complex tau = std::log(Complex{q.real(), q.imag() + 0.0}) / (kI * kPi);
    const double slope = 1e-15 * (1.0 + std::abs(tau)) * (std::abs(theta(j, z, tau, derivative + 2)) + 1.0) + 1e-15 * std::abs(theta(j, z, tau, derivative));
    return v && std::abs(*v - theta(j, z, tau, derivative)) <= 10.0 * slope ? fuzz::pass() : fuzz::Verdict{"the nome"};
}
// 22.6.1: sn^2 + cn^2 = 1, dn^2 + m sn^2 = 1 and dn^2 - m cn^2 = 1 - m for the quotients.
auto neville(Complex z, Complex tau) -> fuzz::Verdict {
    const auto f = [&](NevilleKind k) { return neville_theta(k, z, tau).value_or(Complex{std::nan("")}); };
    const Complex s = f(NevilleKind::s);
    const Complex c = f(NevilleKind::c);
    const Complex d = f(NevilleKind::d);
    const Complex n = f(NevilleKind::n);
    const Complex m = std::pow(theta(2, 0.0, tau) / theta(3, 0.0, tau), 4);
    const double size = std::norm(s) * (1.0 + std::abs(m)) + std::norm(c) + std::norm(d) + std::norm(n);
    if (!std::isfinite(size)) {
        return neville_theta(NevilleKind::n, z, tau) == std::unexpected(MathError::overflow) || size > 1e300 ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    return close(s * s + c * c, n * n, 1e-13, size) && close(d * d + m * s * s, n * n, 1e-13, size) ? fuzz::pass() : fuzz::Verdict{"a quadratic relation"};
}
auto wide(int j, Complex z, Complex tau, int order) -> fuzz::Verdict {
    const auto jet = wide_theta(j, z, tau, order);
    double factorial = 1.0;
    for (const auto& [k, c] : std::views::enumerate(jet)) {
        factorial *= k == 0 ? 1.0 : static_cast<double>(k);
        if (!close(rounded_or_overflow(c).value_or(Complex{std::nan("")}) * factorial, theta(j, z, tau, static_cast<int>(k)), 1e-15)) {
            return "wide_theta";
        }
    }
    return jet.size() == static_cast<std::size_t>(order) + 1 ? fuzz::pass() : fuzz::Verdict{"the number of coefficients"};
}

}  // namespace

auto main() -> int {
    const auto index = fuzz::mapped(fuzz::integers(1, 4), [](std::int64_t v) { return static_cast<int>(v); });
    const auto z = fuzz::complex_of(fuzz::reals(-4.0, 4.0), fuzz::reals(-1.0, 1.0));
    const auto tau = fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::mapped(fuzz::reals(-1.7, 1.0), [](double v) { return std::exp(v); }));
    const auto order = fuzz::mapped(fuzz::integers(0, 10), [](std::int64_t v) { return static_cast<int>(v); });
    const auto shift = fuzz::integers(-3, 3);
    const auto disk = fuzz::complex_of(fuzz::reals(-0.7, 0.7), fuzz::reals(-0.7, 0.7));
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    return fuzz::Suite("fuzz: nimblecas.theta_functions", 300)
        .function("complex_theta", products, index, z, tau)
        .function("complex_theta", periods, index, z, tau, shift, shift)
        .function("complex_theta", identities, z, z, tau)
        .function("complex_theta", derivatives, index, z, tau, z)
        .function("complex_theta", complex_theta, fuzz::mixed(index, fuzz::Arbitrary<int>::make(), 0.1), any, fuzz::mixed(tau, any, 0.5), order)
        .function("complex_theta_nome", nome, index, z, disk, order)
        .function("neville_theta", neville, z, tau)
        .function("wide_theta", wide, index, z, tau, order)
        .function("rounded_or_overflow", wide, index, z, tau, order)
        .run();
}
