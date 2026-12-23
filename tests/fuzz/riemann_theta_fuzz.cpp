// Fuzz tests for nimblecas.riemann_theta (Code Policy Rule 76).
// The laws are the quasi-periods (DLMF 21.3), the modular transformations (21.5) and the reduction to
// the theta functions of one variable; the implementation adds the terms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.theta_functions;
import nimblecas.riemann_theta;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr double kPi = std::numbers::pi;
const Complex kI{0.0, 1.0};
const Complex kNone{std::nan(""), 0.0};

auto close(Complex a, Complex b, double tolerance, double floor) -> bool {
    return std::abs(a - b) <= tolerance * std::max({std::abs(a), std::abs(b), floor});
}
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// Two variables: omega = [a, b; b, d] with a positive definite imaginary part.
struct Two {
    std::vector<Complex> z;
    Complex a, b, d;
    [[nodiscard]] auto omega() const -> std::vector<Complex> { return {a, b, b, d}; }
};
auto two(Complex z, Complex w, Complex a, Complex d, Complex c) -> Two {
    // |Im b| < sqrt(Im a Im d).
    return {{z, w}, a, Complex{c.real(), c.imag() * std::sqrt(a.imag() * d.imag())}, d};
}
// The largest term, for the size of rounding errors.
auto peak(const Two& p) -> double {
    const double det = p.a.imag() * p.d.imag() - p.b.imag() * p.b.imag();
    const double x = p.z.front().imag();
    const double y = p.z.back().imag();
    return std::exp(kPi * (p.d.imag() * x * x - 2.0 * p.b.imag() * x * y + p.a.imag() * y * y) / det);
}

auto periods(Complex z, Complex w, Complex a, Complex d, Complex c) -> fuzz::Verdict {
    const Two p = two(z, w, a, d, c);
    const auto f = [](const Two& q) { return riemann_theta(q.z, q.omega()).value_or(kNone); };
    const Complex v = f(p);
    const double size = 100.0 * peak(p) * (1.0 + std::norm(z) + std::norm(w) + std::norm(a) + std::norm(d) + std::norm(p.b));
    Two moved = p;
    moved.z.front() += 1.0;
    if (!close(f(moved), v, 1e-14, size)) {
        return "z_1 + 1";
    }
    moved = p;
    moved.z.front() += p.a;
    moved.z.back() += p.b;
    const Complex factor = std::exp(-kI * kPi * (p.a + 2.0 * z));
    if (!close(f(moved), factor * v, 1e-14, size * std::abs(factor) + 100.0 * peak(moved))) {
        return "z + the first column";
    }
    // Omega + 2 on the diagonal and + 1 off it, and the exchange of the variables.
    moved = p;
    moved.a += 2.0;
    moved.b += 1.0;
    if (!close(f(moved), v, 1e-14, size)) {
        return "Omega + an even matrix";
    }
    return verdict(close(f(Two{{w, z}, p.d, p.b, p.a}), v, 1e-14, size), "the exchange of the variables");
}
// 21.5.9 for the inverse: theta(Omega^-1 z | -Omega^-1) = sqrt(det(-i Omega)) exp(i pi z Omega^-1 z) theta(z | Omega).
auto inverse(Complex z, Complex w, Complex a, Complex d, Complex c) -> fuzz::Verdict {
    const Two p = two(z, w, a, d, c);
    const Complex det = p.a * p.d - p.b * p.b;
    const Two other{{(p.d * z - p.b * w) / det, (p.a * w - p.b * z) / det}, -p.d / det, p.b / det, -p.a / det};
    const Complex exponent = kI * kPi * (z * other.z.front() + w * other.z.back());
    const auto left = riemann_theta(other.z, other.omega());
    const auto right = riemann_theta(p.z, p.omega());
    if (!left || !right) {
        return fuzz::skip();
    }
    // The root of det(-i Omega) is the product of the roots of its two pivots, each in the right half plane.
    const Complex root = std::sqrt(-kI * p.a) * std::sqrt(-kI * det / p.a);
    const double loss = 1e-13 * (1.0 + std::norm(p.a) + std::norm(p.d)) * (1.0 + std::norm(z) + std::norm(w)) * (1.0 + 1.0 / std::norm(det));
    return verdict(close(*left, root * std::exp(exponent) * *right, loss, peak(other) + std::abs(root * std::exp(exponent)) * peak(p)), "the inverse of Omega");
}
// A diagonal Omega gives products of theta_3; characteristics of halves give the other three functions.
auto product(Complex z, Complex w, Complex a, Complex d, std::int64_t first, std::int64_t second) -> fuzz::Verdict {
    const auto alpha = [](std::int64_t j) { return j == 1 || j == 2 ? 0.5 : 0.0; };
    const auto beta = [](std::int64_t j) { return j == 1 || j == 4 ? 0.5 : 0.0; };
    const auto one = [](std::int64_t j, Complex x, Complex tau) {
        return complex_theta(static_cast<int>(j), kPi * x, tau).value_or(kNone) * (j == 1 ? -1.0 : 1.0);
    };
    const std::vector<Complex> omega{a, 0.0, 0.0, d};
    const auto v = riemann_theta(std::vector{z, w}, omega, {{alpha(first), alpha(second)}, {beta(first), beta(second)}});
    const double size = peak(Two{{z, w}, a, 0.0, d}) * (1.0 + std::abs(z) + std::abs(w));
    return verdict(v && close(*v, one(first, z, a) * one(second, w, d), 1e-14, 10.0 * size), "a product of two");
}
// A characteristic is a shift of z (21.2.5).
auto characteristic(Complex z, Complex w, Complex a, Complex d, Complex c, double s, double u) -> fuzz::Verdict {
    const Two p = two(z, w, a, d, c);
    const auto v = riemann_theta(p.z, p.omega(), {{s, 0.0}, {0.0, u}});
    Two moved = p;
    moved.z.front() += s * p.a;
    moved.z.back() += s * p.b + u;
    const Complex factor = std::exp(2.0 * kI * kPi * (s * s * p.a / 2.0 + s * z));
    const Complex other = riemann_theta(moved.z, moved.omega()).value_or(kNone);
    const double size = (peak(p) + std::abs(factor) * peak(moved)) * (1.0 + std::norm(z) + std::norm(w) + std::norm(a) + std::norm(p.b));
    return verdict(v && close(*v, factor * other, 1e-13, size), "a characteristic");
}
auto scaled(Complex z, Complex w, Complex a, Complex d, Complex c) -> fuzz::Verdict {
    const Two p = two(z, w, a, d, c);
    const auto v = scaled_riemann_theta(p.z, p.omega());
    const auto plain = riemann_theta(p.z, p.omega());
    return verdict(v && plain && close(*v * peak(p), *plain, 1e-13 * (1.0 + std::log(peak(p))), 0.0), "the scale");
}
// Every argument gives a value or an error.
auto total(Complex z, Complex a, Complex b, Complex c, Complex d, double s) -> fuzz::Verdict {
    const std::vector<Complex> omega{a, b, c, d};
    const auto v = riemann_theta(std::vector{z, z}, omega, {{s, 0.0}, {0.0, s}});
    return verdict((v && std::isfinite(v->real()) && std::isfinite(v->imag())) || !v, "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto z = fuzz::complex_of(fuzz::reals(-1.0, 1.0), fuzz::reals(-0.7, 0.7));
    const auto tau = fuzz::complex_of(fuzz::reals(-1.0, 1.0), fuzz::reals(0.5, 2.5));
    const auto corner = fuzz::complex_of(fuzz::reals(-1.0, 1.0), fuzz::reals(-0.8, 0.8));
    const auto index = fuzz::integers(1, 4);
    const auto shift = fuzz::reals(-1.0, 1.0);
    const auto any = fuzz::mixed(tau, fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), 0.2);
    return fuzz::Suite("fuzz: nimblecas.riemann_theta", 60)
        .function("riemann_theta", periods, z, z, tau, tau, corner)
        .function("riemann_theta", inverse, z, z, tau, tau, corner)
        .function("riemann_theta", product, z, z, tau, tau, index, index)
        .function("riemann_theta", characteristic, z, z, tau, tau, corner, shift, shift)
        .function("riemann_theta", total, z, any, any, any, any, fuzz::any_real())
        .function("scaled_riemann_theta", scaled, z, z, tau, tau, corner)
        .run();
}
