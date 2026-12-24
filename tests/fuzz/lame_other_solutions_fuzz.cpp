// Fuzz tests for nimblecas.lame_other_solutions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.lame_equation;
import nimblecas.lame_functions;
import nimblecas.lame_other_solutions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    return !std::isfinite(std::abs(a - b)) || !std::isfinite(tolerance) ? fuzz::skip() : holds(std::abs(a - b) <= tolerance, std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag()));
}
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
// Value and derivative by central differences of order 4.
template <class F>
auto jet(F f, Complex x, double step) -> std::pair<Complex, Complex> { return {f(x), (8.0 * (f(x + step) - f(x - step)) - (f(x + 2.0 * step) - f(x - 2.0 * step))) / (12.0 * step)}; }
auto quarter(double k2) -> double { return wide_quarter_periods(WideReal{k2}).real.to_double(); }
auto other(double k2) -> double { return wide_quarter_periods(WideReal{k2}).imaginary.to_double(); }
// The distance from the nearest pole.
auto clearance(double k2, Complex z) -> double {
    const double x = std::remainder(z.real(), 2.0 * quarter(k2));
    const double y = std::remainder(z.imag() - other(k2), 2.0 * other(k2));
    return std::hypot(x, y);
}
template <class A, class B>
auto wronskian(A a, B b, Complex z, double rate, double want, std::string_view what) -> fuzz::Verdict {
    const auto [v, dv] = jet(a, z, 0.002 / rate);
    const auto [w, dw] = jet(b, z, 0.002 / rate);
    return near(v * dw - dv * w, want, 1e-9 * rate * (std::abs(v) + std::abs(dv) / rate) * (std::abs(w) + std::abs(dw) / rate), what);
}

auto second(std::int64_t which, std::int64_t above, std::int64_t number, double k2, Complex z) -> fuzz::Verdict {
    const auto kind = static_cast<LamePolynomial>(which);
    const int n = static_cast<int>(above + number);
    const int m = static_cast<int>(number);
    const double distance = clearance(k2, z);
    if (distance < 0.2) {
        return fuzz::skip();
    }
    const auto e = [&](Complex x) { return value(complex_lame_polynomial(kind, n, m, k2, x)); };
    const auto f = [&](Complex x) { return value(lame_polynomial_second(kind, n, m, k2, x)); };
    const double rate = (2.0 * n + 4.0) / std::min(distance, 1.0);
    // F(2 i K' - z) = +-F(z), where E goes with the other sign.
    const Complex mirror = Complex{0.0, 2.0 * other(k2)} - z;
    const double sign = std::abs(e(mirror) - e(z)) < std::abs(e(mirror) + e(z)) ? -1.0 : 1.0;
    return both(wronskian(e, f, z, rate, 1.0, "E F' - E' F = 1"), near(f(mirror), sign * f(z), 1e-13 * rate * (std::abs(f(z)) + std::abs(e(z))), "the symmetry about i K'"));
}
auto algebraic(std::int64_t above, std::int64_t number, double k2, double x, double y) -> fuzz::Verdict {
    const int n = static_cast<int>(above + number);
    const int m = static_cast<int>(number);
    const Complex z{x, y};
    const auto even = [&](Complex v) { return value(lame_algebraic_ec(n, m, k2, v)); };
    const auto odd = [&](Complex v) { return value(lame_algebraic_es(n, m, k2, v)); };
    const double turn = 4.0 * quarter(k2);
    const double rate = (2.0 * n + 4.0) / std::min(clearance(k2, z), 1.0);
    // -1 after the half of the period 8 K.
    const double size = std::abs(even(z)) + std::abs(odd(z)) + std::abs(even(z + turn)) + std::abs(odd(z + turn));
    const auto period = both(near(even(z + turn), -even(z), 1e-12 * rate * size, "4 K"), near(odd(z + turn), -odd(z), 1e-12 * rate * size, "4 K"));
    const auto parity = both(near(even(0.5 * turn - z), even(z), 1e-12 * rate * size, "even about K"), near(odd(0.5 * turn - z), -odd(z), 1e-12 * rate * size, "odd about K"));
    const auto order = n > m && lame_algebraic_eigenvalue(n, m, k2).value_or(0.0) >= lame_algebraic_eigenvalue(n, m + 1, k2).value_or(1e300) ? fuzz::Verdict{"the order"} : fuzz::pass();
    const bool beside = std::abs(std::remainder(x, 0.5 * turn)) < 0.2 && std::abs(y) > 0.8 * other(k2);
    return both(order, beside ? parity : both(both(period, parity), wronskian(even, odd, z, rate, -1.0, "the Wronskian")));
}
auto wangerin(double nu, std::int64_t number, double k2, double share) -> fuzz::Verdict {
    const int m = static_cast<int>(number);
    const double period = 2.0 * quarter(k2);
    const double x = share * period;
    const double h = lame_wangerin_eigenvalue(nu, m, k2).value_or(std::nan(""));
    const auto w = [&](double v) { return lame_wangerin(nu, m, k2, v).value_or(std::nan("")); };
    // W'' + (h - nu(nu+1) / sn^2) W = 0 by differences of order 8.
    constexpr std::array weights{8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0};
    const double rate = (nu + 2.0) / std::min(x, period - x) + std::sqrt(h);
    const double step = 0.03 / rate;
    double curve = -205.0 / 72.0 * w(x);
    double size = std::abs(w(x));
    for (const auto& [i, c] : weights | std::views::enumerate) {
        const double d = step * (static_cast<double>(i) + 1.0);
        curve += c * (w(x + d) + w(x - d));
        size = std::max({size, std::abs(w(x + d)), std::abs(w(x - d))});
    }
    curve /= step * step;
    const double sn = wide_jacobi_phase(WideReal{x}, WideReal{k2}).re.to_double();
    const auto equation = near(curve + (h - nu * (nu + 1.0) / (sn * sn)) * w(x), 0.0, 1e-9 * rate * rate * size, "the equation");
    const auto mirror = near(w(period - x), m % 2 == 0 ? w(x) : -w(x), 1e-13 * rate * size, "the reflection");
    const auto start = near(w(1e-6) * std::pow(1e-6, -nu - 1.0), 1.0, 1e-10 * (1.0 + h), "the start");
    const bool grows = h < lame_wangerin_eigenvalue(nu, m + 1, k2).value_or(1e300) && h > lame_wangerin_eigenvalue(nu, m, 0.5 * (1.0 + k2)).value_or(-1.0);
    return both(both(equation, mirror), both(start, holds(!std::isfinite(h) || grows, "the order of the eigenvalues")));
}

}  // namespace

auto main() -> int {
    const auto k2 = fuzz::mapped(fuzz::integers(2, 60), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto part = fuzz::reals(-3.0, 3.0);
    const auto number = fuzz::integers(0, 4);
    const auto wild = fuzz::mixed(part, fuzz::any_real(), 0.2);
    const auto wild_z = fuzz::complex_of(wild, wild);
    const auto wild_n = fuzz::mixed(fuzz::integers(-1, 9), fuzz::integers(-2, 310), 0.2);
    return fuzz::Suite("fuzz: nimblecas.lame_other_solutions", 6)
        .law("lame_polynomial_second", second, fuzz::integers(0, 7), number, number, k2, fuzz::complex_of(part, part))
        .law("lame_algebraic_ec", algebraic, number, number, k2, part, part)
        .law("lame_algebraic_es", algebraic, number, number, k2, part, fuzz::reals(0.0, 0.0))
        .law("lame_algebraic_eigenvalue", algebraic, number, number, k2, part, part)
        .law("lame_wangerin", wangerin, fuzz::reals(-0.5, 8.0), fuzz::integers(0, 8), k2, fuzz::reals(0.05, 0.95))
        .law("lame_wangerin_eigenvalue", wangerin, fuzz::reals(-0.5, 0.5), fuzz::integers(0, 3), k2, fuzz::reals(0.05, 0.95))
        .function("second_anywhere", [](std::int64_t k, int n, int m, double p, Complex z) { return lame_polynomial_second(static_cast<LamePolynomial>(k), n, m, p, z); }, fuzz::integers(0, 7), wild_n, fuzz::integers(0, 1), fuzz::mixed(k2, fuzz::any_real(), 0.1), wild_z)
        .function("algebraic_anywhere", lame_algebraic_ec, wild_n, fuzz::integers(0, 1), fuzz::mixed(k2, fuzz::any_real(), 0.1), wild_z)
        .function("wangerin_anywhere", lame_wangerin, fuzz::mixed(fuzz::reals(-0.5, 9.0), fuzz::any_real(), 0.1), wild_n, fuzz::mixed(k2, fuzz::any_real(), 0.1), fuzz::mixed(fuzz::reals(0.0, 3.2), fuzz::any_real(), 0.1))
        .run();
}
