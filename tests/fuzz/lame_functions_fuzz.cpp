// Fuzz tests for nimblecas.lame_functions (Code Policy Rule 76).
// The laws are Lame's equation by differences, the periods and parities, the order of the eigenvalues, and
// polynomials as functions Ec and Es.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.special;
import nimblecas.elliptic_functions;
import nimblecas.lame_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

// First and second derivative by central differences of order 8 and 9 points, with an error of about
// 1e-14 (step rate)^-2 + (step rate)^8 of the size of f, for a function that changes with the given rate.
template <class F>
auto differences(F f, Complex x, Complex step) -> std::array<Complex, 3> {
    constexpr std::array first{4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0};
    constexpr std::array second{8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0};
    const Complex here = f(x);
    std::array<Complex, 3> out{here, 0.0, -205.0 / 72.0 * here};
    auto& [value, slope, curve] = out;
    for (const auto& [k, a, b] : std::views::zip(std::array{1.0, 2.0, 3.0, 4.0}, first, second)) {
        const Complex up = f(x + k * step);
        const Complex down = f(x - k * step);
        slope += a * (up - down);
        curve += b * (up + down);
    }
    slope /= step;
    curve /= step * step;
    return out;
}
auto real(const Result<double>& r) -> double { return r.value_or(std::nan("")); }
auto near(double a, double b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(a) || !std::isfinite(b)) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} and {}", what, a, b)};
}
// 29.2.1 by differences.
template <class F>
auto equation(F f, double h, double nu, double k2, double z) -> fuzz::Verdict {
    const double kappa = nu * (nu + 1.0) * k2;
    const double rate = std::sqrt(1.0 + std::abs(h) + std::abs(kappa));
    const auto [w, slope, curve] = differences([&](Complex x) { return Complex{real(f(x.real()))}; }, z, 0.0625 / rate);
    const auto sn = jacobi_elliptic(z, k2);
    if (!sn || !std::isfinite(std::abs(curve))) {
        return fuzz::skip();
    }
    const double size = std::abs(w) + std::abs(slope) / rate;
    return std::abs(curve + (h - kappa * sn->sn * sn->sn) * w) <= 3e-10 * rate * rate * (size + 1e-3) ? fuzz::pass() : fuzz::Verdict{"the equation"};
}
auto first_kind(double nu, std::int64_t m, double k2, double z) -> fuzz::Verdict {
    const int n = static_cast<int>(m);
    const auto f = [&](double x) { return lame_ec(nu, n, k2, x); };
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    return both(near(real(f(-z)), sign * real(f(z)), 0.0, "the parity"), equation(f, real(lame_a(nu, n, k2)), nu, k2, z));
}
auto second_kind(double nu, std::int64_t m, double k2, double z) -> fuzz::Verdict {
    const int n = static_cast<int>(m) + 1;
    const auto f = [&](double x) { return lame_es(nu, n, k2, x); };
    const double sign = n % 2 == 0 ? -1.0 : 1.0;
    return both(near(real(f(-z)), sign * real(f(z)), 0.0, "the parity"), equation(f, real(lame_b(nu, n, k2)), nu, k2, z));
}
// 29.3(i) and (ii): the eigenvalues grow with m, a_nu^m < b_nu^(m+1) (their doubles can be equal), nu -> -1 - nu, and for integers 0 <= m <= nu
// a_nu^m(k^2) + a_nu^(nu-m)(1 - k^2) = nu (nu + 1), b_nu^m(k^2) + b_nu^(nu-m+1)(1 - k^2) = nu (nu + 1).
auto eigenvalues(double nu, std::int64_t order, std::int64_t part, double k2) -> fuzz::Verdict {
    const int m = static_cast<int>(part);
    const double a = real(lame_a(nu, m, k2));
    const double next = std::min(real(lame_a(nu, m + 1, k2)), real(lame_b(nu, m + 1, k2)));
    const auto mirror = near(real(lame_a(-1.0 - nu, m, k2)), a, 0.0, "-1 - nu");
    const int n = static_cast<int>(order);
    const int k = std::min(m, n);
    const double sum = n * (n + 1.0);
    const auto dual = near(real(lame_a(n, k, k2)) + real(lame_a(n, n - k, 1.0 - k2)), sum, 1e-14 * (1.0 + sum), "a");
    const auto dual_b = k == 0 ? fuzz::skip() : near(real(lame_b(n, k, k2)) + real(lame_b(n, n - k + 1, 1.0 - k2)), sum, 1e-14 * (1.0 + sum), "b");
    return both(both(a <= next + 1e-15 * std::abs(a) || std::isnan(a + next) ? fuzz::pass() : fuzz::Verdict{"the order"}, mirror), both(dual, dual_b));
}
// 29.12: the function is a product of sn, cn and dn, as its name says, and a polynomial of degree n in sn^2.
auto polynomial(std::int64_t kind, std::int64_t degree, std::int64_t part, double k2) -> fuzz::Verdict {
    using enum LamePolynomial;
    const auto which = static_cast<LamePolynomial>(kind);
    const int n = static_cast<int>(degree);
    const int m = static_cast<int>(std::min(part, degree));
    const bool has_s = which == s || which == sc || which == sd || which == scd;
    const bool has_c = which == c || which == sc || which == cd || which == scd;
    const bool has_d = which == d || which == sd || which == cd || which == scd;
    std::vector<double> x;
    std::vector<double> y;
    double size = 0.0;
    for (int i = 0; i <= n + 1; ++i) {
        const double at = 0.1 + 0.12 * i;
        const auto e = jacobi_elliptic(at, k2);
        const double factor = (has_s ? e->sn : 1.0) * (has_c ? e->cn : 1.0) * (has_d ? e->dn : 1.0);
        x.push_back(e->sn * e->sn);
        y.push_back(real(lame_polynomial(which, n, m, k2, at)) / factor);
        size = std::max(size, std::abs(y.back()));
    }
    // The value at the last point by Lagrange's formula from the others.
    double sum = 0.0;
    double weights = 0.0;
    for (const auto& [i, a] : std::views::zip(x, y) | std::views::take(n + 1) | std::views::enumerate) {
        double product = 1.0;
        for (const auto& [k, b] : x | std::views::take(n + 1) | std::views::enumerate) {
            product *= k == i ? 1.0 : (x.back() - b) / (std::get<0>(a) - b);
        }
        sum += product * std::get<1>(a);
        weights += std::abs(product);
    }
    return near(sum, y.back(), 1e-13 * weights * size, "a polynomial in sn^2");
}
auto polynomial_value(std::int64_t kind, std::int64_t degree, std::int64_t part, double k2) -> fuzz::Verdict {
    const auto which = static_cast<LamePolynomial>(kind);
    const int n = static_cast<int>(degree);
    const int m = static_cast<int>(std::min(part, degree));
    const double h = real(lame_polynomial_eigenvalue(which, n, m, k2));
    const std::array orders{2 * n, 2 * n + 1, 2 * n + 1, 2 * n + 1, 2 * n + 2, 2 * n + 2, 2 * n + 2, 2 * n + 3};
    const double nu = orders[static_cast<std::size_t>(kind)];
    return equation([&](double x) { return lame_polynomial(which, n, m, k2, x); }, h, nu, k2, 0.7);
}

// The equation of the complex functions by differences along the real direction, across the vertical paths of the module; the
// reflections; and the values on the axis.
auto complex_functions(double nu, std::int64_t m, double k2, Complex z, bool second) -> fuzz::Verdict {
    const int n = static_cast<int>(m) + (second ? 1 : 0);
    const auto f = [&](Complex x) { return second ? complex_lame_es(nu, n, k2, x) : complex_lame_ec(nu, n, k2, x); };
    const double kappa = nu * (nu + 1.0) * k2;
    const double h = real(second ? lame_b(nu, n, k2) : lame_a(nu, n, k2));
    const double sign = (n % 2 == 0) != second ? 1.0 : -1.0;
    return zip_results(f(z), f(-z), f(std::conj(z)), complex_jacobi_elliptic(z, k2)).transform([&](const auto& v) {
        const auto& [w, turned, reflected, e] = v;
        if (turned != sign * w || reflected != std::conj(w)) {
            return fuzz::Verdict{"the reflections"};
        }
        const Complex potential = kappa * e.sn * e.sn - h;
        const double rate = std::sqrt(1.0 + std::abs(potential)) + std::abs(e.sn * e.dn / e.cn) + std::abs(e.cn * e.dn / e.sn);
        const auto [here, slope, curve] = differences([&](Complex x) { return f(x).value_or(std::nan("")); }, z, 0.03125 / rate);
        const double size = std::abs(here) + std::abs(slope) / rate;
        return !std::isfinite(std::abs(curve)) || !std::isfinite(rate)       ? fuzz::skip()
               : std::abs(curve - potential * here) <= 1e-8 * rate * rate * size ? fuzz::pass() : fuzz::Verdict{"the equation"};
    }).value_or(fuzz::skip());
}
auto complex_first(double nu, std::int64_t m, double k2, Complex z) -> fuzz::Verdict { return complex_functions(nu, m, k2, z, false); }
auto complex_second(double nu, std::int64_t m, double k2, Complex z) -> fuzz::Verdict { return complex_functions(nu, m, k2, z, true); }
// The polynomials of degree 0 are products of sn, cn and dn in the whole plane: the ratio at z and at a real point.
auto complex_products(std::int64_t kind, double k2, Complex z, double x) -> fuzz::Verdict {
    using enum LamePolynomial;
    const auto which = static_cast<LamePolynomial>(kind);
    const bool has_s = which == s || which == sc || which == sd || which == scd;
    const bool has_c = which == c || which == sc || which == cd || which == scd;
    const bool has_d = which == d || which == sd || which == cd || which == scd;
    const auto product = [&](Complex at) {
        return complex_jacobi_elliptic(at, k2).transform([&](const auto& e) { return (has_s ? e.sn : 1.0) * (has_c ? e.cn : 1.0) * (has_d ? e.dn : 1.0); });
    };
    return zip_results(complex_lame_polynomial(which, 0, 0, k2, z), complex_lame_polynomial(which, 0, 0, k2, x), product(z), product(x)).transform([](const auto& v) {
        const auto& [w, w0, p, p0] = v;
        return cancels({w * p0, -w0 * p}, 1e-14, "a product of sn, cn and dn");
    }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto nu = fuzz::mixed(grid(640), fuzz::mapped(fuzz::integers(-6, 9), [](std::int64_t n) { return static_cast<double>(n); }), 0.4);
    const auto k2 = fuzz::mapped(fuzz::integers(1, 63), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto m = fuzz::integers(0, 9);
    const auto z = grid(400);
    const auto wild = fuzz::mixed(grid(300), fuzz::any_real(), 0.4);
    const auto kind = fuzz::integers(0, 7);
    const auto small = fuzz::integers(0, 4);
    const auto any_order = fuzz::mixed(fuzz::integers(-2, 12), fuzz::integers(-2, 400), 0.3);
    const auto polynomial_kind = fuzz::mapped(kind, [](std::int64_t k) { return static_cast<LamePolynomial>(k); });
    const auto k2_or_not = fuzz::mixed(k2, fuzz::any_real(), 0.2);
    const auto small_nu = fuzz::reals(-3.0, 6.0);
    const auto modulus = fuzz::reals(0.05, 0.95);
    const auto plane = fuzz::complex_of(fuzz::reals(-5.0, 5.0), fuzz::reals(-6.0, 6.0));
    const auto loose_nu = fuzz::mixed(small_nu, fuzz::any_real(), 0.2);
    const auto loose_modulus = fuzz::mixed(modulus, fuzz::any_real(), 0.2);
    const auto any_plane = fuzz::mixed(plane, any, 0.2);
    return fuzz::Suite("fuzz: nimblecas.lame_functions", 12)
        .function("lame_ec", first_kind, nu, m, k2, z)
        .function("lame_es", second_kind, nu, m, k2, z)
        .function("lame_a", eigenvalues, nu, fuzz::integers(1, 12), m, k2)
        .function("lame_b", eigenvalues, nu, fuzz::integers(1, 12), m, k2)
        .function("lame_polynomial", polynomial, kind, small, small, k2)
        .function("lame_polynomial_eigenvalue", polynomial_value, kind, small, small, k2)
        .function("lame_a", lame_a, wild, any_order, k2_or_not)
        .function("lame_b", lame_b, wild, any_order, k2_or_not)
        .function("lame_ec", lame_ec, wild, any_order, k2_or_not, wild)
        .function("lame_es", lame_es, wild, any_order, k2_or_not, wild)
        .function("lame_polynomial", lame_polynomial, polynomial_kind, any_order, any_order, k2_or_not, wild)
        .function("lame_polynomial_eigenvalue", lame_polynomial_eigenvalue, polynomial_kind, any_order, any_order, k2_or_not)
        .function("complex_lame_ec", complex_first, small_nu, fuzz::integers(0, 5), modulus, plane)
        .function("complex_lame_es", complex_second, small_nu, fuzz::integers(0, 5), modulus, plane)
        .function("complex_lame_polynomial", complex_products, fuzz::integers(0, 7), modulus, plane, fuzz::reals(0.2, 1.4))
        .function("complex_lame_ec", complex_lame_ec, loose_nu, fuzz::integers(-1, 30), loose_modulus, any_plane)
        .function("complex_lame_es", complex_lame_es, loose_nu, fuzz::integers(-1, 30), loose_modulus, any_plane)
        .function("complex_lame_polynomial", [](std::int64_t kind, std::int64_t n, std::int64_t m, double k2, Complex z) { return complex_lame_polynomial(static_cast<LamePolynomial>(kind), static_cast<int>(n), static_cast<int>(m), k2, z); },
                  fuzz::integers(-1, 9), fuzz::integers(-1, 12), fuzz::integers(-1, 12), loose_modulus, any_plane)
        .run();
}
