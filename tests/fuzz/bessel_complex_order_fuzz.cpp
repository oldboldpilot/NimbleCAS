// Fuzz tests for nimblecas.bessel_complex_order (Code Policy Rule 76).
// The laws are recurrences, Wronskians and connection formulas of DLMF 10.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.bessel_complex_order;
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

// 10.6.1 with sign 1 and 10.29.1 with sign -1; for K the factor has the other sign.
template <class F>
auto recurrence(F f, Complex nu, Complex z, double sign, double turn) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    return cancels({value(f(nu - 1.0, z)), sign * value(f(nu + 1.0, z)), -turn * 2.0 * nu / z * value(f(nu, z))}, 1e-14, "the recurrence");
}
// 10.5.2.
auto wronskian_jy(Complex nu, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    return cancels({value(bessel_j_of_order(nu + 1.0, z)) * value(bessel_y_of_order(nu, z)), -value(bessel_j_of_order(nu, z)) * value(bessel_y_of_order(nu + 1.0, z)), -2.0 / (kPi * z)}, 1e-14, "the Wronskian");
}
// 10.28.2.
auto wronskian_ik(Complex nu, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    return cancels({value(bessel_i_of_order(nu, z)) * value(bessel_k_of_order(nu + 1.0, z)), value(bessel_i_of_order(nu + 1.0, z)) * value(bessel_k_of_order(nu, z)), -1.0 / z}, 1e-14, "the Wronskian");
}
// 10.4.3.
auto hankel_sum(Complex nu, Complex z) -> fuzz::Verdict {
    const Complex j = value(bessel_j_of_order(nu, z));
    const Complex y = value(bessel_y_of_order(nu, z));
    return both(cancels({value(hankel_1_of_order(nu, z)), -j, -kI * y}, 1e-14, "H1 = J + iY"), cancels({value(hankel_2_of_order(nu, z)), -j, kI * y}, 1e-14, "H2 = J - iY"));
}
auto spherical(std::int64_t n, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    const auto f = [&](std::int64_t k) { return value(spherical_bessel_i2(k, z)); };
    // i_0^(2) = cosh z / z, and 10.51.4.
    const auto start = std::abs(z) < 20.0 ? cancels({f(0), -std::cosh(z) / z}, 1e-13 / std::max(1e-9, std::min(1.0, std::abs(std::cosh(z)))), "cosh z / z") : fuzz::pass();
    return both(start, cancels({f(n - 1), -f(n + 1), -static_cast<double>(2 * n + 1) / z * f(n)}, 1e-14, "the recurrence"));
}
auto kelvin(double nu, double x) -> fuzz::Verdict {
    if (x == 0.0) {
        return fuzz::skip();
    }
    // 10.63.1 and 10.63.2: f_(nu-1) + f_(nu+1) = -(nu sqrt 2 / x) (f_nu - g_nu) for (f, g) = (ber, bei), (bei, -ber), ..
    const double factor = nu * std::numbers::sqrt2 / x;
    const auto law = [&](auto f, auto g, double sign, std::string_view what) {
        const auto of = [&](auto h, double shift) { return h(nu + shift, x).value_or(std::nan("")); };
        return cancels({of(f, -1.0), of(f, 1.0), factor * of(f, 0.0), -sign * factor * of(g, 0.0)}, 1e-14, what);
    };
    return both(both(law(kelvin_ber_of_order, kelvin_bei_of_order, 1.0, "ber"), law(kelvin_bei_of_order, kelvin_ber_of_order, -1.0, "bei")),
                both(law(kelvin_ker_of_order, kelvin_kei_of_order, 1.0, "ker"), law(kelvin_kei_of_order, kelvin_ker_of_order, -1.0, "kei")));
}
// A value with its error is the one that the other function rounds.
template <class B, class F>
auto same(B ball, F f, Complex nu, Complex z) -> fuzz::Verdict {
    return ball(WideComplex{nu}, WideComplex{z}).rounded() == f(nu, z) ? fuzz::pass() : fuzz::Verdict{"another value"};
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto z = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(500)), 0.6), fuzz::complex_of(grid(20000), grid(20000)), 0.3);
    const auto loose = fuzz::mixed(z, any, 0.4);
    const auto x = fuzz::mapped(fuzz::integers(1, 5000), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    return fuzz::Suite("fuzz: nimblecas.bessel_complex_order", 40)
        .function("bessel_j_of_order", [](Complex nu, Complex x) { return recurrence(bessel_j_of_order, nu, x, 1.0, 1.0); }, order, z)
        .function("bessel_y_of_order", [](Complex nu, Complex x) { return recurrence(bessel_y_of_order, nu, x, 1.0, 1.0); }, order, z)
        .function("bessel_i_of_order", [](Complex nu, Complex x) { return recurrence(bessel_i_of_order, nu, x, -1.0, 1.0); }, order, z)
        .function("bessel_k_of_order", [](Complex nu, Complex x) { return recurrence(bessel_k_of_order, nu, x, -1.0, -1.0); }, order, z)
        .function("hankel_1_of_order", [](Complex nu, Complex x) { return recurrence(hankel_1_of_order, nu, x, 1.0, 1.0); }, order, z)
        .function("hankel_2_of_order", [](Complex nu, Complex x) { return recurrence(hankel_2_of_order, nu, x, 1.0, 1.0); }, order, z)
        .function("bessel_y_of_order", wronskian_jy, order, z)
        .function("bessel_k_of_order", wronskian_ik, order, z)
        .function("hankel_1_of_order", hankel_sum, order, z)
        .function("spherical_bessel_i2", spherical, fuzz::integers(1, 40), z)
        .function("kelvin_ber_of_order", kelvin, grid(300), x)
        .function("kelvin_bei_of_order", kelvin, grid(300), x)
        .function("kelvin_ker_of_order", kelvin, grid(300), x)
        .function("kelvin_kei_of_order", kelvin, grid(300), x)
        .function("ball_bessel_j", [](Complex nu, Complex x) { return same(ball_bessel_j, bessel_j_of_order, nu, x); }, order, z)
        .function("ball_bessel_y", [](Complex nu, Complex x) { return same(ball_bessel_y, bessel_y_of_order, nu, x); }, order, z)
        .function("ball_bessel_i", [](Complex nu, Complex x) { return same(ball_bessel_i, bessel_i_of_order, nu, x); }, order, z)
        .function("ball_bessel_k", [](Complex nu, Complex x) { return same(ball_bessel_k, bessel_k_of_order, nu, x); }, order, z)
        .function("ball_hankel_1", [](Complex nu, Complex x) { return same(ball_hankel_1, hankel_1_of_order, nu, x); }, order, z)
        .function("ball_hankel_2", [](Complex nu, Complex x) { return same(ball_hankel_2, hankel_2_of_order, nu, x); }, order, z)
        .function("bessel_j_of_order", bessel_j_of_order, loose, loose)
        .function("bessel_y_of_order", bessel_y_of_order, loose, loose)
        .function("bessel_i_of_order", bessel_i_of_order, loose, loose)
        .function("bessel_k_of_order", bessel_k_of_order, loose, loose)
        .function("hankel_1_of_order", hankel_1_of_order, loose, loose)
        .function("hankel_2_of_order", hankel_2_of_order, loose, loose)
        .function("spherical_bessel_i2", spherical_bessel_i2, fuzz::mixed(fuzz::integers(-2, 300), fuzz::Arbitrary<std::int64_t>::make(), 0.2), loose)
        .function("kelvin_ber_of_order", kelvin_ber_of_order, fuzz::mixed(grid(300), fuzz::any_real(), 0.3), fuzz::mixed(x, fuzz::any_real(), 0.4))
        .function("kelvin_bei_of_order", kelvin_bei_of_order, fuzz::mixed(grid(300), fuzz::any_real(), 0.3), fuzz::mixed(x, fuzz::any_real(), 0.4))
        .function("kelvin_ker_of_order", kelvin_ker_of_order, fuzz::mixed(grid(300), fuzz::any_real(), 0.3), fuzz::mixed(x, fuzz::any_real(), 0.4))
        .function("kelvin_kei_of_order", kelvin_kei_of_order, fuzz::mixed(grid(300), fuzz::any_real(), 0.3), fuzz::mixed(x, fuzz::any_real(), 0.4))
        .run();
}
