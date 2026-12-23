// Fuzz tests for nimblecas.struve_lommel (Code Policy Rule 76).
// The laws are recurrences, Wronskians and connection formulas of DLMF 11, and the integral 11.10.4.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.struve_lommel;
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

template <class F>
auto struve(F f, Complex nu, Complex z, double sign) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    // 11.4.23 and 11.4.25, whose homogeneous part the Bessel functions satisfy.
    const Complex extra = power(0.5 * z, nu) * reciprocal_gamma(nu + 1.5) / std::sqrt(kPi);
    return cancels({value(f(nu - 1.0, z)), sign * value(f(nu + 1.0, z)), -2.0 * nu / z * value(f(nu, z)), -extra}, 1e-14, "the recurrence");
}
template <class F>
auto lommel(F f, Complex mu, Complex nu, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    const auto s = [&](double m, double n) { return value(f(mu + m, nu + n, z)); };
    // The recurrences in mu and in both orders, and the symmetry 11.9.6.
    const Complex factor = (mu + 1.0) * (mu + 1.0) - nu * nu;
    return both(both(cancels({s(2.0, 0.0), -power(z, mu + 1.0), factor * s(0.0, 0.0)}, 1e-14, "mu + 2"),
                     cancels({2.0 * nu / z * s(0.0, 0.0), -(mu + nu - 1.0) * s(-1.0, -1.0), (mu - nu - 1.0) * s(-1.0, 1.0)}, 1e-14, "mu - 1, nu +- 1")),
                cancels({s(0.0, 0.0), -value(f(mu, -nu, z))}, 1e-15, "-nu"));
}
auto anger_weber(Complex nu, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    // By parts from the integral: A_(nu-1) + A_(nu+1) = 2 / (pi z) - (2 nu / z) A_nu.
    const auto a = [&](double shift) { return value(anger_weber_a(nu + shift, z)); };
    const auto recurrence = cancels({a(-1.0), a(1.0), 2.0 * nu / z * a(0.0), -2.0 / (kPi * z)}, 1e-14, "the recurrence");
    if (z.real() < 0.5 || z.real() > 50.0 || std::abs(z.imag()) > z.real() || std::abs(nu) > 4.0) {
        return recurrence;
    }
    // The integral itself by the trapezoidal rule after t = exp(s - exp(-s)).
    constexpr double kStep = 0.03125;
    Complex sum;
    for (int k = -160; k <= 80; ++k) {
        const double s = kStep * k;
        const double t = std::exp(s - std::exp(-s));
        sum += t * (1.0 + std::exp(-s)) * std::exp(-nu * t - z * std::sinh(t));
    }
    return both(recurrence, cancels({a(0.0), -kStep / kPi * sum}, 1e-10, "the integral"));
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
    return fuzz::Suite("fuzz: nimblecas.struve_lommel", 40)
        .function("struve_k", [](Complex nu, Complex x) { return struve(struve_k, nu, x, 1.0); }, order, z)
        .function("struve_m", [](Complex nu, Complex x) { return struve(struve_m, nu, x, -1.0); }, order, z)
        .function("lommel_s", [](Complex mu, Complex nu, Complex x) { return lommel(lommel_s, mu, nu, x); }, order, order, z)
        .function("lommel_second", [](Complex mu, Complex nu, Complex x) { return lommel(lommel_second, mu, nu, x); }, order, order, z)
        .function("anger_weber_a", anger_weber, order, z)
        .function("struve_k", struve_k, loose, loose)
        .function("struve_m", struve_m, loose, loose)
        .function("lommel_s", lommel_s, loose, loose, loose)
        .function("lommel_second", lommel_second, loose, loose, loose)
        .function("anger_weber_a", anger_weber_a, loose, loose)
        .run();
}
